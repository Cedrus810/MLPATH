"""M3 Stage 3.1 runner: network-driven multi-basin E/F-only JAX shooting.

Reads ``min_table.json`` and ``ts_table.json`` from an AFIR network directory,
builds automatic bond-graph basin cores (zero system hardcoding), runs paired
``+v/-v`` NVE shooting at ``--temp`` (default 384 K) with online hysteresis
first-entry (continuing to ``--fs``), and persists resume-safe ``shots.jsonl``,
compact observables + sparse 3D snapshots (``.npz``), and ``shoot_summary.json``.

Usage:
    python benchmarks/afir_mc/run_network_shoot.py \
        --system b09 --network-dir <NET_DIR> --out <OUT_DIR> \
        [--n-pairs 32] [--temp 384] [--fs 500] [--seed 20261216]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from explore.afir_batch import _evaluate  # noqa: E402
from explore.kinetics_shoot import (  # noqa: E402
    BasinCatalog,
    ShotRequest,
    append_shot_records,
    load_completed_keys,
    run_shooting_batch,
    summarize_paired_shots,
)
from explore.ledger import Ledger  # noqa: E402


def _select_ts_nodes(ts_list: list[dict], ts_ids: list[str] | None, only_connected: bool, max_ts: int):
    nodes = list(ts_list)
    if ts_ids:
        want = set(ts_ids)
        nodes = [t for t in nodes if t["ts_id"] in want]
    elif only_connected:
        nodes = [t for t in nodes if t.get("link_status") == "connected"]
    nodes.sort(key=lambda t: (float(t["energy_eV"]), t["ts_id"]))
    if max_ts > 0:
        nodes = nodes[:max_ts]
    return nodes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--system", default="b09")
    ap.add_argument("--network-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-pairs", type=int, default=32)
    ap.add_argument("--temp", type=float, default=384.0)
    ap.add_argument("--fs", type=float, default=500.0)
    ap.add_argument("--dt-fs", type=float, default=0.5)
    ap.add_argument("--record-every-fs", type=float, default=5.0)
    ap.add_argument("--snapshot-every-fs", type=float, default=25.0)
    ap.add_argument("--hysteresis-fs", type=float, default=10.0)
    ap.add_argument("--batch-pairs", type=int, default=32)
    ap.add_argument("--ts-ids", default="", help="Comma-separated TS IDs (optional)")
    ap.add_argument("--only-connected", type=int, default=1)
    ap.add_argument("--max-ts", type=int, default=12)
    ap.add_argument("--seed", type=int, default=20261216)
    ap.add_argument("--evaluator", default="jax", choices=["jax", "jax_fast", "torch"])
    args = ap.parse_args()

    t0 = time.monotonic()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    net_dir = Path(args.network_dir)

    # Build JAX evaluator BEFORE anything touches PyTorch CUDA
    ev = R.make_evaluator(None, args.evaluator)
    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    masses = atoms.get_masses()

    min_data = json.loads((net_dir / "min_table.json").read_text())
    ts_data = json.loads((net_dir / "ts_table.json").read_text())
    catalog = BasinCatalog.from_min_nodes(atoms.numbers, config.bond_scale, min_data["mins"])
    reactant_basins = {b.basin_id for b in catalog.basins if b.n_components > 1}

    ts_ids = [s.strip() for s in args.ts_ids.split(",") if s.strip()] if args.ts_ids else None
    ts_nodes = _select_ts_nodes(ts_data["ts"], ts_ids, bool(args.only_connected), args.max_ts)

    jsonl_path = out / "shots.jsonl"
    done_keys = load_completed_keys(jsonl_path)
    requests = []
    for t in ts_nodes:
        pos = np.asarray(t["positions"], dtype=float)
        for shot_id in range(args.n_pairs):
            if (t["ts_id"], shot_id) in done_keys:
                continue
            requests.append(
                ShotRequest(
                    start_id=t["ts_id"],
                    shot_id=shot_id,
                    positions=pos,
                    mode="paired",
                    source=t.get("source_label", ""),
                )
            )

    print(
        f"system={args.system} basins={len(catalog.basins)} active_pairs={len(catalog.active_pairs)} "
        f"ts_selected={len(ts_nodes)} pending_pairs={len(requests)}",
        flush=True,
    )

    ledger = Ledger(out / "shoot.ledger.jsonl", arm="network_shoot", replay=False)

    def force_fn(x_batch: np.ndarray):
        e, f = _evaluate(ev, atoms, list(x_batch), ledger)
        return np.asarray(e, dtype=float), np.asarray(f, dtype=float)

    chunk_size = max(1, int(args.batch_pairs))
    max_drift = 0.0
    all_basin_seqs = []
    for c_idx in range(0, len(requests), chunk_size):
        chunk = requests[c_idx : c_idx + chunk_size]
        res = run_shooting_batch(
            chunk,
            masses,
            catalog,
            force_fn,
            temp_K=args.temp,
            dt_fs=args.dt_fs,
            total_fs=args.fs,
            record_every_fs=args.record_every_fs,
            snapshot_every_fs=args.snapshot_every_fs,
            hysteresis_fs=args.hysteresis_fs,
            seed=args.seed,
            progress_cb=lambda s, tot: print(
                f"  chunk {c_idx // chunk_size}: step {s}/{tot}, fwd={ledger.spent}",
                flush=True,
            ),
        )
        append_shot_records(jsonl_path, res["records"])
        max_drift = max(max_drift, res["max_energy_drift_eV"])
        all_basin_seqs.extend(res["basin_seqs"])

        # Save compact chunk observables + snapshots
        snap_pos = []
        snap_meta = []
        for b, snaps in enumerate(res["snapshots"]):
            rec = res["records"][b]
            tid = f"{rec['start_id']}|{rec['shot_id']}|{rec['sign']}"
            for t_fs, lab, xyz in snaps:
                snap_pos.append(xyz)
                snap_meta.append(f"{tid}|{t_fs:g}|{lab}")
        np.savez_compressed(
            out / f"traj_chunk_{c_idx // chunk_size:04d}.npz",
            pair_dists=res["pair_dists"],
            e_pot=res["e_pot"],
            e_kin=res["e_kin"],
            e_tot=res["e_tot"],
            final_positions=res["final_positions"],
            basin_seqs=np.array(res["basin_seqs"], dtype=object),
            snapshot_positions=np.stack(snap_pos, axis=0) if snap_pos else np.zeros((0, len(masses), 3), np.float32),
            snapshot_meta=np.array(snap_meta),
        )

    # Reload all records for complete summary (resume-safe)
    all_records = [
        json.loads(line)
        for line in jsonl_path.read_text().splitlines()
        if line.strip()
    ] if jsonl_path.exists() else []
    summary = {
        "args": vars(args),
        "basins": [
            {
                "basin_id": b.basin_id,
                "identity": b.identity,
                "n_components": b.n_components,
                "min_energy_eV": b.min_energy_eV,
                "d_R": b.d_R,
                "n_mins": len(b.min_ids),
            }
            for b in catalog.basins
        ],
        "active_pairs": catalog.active_pairs,
        "paired_summary": summarize_paired_shots(all_records, reactant_basins=reactant_basins),
        "max_energy_drift_eV": max_drift,
        "forwards": int(ledger.spent),
        "wall_s": round(time.monotonic() - t0, 1),
    }
    (out / "shoot_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(
        f"done forwards={ledger.spent} wall_s={summary['wall_s']} max_drift_eV={max_drift:.5f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
