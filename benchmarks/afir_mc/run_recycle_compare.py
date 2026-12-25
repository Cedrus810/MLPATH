"""M3 Stage 3.2 runner: equal-budget comparison of Arm C (TS-only shooting) vs
Arm T (AFIR window frames + inverse-count non-reactive/transition trajectory
recycling).

Both arms share the exact same total E/F budget ``--budget`` (measured in single-
trajectory forward calls) and are evaluated on a common reference FeatureSpace
and k-means microstate grid fit on the union of both arms.

Usage:
    python benchmarks/afir_mc/run_recycle_compare.py \
        --system b09 --network-dir <NET_DIR> --out <OUT_DIR> \
        --budget 100000 --seed 20261216
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from explore.afir_batch import _evaluate  # noqa: E402
from explore.kinetics_msm import count_matrix, largest_scc  # noqa: E402
from explore.kinetics_recycle import (  # noqa: E402
    FeatureSpace,
    FrameRecord,
    active_dihedrals_from_edges,
    assign_microstates,
    extract_window_seeds,
    filter_transition_pool,
    kmeans_pp,
    select_reseed_frames,
)
from explore.kinetics_shoot import (  # noqa: E402
    TRANSITION_LABEL,
    BasinCatalog,
    ShotRequest,
    run_shooting_batch,
)
from explore.ledger import Ledger  # noqa: E402


def _collect_arm_frames(res: dict, wave_tag: str) -> tuple[list[FrameRecord], dict[str, float | None]]:
    frames: list[FrameRecord] = []
    first_entry: dict[str, float | None] = {}
    for b, rec in enumerate(res["records"]):
        tid = f"{wave_tag}:{rec['start_id']}|{rec['shot_id']}|{rec['sign']}"
        first_entry[tid] = rec["first_time_fs"]
        outcome = rec["first_basin"] or "timeout"
        for t_fs, lab, xyz in res["snapshots"][b]:
            frames.append(
                FrameRecord(
                    positions=np.asarray(xyz, dtype=float),
                    basin=lab,
                    time_fs=float(t_fs),
                    traj_id=tid,
                    traj_outcome=outcome,
                )
            )
    return frames, first_entry


def _snapshot_trajs(res: dict) -> list[np.ndarray]:
    """Return list of (T_b, N, 3) snapshot coordinate arrays per trajectory (regular grid only)."""
    trajs = []
    for snaps in res["snapshots"]:
        pts = [np.asarray(xyz, dtype=float) for _, lab, xyz in snaps if lab != "pre_entry"]
        if len(pts) >= 2:
            trajs.append(np.stack(pts, axis=0))
    return trajs


def _confirmed_visits(seq: list[str], need: int, dt_rec_fs: float) -> list[tuple[str, float]]:
    """Ordered basins held for >= ``need`` consecutive recorded frames (same rule as first entry)."""
    out: list[tuple[str, float]] = []
    cur, run = None, 0
    for idx, lab in enumerate(seq):
        if lab == TRANSITION_LABEL or lab.startswith("other:"):
            cur, run = None, 0
            continue
        if lab == cur:
            run += 1
        else:
            cur, run = lab, 1
        if run == need and (not out or out[-1][0] != cur):
            out.append((cur, float((idx + 1) * dt_rec_fs)))
    return out


def _outcome_metrics(records: list[dict], seqs: list[list[str]], need: int, dt_rec_fs: float,
                     steps_per_traj: int, path: Path) -> dict:
    """Per-trajectory outcomes over the full trajectory (not only first entry); writes ``path`` (jsonl)."""
    final_c: Counter = Counter()
    ever_c: Counter = Counter()
    trans_c: Counter = Counter()
    first_idx: dict[str, int] = {}
    with path.open("w") as fh:
        for i, (rec, seq) in enumerate(zip(records, seqs)):
            visits = _confirmed_visits(seq, need, dt_rec_fs)
            final_c[rec.get("final_basin") or TRANSITION_LABEL] += 1
            for b in {v[0] for v in visits}:
                ever_c[b] += 1
                first_idx.setdefault(b, i)
            for (a, _), (b, _) in zip(visits, visits[1:]):
                trans_c[f"{a}->{b}"] += 1
            row = {k: rec.get(k) for k in ("start_id", "shot_id", "sign", "source", "first_basin",
                                            "first_time_fs", "final_basin", "energy_drift_eV")}
            row["launch_index"] = i
            row["confirmed_visits"] = visits
            fh.write(json.dumps(row) + "\n")
    return {
        "final_basin_counts": dict(final_c),
        "ever_confirmed_counts": dict(ever_c),
        "confirmed_transition_counts": dict(trans_c),
        "first_confirmed_launch_index": first_idx,
        "first_confirmed_forwards_serial_equiv": {b: (i + 1) * steps_per_traj for b, i in first_idx.items()},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--system", default="b09")
    ap.add_argument("--network-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--budget", type=int, default=100000, help="Forwards per arm")
    ap.add_argument("--temp", type=float, default=384.0)
    ap.add_argument("--fs", type=float, default=500.0)
    ap.add_argument("--dt-fs", type=float, default=0.5)
    ap.add_argument("--record-every-fs", type=float, default=5.0)
    ap.add_argument("--snapshot-every-fs", type=float, default=25.0)
    ap.add_argument("--hysteresis-fs", type=float, default=10.0)
    ap.add_argument("--n-clusters", type=int, default=40)
    ap.add_argument("--max-ts", type=int, default=8)
    ap.add_argument(
        "--extra-ts",
        default="",
        help="Comma-separated name:path pairs (.extxyz/.xyz) to add to TS pool",
    )
    ap.add_argument(
        "--extra-ts-only",
        type=int,
        default=0,
        help="1 = use ONLY --extra-ts as the TS pool (ignore network ts_table)",
    )
    ap.add_argument("--n-waves", type=int, default=4, help="Adaptive recycle waves for Arm T")
    ap.add_argument("--seed", type=int, default=20261216)
    ap.add_argument("--evaluator", default="jax", choices=["jax", "jax_fast", "torch"])
    args = ap.parse_args()

    t0 = time.monotonic()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    net_dir = Path(args.network_dir)

    ev = R.make_evaluator(None, args.evaluator)
    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    masses = atoms.get_masses()

    min_data = json.loads((net_dir / "min_table.json").read_text())
    ts_data = json.loads((net_dir / "ts_table.json").read_text())
    catalog = BasinCatalog.from_min_nodes(atoms.numbers, config.bond_scale, min_data["mins"])
    edge_sets = [b.edges for b in catalog.basins]
    dihedrals = active_dihedrals_from_edges(atoms.numbers, edge_sets, catalog.active_pairs)

    if args.extra_ts_only:
        ts_nodes = []
    else:
        ts_nodes = [t for t in ts_data["ts"] if t.get("link_status") == "connected"]
        if not ts_nodes:
            ts_nodes = list(ts_data["ts"])
        ts_nodes.sort(key=lambda t: (float(t["energy_eV"]), t["ts_id"]))
        ts_nodes = ts_nodes[: args.max_ts]
    if args.extra_ts:
        from ase.io import read as ase_read

        for item in args.extra_ts.split(","):
            item = item.strip()
            if not item:
                continue
            name, path_s = item.split(":", 1)
            a_ts = ase_read(path_s.strip())
            ts_nodes.append(
                {
                    "ts_id": name.strip(),
                    "positions": a_ts.positions.tolist(),
                    "energy_eV": 0.0,
                    "link_status": "connected",
                    "source_label": f"extra:{path_s.strip()}",
                }
            )
    if not ts_nodes:
        raise RuntimeError(f"No TS nodes found in {net_dir / 'ts_table.json'} or --extra-ts")

    steps_per_traj = max(1, int(round(args.fs / args.dt_fs))) + 1
    total_trajs = max(2, int(args.budget // steps_per_traj))
    print(
        f"system={args.system} budget/arm={args.budget} (~{total_trajs} single trajs/arm) "
        f"ts={len(ts_nodes)} active_pairs={len(catalog.active_pairs)} dihedrals={len(dihedrals)}",
        flush=True,
    )

    # --- Arm C: TS-only (paired shooting, 100% budget) ---
    ledger_c = Ledger(out / "armC.ledger.jsonl", arm="armC_ts_only", replay=False)

    def force_c(x_batch):
        e, f = _evaluate(ev, atoms, list(x_batch), ledger_c)
        return np.asarray(e, float), np.asarray(f, float)

    n_pairs_c = max(1, total_trajs // 2)
    reqs_c = []
    for k in range(n_pairs_c):
        t = ts_nodes[k % len(ts_nodes)]
        reqs_c.append(
            ShotRequest(
                start_id=t["ts_id"],
                shot_id=k,
                positions=np.asarray(t["positions"], float),
                mode="paired",
                source="armC:ts",
            )
        )
    print(f"[Arm C] launching {len(reqs_c)} pairs ({2 * len(reqs_c)} trajs)...", flush=True)
    res_c = run_shooting_batch(
        reqs_c,
        masses,
        catalog,
        force_c,
        temp_K=args.temp,
        dt_fs=args.dt_fs,
        total_fs=args.fs,
        record_every_fs=args.record_every_fs,
        snapshot_every_fs=args.snapshot_every_fs,
        hysteresis_fs=args.hysteresis_fs,
        seed=args.seed,
    )
    frames_c, _ = _collect_arm_frames(res_c, "armC")
    trajs_c = _snapshot_trajs(res_c)
    print(
        f"[Arm C] done fwd={ledger_c.spent} frames={len(frames_c)} max_drift={res_c['max_energy_drift_eV']:.5f}",
        flush=True,
    )

    # --- Arm T: Wave 0 (30% TS + window_frames) + Waves 1..W (70% inverse-count recycle) ---
    ledger_t = Ledger(out / "armT.ledger.jsonl", arm="armT_window_recycle", replay=False)

    def force_t(x_batch):
        e, f = _evaluate(ev, atoms, list(x_batch), ledger_t)
        return np.asarray(e, float), np.asarray(f, float)

    w0_trajs = max(2, int(round(0.30 * total_trajs)))
    rem_trajs = max(0, total_trajs - w0_trajs)
    window_seeds = extract_window_seeds(ts_nodes, catalog, exclude_basin_cores=True)

    # Wave 0 pool: TS nodes + non-basin AFIR window frames
    w0_pool = [
        {"start_id": t["ts_id"], "positions": np.asarray(t["positions"], float), "src": "armT:w0:ts"}
        for t in ts_nodes
    ] + [
        {"start_id": w["start_id"], "positions": w["positions"], "src": f"armT:w0:win:{w['ts_id']}"}
        for w in window_seeds
    ]
    reqs_w0 = [
        ShotRequest(
            start_id=w0_pool[k % len(w0_pool)]["start_id"],
            shot_id=k,
            positions=w0_pool[k % len(w0_pool)]["positions"],
            mode="single",
            source=w0_pool[k % len(w0_pool)]["src"],
        )
        for k in range(w0_trajs)
    ]
    print(
        f"[Arm T] Wave 0: {len(reqs_w0)} trajs (TS={len(ts_nodes)}, window_seeds={len(window_seeds)})...",
        flush=True,
    )
    res_t0 = run_shooting_batch(
        reqs_w0,
        masses,
        catalog,
        force_t,
        temp_K=args.temp,
        dt_fs=args.dt_fs,
        total_fs=args.fs,
        record_every_fs=args.record_every_fs,
        snapshot_every_fs=args.snapshot_every_fs,
        hysteresis_fs=args.hysteresis_fs,
        seed=args.seed + 100,
    )
    frames_t, entry_t = _collect_arm_frames(res_t0, "armT_w0")
    trajs_t = _snapshot_trajs(res_t0)
    records_t = list(res_t0["records"])
    seqs_t = list(res_t0["basin_seqs"])
    max_drift_t = res_t0["max_energy_drift_eV"]
    wave_logs = [{"wave": 0, "n_trajs": len(reqs_w0), "forwards": int(ledger_t.spent)}]

    # Adaptive Waves 1..n_waves
    n_waves = max(1, int(args.n_waves))
    per_wave = [rem_trajs // n_waves + (1 if i < rem_trajs % n_waves else 0) for i in range(n_waves)]
    for w_idx, n_w in enumerate(per_wave, start=1):
        if n_w <= 0:
            continue
        pool = filter_transition_pool(frames_t, deep_basin_cutoff_fs=50.0, first_entry_by_traj=entry_t)
        fs_t = FeatureSpace(atoms.numbers, catalog.active_pairs, dihedrals)
        fs_t.fit(np.stack([fr.positions for fr in pool], axis=0))
        reqs_w, sel_info = select_reseed_frames(
            pool,
            fs_t,
            n_seeds=n_w,
            n_clusters=min(args.n_clusters, max(2, len(pool) // 2)),
            seed=args.seed + w_idx,
            wave_idx=w_idx,
        )
        print(
            f"[Arm T] Wave {w_idx}: {len(reqs_w)} trajs from {sel_info['n_occupied_clusters']} clusters "
            f"(outcomes={sel_info['selected_by_outcome']})...",
            flush=True,
        )
        res_tw = run_shooting_batch(
            reqs_w,
            masses,
            catalog,
            force_t,
            temp_K=args.temp,
            dt_fs=args.dt_fs,
            total_fs=args.fs,
            record_every_fs=args.record_every_fs,
            snapshot_every_fs=args.snapshot_every_fs,
            hysteresis_fs=args.hysteresis_fs,
            seed=args.seed + 100 + w_idx,
        )
        fr_w, en_w = _collect_arm_frames(res_tw, f"armT_w{w_idx}")
        frames_t.extend(fr_w)
        entry_t.update(en_w)
        trajs_t.extend(_snapshot_trajs(res_tw))
        records_t.extend(res_tw["records"])
        seqs_t.extend(res_tw["basin_seqs"])
        max_drift_t = max(max_drift_t, res_tw["max_energy_drift_eV"])
        wave_logs.append(
            {
                "wave": w_idx,
                "n_trajs": len(reqs_w),
                "forwards": int(ledger_t.spent),
                "selected_by_outcome": sel_info["selected_by_outcome"],
            }
        )

    # --- Common Reference FeatureSpace & Microstate Coverage Evaluation ---
    all_frames = frames_c + frames_t
    all_pos = np.stack([f.positions for f in all_frames], axis=0)
    ref_fs = FeatureSpace(atoms.numbers, catalog.active_pairs, dihedrals)
    ref_Z = ref_fs.fit_transform(all_pos)
    ref_centers, all_labels = kmeans_pp(
        ref_Z, n_clusters=min(args.n_clusters, max(2, len(all_pos) // 4)), seed=args.seed
    )
    K_ref = len(ref_centers)

    # Majority basin label for each reference microstate (for CK macrostates & TPT A/B)
    state_basin_labels = []
    for s_idx in range(K_ref):
        bc = Counter(
            all_frames[i].basin
            for i in range(len(all_frames))
            if int(all_labels[i]) == s_idx and all_frames[i].basin != "pre_entry"
        )
        state_basin_labels.append(bc.most_common(1)[0][0] if bc else TRANSITION_LABEL)

    # Project each TS structure onto the common reference microstate grid (for Metric 3 TPT)
    ts_microstates = {}
    for t in ts_nodes:
        pos_t = np.asarray(t["positions"], dtype=float)[None, :, :]
        s_t = int(assign_microstates(ref_fs.transform(pos_t), ref_centers)[0])
        ts_microstates[str(t["ts_id"])] = s_t

    # Chemical tag map for each basin_id in catalog (so M4 can identify (2+1), (4+1), R, Cb)
    basin_tags = {}
    for b in catalog.basins:
        es = set(b.edges)
        if args.system == "b09":
            ca, cb, co = (2, 13) in es, (2, 15) in es, (1, 2) in es
            extra = [e for e in es if 2 in e and e not in {(2, 13), (2, 15), (1, 2), (2, 3), (2, 4)}]
            if ca and cb and not co and not extra:
                basin_tags[b.basin_id] = "(2+1)"
            elif cb and co and not ca and not extra:
                basin_tags[b.basin_id] = "(4+1)"
            elif b.n_components > 1 and not ca and not cb and not co and not extra:
                basin_tags[b.basin_id] = "R"
            elif cb and not ca and not co and not extra:
                basin_tags[b.basin_id] = "Cb"
            else:
                basin_tags[b.basin_id] = "other"
        else:
            basin_tags[b.basin_id] = "R" if b.n_components > 1 else b.basin_id

    def _eval_arm(trajs_arm, records_arm, frames_arm):
        dtrajs = [assign_microstates(ref_fs.transform(tr), ref_centers) for tr in trajs_arm]
        occ = len(set(int(s) for dt in dtrajs for s in dt))
        C1 = count_matrix(dtrajs, lag_steps=1, n_states=K_ref)
        scc = largest_scc(C1)
        basins_hit = Counter(r["first_basin"] or TRANSITION_LABEL for r in records_arm)
        n_trans_frames = sum(1 for fr in frames_arm if fr.basin == TRANSITION_LABEL)
        return dtrajs, {
            "n_trajs": len(records_arm),
            "n_frames": len(frames_arm),
            "n_transition_frames": n_trans_frames,
            "occupied_ref_microstates": occ,
            "total_ref_microstates": K_ref,
            "largest_scc_size": int(len(scc)),
            "first_entry_counts": dict(basins_hit),
        }

    dtrajs_c, metrics_c = _eval_arm(trajs_c, res_c["records"], frames_c)
    dtrajs_t, metrics_t = _eval_arm(trajs_t, records_t, frames_t)
    metrics_c["forwards"] = int(ledger_c.spent)
    metrics_c["max_energy_drift_eV"] = float(res_c["max_energy_drift_eV"])
    metrics_t["forwards"] = int(ledger_t.spent)
    metrics_t["max_energy_drift_eV"] = float(max_drift_t)
    metrics_t["waves"] = wave_logs
    dt_rec = max(1, int(round(args.record_every_fs / args.dt_fs))) * args.dt_fs
    need_h = max(1, int(np.ceil(args.hysteresis_fs / dt_rec - 1e-9)))
    metrics_c.update(_outcome_metrics(res_c["records"], res_c["basin_seqs"], need_h, dt_rec,
                                      steps_per_traj, out / "armC_records.jsonl"))
    metrics_t.update(_outcome_metrics(records_t, seqs_t, need_h, dt_rec,
                                      steps_per_traj, out / "armT_records.jsonl"))

    np.savez_compressed(
        out / "dtrajs_common.npz",
        dtrajs_c=np.array(dtrajs_c, dtype=object),
        dtrajs_t=np.array(dtrajs_t, dtype=object),
        ref_centers=ref_centers,
        n_states=K_ref,
        dt_snap_fs=args.snapshot_every_fs,
        state_basin_labels=np.array(state_basin_labels),
        ts_microstates_json=json.dumps(ts_microstates),
        basin_tags_json=json.dumps(basin_tags),
    )
    report = {
        "args": vars(args),
        "wall_s": round(time.monotonic() - t0, 1),
        "arm_C_ts_only": metrics_c,
        "arm_T_window_recycle": metrics_t,
    }
    (out / "compare_report.json").write_text(json.dumps(report, indent=1) + "\n")
    print("=== EQUAL-BUDGET COMPARISON ===", flush=True)
    print(json.dumps(report, indent=1), flush=True)


if __name__ == "__main__":
    main()
