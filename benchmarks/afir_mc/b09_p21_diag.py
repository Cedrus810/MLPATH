"""Gate 1 diagnostic (2026-12-12): why (2+1) -> (4+1) via TS-2OMe-2 did not trigger in T4 / B1.

TS-2OMe-2 (POLAR-1: C:-Ca 2.191 A, C:-Cb 1.465 A, C:-O 2.786 A; DFT: 2.294 / 1.474 / 2.840 A;
barrier 29.7 kcal/mol > gamma 25.5 kcal/mol) is primarily C:-Ca bond cleavage rather than C:-O
formation. T4 only pushed at 1*gamma, and B1 only tested push(O...C:) and push-pull up to 2*gamma
(never pure pull rho=-1 on C:-Ca, and never > 2*gamma).

This diagnostic tests on W1 (2+1) minima:
  1. Geometry audit: C:-Ca, C:-Cb, C:-O distances vs TS-2OMe-2.
  2. Pure pull on C:-Ca (2, 13) at gamma x {1.5, 2.0, 2.5, 3.0} (PairSumDistance weight -1.0).
  3. Push on O_ald...C: (1, 2) and push-pull (1, 2) - (2, 13) at gamma x {2.5, 3.0}.
  4. Window locator on every bond-changing path + heavy-atom symmetric RMSD to TS-2OMe-2.

    python b09_p21_diag.py OUT_DIR [--limit 0] [--seed 20261212]
"""

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "benchmarks/carbene_ambimodal"))

import brainstorm_push as BP  # noqa: E402
import classify_b09 as C9  # noqa: E402
import run_mc_afir_batch as R  # noqa: E402
from b09_saddle_check import CA, CARBENE, CB, O_ALD, name  # noqa: E402
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from ase.io import read  # noqa: E402

from explore.afir import PairSumDistance, WeightedDistance  # noqa: E402
from explore.afir_batch import edges_of, minimize, run_paths  # noqa: E402
from explore.afir_path import PathSettings  # noqa: E402
from explore.afir_window import locate_windows  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from explore.poses import _jsonable  # noqa: E402

GAMMA = 106.9
TS2_OPT = ROOT / "benchmarks/carbene_ambimodal/results/2026-10-08/opt/TS-2OMe-2/geometry.extxyz"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20261212)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()

    ev = R.make_evaluator(None, "jax")  # before anything initialises torch CUDA
    system = SYSTEMS["b09"]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    numbers = atoms.numbers
    ref = {
        tuple(sorted(map(int, e)))
        for e in edges_of(numbers, atoms.positions, config.bond_scale)
    }
    ts2_atoms = read(TS2_OPT)
    ts2_pos = ts2_atoms.positions
    ts2_e = float(ev([ts2_atoms])[0][0])

    manifest = json.loads((BP.W1 / "b09_sA" / "manifest.json").read_text())
    base = manifest["path_settings"]
    cache_p = out / "starts_cache.json"
    if cache_p.exists():
        raw = json.loads(cache_p.read_text())
        starts = {k: np.asarray(v, float) for k, v in raw.items()}
    else:
        starts = BP.starts_p21(numbers, ref)
        cache_p.write_text(json.dumps({k: v.tolist() for k, v in starts.items()}) + "\n")
    names = list(starts)
    if args.limit:
        names = names[: args.limit]

    # Geometry audit of starts vs TS-2OMe-2
    geom_audit = []
    for k in names:
        x = starts[k]
        geom_audit.append({
            "label": k,
            "d_C_Ca": round(float(np.linalg.norm(x[CARBENE] - x[CA])), 3),
            "d_C_Cb": round(float(np.linalg.norm(x[CARBENE] - x[CB])), 3),
            "d_C_O": round(float(np.linalg.norm(x[CARBENE] - x[O_ALD])), 3),
        })
    d_o_vals = [g["d_C_O"] for g in geom_audit]
    print(
        f"p21_diag: {len(names)} starts, C:-O range [{min(d_o_vals):.2f}, {max(d_o_vals):.2f}] A "
        f"(TS-2OMe-2 C:-O={np.linalg.norm(ts2_pos[CARBENE] - ts2_pos[O_ALD]):.2f} A), "
        f"setup {time.monotonic() - t0:.0f} s",
        flush=True,
    )

    rng = np.random.default_rng(args.seed)
    x_starts = [starts[k] + rng.normal(0.0, 1e-3, starts[k].shape) for k in names]
    e_nodes = [float(r[0]) for r in ev([BP._at(atoms, starts[k]) for k in names])]
    g0 = [
        {tuple(sorted(map(int, e))) for e in edges_of(numbers, starts[k], config.bond_scale)}
        for k in names
    ]

    s2 = 1.0 / np.sqrt(2.0)
    pull_cca = lambda: PairSumDistance.build([(CARBENE, CA)], weights=[-1.0])  # noqa: E731
    push_co = lambda: WeightedDistance.build(numbers, (O_ALD,), (CARBENE,), intent_id="afir-pair")  # noqa: E731
    pp = lambda: PairSumDistance.build([(O_ALD, CARBENE), (CARBENE, CA)], weights=[s2, -s2])  # noqa: E731

    specs = (
        [(f"pull_cca_g{m:g}", pull_cca, GAMMA * m) for m in (1.5, 2.0, 2.5, 3.0)]
        + [(f"push_co_g{m:g}", push_co, GAMMA * m) for m in (2.5, 3.0)]
        + [(f"pushpull_g{m:g}", pp, GAMMA * m) for m in (2.5, 3.0)]
    )

    report = {"starts": geom_audit, "ts2_energy_eV": ts2_e, "specs": {}}
    for tag, mk, gamma in specs:
        if (out / tag / "wave_0000.json").exists():
            print(f"[{tag}] skip (already exists)", flush=True)
            continue
        ts_ = time.monotonic()
        led = Ledger(out / f"{tag}.ledger.jsonl", arm=tag, replay=False)
        settings = PathSettings(**{**base, "gamma_kJ": gamma})
        paths = run_paths(
            atoms, x_starts, [mk() for _ in names], ev, config, settings, led, tag
        )
        ends = minimize(
            atoms,
            [p.frames[-1]["positions"] for p in paths],
            ev,
            config,
            led,
            f"{tag}|ends",
            fmax=config.quench_fmax_eV_A,
            max_steps=2000,
        )
        sel, labels = [], []
        for i, (p, m) in enumerate(zip(paths, ends)):
            lab = name(m.edges, ref) if m.converged else "end_unconverged"
            labels.append(f"{p.status}:{lab}")
            if m.converged and {tuple(sorted(map(int, e))) for e in m.edges} != g0[i]:
                sel.append(i)
        found = (
            locate_windows(
                atoms,
                [
                    {
                        "frames": np.stack([f["positions"] for f in paths[i].frames]),
                        "frame_energies": [f["energy_eV"] for f in paths[i].frames],
                        "start": {"positions": starts[names[i]], "energy_eV": e_nodes[i]},
                        "end": {"positions": ends[i].positions, "energy_eV": ends[i].energy_eV},
                    }
                    for i in sel
                ],
                ev,
                config,
                led,
                f"{tag}|window",
                k=10,
                ceiling_rise=R.CEILING_RISE_EV,
            )
            if sel
            else []
        )
        wave_paths, n_conv, best_ts2 = [], 0, None
        for i, res in zip(sel, found):
            ts_list = []
            for wr in res:
                ci = wr["ci"]
                if ci["ci_status"] != "converged":
                    ts_list.append({"status": f"window:{ci['ci_status']}"})
                    continue
                n_conv += 1
                sd = wr["sides"]
                link = (
                    "side_unconverged"
                    if not all(q.converged for q in sd)
                    else "connected"
                    if sd[0].edges != sd[1].edges
                    else "same_basin"
                )
                rmsd_ts2 = float(C9.heavy_rmsd(BP._at(atoms, ci["ci_positions"]), ts2_atoms))
                de_ts2 = float(ci["ci_energy_eV"] - ts2_e)
                sides = [name(q.edges, ref) for q in sd]
                if best_ts2 is None or rmsd_ts2 < best_ts2["rmsd_ts2"]:
                    best_ts2 = {
                        "start": names[i],
                        "rmsd_ts2": round(rmsd_ts2, 4),
                        "dE_vs_ts2_eV": round(de_ts2, 4),
                        "sides": sides,
                        "link": link,
                    }
                ts_list.append({
                    "status": "converged_candidate",
                    "positions": ci["ci_positions"],
                    "energy_eV": ci["ci_energy_eV"],
                    "rmsd_ts2": rmsd_ts2,
                    "dE_vs_ts2_eV": de_ts2,
                    "link": {"status": link},
                    "sides": sides,
                })
            wave_paths.append({
                "k": i,
                "label": f"{names[i].split(':')[-1]}#{i}",
                "new_events": [],
                "ts": ts_list,
            })
        led.close()
        (out / tag).mkdir(exist_ok=True)
        (out / tag / "wave_0000.json").write_text(
            json.dumps(_jsonable({"wave": 0, "spent_total": int(led.spent), "paths": wave_paths}), default=str)
            + "\n"
        )
        st = {
            "gamma_kJ": gamma,
            "paths": len(names),
            "end_labels": Counter(labels).most_common(),
            "bond_changing": len(sel),
            "converged_candidates": n_conv,
            "candidate_sides": Counter(
                tuple(t["sides"]) for w in wave_paths for t in w["ts"] if "sides" in t
            ).most_common(),
            "best_ts2": best_ts2,
            "forwards": int(led.spent),
            "wall_s": round(time.monotonic() - ts_, 1),
        }
        report["specs"][tag] = st
        print(f"[{tag}] {json.dumps(st, default=str)}", flush=True)

    (out / "diag.json").write_text(json.dumps(report, indent=1, default=str) + "\n")


if __name__ == "__main__":
    main()
