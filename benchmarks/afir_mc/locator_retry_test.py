"""Window locator on b09 three-center push-pull paths, with and without climb retries
(2026-12-16; network round 1: 28 / 34 windows of b09_p21_diag pushpull_g3 climbed above the
ceiling). Rebuilds the pushpull_g3 paths exactly as b09_p21_diag.py (starts_cache.json, seed
20261212 jitter, PairSumDistance([(1, 2), (2, 13)], [+1, -1]/sqrt 2), 3 gamma), E/F-minimizes
the ends, then runs locate_windows on the bond-changing paths for each --retry value.
Per variant: windows, converged, above_ceiling, converged candidates connected, nearest to
r208#6 / TS-2OMe-2 (heavy-atom RMSD, classify_b09.heavy_rmsd), forwards.

    python locator_retry_test.py OUT_DIR [--retry 0,3,6]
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
sys.path[:0] = [str(HERE), str(ROOT / "benchmarks/carbene_ambimodal")]

import run_mc_afir_batch as R  # noqa: E402
import classify_b09 as C9  # noqa: E402
from b09_saddle_check import name  # noqa: E402
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from ase.io import read  # noqa: E402

from explore.afir import PairSumDistance  # noqa: E402
from explore.afir_batch import edges_of, minimize, run_paths  # noqa: E402
from explore.afir_path import PathSettings  # noqa: E402
from explore.afir_window import locate_windows  # noqa: E402
from explore.ledger import Ledger  # noqa: E402

DIAG = HERE / "results/2026-12-12/b09_p21_diag"
W1 = HERE / "results/2026-11-26/w1_regress/b09_sA/manifest.json"
TS2 = ROOT / "benchmarks/carbene_ambimodal/results/2026-10-08/opt/TS-2OMe-2/geometry.extxyz"


def graph(edges):
    return {tuple(sorted(map(int, e))) for e in edges}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--retry", default="0,3,6")
    ap.add_argument("--wide", type=float, default=0.0, help="wide_side_step (0 = off)")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    ev = R.make_evaluator(None, "jax")
    cfg = make_config(SYSTEMS["b09"])
    atoms, _ = make_atoms(SYSTEMS["b09"], cfg)
    z = atoms.numbers
    ref = graph(edges_of(z, atoms.positions, cfg.bond_scale))
    starts = {k: np.asarray(v, float) for k, v in
              json.loads((DIAG / "starts_cache.json").read_text()).items()}  # fmt: skip
    names = list(starts)
    rng = np.random.default_rng(20261212)
    xs = [starts[k] + rng.normal(0.0, 1e-3, starts[k].shape) for k in names]
    base = json.loads(W1.read_text())["path_settings"]
    settings = PathSettings(**{**base, "gamma_kJ": 106.9 * 3.0})
    s2 = 1.0 / np.sqrt(2.0)
    led = Ledger(out / "paths.ledger.jsonl", arm="paths", replay=False)
    t0 = time.monotonic()
    paths = run_paths(atoms, xs, [PairSumDistance.build([(1, 2), (2, 13)], weights=[s2, -s2])
                                  for _ in names], ev, cfg, settings, led, "pp3")  # fmt: skip
    ends = minimize(atoms, [p.frames[-1]["positions"] for p in paths], ev, cfg, led, "ends",
                    fmax=cfg.quench_fmax_eV_A, max_steps=2000)  # fmt: skip
    e_start = [float(r[0]) for r in ev([_at(atoms, starts[k]) for k in names])]
    sel = [i for i, m in enumerate(ends)
           if m.converged and graph(m.edges) != graph(edges_of(z, starts[names[i]], cfg.bond_scale))]  # fmt: skip
    led.close()
    print(f"paths {len(names)}, bond-changing {len(sel)}, end labels "
          f"{Counter(name(ends[i].edges, ref) for i in sel).most_common()}, "
          f"forwards {led.spent}, {time.monotonic() - t0:.0f} s", flush=True)  # fmt: skip
    r208 = _at(atoms, json.loads((DIAG / "pushpull_g3_check.hessian.jsonl").read_text()
                                 .splitlines()[0])["positions"])  # fmt: skip
    ts2 = read(str(TS2))
    items = [{"frames": np.stack([f["positions"] for f in paths[i].frames]),
              "frame_energies": [f["energy_eV"] for f in paths[i].frames],
              "start": {"positions": starts[names[i]], "energy_eV": e_start[i]},
              "end": {"positions": ends[i].positions, "energy_eV": ends[i].energy_eV}}
             for i in sel]  # fmt: skip
    report = {"paths": len(names), "bond_changing": len(sel), "variants": {}}
    for rt in [int(x) for x in args.retry.split(",")]:
        t1 = time.monotonic()
        lv = Ledger(out / f"retry{rt}.ledger.jsonl", arm=f"retry{rt}", replay=False)
        found = locate_windows(atoms, items, ev, cfg, lv, f"retry{rt}", k=10,
                               ceiling_rise=R.CEILING_RISE_EV, retry_nodes=rt,
                               wide_side_step=args.wide or None)  # fmt: skip
        lv.close()
        st, cands = Counter(), []
        for i, res in zip(sel, found):
            for wr in res:
                ci = wr["ci"]
                st[ci["ci_status"]] += 1
                if ci["ci_status"] != "converged":
                    continue
                sd = wr["sides"]
                link = ("side_unconverged" if not all(q.converged for q in sd)
                        else "connected" if graph(sd[0].edges) != graph(sd[1].edges)
                        else "same_basin")  # fmt: skip
                a = _at(atoms, ci["ci_positions"])
                cands.append({"path": names[i], "retry_node": ci.get("retry_node"),
                              "side_step_used": wr.get("side_step_used"),
                              "energy_eV": ci["ci_energy_eV"], "link": link,
                              "sides": sorted(name(q.edges, ref) for q in sd),
                              "rmsd_r208": round(float(C9.heavy_rmsd(a, r208)), 3),
                              "rmsd_ts2": round(float(C9.heavy_rmsd(a, ts2)), 3)})  # fmt: skip
        v = {"windows": sum(st.values()), "status": dict(st), "converged": len(cands),
             "connected": sum(c["link"] == "connected" for c in cands),
             "within_0.3A_r208": sum(c["rmsd_r208"] <= 0.3 for c in cands),
             "within_0.3A_ts2": sum(c["rmsd_ts2"] <= 0.3 for c in cands),
             "forwards": lv.spent, "wall_s": round(time.monotonic() - t1, 1),
             "candidates": cands}  # fmt: skip
        report["variants"][str(rt)] = v
        print(f"retry {rt}: " + json.dumps({k: x for k, x in v.items() if k != "candidates"}),
              flush=True)  # fmt: skip
    (out / "report.json").write_text(json.dumps(report, indent=1, default=str) + "\n")


def _at(template, x):
    a = template.copy()
    a.positions = np.asarray(x, float)
    return a


if __name__ == "__main__":
    main()
