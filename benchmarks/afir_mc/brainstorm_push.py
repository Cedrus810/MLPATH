"""B1 / B2 of the 2026-12-06 brainstorm (user "我缺算力先试试开脑洞行不行"): two b09 channels
whose barrier is at or above the AFIR gamma (106.9 kJ/mol = 25.5 kcal/mol):

  c2        TS-2OMe-C2 (Ca attacked first, DFT 25.27 kcal/mol): push C:...Ca (2-13) alone from
            every SC node of the W1 b09 sA run, gamma x {1, 1.5, 2};
  pushpull  TS-2OMe-2 ((2+1) -> (4+1), DFT 29.7 kcal/mol from (2+1)): from up to 32 distinct
            pure (2+1) end minima of the W1 b09 runs, push O_ald...C: (1-2) and PULL C:...Ca
            (2-13) together (PairSumDistance weights +1/sqrt2, -1/sqrt2: one constant force
            alpha along the joint direction, as a W1 two-pair push but with one pair pulled),
            gamma x {1, 1.5, 2}; the push 1-2 alone as control, gamma x {1, 2}.

Per spec: AFIR paths (explore.afir_batch.run_paths, W1 b09 sA PathSettings with gamma
replaced) from the starts with a 1e-3 A seeded jitter; unbiased E/F minimisation of every
end frame; bond-changing paths go to the window locator (locate_windows, k 10, ceiling start
+ 3 eV, as the runner). Writes OUT/<spec>/wave_0000.json in the runner's format for
b09_ts_summary.py / b09_cluster_check.py, and OUT/brainstorm.json (end labels by
b09_saddle_check.name against the b09 input graph, forwards).

    python brainstorm_push.py OUT_DIR --mode c2|pushpull
"""

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402  (sets sys.path; does not initialise CUDA)
from b09_saddle_check import name  # noqa: E402
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from explore.afir import PairSumDistance, WeightedDistance  # noqa: E402
from explore.afir_batch import edges_of, minimize, run_paths  # noqa: E402
from explore.afir_path import PathSettings  # noqa: E402
from explore.afir_window import locate_windows  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from explore.poses import _jsonable  # noqa: E402

W1 = HERE / "results/2026-11-26/w1_regress"
GAMMA = 106.9


def starts_c2():
    nodes = {}
    for f in sorted(set((W1 / "b09_sA").glob("wave_*.json"))):
        for r in json.loads(f.read_text())["paths"]:
            st = (r.get("mins") or {}).get("start") or {}
            nd = r["label"].split("|")[0]
            if st.get("from_node") and nd not in nodes:
                nodes[nd] = np.asarray(st["positions"], float)
    return nodes


def starts_p21(numbers, ref):
    found = []
    for seed in ("sA", "sB"):
        run = W1 / f"b09_{seed}"
        files = sorted(set(run.glob("wave_*.json")) | set(run.glob("rwave_*.json"))
                       | set(run.glob("dwave_*.json")))  # fmt: skip
        for f in files:
            for r in json.loads(f.read_text())["paths"]:
                en = (r.get("mins") or {}).get("end") or {}
                if en.get("status") != "converged" or en.get("positions") is None:
                    continue
                x = np.asarray(en["positions"], float)
                if name(edges_of(numbers, x, 1.2), ref) == "(2+1)":
                    found.append((en["energy_eV"], f"{seed}/{f.name}:{r['label']}", x))
    found.sort(key=lambda t: t[0])
    out, last = {}, None
    for e, lab, x in found:
        if last is not None and abs(e - last) < 1e-3:
            continue  # same minimum to the float32 energy resolution
        out[lab] = x
        last = e
        if len(out) == 32:
            break
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--mode", choices=("c2", "pushpull"), required=True)
    ap.add_argument("--limit", type=int, default=0, help="smoke: first N starts")
    ap.add_argument("--seed", type=int, default=20261206)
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
    manifest = json.loads((W1 / "b09_sA" / "manifest.json").read_text())
    base = manifest["path_settings"]
    if args.mode == "c2":
        starts = starts_c2()
        s2 = 1 / np.sqrt(2)
        specs = [(f"c2_g{m:g}", lambda: WeightedDistance.build(numbers, (2,), (13,), intent_id="afir-pair"),
                  GAMMA * m) for m in (1.0, 1.5, 2.0)]  # fmt: skip
    else:
        starts = starts_p21(numbers, ref)
        s2 = 1 / np.sqrt(2)
        pp = lambda: PairSumDistance.build([(1, 2), (2, 13)], weights=[s2, -s2])  # noqa: E731
        po = lambda: WeightedDistance.build(numbers, (1,), (2,), intent_id="afir-pair")  # noqa: E731
        # 180 smoke: at gamma both stay at the (2+1) biased minimum -> also 1.5 and 2 gamma
        specs = [(f"pushpull_g{m:g}", pp, GAMMA * m) for m in (1.0, 1.5, 2.0)] + [
            (f"push_only_g{m:g}", po, GAMMA * m) for m in (1.0, 2.0)
        ]
    names = list(starts)
    if args.limit:
        names = names[: args.limit]
    rng = np.random.default_rng(args.seed)
    x_starts = [starts[k] + rng.normal(0.0, 1e-3, starts[k].shape) for k in names]
    e_nodes = [float(r[0]) for r in ev([_at(atoms, starts[k]) for k in names])]
    print(f"{args.mode}: {len(names)} starts, setup {time.monotonic() - t0:.0f} s", flush=True)
    report = {"mode": args.mode, "starts": names, "specs": {}}
    for tag, mk, gamma in specs:
        ts_ = time.monotonic()
        led = Ledger(out / f"{tag}.ledger.jsonl", arm=tag, replay=False)
        settings = PathSettings(**{**base, "gamma_kJ": gamma})
        paths = run_paths(
            atoms, x_starts, [mk() for _ in names], ev, config, settings, led, tag
        )
        ends = minimize(atoms, [p.frames[-1]["positions"] for p in paths], ev, config, led,
                        f"{tag}|ends", fmax=config.quench_fmax_eV_A, max_steps=2000)  # fmt: skip
        g0 = [{tuple(sorted(map(int, e))) for e in edges_of(numbers, starts[k], config.bond_scale)}
              for k in names]  # fmt: skip
        sel, labels = [], []
        for i, (p, m) in enumerate(zip(paths, ends)):
            lab = name(m.edges, ref) if m.converged else "end_unconverged"
            labels.append(f"{p.status}:{lab}")
            if m.converged and {tuple(sorted(map(int, e))) for e in m.edges} != g0[i]:
                sel.append(i)
        found = locate_windows(
            atoms,
            [{"frames": np.stack([f["positions"] for f in paths[i].frames]),
              "frame_energies": [f["energy_eV"] for f in paths[i].frames],
              "start": {"positions": starts[names[i]], "energy_eV": e_nodes[i]},
              "end": {"positions": ends[i].positions, "energy_eV": ends[i].energy_eV}}
             for i in sel],
            ev, config, led, f"{tag}|window", k=10, ceiling_rise=R.CEILING_RISE_EV,
        ) if sel else []  # fmt: skip
        wave_paths, n_conv = [], 0
        for i, res in zip(sel, found):
            ts = []
            for wr in res:
                ci = wr["ci"]
                if ci["ci_status"] != "converged":
                    ts.append({"status": f"window:{ci['ci_status']}"})
                    continue
                n_conv += 1
                sd = wr["sides"]
                link = ("side_unconverged" if not all(q.converged for q in sd)
                        else "connected" if sd[0].edges != sd[1].edges else "same_basin")  # fmt: skip
                ts.append({"status": "converged_candidate", "positions": ci["ci_positions"],
                           "energy_eV": ci["ci_energy_eV"], "link": {"status": link},
                           "sides": [name(q.edges, ref) for q in sd]})  # fmt: skip
            wave_paths.append({"k": i, "label": f"{names[i].split(':')[-1]}#{i}", "new_events": [],
                               "ts": ts})  # fmt: skip
        led.close()
        (out / tag).mkdir(exist_ok=True)
        (out / tag / "wave_0000.json").write_text(json.dumps(_jsonable(
            {"wave": 0, "spent_total": int(led.spent), "paths": wave_paths}), default=str) + "\n")  # fmt: skip
        st = {"gamma_kJ": gamma, "paths": len(names), "end_labels": Counter(labels).most_common(),
              "bond_changing": len(sel), "converged_candidates": n_conv,
              "candidate_sides": Counter(tuple(t["sides"]) for w in wave_paths for t in w["ts"]
                                         if "sides" in t).most_common(),
              "forwards": int(led.spent), "wall_s": round(time.monotonic() - ts_, 1)}  # fmt: skip
        report["specs"][tag] = st
        print(f"[{tag}] {json.dumps(st, default=str)}", flush=True)
    (out / "brainstorm.json").write_text(json.dumps(report, indent=1, default=str) + "\n")


def _at(template, x):
    a = template.copy()
    a.positions = np.asarray(x, float)
    return a


if __name__ == "__main__":
    main()
