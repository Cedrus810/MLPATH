"""W2-b standalone replay (docs/DESIGN_DRAFT_W2_2026-12-07.md §5; user 2026-12-07: 「W2-b 用
2γ，只对主单对层回放一次。触发条件定为 biased_minimum 且无偏弛豫后的终点已收敛、键图未变，
复用原起点和扰动」「先在主单对层实测新增有效鞍点、额外 forward 和副反应」).

From an AFIR-W1 run: every path of the main single-pair layer (wave_*.json only; not rwave_ /
dwave_) with status biased_minimum, end minimum converged and end bond graph == start graph.
Each is rebuilt exactly as run_mc_afir_batch.sc_items built it (node positions from the
record's from_node starts, perturbed_structure with the runner's seed, push_coordinate with
the run's --sc-coord) and pushed once more with gamma x --gamma-mult (PathSettings of the run
manifest otherwise). End frames are E/F-minimised; bond-changing paths go to the window
locator (locate_windows, k 10, ceiling start + 3 eV, as the runner). Writes OUT/wave_0000.json
in the runner's format (b09_ts_summary.py / b09_cluster_check.py) and OUT/replay.json.
--compare W1_CHECK_HESSIAN_JSONL: after b09_cluster_check, see w2b_compare.py.

    python w2b_replay.py --run RUN --system b09 --out OUT [--gamma-mult 2] [--limit N]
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

from explore.afir_batch import edges_of, minimize, run_paths  # noqa: E402
from explore.afir_fragments import perturbed_structure, sc_fragments  # noqa: E402
from explore.afir_path import PathSettings  # noqa: E402
from explore.afir_window import locate_windows  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from explore.poses import _jsonable  # noqa: E402


def graph(edges):
    return {tuple(sorted(map(int, e))) for e in edges}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--system", required=True)
    ap.add_argument("--gamma-mult", type=float, default=2.0)
    ap.add_argument("--limit", type=int, default=0, help="smoke: first N qualifying paths")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    run, out = Path(args.run), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    ev = R.make_evaluator(None, "jax")  # before anything initialises torch CUDA
    manifest = json.loads((run / "manifest.json").read_text())
    margs = manifest["args"]
    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    numbers = atoms.numbers
    ref = graph(edges_of(numbers, atoms.positions, config.bond_scale))

    nodes, qual, n_main = {}, [], 0
    for f in sorted(set(run.glob("wave_*.json"))):
        for r in json.loads(f.read_text())["paths"]:
            n_main += 1
            m = r.get("mins") or {}
            st, en = m.get("start") or {}, m.get("end") or {}
            node = r["label"].split("|")[0]
            if st.get("from_node") and node not in nodes:
                nodes[node] = np.asarray(st["positions"], float)
            if (r.get("status") == "biased_minimum" and en.get("status") == "converged"
                    and st.get("edges") is not None and en.get("edges") is not None
                    and graph(en["edges"]) == graph(st["edges"])):  # fmt: skip
                qual.append(r)
    print(f"main single-layer paths {n_main}, qualifying {len(qual)}", flush=True)
    if args.limit:
        qual = qual[: args.limit]

    starts, coords, items, skipped = [], [], [], []
    for r in qual:
        node, pp = r["label"].split("|")
        x = nodes.get(node)
        if x is None:
            skipped.append({"label": r["label"], "why": "no node positions"})
            continue
        i, j = (int(v) for v in pp.split("-"))
        px = perturbed_structure(numbers, x, i, j, sign=+1, seed=margs["seed"] + i * 97 + j)
        try:
            a_grp, b_grp = sc_fragments(numbers, px, i, j)
        except ValueError as exc:
            skipped.append({"label": r["label"], "why": f"sc_fragments: {exc}"})
            continue
        starts.append(px)
        coords.append(R.push_coordinate(numbers, i, j, a_grp, b_grp, px, margs["sc_coord"]))
        items.append({"rec": r, "node": x})
    gamma = manifest["path_settings"]["gamma_kJ"] * args.gamma_mult
    settings = PathSettings(**{**manifest["path_settings"], "gamma_kJ": gamma})
    led = Ledger(out / "replay.ledger.jsonl", arm="w2b", replay=False)
    tp = time.monotonic()
    paths = run_paths(atoms, starts, coords, ev, config, settings, led, "w2b|paths")
    f_paths = int(led.spent)
    ends = minimize(atoms, [p.frames[-1]["positions"] for p in paths], ev, config, led,
                    "w2b|ends", fmax=config.quench_fmax_eV_A, max_steps=2000)  # fmt: skip
    f_ends = int(led.spent) - f_paths
    labels, sel = [], []
    for k, (it, p, m) in enumerate(zip(items, paths, ends)):
        g0 = graph(it["rec"]["mins"]["start"]["edges"])
        lab = name(m.edges, ref) if m.converged else "end_unconverged"
        labels.append((p.status, lab))
        if m.converged and graph(m.edges) != g0:
            sel.append(k)
    e_start = (
        [float(r[0]) for r in ev([_at(atoms, items[k]["node"]) for k in sel])] if sel else []
    )
    found = locate_windows(
        atoms,
        [{"frames": np.stack([f["positions"] for f in paths[k].frames]),
          "frame_energies": [f["energy_eV"] for f in paths[k].frames],
          "start": {"positions": items[k]["node"], "energy_eV": e_start[q]},
          "end": {"positions": ends[k].positions, "energy_eV": ends[k].energy_eV}}
         for q, k in enumerate(sel)],
        ev, config, led, "w2b|window", k=10, ceiling_rise=R.CEILING_RISE_EV,
    ) if sel else []  # fmt: skip
    f_window = int(led.spent) - f_paths - f_ends
    wave_paths, n_conv, side_kinds = [], 0, Counter()
    for k, res in zip(sel, found):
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
            sides = sorted(name(q.edges, ref) for q in sd)
            side_kinds[tuple(sides)] += 1
            ts.append({"status": "converged_candidate", "positions": ci["ci_positions"],
                       "energy_eV": ci["ci_energy_eV"], "link": {"status": link}, "sides": sides})  # fmt: skip
        wave_paths.append({"k": k, "label": items[k]["rec"]["label"], "new_events": [], "ts": ts,
                           "end_label": labels[k][1]})  # fmt: skip
    led.close()
    (out / "wave_0000.json").write_text(json.dumps(_jsonable(
        {"wave": 0, "spent_total": int(led.spent), "paths": wave_paths}), default=str) + "\n")  # fmt: skip
    report = {
        "run": str(run), "gamma_kJ": gamma, "main_single_paths": n_main,
        "qualifying": len(qual), "replayed": len(items), "skipped": skipped,
        "path_status": Counter(s for s, _ in labels).most_common(),
        "end_labels": Counter(lab for _, lab in labels).most_common(),
        "bond_changing": len(sel), "converged_candidates": n_conv,
        "candidate_sides": [[list(k), c] for k, c in side_kinds.most_common()],
        "forwards": {"paths": f_paths, "end_minima": f_ends, "window": f_window,
                     "total": int(led.spent)},
        "wall_paths_s": round(time.monotonic() - tp, 1), "wall_s": round(time.monotonic() - t0, 1),
    }  # fmt: skip
    (out / "replay.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    print(json.dumps(report, default=str), flush=True)


def _at(template, x):
    a = template.copy()
    a.positions = np.asarray(x, float)
    return a


if __name__ == "__main__":
    main()
