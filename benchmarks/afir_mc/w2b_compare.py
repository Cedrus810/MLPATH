"""W2-b: which saddles of the 2-gamma replay are new against the W1 run (2026-12-07; user
「先在主单对层实测新增有效鞍点、额外 forward 和副反应」). Numpy + ase + prrs, no model.

Inputs: the replay's b09_cluster_check output (OUT_JSON and its .hessian.jsonl, analytic
Hessian) and the W1 run's saddle clusters (a b09_cluster_check .hessian.jsonl with positions).
A replay cluster is "new" when its heavy-atom symmetric RMSD (classify_b09.heavy_rmsd: bond-
graph automorphisms and mirror image) to every W1 cluster exceeds 0.15 A -- the clustering
criterion of b09_ts_summary.py. Per replay cluster: order, sides (b09_saddle_check.name),
new or not, nearest W1 cluster, nearest reference. "Side reaction" = a side whose name has
"+other" or is "mixed" (bond changes beyond the carbene-C bonds).

    python w2b_compare.py REPLAY_CHECK_JSON W1_CHECK_HESSIAN_JSONL
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "benchmarks/carbene_ambimodal"), str(ROOT / "explore/src"),
                str(ROOT / "src"), str(ROOT)]  # fmt: skip
from ase.io import read  # noqa: E402

from classify_b09 import heavy_rmsd  # noqa: E402

INPUT = ROOT / "benchmarks/carbene_ambimodal/results/2026-11-20/b09_afir_input/input.extxyz"


def main():
    check, w1 = Path(sys.argv[1]), Path(sys.argv[2])
    if not check.with_suffix(".hessian.jsonl").exists():  # the replay gave no saddle candidate
        print(json.dumps({"clusters": 0, "order1": 0, "note": "no candidates in the replay"}))
        return
    rows = json.loads(check.read_text())
    pos = {json.loads(ln)["first"]: json.loads(ln)["positions"]
           for ln in check.with_suffix(".hessian.jsonl").read_text().splitlines()}  # fmt: skip
    old = [json.loads(ln) for ln in w1.read_text().splitlines()]
    tmpl = read(INPUT)

    def at(x):
        a = tmpl.copy()
        a.positions = np.asarray(x, float)
        return a

    old_a = [(o["first"], at(o["positions"])) for o in old]
    out = []
    for r in rows:
        a = at(pos[r["first"]])
        d = [(heavy_rmsd(a, b), f) for f, b in old_a]
        best = min(d) if d else (None, None)
        sides = [s["name"] for s in r.get("sides", [])]
        side_rxn = any("+other" in s or s.startswith("mixed") for s in sides)
        nearest_ref = min(r["rmsd_A"].items(), key=lambda kv: kv[1])
        out.append({"first": r["first"], "order": r.get("n_negative"), "sides": sides,
                    "connected": len(sides) == 2 and sides[0] != sides[1],
                    "new_vs_W1": best[0] is None or best[0] > 0.15,
                    "nearest_W1": [best[1], None if best[0] is None else round(best[0], 3)],
                    "nearest_ref": [nearest_ref[0], round(nearest_ref[1], 3)],
                    "side_reaction": side_rxn, "energy_eV": r["energy_eV"]})  # fmt: skip
    one = [o for o in out if o["order"] == 1]
    summary = {
        "clusters": len(out), "order1": len(one),
        "order1_connected": sum(o["connected"] for o in one),
        "order1_connected_new": sum(o["connected"] and o["new_vs_W1"] for o in one),
        "order1_connected_new_no_side_reaction": sum(
            o["connected"] and o["new_vs_W1"] and not o["side_reaction"] for o in one),
        "order1_side_reaction": sum(o["side_reaction"] for o in one),
        "refs_within_0.15": sorted({o["nearest_ref"][0] for o in one if o["nearest_ref"][1] <= 0.15}),
    }  # fmt: skip
    res = check.with_name(check.stem + "_vs_w1.json")
    res.write_text(json.dumps({"summary": summary, "clusters": out}, indent=1) + "\n")
    print(json.dumps(summary))
    for o in sorted(one, key=lambda o: o["energy_eV"]):
        print(
            f"  {o['first'][:36]:36s} new {o['new_vs_W1']!s:5s} sides {o['sides']} "
            f"W1 {o['nearest_W1'][1]} ref {o['nearest_ref']} E {o['energy_eV']:.3f}"
        )


if __name__ == "__main__":
    main()
