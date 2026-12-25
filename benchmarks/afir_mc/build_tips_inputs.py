"""Inputs for the 2026-12-06 tip tests (user "给你对话留的 一大堆tips和开脑洞都可以试试"):

T1 (isolated-monomer conformer pre-scan): the two fragments of N1 (cyclopentadiene, acrolein)
   and of b09 (dimethoxycarbene, 1-cyclohexene-1-carboxaldehyde), cut out of the system inputs
   (bond-graph components, explore edges_of at 1.2), positions as in the complex.
T4 (network expansion from the (2+1) product): the lowest-energy end minimum of the W1 b09
   runs (sA, sB) whose carbene-C bonds are exactly C:-Ca + C:-Cb and whose graph has no other
   change from the input (b09_saddle_check.name == "(2+1)"); b09 atom order kept.

    python build_tips_inputs.py     -> benchmarks/afir_mc/inputs/tips_*.extxyz
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "explore/src"), str(ROOT / "src"), str(ROOT), str(HERE)]
from ase.io import read, write  # noqa: E402

from explore.afir_batch import edges_of  # noqa: E402

CARBENE, CA, CB, O_ALD = 2, 13, 15, 1  # b09 atom order (b09_saddle_check)
KEY = {(CARBENE, CA), (CARBENE, CB), (O_ALD, CARBENE)}
N1 = ROOT / "benchmarks/n1_diels_alder/input.extxyz"
B09 = ROOT / "benchmarks/carbene_ambimodal/results/2026-11-20/b09_afir_input/input.extxyz"
W1 = HERE / "results/2026-11-26/w1_regress"
OUT = HERE / "inputs"


def comps(a):
    parent = list(range(len(a)))

    def f(u):
        while parent[u] != u:
            u = parent[u]
        return u

    for i, j in edges_of(a.numbers, a.positions, 1.2):
        parent[f(i)] = f(j)
    groups = {}
    for i in range(len(a)):
        groups.setdefault(f(i), []).append(i)
    return list(groups.values())


def name(edges, ref):
    e = {tuple(sorted(map(int, x))) for x in edges}
    has = {k: tuple(sorted(k)) in e for k in KEY}
    a, b, o = has[(CARBENE, CA)], has[(CARBENE, CB)], has[(O_ALD, CARBENE)]
    rest = (e ^ ref) - {tuple(sorted(k)) for k in KEY}
    return "(2+1)" if (a and b and not o and not rest) else None


def main():
    OUT.mkdir(exist_ok=True)
    for tag, path in (("n1", N1), ("b09", B09)):
        a = read(path)
        for g in comps(a):
            sub = a[g]
            sub.info = {}
            f = sub.get_chemical_formula()
            p = OUT / f"tips_{tag}_{f}.extxyz"
            write(p, sub)
            print(p.name, len(sub), f)
    a = read(B09)
    ref = {tuple(sorted(map(int, e))) for e in edges_of(a.numbers, a.positions, 1.2)}
    best = None
    for seed in ("sA", "sB"):
        run = W1 / f"b09_{seed}"
        files = sorted(set(run.glob("wave_*.json")) | set(run.glob("rwave_*.json"))
                       | set(run.glob("dwave_*.json")))  # fmt: skip
        for fl in files:
            for r in json.loads(fl.read_text())["paths"]:
                en = (r.get("mins") or {}).get("end") or {}
                if en.get("status") != "converged" or en.get("positions") is None:
                    continue
                x = np.asarray(en["positions"], float)
                if name(edges_of(a.numbers, x, 1.2), ref) != "(2+1)":
                    continue
                if best is None or en["energy_eV"] < best[0]:
                    best = (en["energy_eV"], x, f"{seed}/{fl.name}:{r['label']}")
    p21 = a.copy()
    p21.info = {}
    p21.positions = best[1]
    write(OUT / "tips_b09_p21.extxyz", p21)
    print("tips_b09_p21.extxyz", best[2], best[0])


if __name__ == "__main__":
    main()
