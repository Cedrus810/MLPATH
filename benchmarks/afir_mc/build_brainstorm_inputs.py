"""B3 input (2026-12-06 brainstorm, user "我缺算力先试试开脑洞行不行"): N1 with the acrolein
fragment replaced by the s-cis conformer that the isolated-monomer pre-scan found (T1:
results/2026-12-06/tips/t1_t_n1_acr, path n0|0-3 end minimum, O=C-C=C -5.0 deg). The
conformer is translated to the original acrolein centroid and, if any atom comes closer than
1.2 x covalent radii to cyclopentadiene (fragments merge), moved out along the centroid-centroid
line in 0.5 A steps. prepare() relaxes each fragment and the runner re-places them, so only
the internal geometry matters.

    python build_brainstorm_inputs.py   -> benchmarks/afir_mc/inputs/brainstorm_n1_scis.extxyz
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "explore/src"), str(ROOT / "src"), str(ROOT), str(HERE)]
from ase.io import read, write  # noqa: E402

from build_tips_inputs import comps  # noqa: E402
from explore.afir_batch import edges_of  # noqa: E402

N1 = ROOT / "benchmarks/n1_diels_alder/input.extxyz"
T1 = HERE / "results/2026-12-06/tips/t1_t_n1_acr"


def main():
    a = read(N1)
    groups = comps(a)
    acr = next(g for g in groups if "O" in a[g].get_chemical_symbols())
    cpd = [i for i in range(len(a)) if i not in acr]
    x_scis = None
    for f in sorted(set(T1.glob("wave_*.json"))):
        for p in json.loads(f.read_text())["paths"]:
            if p["label"] == "n0|0-3":
                x_scis = np.asarray(p["mins"]["end"]["positions"], float)
    assert x_scis is not None and len(x_scis) == len(acr)
    ref = {tuple(sorted(map(int, e))) for e in edges_of(a.numbers, a.positions, 1.2)}
    c_old = a.positions[acr].mean(0)
    c_cpd = a.positions[cpd].mean(0)
    u = (c_old - c_cpd) / np.linalg.norm(c_old - c_cpd)
    b = a.copy()
    for k in range(40):
        b.positions[acr] = x_scis - x_scis.mean(0) + c_old + 0.5 * k * u
        e = {tuple(sorted(map(int, q))) for q in edges_of(b.numbers, b.positions, 1.2)}
        if e == ref:
            break
    else:
        raise SystemExit("could not place the s-cis conformer")
    b.info = {}
    out = HERE / "inputs/brainstorm_n1_scis.extxyz"
    write(out, b)
    print(out.name, "shift", 0.5 * k, "A")


if __name__ == "__main__":
    main()
