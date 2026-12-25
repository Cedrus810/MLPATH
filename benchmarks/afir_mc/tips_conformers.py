"""T1 analysis (2026-12-06 tip tests): which conformers does the single-pair layer find on an
isolated monomer? Reads the single-layer waves (wave_*.json) of a unimolecular AFIR run, keeps
end minima whose bond graph equals the start's, groups them into distinct conformers (symmetric
RMSD > config.basin_rmsd_A to every earlier one, prrs automorphisms incl. mirror -- the
reflow rule of run_mc_afir_batch) and prints per conformer its key torsions:
  C3H4O (acrolein)        O=C-C=C
  C7H10O (aldehyde)       O=C-Ca=Cb and the ring torsion about the bond opposite C=C
  C3H6O2 (carbene)        Me-O-C:-O' for both methoxy groups
  anything else           none (count only)
Also: torsions of the input. Standard numpy + ase + prrs (no model).

    python tips_conformers.py RUN_DIR SYSTEM
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402,F401  (sets sys.path)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from ase import Atoms  # noqa: E402

from explore.afir_batch import edges_of  # noqa: E402
from prrs.chemistry import automorphisms, symmetric_rmsd  # noqa: E402


def dih(x, a, b, c, d):
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def torsions(sym, edges):
    nb = {i: set() for i in range(len(sym))}
    for i, j in edges:
        nb[i].add(j)
        nb[j].add(i)
    H = lambda i: sum(sym[j] == "H" for j in nb[i])  # noqa: E731
    heavy = lambda i: [j for j in nb[i] if sym[j] != "H"]  # noqa: E731
    f = "".join(sorted(set(sym)))
    O = [i for i, s in enumerate(sym) if s == "O"]  # noqa: E741
    out = {}
    if len(O) == 1:  # acrolein / aldehyde: O=C-C=C
        o = O[0]
        c1 = heavy(o)[0]
        c2 = next(j for j in heavy(c1) if j != o)
        c3 = min((j for j in heavy(c2) if j != c1), key=H)
        out["O=C-C=C"] = (o, c1, c2, c3)
        ring = [c2, c3]
        while len(ring) < 7:
            nxt = [j for j in heavy(ring[-1]) if j not in ring and sym[j] == "C" and j != c1]
            if not nxt:
                break
            ring.append(nxt[0])
        if len(ring) == 6:
            out["ring_opposite"] = (ring[2], ring[3], ring[4], ring[5])
    elif len(O) == 2 and f:  # dimethoxycarbene
        c = next(
            i for i, s in enumerate(sym) if s == "C" and len([j for j in nb[i] if j in O]) == 2
        )
        for k, o in enumerate(O):
            me = next(j for j in heavy(o) if j != c)
            out[f"Me-O-C:-O'_{k}"] = (me, o, c, O[1 - k])
    return out


def main():
    run, sname = Path(sys.argv[1]), sys.argv[2]
    system = SYSTEMS[sname]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    sym = atoms.get_chemical_symbols()
    e_in = {tuple(sorted(map(int, e))) for e in edges_of(atoms.numbers, atoms.positions, 1.2)}
    tors = torsions(sym, e_in)
    print("input", {k: round(dih(atoms.positions, *v), 1) for k, v in tors.items()})
    group, _ = automorphisms(
        atoms, config.bond_scale, config.active_atoms, config.automorphism_limit
    )
    confs = []
    n_same = 0
    for f in sorted(set(run.glob("wave_*.json"))):
        for r in json.loads(f.read_text())["paths"]:
            m = r.get("mins") or {}
            st, en = m.get("start") or {}, m.get("end") or {}
            if en.get("status") != "converged" or st.get("edges") is None:
                continue
            if {tuple(map(int, e)) for e in en["edges"]} != {
                tuple(map(int, e)) for e in st["edges"]
            }:
                continue
            n_same += 1
            a = Atoms(numbers=atoms.numbers, positions=np.asarray(en["positions"], float))
            if any(symmetric_rmsd(a, c["atoms"], group, config.active_atoms) <= config.basin_rmsd_A
                   for c in confs):  # fmt: skip
                continue
            confs.append({"atoms": a, "source": r["label"], "E": en["energy_eV"]})
    print(f"same-graph end minima {n_same}, distinct conformers {len(confs)} "
          f"(basin_rmsd_A {config.basin_rmsd_A})")  # fmt: skip
    e_min = min((c["E"] for c in confs), default=0.0)
    for c in sorted(confs, key=lambda c: c["E"]):
        t = {k: round(dih(c["atoms"].positions, *v), 1) for k, v in tors.items()}
        print(f"  {c['source']:14s} dE {c['E'] - e_min:+.3f} eV  {t}")


if __name__ == "__main__":
    main()
