"""Search-side inputs for the RGD1 held-out slots (PLAN_FREEZE §3.1, selection rule v2).

Reads ``scoring/shortlist_v2_heavy6-10.json`` (registered H2 / H3 molecules) and
``data/RGD1_allrxns.h5``; for each registered molecule takes the geometry of the side
that is the molecule (``RG`` for a forward record, ``PG`` for a reverse record) of its
``first_record`` and writes ``inputs/<slot><k>.extxyz`` (charge 0, multiplicity 1, as
registered; ``state_unverified`` in the shortlist). Only the reactant geometry goes to
the search side; products and TS stay in ``scoring/``.

Usage:
    python benchmarks/heldout_rgd1/build_heldout_inputs.py
"""

from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
from ase import Atoms
from ase.data import chemical_symbols
from ase.io import write

HERE = Path(__file__).resolve().parent
SHORTLIST = HERE / "scoring/shortlist_v2_heavy6-10.json"
H5 = HERE / "data/RGD1_allrxns.h5"
OUT = HERE / "inputs"


def record_key(rec: str) -> str:
    return rec


def main():
    sl = json.loads(SHORTLIST.read_text())
    OUT.mkdir(exist_ok=True)
    manifest = []
    with h5py.File(H5, "r") as hf:
        for slot in ("H2", "H3"):
            for k, mol in enumerate(sl[slot]["registered"], start=1):
                rec = mol["first_record"]
                direction = next(
                    r["direction"]
                    for ev in mol["events"]
                    for r in ev["records"]
                    if r["record"] == rec
                )
                grp = hf[record_key(rec)]
                z = np.asarray(grp["elements"], int)
                xyz = np.asarray(grp["RG" if direction == "forward" else "PG"], float)
                atoms = Atoms(numbers=z, positions=xyz)
                atoms.info.update(
                    {
                        "charge": 0,
                        "spin": 1,
                        "rgd1_record": rec,
                        "rgd1_side": "RG" if direction == "forward" else "PG",
                        "smiles": mol["smiles"],
                        "inchikey": mol["inchikey"],
                    }
                )
                name = f"{slot.lower()}{k}"
                path = OUT / f"{name}.extxyz"
                write(path, atoms, format="extxyz")
                formula = atoms.get_chemical_formula()
                manifest.append(
                    {
                        "name": name,
                        "slot": slot,
                        "smiles": mol["smiles"],
                        "inchikey": mol["inchikey"],
                        "record": rec,
                        "side": atoms.info["rgd1_side"],
                        "formula": formula,
                        "n_atoms": len(atoms),
                        "symbols": "".join(chemical_symbols[i] for i in z),
                        "path": str(path.relative_to(HERE.parents[1])),
                    }
                )
                print(name, slot, mol["smiles"], rec, atoms.info["rgd1_side"], formula, flush=True)
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")


if __name__ == "__main__":
    main()
