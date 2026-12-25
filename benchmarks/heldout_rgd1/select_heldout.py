"""Held-out slot selection from the RGD1 2023-04-24 index (paper/HORIZONTAL_VALIDATION_DESIGN
_2026-11-13.md §3.2 steps 1-4; docs/PLAN_FREEZE_AND_HELDOUT_2026-11-26.md §3.1). Reads only the
index CSV (mapped SMILES); no search result is looked at. Output is SCORING side (it names
products and TS records): keep it out of any search input.

  python select_heldout.py DATA_DIR OUT_JSON [--heavy-min 3] [--heavy-max 10]

Versions: v1 (2026-11-30) = defaults, heavy atoms 3-10 (scoring/shortlist.json); v2
(2026-12-02, user "都行  要不就是 6-10", decided before any held-out search was run) =
--heavy-min 6 --heavy-max 10 (scoring/shortlist_v2_heavy6-10.json). Everything else unchanged.

Step 1  group records by reactant identity (InChIKey of the de-mapped reactant; conformer
        records MR_x_k fall into one group); a record whose product is one connected molecule
        is also counted, reversed, as an event of that product (reverse records merged);
        events of a reactant = distinct de-mapped other-side identities; development
        identities excluded (b01 malonaldehyde enol = s01, b02 3-oxobutanal enols, b03
        benzoylacetone; b04 / b05 / N1 / b09 are bimolecular and fail step 2 anyway).
Step 2  C/H/O only, total formal charge 0, one connected reactant, heavy atoms in
        [--heavy-min, --heavy-max] (v1 3-10, v2 6-10), <= 25 atoms. The CSV has no charge /
        multiplicity field: every entry is state_unverified. RDKit parse failure ->
        source_incomplete.
Step 3  graph difference on mapped atoms (connectivity only): H1 = some H changes its heavy
        partner; H2 = some heavy-heavy change and no H change; H3 = >= 2 distinct events.
        One slot per molecule, assigned H3 -> H2 -> H1.
Step 4  per slot sort by (heavy atoms, atoms, InChIKey, first record ID); first three
        reactants + three backups; single-event slots: first two records of the event; H3:
        first two events (by first record ID), at most two records each.
"""

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

DEV_SMILES = ["O/C=C\\C=O", "OC=CC=O", "CC(=O)C=CO", "CC(O)=CC=O", "CC(=O)CC(=O)c1ccccc1",
              "CC(O)=CC(=O)c1ccccc1", "CC(=O)C=C(O)c1ccccc1"]  # fmt: skip


def flat(smi):
    m = Chem.MolFromSmiles(smi)
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


DEV = {flat(s) for s in DEV_SMILES}


def rid_key(r):
    a, b = re.match(r"MR_(\d+)_(\d+)", r).groups()
    return int(a), int(b)


def parse(smi):
    p = Chem.SmilesParserParams()
    p.removeHs = False
    m = Chem.MolFromSmiles(smi, p)
    if m is None:
        return None
    bonds = {frozenset((b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()))
             for b in m.GetBonds()}  # fmt: skip
    elem = {a.GetAtomMapNum(): a.GetSymbol() for a in m.GetAtoms()}
    plain = Chem.Mol(m)
    for a in plain.GetAtoms():
        a.SetAtomMapNum(0)
    plain = Chem.RemoveHs(plain)
    return {"mol": m, "bonds": bonds, "elem": elem, "smiles": Chem.MolToSmiles(plain),
            "flat": flat(Chem.MolToSmiles(plain)), "inchikey": Chem.MolToInchiKey(plain),
            "nfrag": len(Chem.GetMolFrags(m)),
            "charge": sum(a.GetFormalCharge() for a in m.GetAtoms()),
            "radical": sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()),
            "heavy": sum(a.GetAtomicNum() > 1 for a in m.GetAtoms()), "n": m.GetNumAtoms()}  # fmt: skip


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data")
    ap.add_argument("out")
    ap.add_argument("--heavy-min", type=int, default=3)
    ap.add_argument("--heavy-max", type=int, default=10)
    args = ap.parse_args()
    data, out = Path(args.data), Path(args.out)
    counts = defaultdict(int)
    info = {}
    with open(data / "DFT_reaction_info.csv") as fh:
        for row in csv.DictReader(fh):
            info[row["channel"]] = row["type"]
    groups = defaultdict(lambda: {"events": defaultdict(list)})
    with open(data / "RGD1CHNO_AMsmiles.csv") as fh:
        for row in csv.DictReader(fh):
            counts["records"] += 1
            r, p = parse(row["reactant"]), parse(row["product"])
            if r is None or p is None:
                counts["source_incomplete"] += 1
                continue
            changed = r["bonds"] ^ p["bonds"]
            h = any("H" in {r["elem"][i] for i in pair} for pair in changed)
            hh = any("H" not in {r["elem"][i] for i in pair} for pair in changed)
            for me, other, direction in ((r, p, "forward"), (p, r, "reverse")):
                if me["nfrag"] != 1 or (direction == "reverse" and r["inchikey"] == p["inchikey"]):
                    continue  # self-reactions (degenerate) are counted once
                g = groups[me["inchikey"]]
                g.update({k: me[k] for k in ("smiles", "flat", "heavy", "n", "charge", "radical")})
                g["elements"] = sorted(set(me["elem"].values()))
                g["events"][other["smiles"]].append({
                    "record": row["reaction"], "direction": direction, "h_change": h,
                    "heavy_change": hh, "n_changed_bonds": len(changed),
                    "DE_F_kcal": float(row["DE_F"] if direction == "forward" else row["DE_B"]),
                    "type": info.get(row["reaction"])})  # fmt: skip
    counts["reactant_identities_single_connected"] = len(groups)
    slots = {"H1": [], "H2": [], "H3": []}
    excluded = []
    for key, g in groups.items():
        if g["flat"] in DEV:
            excluded.append({"inchikey": key, "smiles": g["smiles"], "reason": "development"})
            continue
        if not set(g["elements"]) <= {"C", "H", "O"}:
            continue
        counts["step2_cho"] += 1
        if g["charge"] != 0:
            continue
        counts["step2_charge0"] += 1
        if not (args.heavy_min <= g["heavy"] <= args.heavy_max and g["n"] <= 25):
            continue
        counts["step2_size"] += 1
        evs = []
        for prod, recs in g["events"].items():
            recs.sort(key=lambda x: rid_key(x["record"]))
            evs.append({"product": prod, "records": recs,
                        "h_change": any(x["h_change"] for x in recs),
                        "heavy_change": any(x["heavy_change"] for x in recs)})  # fmt: skip
        evs.sort(key=lambda e: rid_key(e["records"][0]["record"]))
        first = evs[0]["records"][0]["record"]
        entry = {"inchikey": key, "smiles": g["smiles"], "heavy": g["heavy"], "atoms": g["n"],
                 "radical_electrons": g["radical"], "state": "state_unverified",
                 "n_events": len(evs), "first_record": first}  # fmt: skip
        if len(evs) >= 2:
            slot, chosen = "H3", [e | {"records": e["records"][:2]} for e in evs[:2]]
        elif evs[0]["heavy_change"] and not evs[0]["h_change"]:
            slot, chosen = "H2", [evs[0] | {"records": evs[0]["records"][:2]}]
        elif evs[0]["h_change"]:
            slot, chosen = "H1", [evs[0] | {"records": evs[0]["records"][:2]}]
        else:
            continue
        slots[slot].append(entry | {"events": chosen})
    res = {"source": "RGD1 Zenodo 7860446 (2023-04-24), RGD1CHNO_AMsmiles.csv + "
                     "DFT_reaction_info.csv", "heavy_range": [args.heavy_min, args.heavy_max],
           "counts": dict(counts),
           "excluded_development": excluded}  # fmt: skip
    for s, lst in slots.items():
        lst.sort(key=lambda e: (e["heavy"], e["atoms"], e["inchikey"], rid_key(e["first_record"])))
        res[f"{s}_pool"] = len(lst)
        res[s] = {"registered": lst[:3], "backups": lst[3:6]}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if k not in ("H1", "H2", "H3")}, indent=1))
    for s in ("H3", "H2", "H1"):
        for tag in ("registered", "backups"):
            for e in res[s][tag]:
                print(s, tag, e["smiles"], e["heavy"], e["atoms"], e["n_events"],
                      [(ev["product"], [x["record"] for x in ev["records"]]) for ev in e["events"]])


if __name__ == "__main__":
    main()
