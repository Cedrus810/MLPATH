"""Read-only (2026-12-02, user "X1 然后做3"): why did the AFIR-W1 single-pair layer on N1 give
no s-cis acrolein end minimum (so conformer reflow found nothing), while the 11-15 rules
(PBS 29729, results/2026-11-15/pbs_pair_double) gave 11 (sA) / 10 (sB)? For each run, the
single-pair waves (wave_*.json, the only files reflow reads): every path by pair class
(intra-acrolein / intra-diene / inter-fragment) and node; end MIN converged and with the
node's bond graph (reflow's condition); acrolein O=C-C=C dihedral of start and end. Lists
every s-cis end (|dihedral| < 45 deg) and every intra-acrolein path on node n0 of both runs
side by side (same seed per tag). Plain python + numpy, no model.

    python3 n1_scis_w1_check.py OUT_JSON
"""

import glob
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "contact_flood"))
from x0_contact_geometry import dihed  # noqa: E402

R = HERE / "results"
RUNS = {
    "29729_sA": R / "2026-11-15/pbs_pair_double/n1_sA",
    "29729_sB": R / "2026-11-15/pbs_pair_double/n1_sB",
    "W1_sA": R / "2026-11-26/w1_regress/n1_sA",
    "W1_sB": R / "2026-11-27/w1_regress_sB/n1_sB",
}
ACRO = set(range(11, 19))  # fragment of C11 C12 C13 O14 H15-18 (x0 log: fragments)
TORS = (14, 13, 12, 11)


def cls(i, j):
    a, b = i in ACRO, j in ACRO
    return "intra_acrolein" if a and b else ("intra_diene" if not a and not b else "inter")


def main():
    out = Path(sys.argv[1])
    report = {}
    for tag, run in RUNS.items():
        rows = []
        for f in sorted(set(glob.glob(str(run / "wave_*.json")))):  # set(): 181 NFS lists twice
            for p in json.load(open(f))["paths"]:
                node, pair = p["label"].split("|")
                i, j = map(int, pair.split("-"))
                m = p.get("mins") or {}
                st, en = m.get("start") or {}, m.get("end") or {}
                row = {"file": Path(f).name, "label": p["label"], "node": node, "pair": [i, j],
                       "class": cls(i, j), "status": p["status"], "steps": p.get("steps"),
                       "end_status": en.get("status"),
                       "end_same_graph": en.get("edges") == p.get("ref_edges") if en else None}  # fmt: skip
                if "positions" in en:
                    row["end_dihedral"] = round(dihed(np.asarray(en["positions"]), *TORS), 1)
                if "positions" in st:
                    row["start_dihedral"] = round(dihed(np.asarray(st["positions"]), *TORS), 1)
                rows.append(row)
        scis = [r for r in rows if "end_dihedral" in r and abs(r["end_dihedral"]) < 45]
        reflow_ok = [r for r in scis if r["end_status"] == "converged" and r["end_same_graph"]]
        nodes = Counter(r["node"] for r in rows)
        rep = {
            "paths": len(rows),
            "nodes": len(nodes),
            "by_class": dict(Counter(r["class"] for r in rows)),
            "intra_acrolein_nodes": sorted({r["node"] for r in rows if r["class"] == "intra_acrolein"},
                                           key=lambda s: int(s[1:])),  # fmt: skip
            "status_by_class": {c: dict(Counter(r["status"] for r in rows if r["class"] == c))
                                for c in ("intra_acrolein", "intra_diene", "inter")},  # fmt: skip
            "scis_ends": scis,
            "scis_ends_reflow_eligible": len(reflow_ok),
            "n0_intra_acrolein": [r for r in rows if r["node"] == "n0" and r["class"] == "intra_acrolein"],
        }
        report[tag] = rep
        print(f"== {tag} ({run.relative_to(R)}): {len(rows)} single-pair paths, {len(nodes)} nodes, "
              f"{rep['by_class']}")  # fmt: skip
        print(f"   intra-acrolein on nodes: {rep['intra_acrolein_nodes'][:12]}"
              f"{' ...' if len(rep['intra_acrolein_nodes']) > 12 else ''} ({len(rep['intra_acrolein_nodes'])})")  # fmt: skip
        print(f"   status by class: {rep['status_by_class']}")
        print(f"   s-cis ends: {len(scis)} (reflow-eligible: converged + node graph {len(reflow_ok)})")
        for r in scis:
            print(f"     {r['file']} {r['label']:12s} {r['class']:15s} {r['status']:16s} end "
                  f"{r['end_status']} same_graph={r['end_same_graph']} dih {r.get('start_dihedral')} -> "
                  f"{r['end_dihedral']}")  # fmt: skip
    for s in ("sA", "sB"):
        a = {r["label"]: r for r in report[f"29729_{s}"]["n0_intra_acrolein"]}
        b = {r["label"]: r for r in report[f"W1_{s}"]["n0_intra_acrolein"]}
        print(f"== n0 intra-acrolein paths, 29729 vs W1 ({s}); label: status / end dihedral")
        for lab in sorted(set(a) | set(b), key=lambda t: tuple(map(int, t.split("|")[1].split("-")))):
            fa, fb = a.get(lab, {}), b.get(lab, {})
            print(f"   {lab:10s} 29729 {fa.get('status')!s:16s} {fa.get('end_dihedral')!s:>7s}   "
                  f"W1 {fb.get('status')!s:16s} {fb.get('end_dihedral')!s:>7s}")  # fmt: skip
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
