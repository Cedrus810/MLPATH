"""Read-only (2026-12-02, user "继续 搞定这些问题"): can AFIR-W1 reach TS-2OMe-cis on b09 at all?
TS-2OMe and -cis have the same bond change and differ in the aldehyde orientation
(B09_DISTANCE §3a). Measures the aldehyde torsion O=C(ald)-C(ring)=C(ring) on:
  - the input and the four POLAR-1 references;
  - every olefin-fragment conformer in the W1 reflow library (reflow.json gives the source
    single-pair path; its end MIN is read from wave_*.json);
  - the first saddle of every cluster of the 11-27 / 11-29 summaries (b09_ts_summary output,
    positions read from the named wave file), with the carbene-C distances to Ca / Cb /
    aldehyde O and the side names already in the summary;
  - (counts only) the aldehyde torsion of every same-graph single-pair end MIN.
Plain python + numpy, no model.

    python3 b09_cis_check.py OUT_JSON
"""

import glob
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "benchmarks" / "contact_flood"))
from x0_contact_geometry import Contacts, components, dihed, read_xyz  # noqa: E402

W1 = HERE / "results/2026-11-26/w1_regress"
SUM = HERE / "results/2026-11-27/b09_w1_summary"
SUMMARIES = {"b09_sA": SUM / "b09_sA.json", "b09_sB": SUM / "b09_sB180.json"}
INPUT = ROOT / "benchmarks/carbene_ambimodal/results/2026-11-20/b09_afir_input/input.extxyz"
OPT = ROOT / "benchmarks/carbene_ambimodal/results/2026-10-08/opt"
REFS = ("TS-2OMe", "TS-2OMe-cis", "TS-2OMe-C2", "TS-2OMe-2")
CARBENE_C, CA, CB = 2, 13, 15  # x0 log: TS-2OMe forms C2-C15 (Cb, 1.98 A), C2-C13 (Ca)


def nb(edges, i):
    return [b if a == i else a for a, b in edges if i in (a, b)]


def main():
    out = Path(sys.argv[1])
    sym, x0 = read_xyz(INPUT)
    c = Contacts(sym)
    e0 = c.edges(x0)
    o = [i for i in range(len(sym)) if sym[i] == "O" and any(sym[k] == "C" for k in nb(e0, i))
         and len(nb(e0, i)) == 1][0]  # fmt: skip  (aldehyde O: one neighbour)
    cald = nb(e0, o)[0]
    cring = [k for k in nb(e0, cald) if sym[k] == "C"][0]
    calk = [k for k in nb(e0, cring) if k in (CA, CB) and k != cring]
    tors = (o, cald, cring, calk[0])
    print(f"fragments {components(len(sym), e0)}; aldehyde torsion atoms {tors}")
    report = {"torsion_atoms": tors, "refs": {}}

    def d_(x):
        return round(dihed(np.asarray(x), *tors), 1)

    def marks(x):
        x = np.asarray(x)
        return [round(float(np.linalg.norm(x[CARBENE_C] - x[k])), 2) for k in (CA, CB, o)]

    print(f"  input: torsion {d_(x0)}  C:-Ca/Cb/O {marks(x0)}")
    for r in REFS:
        _, x = read_xyz(OPT / r / "geometry.extxyz")
        report["refs"][r] = {"torsion": d_(x), "C_Ca_Cb_O": marks(x)}
        print(f"  {r:12s} torsion {d_(x):7.1f}  C:-Ca/Cb/O {marks(x)}")

    for tag, summ in SUMMARIES.items():
        run = W1 / tag
        rep = {}
        # single-pair layer end MINs: torsion census + reflow sources
        lib = json.loads((run / "reflow.json").read_text())["conformers"]
        want = {cf["source"] for cf in lib if cf["fragment"] == 1}
        src, tors_all = {}, []
        for f in sorted(set(glob.glob(str(run / "wave_*.json")))):  # set(): 181 NFS lists twice
            for p in json.load(open(f))["paths"]:
                en = (p.get("mins") or {}).get("end") or {}
                if "positions" not in en:
                    continue
                if en.get("status") == "converged" and en.get("edges") == p.get("ref_edges"):
                    tors_all.append(d_(en["positions"]))
                if p["label"] in want:
                    src[p["label"]] = {"torsion": d_(en["positions"]),
                                       "start_torsion": d_(p["mins"]["start"]["positions"])
                                       if "positions" in (p["mins"].get("start") or {}) else None}  # fmt: skip
        t = np.abs(np.asarray(tors_all))
        rep["single_layer_same_graph_ends"] = {
            "n": int(len(t)),
            "abs_torsion_hist_0_45_90_135_180": np.histogram(t, bins=[0, 45, 90, 135, 180.1])[0].tolist(),
        }
        rep["reflow_olefin_conformers"] = src
        print(f"== {tag}: single-layer same-graph end MINs {rep['single_layer_same_graph_ends']}")
        print(f"   reflow olefin conformers (source: end torsion / start torsion): {src}")
        # saddle clusters
        cl = json.loads(Path(summ).read_text())["clusters"]
        rows = []
        files = {}
        for k in cl:
            fn, lab = k["first"].split(":", 1)
            files.setdefault(fn, []).append((lab, k))
        for fn, items in files.items():
            paths = {p["label"]: p for p in json.load(open(run / fn))["paths"]}
            for lab, k in items:
                p = paths.get(lab) or {}
                ts = [t for t in p.get("ts", []) if t.get("status") == "converged_candidate"
                      and t.get("positions") is not None]  # fmt: skip
                best = min(ts, key=lambda t: abs(t["energy_eV"] - k["energy_eV"])) if ts else None
                rows.append({"first": k["first"], "sides": k["sides"], "nearest_ref": k["nearest_ref"],
                             "rmsd_A": {r: round(v, 2) for r, v in k["rmsd_A"].items()},
                             "torsion": d_(best["positions"]) if best else None,
                             "C_Ca_Cb_O": marks(best["positions"]) if best else None})  # fmt: skip
        rep["clusters"] = rows
        print(f"   clusters: {len(rows)}; |torsion| histogram 0-45/45-90/90-135/135-180:",
              np.histogram([abs(r["torsion"]) for r in rows if r["torsion"] is not None],
                           bins=[0, 45, 90, 135, 180.1])[0].tolist())  # fmt: skip
        for r in rows:
            print(f"     {r['first']:34s} tors {r['torsion']!s:>7s} C:-Ca/Cb/O {r['C_Ca_Cb_O']}"
                  f" sides {r['sides']} nearest {r['nearest_ref']} {r['rmsd_A']}")  # fmt: skip
        rep["clusters_by_torsion_side"] = dict(Counter(
            ("cis-like" if r["torsion"] is not None and abs(r["torsion"]) < 90 else "trans-like")
            for r in rows))  # fmt: skip
        report[tag] = rep
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
