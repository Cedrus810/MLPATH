"""Table of the locator comparison (2026-12-06): per system and arm, from compare.json
(locator_compare.py), val_<s>_<arm>.json (afir_validate.py; b04 / b05 / n1) and
b09_<arm>_check.json (b09_cluster_check.py). Standard library only.

    python3 locator_compare_table.py RESULTS_DIR   -> prints and writes RESULTS_DIR/table.md
"""

import json
import sys
from pathlib import Path

ARMS = ("window", "hf", "neb", "dimer")
W1 = Path(__file__).resolve().parent / "results/2026-11-26/w1_regress"
CEILING = 3.0  # eV above the path start: the runner's CEILING_RISE_EV for window / hf


def start_energies(system):
    """Recorded start-minimum energy per path label of the W1 sA run (torch float32)."""
    out = {}
    run = W1 / f"{system}_sA"
    files = sorted(set(run.glob("wave_*.json")) | set(run.glob("rwave_*.json"))
                   | set(run.glob("dwave_*.json")))  # fmt: skip
    for f in files:
        for r in json.loads(f.read_text())["paths"]:
            st = (r.get("mins") or {}).get("start") or {}
            if st.get("energy_eV") is not None:
                out[r["label"]] = st["energy_eV"]
    return out


def above_ceiling(d, system, arm, e_start):
    w = json.loads((d / system / arm / "wave_0000.json").read_text())
    n = 0
    for p in w["paths"]:
        for t in p["ts"]:
            if t.get("status") == "converged_candidate" and p["label"] in e_start:
                n += t["energy_eV"] - e_start[p["label"]] > CEILING
    return n


def main():
    d = Path(sys.argv[1])
    lines = [
        "| system | arm | paths with conv. / paths | converged / attempts | conv. > start + 3 eV "
        "| connected | "
        "forwards | forwards / conv. | order-1 cand. | distinct order-1 | references hit "
        "(mirror allowed) |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for s in ("b04", "b05", "n1", "b09"):
        cmp_ = d / s / "compare.json"
        if not cmp_.exists():
            continue
        arms = json.loads(cmp_.read_text())["arms"]
        e_start = start_energies(s)
        for a in ARMS:
            st = arms.get(a)
            if st is None:
                continue
            conv = st["converged"]
            per = f"{st['forwards'] / conv:,.0f}" if conv else "-"
            o1 = dist = hit = "?"
            if s != "b09":
                vf = d / f"val_{s}_{a}.json"
                if vf.exists():
                    v = json.loads(vf.read_text())[f"{s}_sA"]
                    rows = v["ts_rows"]
                    o1 = sum(r["order"] == 1 for r in rows)
                    dist = v["distinct_ts_order1"]
                    refs = v["references"]
                    m = {r["match"] for r in rows if r["order"] == 1 and r.get("match")}
                    mm = m | {r["mirror_match"] for r in rows
                              if r["order"] == 1 and r.get("mirror_match")}  # fmt: skip
                    hit = f"{len(m)}/{len(refs)} ({len(mm)})"
            else:
                cf = d / f"b09_{a}_check.json"
                if cf.exists():
                    cl = json.loads(cf.read_text())
                    one = [c for c in cl if c.get("n_negative") == 1]
                    o1, dist = "clusters", len(one)
                    names = [sorted(sd["name"] for sd in c["sides"]) for c in one]
                    r21 = sum(n == ["(2+1)", "none"] for n in names)
                    r41 = sum(n == ["(4+1)", "none"] for n in names)
                    best = min((min(c["rmsd_A"].values()) for c in one), default=None)
                    hit = (f"<=0.15 A: {sum(min(c['rmsd_A'].values()) <= 0.15 for c in one)}/4; "
                           f"R<->(2+1) {r21}, R<->(4+1) {r41}; nearest "
                           f"{'-' if best is None else f'{best:.2f}'} A")  # fmt: skip
            lines.append(
                f"| {s} | {a} | {st['paths_with_converged']}/{st['paths']} | "
                f"{conv}/{st['attempts']} | {above_ceiling(d, s, a, e_start)} | {st['connected']} | "
                f"{st['forwards']:,} | {per} | "
                f"{o1} | {dist} | {hit} |"
            )
    text = "\n".join(lines)
    (d / "table.md").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
