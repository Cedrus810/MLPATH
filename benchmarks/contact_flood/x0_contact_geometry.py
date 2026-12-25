"""X0 of the contact-space flooding draft (docs/CONTACT_FLOOD_DRAFT_2026-12-02.md §5): pure
geometry, no model calls, no forwards. Question: on the contact vector

    b_ij = 1 / (1 + (r_ij / r0_ij)^6),   r0_ij = 1.5 (R_i + R_j)   (Cordero covalent radii),

all pairs i < j, distance d(x, y) = ||b(x) - b(y)||_2 over the upper triangle (the full
symmetric matrix norm is sqrt(2) times this), can the reactant bowl / saddle dam separate
  - bond-graph changes (reference saddles, AFIR end minima whose graph changed)
from
  - same-graph changes (s-cis vs s-trans, conformers / orientations from AFIR end minima,
    fragment separation, methyl rotation as a label permutation)?
Also reads the acrolein O=C-C=C dihedral of every N1 end minimum (read-only side check: did
the W1 run reach s-cis acrolein minima although reflow found no new conformer?).

    python3 x0_contact_geometry.py OUT_DIR

Plain numpy, reads the structure files and the W1 run wave JSONs (positions and edges as the
runner stored them); writes OUT_DIR/x0.json and prints a log.
"""

import glob
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RAD = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "Cl": 1.02}  # Cordero 2008 (= ase)
N1REF = ROOT / "benchmarks/n1_diels_alder/results/2026-11-09"
B09REF = ROOT / "benchmarks/carbene_ambimodal/results/2026-10-08/opt"
W1 = ROOT / "benchmarks/afir_mc/results/2026-11-26/w1_regress"
SIGMAS = (0.5, 1.0)


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    sym = [ln.split()[0] for ln in lines[2 : 2 + n]]
    pos = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2 : 2 + n]])
    return sym, pos


class Contacts:
    def __init__(self, sym):
        self.sym = sym
        rad = np.array([RAD[s] for s in sym])
        self.iu = np.triu_indices(len(sym), 1)
        self.rsum = (rad[:, None] + rad[None, :])[self.iu]
        self.r0 = 1.5 * self.rsum

    def b(self, x):
        d = np.linalg.norm(x[:, None] - x[None, :], axis=2)[self.iu]
        return 1.0 / (1.0 + (d / self.r0) ** 6)

    def dist(self, x, y):
        return float(np.linalg.norm(self.b(x) - self.b(y)))

    def top(self, x, y, k=4):
        db = self.b(x) - self.b(y)
        o = np.argsort(-np.abs(db))[:k]
        return [
            f"{self.sym[self.iu[0][i]]}{self.iu[0][i]}-{self.sym[self.iu[1][i]]}{self.iu[1][i]}"
            f" {db[i]:+.2f}"
            for i in o
        ]

    def edges(self, x, scale=1.2):
        d = np.linalg.norm(x[:, None] - x[None, :], axis=2)[self.iu]
        keep = d < scale * self.rsum
        return {(int(i), int(j)) for i, j, k in zip(*self.iu, keep) if k}


def components(n, edges):
    lab = list(range(n))

    def f(i):
        while lab[i] != i:
            lab[i] = lab[lab[i]]
            i = lab[i]
        return i

    for i, j in edges:
        lab[f(i)] = f(j)
    groups = {}
    for i in range(n):
        groups.setdefault(f(i), []).append(i)
    return sorted(groups.values(), key=len)


def side(n, edges, a, b):
    """Atoms on b's side of bond a-b (a-b removed)."""
    adj = {i: set() for i in range(n)}
    for i, j in edges:
        if {i, j} != {a, b}:
            adj[i].add(j)
            adj[j].add(i)
    seen, stack = {b}, [b]
    while stack:
        for k in adj[stack.pop()]:
            if k not in seen:
                seen.add(k)
                stack.append(k)
    return sorted(seen)


def rotate(x, a, b, atoms, deg):
    x = x.copy()
    ax = (x[b] - x[a]) / np.linalg.norm(x[b] - x[a])
    t = math.radians(deg)
    for i in atoms:
        v = x[i] - x[b]
        v = v * math.cos(t) + np.cross(ax, v) * math.sin(t) + ax * np.dot(ax, v) * (1 - math.cos(t))
        x[i] = x[b] + v
    return x


def separate(x, frag, dist):
    x = x.copy()
    rest = [i for i in range(len(x)) if i not in frag]
    u = x[frag].mean(0) - x[rest].mean(0)
    x[frag] += dist * u / np.linalg.norm(u)
    return x


def dihed(x, a, b, c, d):
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w)))


def gauss(d):
    return {f"sigma_{s}": round(math.exp(-(d**2) / (2 * s * s)), 3) for s in SIGMAS}


def row(rows, cat, name, c, x, y):
    d = c.dist(x, y)
    rows.append({"category": cat, "name": name, "dB": round(d, 3), **gauss(d), "top": c.top(x, y)})
    print(f"  {cat:12s} {name:44s} dB={d:6.3f}  {' '.join(c.top(x, y, 3))}")


def run_paths(run, c, ref_x, acrolein=None):
    """Per path with both minima: d(start,end), graph changed or not; plus end dihedral."""
    out = {"same_graph": [], "changed": [], "dihedral_ends": []}
    # set(): the NFS client on 181 can list a directory entry twice (2026-12-02: 29729 N1 sB
    # 1312 entries on 181, 933 on 180 / 183)
    files = (sorted(set(glob.glob(str(run / "wave_*.json"))))
             + sorted(set(glob.glob(str(run / "dwave_*.json"))))
             + sorted(set(glob.glob(str(run / "rwave_*.json")))))  # fmt: skip
    for f in files:
        for p in json.load(open(f))["paths"]:
            m = p.get("mins") or {}
            st, en = m.get("start") or {}, m.get("end") or {}
            if "positions" not in st or "positions" not in en:
                continue
            xs, xe = np.asarray(st["positions"]), np.asarray(en["positions"])
            same = sorted(map(tuple, st["edges"])) == sorted(map(tuple, en["edges"]))
            d = c.dist(xs, xe)
            out["same_graph" if same else "changed"].append(round(d, 3))
            if acrolein and same:
                out["dihedral_ends"].append(
                    {"label": f"{Path(f).name}:{p['label']}", "dihedral": round(dihed(xe, *acrolein), 1),
                     "start_dihedral": round(dihed(xs, *acrolein), 1)}  # fmt: skip
                )
    return out


def summary(v):
    v = np.asarray(v)
    if not len(v):
        return {"n": 0}
    q = np.percentile(v, [5, 25, 50, 75, 95])
    return {"n": int(len(v)), "p5_25_50_75_95": [round(float(t), 3) for t in q],
            "max": round(float(v.max()), 3)}  # fmt: skip


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    report = {}

    # ---------------- N1 ----------------
    print("== N1 (19 atoms; reactant = benchmarks/n1_diels_alder/input.extxyz, s-trans acrolein)")
    sym, x0 = read_xyz(ROOT / "benchmarks/n1_diels_alder/input.extxyz")
    c = Contacts(sym)
    e0 = c.edges(x0)
    frags = components(len(sym), e0)
    acro = frags[0]  # smaller fragment
    o = [i for i in acro if sym[i] == "O"][0]
    c_o = [j for i, j in e0 if i == o] + [i for i, j in e0 if j == o]
    c_o = [k for k in c_o if sym[k] == "C"][0]
    c_mid = [k for k in acro if sym[k] == "C" and ((c_o, k) in e0 or (k, c_o) in e0)][0]
    c_end = [k for k in acro if sym[k] == "C" and k not in (c_o, c_mid)][0]
    torsion = (o, c_o, c_mid, c_end)
    print(f"  fragments {frags}; acrolein dihedral atoms {torsion}: {dihed(x0, *torsion):.1f} deg")
    rows = []
    refs = {k: read_xyz(N1REF / f"ts_{k}/geometry.extxyz")[1]
            for k in ("endo_s-trans", "exo_s-trans", "endo_s-cis", "exo_s-cis")}  # fmt: skip
    for k, x in refs.items():
        row(rows, "react->TS", k, c, x, x0)
    for a, b in (("endo_s-trans", "endo_s-cis"), ("exo_s-trans", "exo_s-cis"),
                 ("endo_s-trans", "exo_s-trans"), ("endo_s-cis", "exo_s-cis")):  # fmt: skip
        row(rows, "TS<->TS", f"{a} vs {b}", c, refs[a], refs[b])
    x_scis = rotate(x0, c_o, c_mid, side(len(sym), e0, c_o, c_mid), 180.0)
    print(f"  s-cis built by 180 deg about C{c_o}-C{c_mid} (unrelaxed): dihedral {dihed(x_scis, *torsion):.1f}")
    row(rows, "conformer", "reactant s-trans vs s-cis (rigid rotation)", c, x_scis, x0)
    for dd in (0.5, 1.0, 2.0, 5.0):
        row(rows, "separation", f"acrolein moved away +{dd} A", c, separate(x0, acro, dd), x0)
    print("  W1 N1 sA end minima (start min vs end min of each path):")
    paths = run_paths(W1 / "n1_sA", c, x0, torsion)
    dh = paths.pop("dihedral_ends")
    scis = [r for r in dh if abs(r["dihedral"]) < 45]
    print(f"    same graph {summary(paths['same_graph'])}")
    print(f"    changed    {summary(paths['changed'])}")
    print(f"    same-graph end minima with |O=C-C=C| < 45 deg (s-cis acrolein): {len(scis)} of {len(dh)}")
    for r in scis[:12]:
        print(f"      {r}")
    report["n1"] = {"rows": rows, "torsion_atoms": torsion,
                    "w1_sA_paths": {k: summary(v) for k, v in paths.items()},
                    "w1_sA_scis_end_minima": scis}  # fmt: skip

    # ---------------- b09 ----------------
    print("== b09 (29 atoms; reactant = carbene_ambimodal/results/2026-11-20/b09_afir_input)")
    sym, x0 = read_xyz(ROOT / "benchmarks/carbene_ambimodal/results/2026-11-20/b09_afir_input/input.extxyz")
    c = Contacts(sym)
    e0 = c.edges(x0)
    frags = components(len(sym), e0)
    print(f"  fragments {frags}")
    rows = []
    names = ("TS-2OMe", "TS-2OMe-cis", "TS-2OMe-C2", "TS-2OMe-2")
    refs = {}
    for k in names:
        s, x = read_xyz(B09REF / k / "geometry.extxyz")
        assert s == sym, k
        refs[k] = x
        ek = c.edges(x)
        print(f"  {k}: edges vs reactant  +{sorted(ek - e0)}  -{sorted(e0 - ek)}")
        row(rows, "react->TS", k, c, x, x0)
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            row(rows, "TS<->TS", f"{a} vs {b}", c, refs[a], refs[b])
    carbene = min(frags, key=len)
    for dd in (0.5, 1.0, 2.0, 5.0):
        row(rows, "separation", f"carbene moved away +{dd} A", c, separate(x0, carbene, dd), x0)
    # methyl rotation by 120 deg = permutation of the three H labels (same structure physically)
    for ci in [i for i in range(len(sym)) if sym[i] == "C"]:
        nb = [j for i, j in e0 if i == ci] + [i for i, j in e0 if j == ci]
        hs = [j for j in nb if sym[j] == "H"]
        heavy = [j for j in nb if sym[j] != "H"]
        if len(hs) == 3 and len(heavy) == 1:
            row(rows, "methyl_rot", f"CH3 C{ci} rotated 120 deg (H relabel)", c,
                rotate(x0, heavy[0], ci, hs, 120.0), x0)  # fmt: skip
    for run in ("b09_sA", "b09_sB"):
        print(f"  W1 {run} end minima:")
        paths = run_paths(W1 / run, c, x0)
        paths.pop("dihedral_ends")
        print(f"    same graph {summary(paths['same_graph'])}")
        print(f"    changed    {summary(paths['changed'])}")
        report.setdefault("b09", {})[f"w1_{run}_paths"] = {k: summary(v) for k, v in paths.items()}
    report["b09"]["rows"] = rows

    report["definition"] = ("b_ij = 1/(1+(r/r0)^6), r0 = 1.5 (R_i+R_j), Cordero radii; dB = L2 over "
                            "i<j (full-matrix Frobenius = sqrt(2) dB); sigma_s = exp(-dB^2/2s^2)")  # fmt: skip
    (out / "x0.json").write_text(json.dumps(report, indent=1))
    print(f"wrote {out / 'x0.json'}")


if __name__ == "__main__":
    main()
