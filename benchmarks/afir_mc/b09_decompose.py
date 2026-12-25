"""Where do the b09 AFIR saddles differ from the POLAR-1 references? (0 forward, numpy only)

For each saddle cluster near a reference (heavy-atom symmetric RMSD <= RMAX to any of the four
POLAR-1 references) and for the references themselves:

1. Block decomposition of the heavy-atom RMSD to TS-2OMe (and to the nearest reference). The
   alignment is the same as classify_b09.heavy_rmsd (Kabsch, minimised over mirror image and
   the methoxy swap); the squared deviation is then split over three blocks:
   core = carbene C, Ca, Cb, aldehyde C, aldehyde O; ring = the four sp3 ring carbons;
   OMe = two methoxy O + two methyl C. Also a core-only RMSD (core aligned on its own).
2. Signed descriptors. face = sign of ((Cb-Ca) x (Cald-Ca)) . (C:-Ca); a mirror image flips
   every signed quantity, so each torsion is reported multiplied by face (mirror-invariant).
   ring = torsion R1-R2-R3-R4 of the sp3 ring carbons (half-chair sign); OMe = torsions
   Me-O-C:-O' (carbene conformer) and O-C:-Cb-Ca (carbene orientation on the alkene);
   ald = O=C-Ca=Cb.
3. Energy relative to POLAR-1 TS-2OMe (energy stored in the reference geometry file).

Inputs: refs from benchmarks/carbene_ambimodal/results/2026-10-08/opt/<ref>/geometry.extxyz;
saddles from b09_cluster_check hessian.jsonl files (positions) and the 11-25 window-regress
wave_0007 n28|2-15 record. Atom order is the same in all of them (checked: element list).

Usage: python3 b09_decompose.py OUT_DIR
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OPT = ROOT / "benchmarks/carbene_ambimodal/results/2026-10-08/opt"
DFT = ("TS-2OMe", "TS-2OMe-cis", "TS-2OMe-C2", "TS-2OMe-2")
SUM = HERE / "results/2026-11-27/b09_w1_summary"
SOURCES = {
    "W1 sA": SUM / "b09_sA_check180.hessian.jsonl",
    "W1 sB": SUM / "b09_sB_check180.hessian.jsonl",
}
INPUT = ROOT / "benchmarks/carbene_ambimodal/results/2026-11-20/b09_afir_input/input.extxyz"
WINDOW = HERE / "results/2026-11-25/window_regress/b09_sB/wave_0007.json"
RMAX = (
    0.8  # report clusters within this heavy RMSD of any reference (scope only, not a judgment)
)
RCOV = {"H": 0.31, "C": 0.76, "O": 0.66}


def read_extxyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    head = lines[1]
    energy = None
    for tok in head.split():
        if tok.startswith("energy="):
            energy = float(tok.split("=")[1])
    sym = [ln.split()[0] for ln in lines[2 : 2 + n]]
    pos = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2 : 2 + n]])
    return sym, pos, energy


def bonds(sym, pos, scale=1.2):
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    r = np.array([RCOV[s] for s in sym])
    b = (d < scale * (r[:, None] + r[None])) & ~np.eye(len(sym), dtype=bool)
    return b


def labels(sym, pos):
    """Atom roles from the TS-2OMe reference connectivity (forming C:-Cb at 1.98 A is not bonded)."""
    b = bonds(sym, pos)
    nb = lambda i: [j for j in np.flatnonzero(b[i])]  # noqa: E731
    heavy = lambda i: [j for j in nb(i) if sym[j] != "H"]  # noqa: E731
    carbons = [i for i, s in enumerate(sym) if s == "C"]
    oxygens = [i for i, s in enumerate(sym) if s == "O"]
    carbene = next(c for c in carbons if sum(sym[j] == "O" for j in nb(c)) == 2)
    ome_o = [o for o in oxygens if carbene in nb(o)]
    me = [next(j for j in heavy(o) if j != carbene) for o in ome_o]
    o_ald = next(o for o in oxygens if o not in ome_o)
    c_ald = heavy(o_ald)[0]
    ca = next(j for j in heavy(c_ald) if j != o_ald)
    # the alkene CH (one H), not the ring CH2 -- as in classify_b09.atoms_of_interest
    cb = min(
        (j for j in heavy(ca) if j != c_ald), key=lambda j: sum(sym[h] == "H" for h in nb(j))
    )
    # ring walk Ca -> Cb -> R1 -> R2 -> R3 -> R4 -> Ca
    ring = [ca, cb]
    while True:
        nxt = [j for j in heavy(ring[-1]) if j not in ring and sym[j] == "C" and j != c_ald]
        if not nxt:
            break
        ring.append(nxt[0])
    assert len(ring) == 6 and ca in heavy(ring[-1]), ring
    return dict(carbene=carbene, ome_o=ome_o, me=me, o_ald=o_ald, c_ald=c_ald, ca=ca, cb=cb,
                r=ring[2:])  # fmt: skip


def kabsch(x, y):
    """RMSD of y onto x after centring and optimal rotation (proper rotations only)."""
    x = x - x.mean(0)
    y = y - y.mean(0)
    u, s, vt = np.linalg.svd(y.T @ x)
    dd = np.sign(np.linalg.det(u @ vt))
    m = np.diag([1, 1, dd])
    rot = u @ m @ vt
    return y @ rot, x


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1) * b1
    w = b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    refs = {s: read_extxyz(OPT / s / "geometry.extxyz") for s in DFT}
    sym = refs["TS-2OMe"][0]
    L = labels(sym, refs["TS-2OMe"][1])
    core = [L["carbene"], L["ca"], L["cb"], L["c_ald"], L["o_ald"]]
    ring = list(L["r"])
    ome = list(L["ome_o"]) + list(L["me"])
    heavy = core + ring + ome
    assert len(heavy) == sum(s != "H" for s in sym) == 13
    # methoxy swap as an index permutation (heavy atoms only matter)
    swap = np.arange(len(sym))
    for a, b in ((L["ome_o"][0], L["ome_o"][1]), (L["me"][0], L["me"][1])):
        swap[a], swap[b] = b, a
    perms = [np.arange(len(sym)), swap]

    def align(p, q):
        """q onto p over heavy atoms, best over mirror x methoxy swap; per-atom sq. dev."""
        best = None
        for sign in (1.0, -1.0):
            for pm in perms:
                y, x = kabsch(p[heavy], sign * q[pm][heavy])
                dev = ((y - x) ** 2).sum(1)
                if best is None or dev.sum() < best[0].sum():
                    best = (dev, sign, pm)
        return best

    def core_rmsd(p, q):
        best = np.inf
        for sign in (1.0, -1.0):
            y, x = kabsch(p[core], sign * q[core])
            best = min(best, float(np.sqrt(((y - x) ** 2).sum(1).mean())))
        return best

    def describe(p):
        c, ca, cb, cal, oal = (p[i] for i in core)
        face = float(np.sign(np.cross(cb - ca, cal - ca) @ (c - ca)))
        o1, o2 = (p[i] for i in L["ome_o"])
        m1, m2 = (p[i] for i in L["me"])
        r1, r2, r3, r4 = (p[i] for i in ring)
        d = np.linalg.norm
        tors = {
            "ring_R1R2R3R4": dihedral(r1, r2, r3, r4),
            "OMe1_Me-O-C:-O'": dihedral(m1, o1, c, o2),
            "OMe2_Me-O-C:-O'": dihedral(m2, o2, c, o1),
            "carb1_O-C:-Cb-Ca": dihedral(o1, c, cb, ca),
            "carb2_O-C:-Cb-Ca": dihedral(o2, c, cb, ca),
            "ald_O=C-Ca=Cb": dihedral(oal, cal, ca, cb),
        }
        # methoxy groups are interchangeable: order the pair by the carbene-orientation torsion
        f = {k: round(face * v, 1) for k, v in tors.items()}
        pair = sorted(
            [(f["carb1_O-C:-Cb-Ca"], f["OMe1_Me-O-C:-O'"]), (f["carb2_O-C:-Cb-Ca"], f["OMe2_Me-O-C:-O'"])]
        )  # fmt: skip
        # all six ring torsions, about bonds Cb-R1, R1-R2, R2-R3, R3-R4, R4-Ca, Ca-Cb
        cyc = [core[1], core[2], *ring]
        ring6 = [
            round(face * dihedral(*(p[cyc[(i + k) % 6]] for k in range(4))), 1)
            for i in range(6)
        ]
        return {
            "face": face,
            "ring6_x_face": ring6,
            "ring_x_face": f["ring_R1R2R3R4"],
            "ald_x_face": f["ald_O=C-Ca=Cb"],
            "carbO_x_face_sorted": [pair[0][0], pair[1][0]],
            "MeOCO_x_face_sorted": [pair[0][1], pair[1][1]],
            "C:-Ca/Cb/O": [
                round(float(d(c - ca)), 2),
                round(float(d(c - cb)), 2),
                round(float(d(c - oal)), 2),
            ],  # fmt: skip
        }

    e_ref = refs["TS-2OMe"][2]
    rows = []

    def add(src, name, pos, energy, extra):
        q = np.asarray(pos)
        to = {}
        for s, (_, rp, _) in refs.items():
            dev, sign, _ = align(rp, q)
            tot = dev.sum()
            n = len(heavy)
            blocks = {
                "core": dev[: len(core)].sum(),
                "ring": dev[len(core) : len(core) + len(ring)].sum(),
                "OMe": dev[len(core) + len(ring) :].sum(),
            }
            to[s] = {
                "rmsd": round(float(np.sqrt(tot / n)), 3),
                "share": {
                    k: round(float(v / tot), 2) if tot > 0 else 0.0 for k, v in blocks.items()
                },
                "core_rmsd": round(core_rmsd(rp, q), 3),
                "mirror": sign < 0,
            }
        nearest = min(to, key=lambda s: to[s]["rmsd"])
        rows.append({
            "source": src, "name": name, "nearest": nearest,
            "dE_vs_TS-2OMe_eV": None if energy is None else round(float(energy - e_ref), 3),
            **extra, "desc": describe(q), "to": to,
        })  # fmt: skip

    for s, (sy, p, e) in refs.items():
        assert sy == sym
        add("ref", s, p, e, {})
    _, p_in, _ = read_extxyz(INPUT)
    add("input", "AFIR reactant input", p_in, None, {})
    for src, path in SOURCES.items():
        for ln in path.read_text().splitlines():
            r = json.loads(ln)
            if min(r["rmsd_A"].values()) > RMAX:
                continue
            add(src, r["first"], r["positions"], r["energy_eV"],
                {"n_negative": r["n_negative"],
                 "nu_cm": [round(w) for w in r["lowest_wavenumbers_cm"][:2]]})  # fmt: skip
    w = json.loads(WINDOW.read_text())
    for p in w["paths"]:
        for t in p.get("ts", []):
            if p["label"] == "n28|2-15" and t.get("status") == "converged_candidate":
                add(
                    "window 11-25 sB",
                    "wave_0007.json:n28|2-15",
                    t["positions"],
                    t["energy_eV"],
                    {},
                )

    # cluster sides (search_sides / check sides) for the reader
    sides = {}
    for tag in ("sA", "sB"):
        for c in json.loads((SUM / f"b09_{tag}_check180.json").read_text()):
            sides[(f"W1 {tag}", c["first"])] = [s["name"] for s in c["sides"]]
    for r in rows:
        r["sides"] = sides.get((r["source"], r["name"]))

    (out / "decompose.json").write_text(json.dumps({"labels": {k: v for k, v in L.items()},
                                                    "rows": rows}, indent=1, default=int))  # fmt: skip
    hdr = (f"{'source':16s} {'name':32s} {'near':12s} {'dE':>7s} {'rms2OMe':>7s} "
           f"{'core':>5s} {'shr core/ring/OMe':>17s} {'face':>4s} {'ring':>6s} {'ald':>6s} "
           f"{'carbO (x face)':>15s} {'MeOCO (x face)':>15s}  C:-Ca/Cb/O  sides")  # fmt: skip
    lines = [f"labels {L}", hdr]
    for r in rows:
        t = r["to"]["TS-2OMe"]
        d = r["desc"]
        sh = "/".join(f"{t['share'][k]:.2f}" for k in ("core", "ring", "OMe"))
        de = "" if r["dE_vs_TS-2OMe_eV"] is None else f"{r['dE_vs_TS-2OMe_eV']:+.3f}"
        lines.append(
            f"{r['source']:16s} {r['name'][:32]:32s} {r['nearest']:12s} {de:>7s} {t['rmsd']:7.3f} "
            f"{t['core_rmsd']:5.2f} {sh:>17s} {int(d['face']):4d} {d['ring_x_face']:6.1f} "
            f"{d['ald_x_face']:6.1f} {str(d['carbO_x_face_sorted']):>15s} "
            f"{str(d['MeOCO_x_face_sorted']):>15s}  {d['C:-Ca/Cb/O']}  {r.get('sides')}"
        )  # fmt: skip
    lines.append("")
    lines.append("ring torsions x face, about Cb-R1, R1-R2, R2-R3, R3-R4, R4-Ca, Ca-Cb")
    for r in rows:
        lines.append(f"{r['source']:16s} {r['name'][:32]:32s} {r['desc']['ring6_x_face']}")
    lines.append("")
    lines.append("per reference: heavy RMSD / core RMSD / MSD share core,ring,OMe")
    for r in rows:
        lines.append(f"{r['source']:16s} {r['name'][:32]:32s} " + " | ".join(
            f"{s}: {v['rmsd']:.2f} / {v['core_rmsd']:.2f} / "
            f"{v['share']['core']:.2f},{v['share']['ring']:.2f},{v['share']['OMe']:.2f}"
            for s, v in r["to"].items()))  # fmt: skip
    text = "\n".join(lines)
    (out / "decompose.log").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
