"""Does POLAR-1 have an open carbene-C--Cb intermediate next to TS-2OMe? (2026-11-29; user
"可以核实"). Validation only, post hoc (design §4.4), real model float32 POLAR-1.

1. TS-2OMe as optimized on POLAR-1 (geomeTRIC TS search, carbene_ambimodal opt/TS-2OMe,
   TS-2OMe atom order): Hessian spectrum; displace +/- STEP along the lowest mode for
   STEP in (0.05, 0.15) A; E/F minimize; name each end by the carbene-C bonds
   (b09_saddle_check.name); Hessian at each end (minimum = 0 negative internal modes).
2. The sB saddle rwave_0007 r38 ((4+1) <-> Cb in b09_sB_check180): same descent, Hessian
   at the ends; symmetric heavy-atom RMSD between its Cb end and any Cb end from step 1.

  python b09_ref_descent.py SB_CHECK_HESSIAN_JSONL OUT_JSON
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from b09_saddle_check import name  # noqa: E402  (imports run_mc_afir_batch first)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from ase.io import read  # noqa: E402

from benchmarks.b04_sn2_chloride.calculator import polar1  # noqa: E402
from explore.afir_batch import edges_of, minimize  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from explore.parallel import MACEBatchEvaluator  # noqa: E402
from prrs.chemistry import automorphisms  # noqa: E402
from prrs.config import SearchConfig  # noqa: E402
from prrs.runner import _trivial_modes, _wavenumbers, hessian_spectrum  # noqa: E402
from prrs.state import centred_kabsch_rmsd  # noqa: E402

REF = ROOT / "benchmarks/carbene_ambimodal/results/2026-10-08/opt/TS-2OMe/geometry.extxyz"
STEPS = (0.05, 0.15)
SB_LABEL = "rwave_0007.json:r38|2-15"


def main():
    sb_part, out = Path(sys.argv[1]), Path(sys.argv[2])
    system = SYSTEMS["b09"]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    calc = polar1("cuda", "float32")
    masses = atoms.get_masses()
    ref_edges = edges_of(atoms.numbers, atoms.positions, config.bond_scale)
    ev_ = MACEBatchEvaluator(calc)
    led = Ledger(out.with_suffix(".ledger.jsonl"), arm="check", replay=False)

    def spectrum(x):
        a = atoms.copy()
        a.positions = np.asarray(x)
        a.info.update({"charge": 0, "spin": 1})
        a.calc = calc
        e = float(a.get_potential_energy())
        ev, vec = hessian_spectrum(a, lambda: calc, SearchConfig(), return_vectors=True)
        keep = np.argsort(np.abs(ev))[len(_trivial_modes(a.positions, masses)):]
        ev, vec = ev[keep], vec[:, keep]
        o = np.argsort(ev)
        ev, vec = ev[o], vec[:, o]
        mode = (vec[:, 0] / np.sqrt(np.repeat(masses, 3))).reshape(-1, 3)
        mode /= np.abs(np.linalg.norm(mode, axis=1)).max()
        return e, int((ev < 0).sum()), [float(w) for w in _wavenumbers(ev[:3])], mode

    def descend(tag, x0, mode, steps):
        starts = [x0 + s * sign * mode for s in steps for sign in (1.0, -1.0)]
        mins = minimize(atoms, starts, ev_, config, led, f"check|{tag}",
                        fmax=config.quench_fmax_eV_A, max_steps=5000)  # fmt: skip
        ends = []
        for i, m in enumerate(mins):
            e, neg, w, _ = spectrum(m.positions) if m.converged else (None, None, None, None)
            ends.append({"step_A": steps[i // 2], "sign": "+" if i % 2 == 0 else "-",
                         "converged": m.converged, "energy_eV": m.energy_eV,
                         "name": name(m.edges, ref_edges), "n_negative": neg,
                         "lowest_wavenumbers_cm": w, "positions": m.positions.tolist()})  # fmt: skip
            print(json.dumps({k: v for k, v in ends[-1].items() if k != "positions"} | {"tag": tag}),
                  flush=True)  # fmt: skip
        return ends

    ref = read(REF)
    assert list(ref.numbers) == list(atoms.numbers)
    e_ts, neg_ts, w_ts, mode_ts = spectrum(ref.positions)
    print(json.dumps({"TS-2OMe": e_ts, "n_negative": neg_ts, "w": w_ts}), flush=True)
    ref_ends = descend("TS-2OMe", ref.positions, mode_ts, STEPS)

    row = next(json.loads(ln) for ln in sb_part.read_text().splitlines()
               if json.loads(ln)["first"] == SB_LABEL)  # fmt: skip
    x_sb = np.asarray(row["positions"])
    e_sb, neg_sb, w_sb, mode_sb = spectrum(x_sb)
    print(json.dumps({SB_LABEL: e_sb, "n_negative": neg_sb, "w": w_sb}), flush=True)
    sb_ends = descend("sB_r38", x_sb, mode_sb, STEPS[:1])
    led.close()

    heavy = np.array([i for i, z in enumerate(atoms.numbers) if z > 1])

    def perms(x):
        a = atoms.copy()
        a.positions = np.asarray(x)
        g, _ = automorphisms(a, 1.2)
        return {tuple(np.asarray(p)[heavy]) for p in g} | {tuple(heavy)}

    def rmsd(xa, xb):
        a = np.asarray(xa)[heavy]
        a = a - a.mean(axis=0)
        best = np.inf
        for pm in perms(xa) | perms(xb):
            for sgn in (1.0, -1.0):
                y = sgn * np.asarray(xb)[list(pm)]
                best = min(best, centred_kabsch_rmsd(a, y - y.mean(axis=0)))
        return float(best)

    cmp = [{"ref_end": f"{r['step_A']}{r['sign']}", "sb_end": f"{s['step_A']}{s['sign']}",
            "rmsd_A": rmsd(r["positions"], s["positions"])}
           for r in ref_ends if r["name"].startswith("Cb") and r["converged"]
           for s in sb_ends if s["name"].startswith("Cb") and s["converged"]]  # fmt: skip
    print(json.dumps({"cb_end_rmsd": cmp}), flush=True)
    res = {"TS-2OMe": {"energy_eV": e_ts, "n_negative": neg_ts, "w": w_ts, "ends": ref_ends},
           SB_LABEL: {"energy_eV": e_sb, "n_negative": neg_sb, "w": w_sb, "ends": sb_ends},
           "cb_end_rmsd": cmp}  # fmt: skip
    out.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
