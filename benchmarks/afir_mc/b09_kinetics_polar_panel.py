"""b09 384 K master equation: DFT free-energy panel vs POLAR-1-electronic panel.

Both panels use the same channels, branching weights and DFT geometries as
``analyze_b09_kinetics.default_b09_dft_channels`` but are rebuilt here from the
ORCA outputs, with every (2+1) barrier taken against the same (2+1) minimum
(hcA_r38_B) and every (4+1) barrier against the same (4+1) minimum (r41_sA_r55_F):

  dft   : dG = G_DFT(TS) - G_DFT(ref)                     (M06-2X/def2-TZVP SMD(toluene), 384 K)
  polar : dG = dG_dft - dE_DFT + dE_POLAR1                 (POLAR-1 gas-phase single points at the
                                                          DFT geometries replace the DFT SMD
                                                          electronic energy; DFT thermal and
                                                          solvation-free-energy terms kept)

Entry barriers are from isolated ald6O + dmc with the 1 atm -> 1 M correction (Delta n = -1).
Does not modify analyze_b09_kinetics.py or its outputs.

Usage:
    python benchmarks/afir_mc/b09_kinetics_polar_panel.py --out <DIR>
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "src"), str(ROOT / "explore" / "src")]
sys.path.insert(0, str(ROOT / "benchmarks" / "explore_d2"))

from ase.io import read  # noqa: E402

from explore.kinetics_msm import (  # noqa: E402
    ChannelSpec,
    build_rate_matrix,
    propagate_master_equation,
    tst_rate_s_inv,
)

EH_KCAL = 627.5095
QM = ROOT / "benchmarks/carbene_ambimodal/results"
DFT = {
    "ald6O": QM / "2026-12-15/b09_qm_line1/ald6O",
    "dmc": QM / "2026-12-15/b09_qm_line1/dmc",
    "hcA_r38": QM / "2026-12-12/b09_qm_optts/hcA_r38",
    "cis_r154": QM / "2026-12-12/b09_qm_optts/cis_r154",
    "hcB_r1": QM / "2026-12-12/b09_qm_optts/hcB_r1",
    "TS-2OMe": QM / "2026-12-12/b09_qm_optts/ts2ome_dft",
    "r41_sA_r55": QM / "2026-12-12/b09_qm_optts/r41_sA_r55",
    "r208_6": QM / "2026-12-15/b09_qm_line1/r208_6",
    "TS-2OMe-2": QM / "2026-12-15/b09_qm_line1/ts2ome2_dft",
    "P21": QM / "2026-12-16/b09_qm_irc_ends/hcA_r38_B",
    "P41": QM / "2026-12-16/b09_qm_irc_ends/r41_sA_r55_F",
}
# (name, source, TS key, reference key(s), product_probs) -- weights as analyze_b09_kinetics
CHANNELS = [
    ("hcA_r38", "R", "hcA_r38", ("ald6O", "dmc"), {"(2+1)": 1.0}),
    ("cis_r154", "R", "cis_r154", ("ald6O", "dmc"), {"(2+1)": 1.0}),
    ("hcB_r1", "R", "hcB_r1", ("ald6O", "dmc"), {"(2+1)": 1.0}),
    ("TS-2OMe", "R", "TS-2OMe", ("ald6O", "dmc"), {"(2+1)": 0.559, "(4+1)": 0.441}),
    ("r41_sA_r55", "R", "r41_sA_r55", ("ald6O", "dmc"), {"(4+1)": 1.0}),
    ("hcA_r38_rev", "(2+1)", "hcA_r38", ("P21",), {"R": 1.0}),
    ("r208_6_rearr", "(2+1)", "r208_6", ("P21",), {"(4+1)": 1.0}),
    ("TS-2OMe-2_rearr", "(2+1)", "TS-2OMe-2", ("P21",), {"(4+1)": 1.0}),
    ("r208_6_rev", "(4+1)", "r208_6", ("P41",), {"(2+1)": 1.0}),
    ("TS-2OMe-2_rev", "(4+1)", "TS-2OMe-2", ("P41",), {"(2+1)": 1.0}),
]
STATES = ["R", "(2+1)", "(4+1)"]
TIMES_S = np.array([1e-6, 1e-3, 1e-1, 1.0, 10.0, 60.0, 600.0, 3600.0, 21600.0, 86400.0])


def orca_e_g(stem: Path) -> tuple[float, float]:
    e = g = None
    for line in stem.with_suffix(".out").read_text(errors="replace").splitlines():
        if line.startswith("FINAL SINGLE POINT ENERGY"):
            e = float(line.split()[-1])
        elif line.startswith("Final Gibbs free energy"):
            g = float(line.split()[-2])
    if e is None or g is None:
        raise RuntimeError(f"no E/G in {stem}.out")
    return e, g


def standard_state_kcal(temp_K: float) -> float:
    """RT ln(V_1atm / V_1M) per species, kcal/mol."""
    r_kcal = 1.987204e-3
    v_ratio = 0.0820573661 * temp_K  # L/mol at 1 atm
    return r_kcal * temp_K * math.log(v_ratio)


def panel(barriers: dict[str, float], temp_K: float) -> dict:
    chans = [
        ChannelSpec(name, src, barrier=barriers[name], product_probs=pp)
        for name, src, _, _, pp in CHANNELS
    ]
    K = build_rate_matrix(STATES, chans, temp_K=temp_K)
    p0 = np.array([1.0, 0.0, 0.0])
    pop = propagate_master_equation(K, p0, TIMES_S)
    return {
        "barriers_kcal_mol": {k: round(v, 2) for k, v in barriers.items()},
        "k_tst_s_inv": {k: tst_rate_s_inv(v, temp_K) for k, v in barriers.items()},
        "times_s": TIMES_S.tolist(),
        "populations": {s: [round(float(x), 6) for x in pop[:, i]] for i, s in enumerate(STATES)},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--temp", type=float, default=384.0)
    ap.add_argument("--device", default="cuda")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    from benchmarks.b04_sn2_chloride.calculator import polar1

    calc = polar1(args.device, "float32")
    rows = {}
    for key, stem in DFT.items():
        e_dft, g_dft = orca_e_g(stem)
        atoms = read(stem.with_suffix(".xyz"))
        atoms.info["charge"] = 0
        atoms.info["spin"] = 1
        atoms.calc = calc
        e_pol = float(atoms.get_potential_energy())  # eV
        rows[key] = {
            "E_dft_Eh": e_dft,
            "G_dft_Eh": g_dft,
            "E_polar1_eV": e_pol,
            "n_atoms": len(atoms),
            "formula": atoms.get_chemical_formula(),
        }
        print(f"{key:12s} {atoms.get_chemical_formula():10s} E_dft {e_dft:.6f}  G {g_dft:.6f}  "
              f"E_POLAR1 {e_pol:.4f} eV", flush=True)

    ss = standard_state_kcal(args.temp)
    ev_kcal = 23.060548
    dft_b, pol_b, de = {}, {}, {}
    for name, _src, ts, refs, _pp in CHANNELS:
        g_ref = sum(rows[r]["G_dft_Eh"] for r in refs)
        e_ref = sum(rows[r]["E_dft_Eh"] for r in refs)
        p_ref = sum(rows[r]["E_polar1_eV"] for r in refs)
        corr = -ss if len(refs) == 2 else 0.0
        dg = (rows[ts]["G_dft_Eh"] - g_ref) * EH_KCAL + corr
        de_dft = (rows[ts]["E_dft_Eh"] - e_ref) * EH_KCAL
        de_pol = (rows[ts]["E_polar1_eV"] - p_ref) * ev_kcal
        dft_b[name] = dg
        pol_b[name] = dg - de_dft + de_pol
        de[name] = {"dE_dft": round(de_dft, 2), "dE_polar1": round(de_pol, 2),
                    "dE_polar1_minus_dft": round(de_pol - de_dft, 2)}

    report = {
        "temp_K": args.temp,
        "standard_state_kcal_per_species": round(ss, 3),
        "structures": rows,
        "electronic_barriers_kcal_mol": de,
        "panel_dft": panel(dft_b, args.temp),
        "panel_polar1_electronic": panel(pol_b, args.temp),
        "note": "polar panel = DFT dG with DFT SMD electronic energy replaced by POLAR-1 gas-phase "
        "single points at DFT geometries; (2+1) ref hcA_r38_B, (4+1) ref r41_sA_r55_F",
    }
    (out / "kinetics_polar_panel.json").write_text(json.dumps(report, indent=1) + "\n")
    print(f"\nstandard state 1 atm -> 1 M: {ss:.3f} kcal/mol per species")
    print(f"{'channel':18s} {'dG_dft':>8s} {'dG_polar':>9s} {'dE_dft':>8s} {'dE_pol':>8s}")
    for name, *_ in CHANNELS:
        print(f"{name:18s} {dft_b[name]:8.2f} {pol_b[name]:9.2f} "
              f"{de[name]['dE_dft']:8.2f} {de[name]['dE_polar1']:8.2f}")
    for tag in ("panel_dft", "panel_polar1_electronic"):
        print(f"\n[{tag}]")
        sec = report[tag]
        for i, t in enumerate(sec["times_s"]):
            print(f"  t={t:8.1e} s : " + "  ".join(
                f"{s}={sec['populations'][s][i]:.4f}" for s in STATES))


if __name__ == "__main__":
    main()
