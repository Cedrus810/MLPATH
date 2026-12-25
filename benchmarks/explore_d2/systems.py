"""Per-system constants for run_d2.py (docs/PLAN_HF5_CROSS_SYSTEM_2026-11-08.md §3).

b04 / b05 values are imported from their own runners (run_b04_d2.py, run_b05_d2.py) so
there is one source for each measured number; those runners are not changed. A value that
has not been measured for a system is None, and run_d2.py refuses the option that needs it.
"""

from dataclasses import dataclass
from pathlib import Path

from run_b04_d2 import HF_B04
from run_b05_d2 import FRAGMENT_STATES as FRAGMENT_STATES_B05
from run_b05_d2 import HF_B05, HS_BRACKET_B05

from explore.d2 import GeometryNoiseMeasure, HFSettings, HSBracket

ROOT = Path(__file__).resolve().parents[2]

# D2-HF-v1.5 (docs/PLAN_HF_D2_V15_2026-11-13.md; user 2026-11-13 chose M2 and N1 of
# docs/HF_GENERAL_RULES_OPTIONS_2026-11-12.md): one set for every system on fp32 POLAR-1.
# sigma and the sign bound B are the largest measured on b04 / b05 / N1 (0.0042 b04;
# 0.025 b05, 0.0237 b04); thresholds and caps as before. geometry_noise_A is measured in
# the run (GN_V15); the HFSettings value is only its fallback (0.0104 A, N1, the largest
# measured) and is replaced once the run has measured it. Re-derive all of it for another
# model or precision.
HF_V15 = HFSettings(
    reaction_force_sigma=0.0042,
    geometry_noise_A=0.0104,
    midpoint_transverse_fmax_eV_A=1e-3,
    hs_cap=3000,
    hc_cap=3000,
)
HS_BRACKET_V15 = HSBracket(
    midpoint_coarse_transverse_fmax_eV_A=2e-3, midpoint_sign_bound_eV_A=0.025
)
GN_V15 = GeometryNoiseMeasure(
    ridges=4, repeats=8, sigma_A=0.01, taus=(3e-3, 1e-3), max_steps=400, fallback_A=0.0104
)
# noise_eV = NOISE_QUANTA_V15 x the float32 spacing at the first pose's energy (N1, c = 2)
NOISE_QUANTA_V15 = 2


@dataclass(frozen=True)
class System:
    name: str
    input_path: Path
    charge: int
    multiplicity: int
    # keyed by prrs.chemistry._formula of each fragment (ase Hill order)
    fragment_states: dict
    hf: HFSettings | None
    hs_bracket: HSBracket | None
    note: str


SYSTEMS = {
    "b04": System(
        name="b04",
        input_path=ROOT / "benchmarks/b04_sn2_chloride/input.extxyz",
        charge=-1,
        multiplicity=1,
        fragment_states={
            "CH3Cl": {"charge": 0, "multiplicity": 1},
            "Cl": {"charge": -1, "multiplicity": 1},
        },
        hf=HF_B04,
        # HF-5 a2 (DONE_LOG 2026-11-09): sigma_c p90 0.0069 -> B = 0.003 + 3 x 0.0069 =
        # 0.0237 (user 2026-11-09 「可以」); coarse threshold 2e-3 as b05 (b04 sigma_c not larger).
        hs_bracket=HSBracket(
            midpoint_coarse_transverse_fmax_eV_A=2e-3, midpoint_sign_bound_eV_A=0.0237
        ),
        note="Cl- + CH3Cl; HF values: DONE_LOG 2026-10-25 (run_b04_d2.HF_B04)",
    ),
    "b05": System(
        name="b05",
        input_path=ROOT / "benchmarks/b05_tertiary_halide/input.extxyz",
        charge=-1,
        multiplicity=1,
        fragment_states=FRAGMENT_STATES_B05,
        hf=HF_B05,
        hs_bracket=HS_BRACKET_B05,
        note="tBuCl + OH-; consistency entry only, production b05 runs use run_b05_d2.py",
    ),
    "n1": System(
        name="n1",
        input_path=ROOT / "benchmarks/n1_diels_alder/input.extxyz",
        charge=0,
        multiplicity=1,
        fragment_states={
            "C5H6": {"charge": 0, "multiplicity": 1},
            "C3H4O": {"charge": 0, "multiplicity": 1},
        },
        # HF-5 n1 (DONE_LOG 2026-11-09, rf_jitter_scan.py over 8 L0 orientations, bond-changing
        # ridges only, (point, tau) with repeats > branch_rmsd_A 0.05 A dropped, max taken):
        # sigma 0.0027, geometry noise 0.0104 A (user 2026-11-09「可以」). B not measured (n2).
        hf=HFSettings(
            reaction_force_sigma=0.0027,
            geometry_noise_A=0.0104,
            midpoint_transverse_fmax_eV_A=1e-3,
            hs_cap=3000,
            hc_cap=3000,
        ),
        hs_bracket=None,
        note="cyclopentadiene + acrolein; input built by benchmarks/n1_diels_alder/build.py",
    ),
    # s01: unimolecular code-path smoke only (malonaldehyde enol, intramolecular H transfer;
    # docs/PLAN_FREEZE_AND_HELDOUT_2026-11-26.md §3.0). Not a benchmark, no reference.
    "s01": System(
        name="s01",
        input_path=ROOT / "benchmarks/afir_mc/inputs/s01_malonaldehyde.extxyz",
        charge=0,
        multiplicity=1,
        fragment_states={"C3H4O2": {"charge": 0, "multiplicity": 1}},
        hf=None,
        hs_bracket=None,
        note="malonaldehyde enol (RDKit ETKDG + MMFF), unimolecular smoke of the AFIR runner",
    ),
    # s02 (2026-12-02): as s01 but the planar O-H...O enol of runs/p1_malonaldehyde/input.extxyz,
    # so that the unimolecular smoke reaches the locator (s01 never did: DONE_LOG 11-26).
    # Smoke only, not a benchmark, no reference (b01 is a development identity).
    "s02": System(
        name="s02",
        input_path=ROOT / "benchmarks/afir_mc/inputs/s02_malonaldehyde_hbond.extxyz",
        charge=0,
        multiplicity=1,
        fragment_states={"C3H4O2": {"charge": 0, "multiplicity": 1}},
        hf=None,
        hs_bracket=None,
        note="malonaldehyde H-bonded enol (P1 input), unimolecular locator smoke",
    ),
    # b09 (docs/B09_DISTANCE_2026-11-20.md §5 A; user 2026-11-20 "180跑"): AFIR runner only.
    # The AFIR runner uses the global HF_V15 / HS_BRACKET_V15, so no per-system HF values are
    # measured here (None: run_d2.py refuses options that need them).
    "b09": System(
        name="b09",
        input_path=ROOT
        / "benchmarks/carbene_ambimodal/results/2026-11-20/b09_afir_input/input.extxyz",
        charge=0,
        multiplicity=1,
        fragment_states={
            "C3H6O2": {"charge": 0, "multiplicity": 1},
            "C7H10O": {"charge": 0, "multiplicity": 1},
        },
        hf=None,
        hs_bracket=None,
        note="dimethoxycarbene + 1-cyclohexene-1-carboxaldehyde; unbiased input built by "
        "benchmarks/carbene_ambimodal/build_b09_afir_input.py",
    ),
}

# 2026-12-06 tip tests (user "给你对话留的 一大堆tips和开脑洞都可以试试"): tests only, not
# benchmarks, no reference. Inputs from benchmarks/afir_mc/build_tips_inputs.py: the isolated
# fragments of N1 / b09 (T1, conformer pre-scan) and the lowest pure (2+1) end minimum of the
# W1 b09 runs (T4, expansion from the product; b09 atom order).
for _key, _file, _formula, _note in (
    ("t_n1_cpd", "tips_n1_C5H6.extxyz", "C5H6", "N1 cyclopentadiene, isolated"),
    ("t_n1_acr", "tips_n1_C3H4O.extxyz", "C3H4O", "N1 acrolein, isolated"),
    ("t_b09_ald", "tips_b09_C7H10O.extxyz", "C7H10O", "b09 cyclohexene carbaldehyde, isolated"),
    ("t_b09_carb", "tips_b09_C3H6O2.extxyz", "C3H6O2", "b09 dimethoxycarbene, isolated"),
    ("t_b09_p21", "tips_b09_p21.extxyz", "C10H16O3", "b09 (2+1) product minimum (W1 sB)"),
):
    SYSTEMS[_key] = System(
        name=_key,
        input_path=ROOT / "benchmarks/afir_mc/inputs" / _file,
        charge=0,
        multiplicity=1,
        fragment_states={_formula: {"charge": 0, "multiplicity": 1}},
        hf=None,
        hs_bracket=None,
        note=f"tip test 2026-12-06: {_note}",
    )

# 2026-12-06 brainstorm B3 (user "我缺算力先试试开脑洞行不行"): N1 with the s-cis acrolein of
# the isolated-monomer pre-scan (benchmarks/afir_mc/build_brainstorm_inputs.py). Test only.
SYSTEMS["t_n1_scis"] = System(
    name="t_n1_scis",
    input_path=ROOT / "benchmarks/afir_mc/inputs/brainstorm_n1_scis.extxyz",
    charge=0,
    multiplicity=1,
    fragment_states=SYSTEMS["n1"].fragment_states,
    hf=None,
    hs_bracket=None,
    note="brainstorm 2026-12-06: N1 with s-cis acrolein from the monomer pre-scan",
)

# 2026-12-22 held-out slots H2 / H3 (PLAN_FREEZE_AND_HELDOUT §3.1, selection rule v2; user
# "要大卡 的 赶快跑"): reactant geometry only (benchmarks/heldout_rgd1/build_heldout_inputs.py);
# products and TS records stay in benchmarks/heldout_rgd1/scoring/. Run with AFIR-W2a only.
for _key, _formula in (("h21", "C2O4"), ("h22", "C2O4"), ("h23", "C2H2O4"),
                       ("h31", "C2H2O4"), ("h32", "CH2O5"), ("h33", "C4H2O2")):  # fmt: skip
    SYSTEMS[_key] = System(
        name=_key,
        input_path=ROOT / "benchmarks/heldout_rgd1/inputs" / f"{_key}.extxyz",
        charge=0,
        multiplicity=1,
        fragment_states={_formula: {"charge": 0, "multiplicity": 1}},
        hf=None,
        hs_bracket=None,
        note="RGD1 held-out, registered 2026-12-02 (shortlist_v2_heavy6-10.json)",
    )
