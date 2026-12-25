"""M4 runner: MSM/TPT validation (Layer 1) + dynamic-corrected rate network &
384 K master equation selectivity closure (Layer 2) for b09.

Can run in two modes:
  1. Layer 2 standalone (immediate, 0 GPU): integrates the dynamic-corrected
     master equation on both the verified 183 ORCA M06-2X/def2-TZVP-SMD(toluene)
     free-energy landscape and the POLAR-1 landscape from 1 ns to 24 h at 384 K.
  2. Layer 1 + Layer 2 combined (with ``--dtrajs <compare_dir>/dtrajs_common.npz``):
     also runs reversible MLE MSM, ITS, and CK validation on the M3 trajectory
     database.

Usage:
    python benchmarks/afir_mc/analyze_b09_kinetics.py --out <OUT_DIR> \
        [--dtrajs <DIR>/dtrajs_common.npz] [--temp 384]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "explore/src"))

from explore.kinetics_msm import (  # noqa: E402
    ChannelSpec,
    build_rate_matrix,
    chapman_kolmogorov_test,
    count_matrix,
    estimate_reversible_msm,
    implied_timescales,
    propagate_master_equation,
    tpt_committor_and_flux,
    tst_rate_s_inv,
)


def default_b09_dft_channels() -> tuple[list[str], list[ChannelSpec]]:
    """Verified M06-2X/def2-TZVP-SMD(toluene) @ 384 K free-energy barriers
    (1 M standard state, DONE_LOG 2026-12-15) coupled with 200-pair unbiased
    JAX shooting branching ratios (2026-12-12).

    Barriers (kcal/mol):
      - Entry from R (ald6O + dmc, 1 M):
          hcA_r38:     21.4 kcal/mol -> 100% (2+1)  (192:0)
          cis_r154:    22.2 kcal/mol -> 100% (2+1)  (191:0)
          hcB_r1:      24.7 kcal/mol -> 100% (2+1)  (192:0)
          TS-2OMe:     26.8 kcal/mol -> 55.9% (2+1), 44.1% (4+1) (104:82)
          r41_sA_r55:  27.2 kcal/mol -> 100% (4+1)  (0:190)
      - Rearrangement (2+1) -> (4+1):
          r208_6 (half-chair): 24.03 kcal/mol (vs verified hcA_r38_B half-chair (2+1),
                               G = -616.105139 Eh -> -616.066837 Eh; 0 imag verified)
          TS-2OMe-2 (boat):    29.6 kcal/mol (vs SI boat (2+1)) -> (4+1)
      - Reverse (4+1) -> (2+1):
          r41_sA_r55_F (lowest (4+1), G = -616.126515 Eh, 0 imag) -> r208_6:
          (-616.066837 - (-616.126515)) * 627.5095 = 37.45 kcal/mol
    """
    states = ["R", "(2+1)", "(4+1)"]
    channels = [
        ChannelSpec("hcA_r38", "R", barrier=21.4, product_probs={"(2+1)": 1.0}),
        ChannelSpec("cis_r154", "R", barrier=22.2, product_probs={"(2+1)": 1.0}),
        ChannelSpec("hcB_r1", "R", barrier=24.7, product_probs={"(2+1)": 1.0}),
        ChannelSpec("TS-2OMe_boat", "R", barrier=26.8, product_probs={"(2+1)": 0.559, "(4+1)": 0.441}),
        ChannelSpec("r41_sA_r55", "R", barrier=27.2, product_probs={"(4+1)": 1.0}),
        # Reverse of entry (2+1) -> R: hcA_r38 (-616.0446) vs hcA_r38_B (-616.1051) = 38.0 kcal/mol
        ChannelSpec("hcA_r38_rev", "(2+1)", barrier=38.0, product_probs={"R": 1.0}),
        # Rearrangement (2+1) <-> (4+1)
        ChannelSpec("r208_6_hc_rearr", "(2+1)", barrier=24.03, product_probs={"(4+1)": 1.0}),
        ChannelSpec("TS-2OMe-2_boat_rearr", "(2+1)", barrier=29.6, product_probs={"(4+1)": 1.0}),
        ChannelSpec("r208_6_hc_rev", "(4+1)", barrier=37.45, product_probs={"(2+1)": 1.0}),
    ]
    return states, channels


def default_b09_boat_only_channels() -> tuple[list[str], list[ChannelSpec]]:
    """Literature-only (boat TS-2OMe + boat TS-2OMe-2) baseline for contrast."""
    states = ["R", "(2+1)", "(4+1)"]
    channels = [
        ChannelSpec("TS-2OMe_boat", "R", barrier=26.8, product_probs={"(2+1)": 0.559, "(4+1)": 0.441}),
        ChannelSpec("TS-2OMe-2_boat_rearr", "(2+1)", barrier=29.6, product_probs={"(4+1)": 1.0}),
        ChannelSpec("TS-2OMe-2_boat_rev", "(4+1)", barrier=44.6, product_probs={"(2+1)": 1.0}),
    ]
    return states, channels


def run_master_equation_panel(states, channels, temp_K: float) -> dict:
    K = build_rate_matrix(states, channels, temp_K=temp_K)
    times_s = np.array(
        [1e-6, 1e-3, 1e-1, 1.0, 10.0, 60.0, 600.0, 3600.0, 21600.0, 86400.0],
        dtype=float,
    )
    p0 = np.zeros(len(states), dtype=float)
    p0[0] = 1.0
    pop = propagate_master_equation(K, p0, times_s)
    rates = {
        ch.name: {
            "source": ch.source,
            "barrier_kcal_mol": ch.barrier,
            "k_tst_s_inv": tst_rate_s_inv(ch.barrier, temp_K, unit=ch.unit),
            "product_probs": ch.product_probs,
        }
        for ch in channels
    }
    return {
        "states": states,
        "temp_K": temp_K,
        "K_s_inv": K.tolist(),
        "channel_rates": rates,
        "times_s": times_s.tolist(),
        "populations": {
            s: [round(float(x), 6) for x in pop[:, i]] for i, s in enumerate(states)
        },
    }


def _load_ref_branching(ref_shoot_path: str) -> dict[str, float]:
    """Load independent direct-shooting P((4+1) | (2+1) or (4+1)) per TS name."""
    p = Path(ref_shoot_path)
    if not p.exists():
        return {}
    dat = json.loads(p.read_text())
    alias = {
        "hcA_sB_r38": "hcA_r38",
        "hcB_sB_r1": "hcB_r1",
        "cis_sB_r154": "cis_r154",
    }
    out = {}
    for k, v in dat.get("per_start", {}).items():
        rp = v.get("reactive_pairs", {})
        # shoot.json pair keys are truncated at "+", e.g. "(4 | reactant" for "(4+1) | reactant"
        def _sides(pk: str) -> list[str]:
            return [s.strip() for s in pk.split("|")]

        n21 = sum(c for pk, c in rp.items() if any(s.startswith("(2") for s in _sides(pk)))
        n41 = sum(c for pk, c in rp.items() if any(s.startswith("(4") for s in _sides(pk)))
        if n21 + n41 > 0:
            frac41 = float(n41 / (n21 + n41))
            out[k] = frac41
            if k in alias:
                out[alias[k]] = frac41
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--temp", type=float, default=384.0)
    ap.add_argument("--dtrajs", default="", help="Optional path to dtrajs_common.npz from M3")
    ap.add_argument(
        "--ref-shoot",
        default="benchmarks/afir_mc/results/2026-12-12/b09_shoot_200/shoot.json",
        help="Independent direct-shooting reference JSON for Metric 3 committor validation",
    )
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    states_full, ch_full = default_b09_dft_channels()
    states_boat, ch_boat = default_b09_boat_only_channels()

    report: dict = {
        "temp_K": args.temp,
        "layer2_full_mlpath_dft": run_master_equation_panel(states_full, ch_full, args.temp),
        "layer2_literature_boat_only": run_master_equation_panel(states_boat, ch_boat, args.temp),
    }

    if args.dtrajs and Path(args.dtrajs).exists():
        dat = np.load(args.dtrajs, allow_pickle=True)
        n_states = int(dat["n_states"])
        dt_snap = float(dat["dt_snap_fs"])
        state_basins = (
            [str(x) for x in dat["state_basin_labels"]]
            if "state_basin_labels" in dat.files
            else None
        )
        ts_microstates = (
            json.loads(str(dat["ts_microstates_json"]))
            if "ts_microstates_json" in dat.files
            else {}
        )
        basin_tags = (
            json.loads(str(dat["basin_tags_json"]))
            if "basin_tags_json" in dat.files
            else {}
        )
        ref_branching = _load_ref_branching(args.ref_shoot)

        # Build macrostate map: 0=R, 1=(2+1), 2=(4+1), 3=Cb/transition/other
        macro_names = ["R", "(2+1)", "(4+1)", "transition_Cb"]
        state_to_macro = None
        if state_basins is not None:
            m_idx = {"R": 0, "(2+1)": 1, "(4+1)": 2}
            state_to_macro = np.array(
                [m_idx.get(basin_tags.get(b, b), 3) for b in state_basins], dtype=int
            )

        msm_section = {}
        for key in ("dtrajs_c", "dtrajs_t"):
            dtrajs = [np.asarray(x, dtype=int) for x in dat[key]]
            C1 = count_matrix(dtrajs, lag_steps=1, n_states=n_states)
            try:
                msm = estimate_reversible_msm(C1)
                its = implied_timescales(dtrajs, [1, 2, 4, 6], n_states, dt_fs=dt_snap, n_its=4)
                sec: dict = {
                    "n_trajs": len(dtrajs),
                    "active_states": len(msm.active_states),
                    "detailed_balance_err": msm.detailed_balance_err,
                    "converged": msm.converged,
                    "n_iter": msm.n_iter,
                    "lags_fs": its["lags_fs"],
                    "timescales_fs": np.where(
                        np.isnan(its["timescales_fs"]), None, np.round(its["timescales_fs"], 3)
                    ).tolist(),
                }
                # Gate 2: Chapman-Kolmogorov test on macrostates
                if state_to_macro is not None:
                    ck = chapman_kolmogorov_test(
                        dtrajs,
                        lag_steps=1,
                        n_states=n_states,
                        state_to_macro=state_to_macro,
                        n_macro=len(macro_names),
                        multiples=(1, 2, 3, 4),
                        n_bootstrap=40,
                        seed=20261218,
                    )
                    ck_errs = {}
                    for mult in ck["multiples"]:
                        diff = np.abs(ck["predicted"][mult] - ck["observed"][mult])
                        finite = diff[np.isfinite(diff)]
                        ck_errs[str(mult)] = (
                            round(float(np.max(finite)), 4) if len(finite) else None
                        )
                    sec["ck_macro_names"] = macro_names
                    sec["ck_max_abs_err_by_mult"] = ck_errs

                    # Gate 3 + Metric 3: TPT forward committor A=(2+1) -> B=(4+1)
                    act = msm.active_states
                    act_map = {int(s): i for i, s in enumerate(act)}
                    src_A = [i for i, s in enumerate(act) if state_to_macro[int(s)] == 1]
                    snk_B = [i for i, s in enumerate(act) if state_to_macro[int(s)] == 2]
                    if src_A and snk_B:
                        tpt = tpt_committor_and_flux(
                            msm.T_rev, msm.pi, src_A, snk_B, tau_fs=dt_snap
                        )
                        q_plus = tpt["q_plus"]
                        ts_q = {}
                        sq_errs = []
                        abs_errs = []
                        for ts_name, s_full in sorted(ts_microstates.items()):
                            if int(s_full) in act_map:
                                q_val = float(q_plus[act_map[int(s_full)]])
                                entry = {"microstate": int(s_full), "q_plus_P4": round(q_val, 4)}
                                if ts_name in ref_branching:
                                    ref_v = ref_branching[ts_name]
                                    entry["ref_direct_P4"] = round(ref_v, 4)
                                    entry["abs_err"] = round(abs(q_val - ref_v), 4)
                                    sq_errs.append((q_val - ref_v) ** 2)
                                    abs_errs.append(abs(q_val - ref_v))
                                ts_q[ts_name] = entry
                            else:
                                ts_q[ts_name] = {"microstate": int(s_full), "in_scc": False}
                        sec["tpt"] = {
                            "n_source_21": len(src_A),
                            "n_sink_41": len(snk_B),
                            "total_flux": float(tpt["total_flux"]),
                            "rate_fs_inv": float(tpt["rate_fs_inv"]),
                            "ts_committor": ts_q,
                            "metric3_mse_vs_ref": round(float(np.mean(sq_errs)), 5)
                            if sq_errs
                            else None,
                            "metric3_mae_vs_ref": round(float(np.mean(abs_errs)), 4)
                            if abs_errs
                            else None,
                        }
                msm_section[key] = sec
            except ValueError as exc:
                msm_section[key] = {"error": str(exc)}
        report["layer1_msm"] = msm_section

    (out / "kinetics_report.json").write_text(json.dumps(report, indent=1) + "\n")
    print("=== b09 384 K Master Equation (Full MLPATH+DFT vs Boat-Only) ===", flush=True)
    for tag in ("layer2_full_mlpath_dft", "layer2_literature_boat_only"):
        sec = report[tag]
        print(f"\n[{tag}]")
        for idx, t_s in enumerate(sec["times_s"]):
            row = "  ".join(f"{s}={sec['populations'][s][idx]:.4f}" for s in sec["states"])
            print(f"  t={t_s:8.1e} s : {row}")


if __name__ == "__main__":
    main()
