"""T3 of the 2026-12-06 tip tests (user "给你对话留的 一大堆tips和开脑洞都可以试试"): does the
saddle order of the AFIR candidates change between GPUs because of the central-difference
Hessian? (DONE_LOG 2026-11-28: b05 sA order-1 count 4 on PBS vs 3 on 181, event1 first hit
40 632 vs 75 665.)

Candidates: every converged_candidate of an AFIR run in afir_validate's iteration order
(wave_* then dwave_*), zipped with the ts_rows of two existing validations (their central-
difference orders). Here the same criterion as prrs.runner.confirm_minimum (mass-weighted,
rigid-body basis projected out, eigenvalue < -minimum_check_eigenvalue_tol is negative) on
the analytic Hessian of fast_macepolar (jax.hessian; --dtype float32 or float64). Run it on
two GPUs with float32 to see whether the analytic order depends on the card.

    python hess_order_compare.py --run RUN --validate KEY=JSON ... --key b05_sA --system b05
        --dtype float32 --out OUT_JSON
"""

import argparse
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402  (sets sys.path; does not initialise CUDA)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from prrs.runner import _trivial_modes  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--validate", nargs="+", required=True, help="LABEL=validate.json")
    ap.add_argument("--key", required=True)
    ap.add_argument("--system", required=True)
    ap.add_argument("--dtype", default="float32")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t0 = time.monotonic()
    ev = R.make_evaluator(None, "jax")
    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    tol = config.minimum_check_eigenvalue_tol
    run = Path(args.run)
    cands = []
    files = sorted(set(run.glob("wave_*.json"))) + sorted(set(run.glob("dwave_*.json")))
    for f in files:
        for p in json.loads(f.read_text())["paths"]:
            for t in p.get("ts", []):
                if t.get("status") == "converged_candidate":
                    cands.append({"label": p["label"], "positions": t["positions"]})
    vals = {}
    for spec in args.validate:
        lab, path = spec.split("=")
        rows = json.loads(Path(path).read_text())[args.key]["ts_rows"]
        if len(rows) != len(cands):
            raise SystemExit(f"{lab}: {len(rows)} rows vs {len(cands)} candidates")
        if any(r["label"] != c["label"] for r, c in zip(rows, cands)):
            raise SystemExit(f"{lab}: row labels do not follow the candidate order")
        vals[lab] = rows
    masses = atoms.get_masses()
    root = np.sqrt(np.repeat(masses, 3))
    out_rows = []
    for k, c in enumerate(cands):
        a = atoms.copy()
        a.positions = np.asarray(c["positions"], float)
        h = ev.hessian(a, dtype=args.dtype)
        mw = h / np.outer(root, root)
        basis = _trivial_modes(a.positions, masses)
        p = np.eye(mw.shape[0]) - basis.T @ basis
        w = np.linalg.eigvalsh(p @ mw @ p)
        internal = np.sort(w[np.argsort(np.abs(w))[len(basis) :]])
        row = {"k": k, "label": c["label"], "order_analytic": int((internal < -tol).sum()),
               "lowest_mw": [float(q) for q in internal[:3]]}  # fmt: skip
        for lab, rows in vals.items():
            row[f"order_{lab}"] = rows[k]["order"]
            row[f"match_{lab}"] = rows[k].get("match")
        out_rows.append(row)
        print(json.dumps(row), flush=True)
    labs = list(vals)
    summary = {
        "host": socket.gethostname(), "dtype": args.dtype, "candidates": len(cands),
        "order1_analytic": sum(r["order_analytic"] == 1 for r in out_rows),
        **{f"order1_{lab}": sum(r[f"order_{lab}"] == 1 for r in out_rows) for lab in labs},
        "disagree_rows": [r for r in out_rows
                          if len({r["order_analytic"], *[r[f"order_{lab}"] for lab in labs]}) > 1],
        "wall_s": round(time.monotonic() - t0, 1),
    }  # fmt: skip
    Path(args.out).write_text(
        json.dumps({"summary": summary, "rows": out_rows}, indent=1) + "\n"
    )
    print(json.dumps({k: v for k, v in summary.items() if k != "disagree_rows"}), flush=True)
    for r in summary["disagree_rows"]:
        print("DISAGREE", json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
