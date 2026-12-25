"""Score hf6_e2e_db.py Dimer runs with afir_validate.py's criteria (2026-12-24): analytic fp32 Hessian
order, symmetric RMSD <= basin_rmsd_A and |dE| <= basin_energy_eV to the references, mirror image
also tried; cost of a hit = cumulative forwards at the end of its attempt. Also counts converged
points more than 3 eV above the lowest L0 pose (the AFIR locator's ceiling).

    python dimer_e2e_score.py OUT_JSON DB_DIR:SYSTEM:SEEDTAG [...]
"""

import collections
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "benchmarks" / "afir_mc"), str(ROOT / "benchmarks" / "explore_d2")]

from run_mc_afir_batch import make_evaluator  # noqa: E402

EV = make_evaluator(None, "jax")  # before torch initialises CUDA

import numpy as np  # noqa: E402
from afir_validate import analytic_order  # noqa: E402
from ase import Atoms  # noqa: E402
from ase.io import read  # noqa: E402
from hf_event_validate import match_group, validation_config  # noqa: E402

import hf6_e2e_summary as e2e  # noqa: E402
from prrs.chemistry import symmetric_rmsd  # noqa: E402
from prrs.config import SearchConfig  # noqa: E402
from prrs.search import _stamped_with_charge  # noqa: E402

CEILING_EV = 3.0


def main():
    out, report, t0 = Path(sys.argv[1]), {}, time.monotonic()
    for spec in sys.argv[2:]:
        db_s, name, tag = spec.split(":")
        db, s = Path(db_s), e2e.systems(tag)[name]
        d2 = s["d2"]
        cfg = validation_config(
            SearchConfig.from_dict(json.loads((d2 / "manifest.json").read_text())["config"])
        )
        poses = [json.loads(q) for q in (d2 / "poses.jsonl").read_text().splitlines()]

        def at(x, numbers=poses[0]["numbers"], cfg=cfg):
            a = _stamped_with_charge(Atoms(numbers, np.asarray(x, float)), cfg)
            a.info["spin"] = cfg.multiplicity
            return a

        e_pose = min(EV([at(p["positions"])])[0][0] for p in poses)
        if "refs" in s:
            refs = [(p.parent.name if p.name == "geometry.extxyz" else p.stem, read(p).positions)
                    for p in s["refs"]]  # fmt: skip
        else:
            refs = [(f"b05_event{k}", r["positions"])
                    for k, r in enumerate(e2e.hc_connected(s["ref_events"]))]  # fmt: skip
        refs = [(n, at(x)) for n, x in refs]
        refs = [(n, a, EV([a])[0][0], match_group(a, d2, cfg)) for n, a in refs]
        status, rows = collections.Counter(), []
        for f in sorted(set(db.glob("[0-9][0-9][0-9]_[0-9][0-9][0-9].json"))):
            r = json.loads(f.read_text())
            status[r["status"]] += 1
            if r["status"] != "converged":
                continue
            row = {"attempt": f.stem, "cost": r["cumulative_forwards"], "match": None,
                   "mirror": False, "above_pose_eV": round(r["energy_eV"] - e_pose, 3)}  # fmt: skip
            try:
                a = at(r["positions"])
                e = EV([a])[0][0]
                row["order"] = analytic_order(EV, a, cfg.minimum_check_eigenvalue_tol)["saddle_order"]
                for n, ra, re, g in refs:
                    if abs(e - re) > cfg.basin_energy_eV:
                        continue
                    for mirror in (False, True):
                        b = at((-1.0 if mirror else 1.0) * a.positions)
                        d = float(symmetric_rmsd(b, ra, g, cfg.active_atoms))
                        if row["match"] is None and d <= cfg.basin_rmsd_A:
                            row.update(match=n, mirror=mirror, rmsd_A=round(d, 3))
            except Exception as exc:  # noqa: BLE001  (fragmented structures can exhaust memory)
                row["order"] = f"error:{type(exc).__name__}"
            rows.append(row)
        first = {n: {k: min((q["cost"] for q in rows if q["match"] == n and q["order"] == 1
                             and (k == "with_mirror" or not q["mirror"])), default=None)
                     for k in ("direct", "with_mirror")} for n, *_ in refs}  # fmt: skip
        report[f"{name}_{tag}"] = {
            "db": str(db), "done": json.loads((db / "done.json").read_text())
            if (db / "done.json").exists() else None,
            "attempts": dict(status), "converged": len(rows),
            "order": dict(collections.Counter(str(q["order"]) for q in rows)),
            "converged_above_ceiling": sum(q["above_pose_eV"] > CEILING_EV for q in rows),
            "order1_below_ceiling": sum(q["order"] == 1 and q["above_pose_eV"] <= CEILING_EV
                                        for q in rows),
            "first_hit": first, "rows": rows,
        }  # fmt: skip
        print(f"{name}_{tag}", json.dumps({k: v for k, v in report[f"{name}_{tag}"].items()
                                          if k != "rows"}), flush=True)  # fmt: skip
        out.write_text(json.dumps(report, indent=1) + "\n")
    print(f"wall {time.monotonic() - t0:.0f} s")


if __name__ == "__main__":
    main()
