"""Post-hoc order and two sides of every distinct saddle in a b09_ts_summary.py output
(2026-11-27; same checks as b09_saddle_check.py, which handles one refine row).
Validation only (design §4.4: Hessian after the search, reference only, never fed back).
Real model, float32 POLAR-1.

For each cluster (its first member): find the ts record in RUN_DIR/<wave file> by path label
and energy, mass-weighted Hessian spectrum (internal modes), displace +/- STEP_A along the
lowest mode, E/F minimize both sides (all clusters in one batch), name sides by the
carbene-C bonds (b09_saddle_check.name). Resumable: OUT_JSONL keeps one line per finished
cluster Hessian; the side minimization reruns for all clusters at the end.

  python b09_cluster_check.py SUMMARY_JSON RUN_DIR OUT_JSON [--hessian analytic|cd]

2026-12-07 (user: 「解析 Hessian 先切」, 「用同一套判阶重评」): the Hessian is by default the
analytic float32 Hessian of the fast_macepolar JAX port (mass-weighted, rigid-body basis
projected out), and n_negative counts eigenvalues < -SearchConfig().minimum_check_eigenvalue_tol
-- the same criterion as afir_validate.py. --hessian cd = the central-difference
hessian_spectrum and the tolerance-free count used before (reproduces old outputs).
"""

import json
import sys
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from b09_saddle_check import STEP_A, name  # noqa: E402  (imports run_mc_afir_batch first)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from benchmarks.b04_sn2_chloride.calculator import polar1  # noqa: E402
from explore.afir_batch import edges_of, minimize  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from explore.parallel import MACEBatchEvaluator  # noqa: E402
from prrs.config import SearchConfig  # noqa: E402
from prrs.runner import _trivial_modes, _wavenumbers, hessian_spectrum  # noqa: E402


def ts_positions(run, first, energy):
    fn, label = first.split(":", 1)
    for p in json.loads((run / fn).read_text())["paths"]:
        if p["label"] != label:
            continue
        for t in p.get("ts", []):
            if t.get("status") == "converged_candidate" and t.get("energy_eV") == energy:
                return np.asarray(t["positions"])
    raise KeyError(first)


def side_minima(atoms, starts, ev_, config, led, good):
    """Batched side descents; on CUDA OOM one row at a time (a row that still does not fit
    gets no sides)."""
    try:
        return minimize(atoms, starts, ev_, config, led, "check|sides",
                        fmax=config.quench_fmax_eV_A, max_steps=3000)  # fmt: skip
    except torch.OutOfMemoryError:
        # 2026-12-06: a dissociated end point in the batch (torch k-space grid); one row at
        # a time, a row that still does not fit gets no sides
        torch.cuda.empty_cache()
        mins = []
        for q in range(0, len(starts), 2):
            try:
                mins += minimize(atoms, starts[q : q + 2], ev_, config, led, "check|sides",
                                 fmax=config.quench_fmax_eV_A, max_steps=3000)  # fmt: skip
            except torch.OutOfMemoryError:
                torch.cuda.empty_cache()
                good[q // 2]["sides_error"] = "OutOfMemoryError"
                mins += [None, None]
    return mins


def main():
    argv = sys.argv[1:]
    hessian = "analytic"
    if "--hessian" in argv:
        i = argv.index("--hessian")
        hessian = argv[i + 1]
        del argv[i : i + 2]
    if hessian not in ("analytic", "cd"):
        raise SystemExit("--hessian analytic|cd")
    summ, run, out = Path(argv[0]), Path(argv[1]), Path(argv[2])
    jev = None
    if hessian == "analytic":
        from run_mc_afir_batch import make_evaluator  # imported first by b09_saddle_check

        jev = make_evaluator(None, "jax")  # before torch initialises CUDA (DONE_LOG 12-05)
    tol = SearchConfig().minimum_check_eigenvalue_tol if hessian == "analytic" else 0.0
    clusters = json.loads(summ.read_text())["clusters"]
    system = SYSTEMS["b09"]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    calc = polar1("cuda", "float32")
    ref_edges = edges_of(atoms.numbers, atoms.positions, config.bond_scale)
    part = out.with_suffix(".hessian.jsonl")
    done = {}
    if part.exists():
        for line in part.read_text().splitlines():
            r = json.loads(line)
            done[r["first"]] = r
    masses = atoms.get_masses()
    for c in clusters:
        if c["first"] in done:
            continue
        ts = atoms.copy()
        ts.positions = ts_positions(run, c["first"], c["energy_eV"])
        ts.info.update({"charge": 0, "spin": 1})
        ts.calc = calc
        try:
            if jev is not None:
                h = jev.hessian(ts, dtype="float32")
                root = np.sqrt(np.repeat(masses, 3))
                mw = h / np.outer(root, root)
                basis = _trivial_modes(ts.positions, masses)
                proj = np.eye(mw.shape[0]) - basis.T @ basis
                ev, vec = np.linalg.eigh(proj @ mw @ proj)
            else:
                ev, vec = hessian_spectrum(
                    ts, lambda: calc, SearchConfig(), return_vectors=True
                )
        except torch.OutOfMemoryError as exc:
            # 2026-12-06: dissociated Dimer end points (extent ~100 A) send POLAR-1 into a
            # k-space grid that does not fit the GPU; record and go on (no order for it)
            torch.cuda.empty_cache()
            r = {"first": c["first"], "energy_eV": c["energy_eV"], "nearest_ref": c["nearest_ref"],
                 "rmsd_A": c["rmsd_A"], "search_sides": c["sides"], "n_negative": None,
                 "lowest_wavenumbers_cm": [], "positions": ts.positions.tolist(), "mode": None,
                 "error": f"OutOfMemoryError: {str(exc)[:120]}"}  # fmt: skip
            with part.open("a") as fh:
                fh.write(json.dumps(r) + "\n")
            done[c["first"]] = r
            print(json.dumps({"first": c["first"], "error": r["error"]}), flush=True)
            continue
        trivial = len(_trivial_modes(ts.positions, masses))
        keep = np.argsort(np.abs(ev))[trivial:]
        ev_int, vec_int = ev[keep], vec[:, keep]
        o = np.argsort(ev_int)
        ev_int, vec_int = ev_int[o], vec_int[:, o]
        mode = (vec_int[:, 0] / np.sqrt(np.repeat(masses, 3))).reshape(-1, 3)
        mode /= np.abs(np.linalg.norm(mode, axis=1)).max()
        r = {"first": c["first"], "energy_eV": c["energy_eV"], "nearest_ref": c["nearest_ref"],
             "rmsd_A": c["rmsd_A"], "search_sides": c["sides"],
             "n_negative": int((ev_int < -tol).sum()), "hessian": hessian,
             "lowest_wavenumbers_cm": [float(w) for w in _wavenumbers(ev_int[:4])],
             "positions": ts.positions.tolist(), "mode": mode.tolist()}  # fmt: skip
        with part.open("a") as fh:
            fh.write(json.dumps(r) + "\n")
        done[c["first"]] = r
        print(json.dumps({k: r[k] for k in ("first", "n_negative", "lowest_wavenumbers_cm")}),
              flush=True)  # fmt: skip
    rows = [done[c["first"]] for c in clusters]
    good = [r for r in rows if r.get("mode") is not None]
    starts = []
    for r in good:
        x, m = np.asarray(r["positions"]), np.asarray(r["mode"])
        starts += [x + STEP_A * m, x - STEP_A * m]
    led = Ledger(out.with_suffix(".ledger.jsonl"), arm="check", replay=False)
    ev_ = MACEBatchEvaluator(calc)
    mins = side_minima(atoms, starts, ev_, config, led, good) if starts else []
    led.close()
    res = []
    for r in rows:
        i = next((q for q, g in enumerate(good) if g is r), None)
        sides = [] if i is None or mins[2 * i] is None else [
            {"converged": m.converged, "energy_eV": m.energy_eV,
             "rel_to_ts_eV": None if m.energy_eV is None else m.energy_eV - r["energy_eV"],
             "name": name(m.edges, ref_edges)} for m in mins[2 * i:2 * i + 2]]  # fmt: skip
        res.append(
            {k: v for k, v in r.items() if k not in ("positions", "mode")} | {"sides": sides}
        )
        print(json.dumps({"first": r["first"], "n_negative": r["n_negative"],
                          "sides": [s["name"] for s in sides]}), flush=True)  # fmt: skip
    out.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
