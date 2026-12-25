"""TS locator comparison on identical inputs (2026-12-06, user "<gpu-host> 跑起来"; TS_LOCATOR_DESIGN
§5 E7 direction): bond-window String + fixed-direction climb (default) vs the HF bracket /
kernel (control arm) vs CI-NEB vs Dimer, all E/F only, on the same AFIR paths.

Inputs: every path of an AFIR-W1 run (wave_ / rwave_ / dwave_*.json) with a bond change and
both end minima converged. Items are rebuilt exactly as run_mc_afir_batch.sc_items builds them
(node positions from the record's from_node starts; perturbed_structure /
perturbed_structure_pairs with the runner's seeds; --sc-coord pair / PairSumDistance) and
replayed with every frame kept (run_paths, manifest PathSettings). Paths whose replay ends in
a different bond graph from the recorded end minimum are skipped for all arms. End minima =
the recorded ones; their energies are re-evaluated with the arm's evaluator.

Arms (one shared JAX evaluator, float32; per-arm ledger):
  window  explore.afir_window.locate_windows, k 10, ceiling start + 3 eV (as the runner);
  hf      the runner's --locator hf branch: up to MAX_MAXIMA highest maxima -> bracket_frames,
          expand / narrow brackets, bracket_task (HF kernel + link) via run_many;
  neb     ASE NEB, improved tangent, climbing image from the start, k 0.1 eV/A^2, 12 interior
          images from the early low-energy frame to the end (as n1_cineb_check.py), FIRE
          maxstep 0.1, fmax 0.01, <= 2000 steps; the 12 images are evaluated in one batch;
  dimer   ASE MinModeTranslate (DimerControl defaults except dimer_separation 0.01 A, see
          DIMER_SEP) from the highest-energy path frame,
          initial mode = path tangent there (x[i+1] - x[i-1]), fmax 0.01, <= 2000 steps.
neb / dimer converged points get the window arm's side check: E/F minimisation from
x -/+ 0.05 A tau (tau = CI tangent / final dimer mode); "connected" when the two sides have
different bond graphs. Each arm writes OUT/<arm>/wave_0000.json in the runner's format for
afir_validate.py (order by Hessian, reference / mirror match).

    python locator_compare.py --run RUN_DIR --system b04 --out OUT [--arms window hf neb dimer]
        [--limit N]
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402  (sets sys.path; does not initialise CUDA)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import HF_V15, HS_BRACKET_V15, SYSTEMS  # noqa: E402

from ase.calculators.calculator import Calculator, all_changes  # noqa: E402
from ase.calculators.singlepoint import SinglePointCalculator  # noqa: E402
from ase.mep import NEB  # noqa: E402
from ase.optimize import FIRE  # noqa: E402

from explore.afir import PairSumDistance  # noqa: E402
from explore.afir_batch import (  # noqa: E402
    bracket_frames,
    edges_of,
    expand_brackets,
    minimize,
    narrow_brackets,
    run_paths,
)
from explore.afir_fragments import (  # noqa: E402
    perturbed_structure,
    perturbed_structure_pairs,
    sc_fragments,
)
from explore.afir_path import PathSettings  # noqa: E402
from explore.afir_string import resample  # noqa: E402
from explore.afir_window import locate_windows  # noqa: E402
from explore.d2 import _ef_settings  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from explore.parallel import TaskJob, run_many  # noqa: E402
from explore.poses import _jsonable  # noqa: E402
from explore.ts_branch import BranchSettings  # noqa: E402

SIDE_STEP = 0.05
FMAX = 0.01
STEPS = 2000
# ASE's default dimer separation (1e-4 A) is below the float32 force noise: with |dF| ~ 2e-3
# eV/A (fast_macepolar FP32 vs FP64) the finite-difference curvature noise is ~2 dF / dR =
# 40 eV/A^2; at 0.01 A it is ~0.4 eV/A^2 (b04 smoke 2026-12-06: 0/3 converged at 1e-4).
DIMER_SEP = 0.01


def graph(numbers, x, config):
    return {tuple(sorted(map(int, e))) for e in edges_of(numbers, x, config.bond_scale)}


def load(run):
    recs, nodes = [], {}
    files = sorted(set(run.glob("wave_*.json")) | set(run.glob("rwave_*.json")))
    files += sorted(set(run.glob("dwave_*.json")))
    for f in files:
        for r in json.loads(f.read_text())["paths"]:
            node = r["label"].split("|")[0]
            st = (r.get("mins") or {}).get("start") or {}
            if st.get("from_node") and node not in nodes:
                nodes[node] = np.asarray(st["positions"], float)
            m = r.get("mins") or {}
            if (r.get("bond_change") and (m.get("start") or {}).get("status") == "converged"
                    and (m.get("end") or {}).get("status") == "converged"):  # fmt: skip
                recs.append((f.name, r))
    return recs, nodes


class JaxCalc(Calculator):
    """Single-structure ASE calculator on the batch evaluator, counting forwards."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, ev, counter):
        super().__init__()
        self.ev, self.counter = ev, counter

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        e, f = self.ev([self.atoms])[0]
        self.counter[0] += 1
        self.results = {"energy": float(e), "forces": np.asarray(f, float)}


class BatchNEB(NEB):
    """Interior images evaluated in one batch call per force evaluation."""

    def __init__(self, images, ev, counter, **kw):
        super().__init__(images, **kw)
        self.ev, self.counter = ev, counter

    def get_forces(self):
        inner = self.images[1:-1]
        res = self.ev(inner)
        self.counter[0] += len(inner)
        for a, (e, f) in zip(inner, res):
            a.calc = SinglePointCalculator(a, energy=float(e), forces=np.asarray(f, float))
        return super().get_forces()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--system", required=True)
    ap.add_argument("--arms", nargs="+", default=["window", "hf", "neb", "dimer"])
    ap.add_argument("--limit", type=int, default=0, help="smoke: first N paths")
    ap.add_argument("--max-active", type=int, default=16)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    run, out = Path(args.run), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    ev = R.make_evaluator(None, "jax")  # before anything initialises torch CUDA
    manifest = json.loads((run / "manifest.json").read_text())
    margs = manifest["args"]
    seed = margs["seed"]
    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    numbers = atoms.numbers
    settings = PathSettings(**manifest["path_settings"])
    recs, nodes = load(run)
    if args.limit:
        recs = recs[: args.limit]

    # rebuild + replay
    items, skipped = [], []
    for fname, r in recs:
        node, pp = r["label"].split("|")
        x = nodes.get(node)
        if x is None:
            skipped.append({"label": r["label"], "why": "no node positions"})
            continue
        pairs = [tuple(int(v) for v in s.split("-")) for s in pp.split("+")]
        try:
            if len(pairs) == 1:
                ((i, j),) = pairs
                px = perturbed_structure(numbers, x, i, j, sign=+1, seed=seed + i * 97 + j)
                a_grp, b_grp = sc_fragments(numbers, px, i, j)
                coord = R.push_coordinate(numbers, i, j, a_grp, b_grp, px, margs["sc_coord"])
            else:
                (k, l_), (m, q) = pairs
                px = perturbed_structure_pairs(numbers, x, pairs, sign=+1,
                                               seed=seed + 7919 * (k * 97 + l_) + m * 97 + q)  # fmt: skip
                sc_fragments(numbers, px, k, l_)
                sc_fragments(numbers, px, m, q)
                coord = PairSumDistance.build(pairs)
        except ValueError as exc:
            skipped.append({"label": r["label"], "why": f"sc_fragments: {exc}"})
            continue
        items.append({"file": fname, "rec": r, "start": px, "coord": coord,
                      "node_edges": graph(numbers, x, config)})  # fmt: skip
    led = Ledger(out / "replay.ledger.jsonl", arm="replay", replay=False)
    paths = run_paths(atoms, [it["start"] for it in items], [it["coord"] for it in items], ev,
                      config, settings, led, "replay")  # fmt: skip
    led.close()
    sel = []
    for it, p in zip(items, paths):
        r = it["rec"]
        end_rec = np.asarray(r["mins"]["end"]["positions"], float)
        if (
            not p.frames
            or graph(numbers, p.frames[-1]["positions"], config) == it["node_edges"]
        ):
            skipped.append(
                {"label": r["label"], "why": f"replay without bond change ({p.status})"}
            )
            continue
        st = np.asarray(r["mins"]["start"]["positions"], float)
        sel.append({**it, "path": p, "st": st, "en": end_rec,
                    "end_graph_match": graph(numbers, p.frames[-1]["positions"], config)
                    == graph(numbers, end_rec, config)})  # fmt: skip
    ends = (
        ev([_at(atoms, s["st"]) for s in sel] + [_at(atoms, s["en"]) for s in sel])
        if sel
        else []
    )
    for n_, s in enumerate(sel):
        s["e_st"], s["e_en"] = float(ends[n_][0]), float(ends[len(sel) + n_][0])
    print(f"{len(recs)} recorded bond-changing paths, {len(items)} rebuilt, {len(sel)} replayed "
          f"with a bond change ({sum(s['end_graph_match'] for s in sel)} end graph = recorded); "
          f"replay {led.spent} forwards, {time.monotonic() - t0:.0f} s", flush=True)  # fmt: skip
    summary = {"run": str(run), "system": args.system, "recorded": len(recs),
               "replayed": len(sel), "skipped": skipped, "replay_forwards": int(led.spent),
               "arms": {}}  # fmt: skip

    def side_check(points, taus, arm_led, task):
        starts = []
        for x, t in zip(points, taus):
            t = np.asarray(t, float) / np.linalg.norm(t)
            starts += [x - SIDE_STEP * t, x + SIDE_STEP * t]
        res = minimize(atoms, starts, ev, config, arm_led, task, fmax=config.quench_fmax_eV_A,
                       max_steps=2000) if starts else []  # fmt: skip
        links = []
        for q in range(len(points)):
            a, b = res[2 * q], res[2 * q + 1]
            status = ("side_unconverged" if not (a.converged and b.converged)
                      else "connected" if a.edges != b.edges else "same_basin")  # fmt: skip
            links.append({"status": status})
        return links

    for arm in args.arms:
        ta = time.monotonic()
        arm_led = Ledger(out / f"{arm}.ledger.jsonl", arm=arm, replay=False)
        per_path = [[] for _ in sel]
        if arm == "window":
            found = locate_windows(
                atoms,
                [{"frames": np.stack([f["positions"] for f in s["path"].frames]),
                  "frame_energies": [f["energy_eV"] for f in s["path"].frames],
                  "start": {"positions": s["st"], "energy_eV": s["e_st"]},
                  "end": {"positions": s["en"], "energy_eV": s["e_en"]}} for s in sel],
                ev, config, arm_led, "window", k=10, ceiling_rise=R.CEILING_RISE_EV,
            ) if sel else []  # fmt: skip
            for n_, res in enumerate(found):
                for wr in res:
                    ci = wr["ci"]
                    ok = ci["ci_status"] == "converged"
                    t = {"status": "converged_candidate" if ok else f"window:{ci['ci_status']}",
                         "energy_eV": ci["ci_energy_eV"], "forwards": ci["ci_forwards"]}  # fmt: skip
                    if ok:
                        t["positions"] = ci["ci_positions"]
                        sd = wr["sides"]
                        t["link"] = {"status": "side_unconverged" if not all(m.converged for m in sd)
                                     else "connected" if sd[0].edges != sd[1].edges
                                     else "same_basin"}  # fmt: skip
                    per_path[n_].append(t)
        elif arm == "hf":
            ef = _ef_settings(HF_V15, HS_BRACKET_V15)
            branch = BranchSettings(geometry_noise_A=HF_V15.geometry_noise_A)
            sigma = HF_V15.reaction_force_sigma
            cands = []
            for n_, s in enumerate(sel):
                p = s["path"]
                for j, top in enumerate(sorted(p.maxima, key=lambda k: -p.frames[k]["energy_eV"])
                                        [: R.MAX_MAXIMA]):  # fmt: skip
                    back, fwd = bracket_frames(p.frames, top)
                    cands.append((n_, j, top, back, fwd))
            expanded = expand_brackets(
                atoms, [(sel[c[0]]["path"].frames, c[3], c[4], sel[c[0]]["coord"]) for c in cands],
                ev, config, arm_led, "hf|bracket", fmax=ef.transverse_fmax_eV_A,
                max_steps=R.SCAN_MAX_STEPS,
            ) if cands else []  # fmt: skip
            todo = [(c, pair) for c, (_, _, pair) in zip(cands, expanded) if pair is not None]
            for c, (_, _, pair) in zip(cands, expanded):
                if pair is None:
                    per_path[c[0]].append({"status": "no_bracket"})
            if todo:
                new_pairs, _ = narrow_brackets(
                    atoms, [sel[c[0]]["coord"] for c, _ in todo], [pr for _, pr in todo], ev,
                    config, arm_led, "hf|narrow", fmax=ef.transverse_fmax_eV_A,
                    max_steps=R.SCAN_MAX_STEPS,
                )  # fmt: skip
                jobs, meta = [], []
                for (c, _), pair in zip(todo, new_pairs):
                    n_, j, top = c[0], c[1], c[2]
                    s = sel[n_]
                    tl = Ledger(out / f"hf_ts_{n_:04d}_{j}.ledger.jsonl", arm="hf",
                                budget=R.TS_CAP, replay=False)  # fmt: skip
                    go = R.bracket_task(atoms, s["coord"], pair, config, ef, branch, sigma,
                                        seed + 1000 * n_ + j,
                                        s["path"].frames[0]["energy_eV"] + R.CEILING_RISE_EV,
                                        f"hf|{n_}|{j}")  # fmt: skip
                    go.ledger = tl
                    jobs.append(TaskJob(go, tl))
                    meta.append((n_, tl))
                outcomes, _ = run_many(jobs, ev, args.max_active)
                for (n_, tl), o in zip(meta, outcomes):
                    tl.close()
                    t = o.result if o.error is None else {"status": f"error:{o.error}"}
                    t = {k: v for k, v in t.items() if k in ("status", "positions", "energy_eV",
                                                             "link", "kernel_attempts")}  # fmt: skip
                    if isinstance(t.get("link"), dict):
                        t["link"] = {"status": t["link"].get("status")}
                    t["forwards"] = tl.spent
                    per_path[n_].append(t)
        elif arm == "neb":
            pts, taus, where = [], [], []
            for n_, s in enumerate(sel):
                cnt = [0]
                fr = s["path"].frames
                e = np.array([f["energy_eV"] for f in fr])
                low = int(np.argmin(e[: len(fr) // 3 + 1]))
                mids = resample([f["positions"] for f in fr[low:]], 14)[1:-1]
                imgs = (
                    [_at(atoms, s["st"])]
                    + [_at(atoms, x) for x in mids]
                    + [_at(atoms, s["en"])]
                )
                for a, en in ((imgs[0], s["e_st"]), (imgs[-1], s["e_en"])):
                    a.calc = SinglePointCalculator(a, energy=en, forces=np.zeros((len(a), 3)))
                neb = BatchNEB(imgs, ev, cnt, k=0.1, climb=True, method="improvedtangent")
                opt = FIRE(neb, logfile=None, maxstep=0.1)
                try:
                    conv = bool(opt.run(fmax=FMAX, steps=STEPS))
                    err = None
                except Exception as exc:  # noqa: BLE001  (recorded, the comparison goes on)
                    conv, err = False, f"{type(exc).__name__}: {exc}"
                en = [float(a.get_potential_energy()) for a in imgs]
                top = int(np.argmax(en[1:-1])) + 1
                t = {"status": "converged_candidate" if conv else (err or "neb:max_steps"),
                     "energy_eV": en[top], "steps": opt.nsteps, "forwards": cnt[0]}  # fmt: skip
                arm_led.spent_extra = getattr(arm_led, "spent_extra", 0) + cnt[0]
                if conv:
                    t["positions"] = imgs[top].positions.copy()
                    pts.append(t["positions"])
                    taus.append(imgs[top + 1].positions - imgs[top - 1].positions)
                    where.append(t)
                per_path[n_].append(t)
            for t, lk in zip(where, side_check(pts, taus, arm_led, "neb|sides")):
                t["link"] = lk
        elif arm == "dimer":
            from ase.mep.dimer import DimerControl, MinModeAtoms, MinModeTranslate

            pts, taus, where = [], [], []
            for n_, s in enumerate(sel):
                cnt = [0]
                fr = s["path"].frames
                e = np.array([f["energy_eV"] for f in fr])
                i = int(np.clip(np.argmax(e), 1, len(fr) - 2))
                tau = np.asarray(fr[i + 1]["positions"]) - np.asarray(fr[i - 1]["positions"])
                a = _at(atoms, fr[i]["positions"])
                a.calc = JaxCalc(ev, cnt)
                ctl = DimerControl(initial_eigenmode_method="displacement",
                                   displacement_method="vector", dimer_separation=DIMER_SEP, logfile=None)  # fmt: skip
                da = MinModeAtoms(a, ctl)
                da.displace(displacement_vector=1e-3 * tau / np.linalg.norm(tau))
                opt = MinModeTranslate(da, trajectory=None, logfile=None)
                try:
                    conv = bool(opt.run(fmax=FMAX, steps=STEPS))
                    err = None
                except Exception as exc:  # noqa: BLE001  (recorded, the comparison goes on)
                    conv, err = False, f"{type(exc).__name__}: {exc}"
                t = {"status": "converged_candidate" if conv else (err or "dimer:max_steps"),
                     "energy_eV": float(a.get_potential_energy()), "steps": opt.nsteps,
                     "forwards": cnt[0]}  # fmt: skip
                arm_led.spent_extra = getattr(arm_led, "spent_extra", 0) + cnt[0]
                if conv:
                    t["positions"] = a.positions.copy()
                    pts.append(t["positions"])
                    taus.append(np.asarray(da.get_eigenmode(), float).reshape(-1, 3))
                    where.append(t)
                per_path[n_].append(t)
            for t, lk in zip(where, side_check(pts, taus, arm_led, "dimer|sides")):
                t["link"] = lk
        arm_led.close()
        spent = int(arm_led.spent) + int(getattr(arm_led, "spent_extra", 0))
        wave = {"wave": 0, "spent_total": spent, "paths": [
            {"k": n_, "label": s["rec"]["label"], "new_events": [], "ts": per_path[n_]}
            for n_, s in enumerate(sel)]}  # fmt: skip
        (out / arm).mkdir(exist_ok=True)
        (out / arm / "wave_0000.json").write_text(
            json.dumps(_jsonable(wave), default=str) + "\n"
        )
        flat = [t for ts in per_path for t in ts]
        conv = [t for t in flat if t["status"] == "converged_candidate"]
        stat = {
            "forwards": spent, "wall_s": round(time.monotonic() - ta, 1),
            "paths": len(sel), "paths_with_converged": sum(
                any(t["status"] == "converged_candidate" for t in ts) for ts in per_path),
            "attempts": len(flat), "converged": len(conv),
            "connected": sum((t.get("link") or {}).get("status") == "connected" for t in conv),
            "statuses": dict(__import__("collections").Counter(t["status"] for t in flat)),
        }  # fmt: skip
        summary["arms"][arm] = stat
        print(f"[{arm}] {json.dumps(stat)}", flush=True)
    summary["wall_s"] = round(time.monotonic() - t0, 1)
    (out / "compare.json").write_text(
        json.dumps(_jsonable(summary), indent=1, default=str) + "\n"
    )
    print(
        json.dumps({k: v for k, v in summary.items() if k != "skipped"}, default=str),
        flush=True,
    )


def _at(template, x):
    a = template.copy()
    a.set_constraint()
    a.positions = np.asarray(x, float)
    return a


if __name__ == "__main__":
    main()
