"""T2 of the 2026-12-06 tip tests (user "给你对话留的 一大堆tips和开脑洞都可以试试"): unbiased
two-sided shooting from b09 saddles, as a joint connection (level 5) and bifurcation (level 6)
probe. E/F only during the dynamics; one analytic Hessian per start (post hoc, as the order
checks) only to get the descent directions that define the reactant side.

Starts: POLAR-1 TS-2OMe and TS-2OMe-cis (carbene_ambimodal opt), and four W1 saddle clusters
(b09_cluster_check hessian.jsonl): half-chair (2+1) saddles of both diastereomer classes
(sB dwave_0025 r38, sB dwave_0039 r1), the cis-aldehyde one (sB rwave_0027 r154) and a
reactant <-> (4+1) saddle (sA dwave_0026 r55); see DONE_LOG 2026-12-05 decomposition.

Per start: lowest internal mode of the mass-weighted analytic Hessian (fast_macepolar, FP32,
rigid-body modes projected), E/F minimisation from x -/+ 0.05 A along it; the side without
carbene-C bonds gives d_R = its C:-Cb distance. N momentum pairs: Maxwell-Boltzmann at --temp
(default 384 K, the DFT QCMD reference temperature, B09_DISTANCE §1), centre-of-mass momentum
removed, each run with +v and -v; NVE velocity Verlet (0.5 fs) for --fs per half. Every 10
steps: C:-Ca / C:-Cb / C:-O_ald distances and the carbene-bond label (b09_saddle_check.name).
Outcome of a half = label of its last frame; a label without carbene-C bonds counts as
"reactant" only when C:-Cb >= d_R, else "undecided". No other threshold.

    python b09_shoot.py OUT_DIR [--n 64] [--temp 384] [--fs 500] [--seed 20261206]
"""

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402  (sets sys.path; does not initialise CUDA)
from b09_saddle_check import CA, CARBENE, CB, O_ALD, name  # noqa: E402
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from ase import units  # noqa: E402
from ase.io import read  # noqa: E402

from explore.afir_batch import _evaluate, edges_of, minimize  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from prrs.runner import _trivial_modes  # noqa: E402

OPT = ROOT / "benchmarks/carbene_ambimodal/results/2026-10-08/opt"
SUM = HERE / "results/2026-11-27/b09_w1_summary"
W1_STARTS = {
    "hcA_sB_r38": ("b09_sB_check180.hessian.jsonl", "dwave_0025.json:r38|2-15+3-13"),
    "hcB_sB_r1": ("b09_sB_check180.hessian.jsonl", "dwave_0039.json:r1|2-15+4-14"),
    "cis_sB_r154": ("b09_sB_check180.hessian.jsonl", "rwave_0027.json:r154|2-15"),
    "r41_sA_r55": ("b09_sA_check180.hessian.jsonl", "dwave_0026.json:r55|2-15+5-13"),
}
STEP_A = 0.05


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--n", type=int, default=64)
    ap.add_argument("--temp", type=float, default=384.0)
    ap.add_argument("--fs", type=float, default=500.0)
    ap.add_argument("--dt-fs", type=float, default=0.5)
    ap.add_argument("--every", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261206)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    ev = R.make_evaluator(None, "jax")  # before anything initialises torch CUDA
    system = SYSTEMS["b09"]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    numbers = atoms.numbers
    masses = atoms.get_masses()
    ref_edges = edges_of(numbers, atoms.positions, config.bond_scale)
    ledger = Ledger(out / "shoot.ledger.jsonl", arm="shoot", replay=False)
    rng = np.random.default_rng(args.seed)

    starts = {}
    for s in ("TS-2OMe", "TS-2OMe-cis"):
        starts[s] = read(OPT / s / "geometry.extxyz").positions
    for key, (f, first) in W1_STARTS.items():
        for line in (SUM / f).read_text().splitlines():
            r = json.loads(line)
            if r["first"] == first:
                starts[key] = np.asarray(r["positions"], float)
    names = list(starts)

    # descent directions and d_R
    info = {}
    side_x, side_of = [], []
    for s in names:
        a = atoms.copy()
        a.positions = starts[s]
        h = ev.hessian(
            a, dtype="float32"
        )  # direction only; FP64 did not fit a 2080 Ti (180 smoke)
        root = np.sqrt(np.repeat(masses, 3))
        mw = h / np.outer(root, root)
        basis = _trivial_modes(a.positions, masses)
        p = np.eye(mw.shape[0]) - basis.T @ basis
        w, v = np.linalg.eigh(p @ mw @ p)
        keep = np.argsort(np.abs(w))[len(basis) :]
        o = keep[np.argmin(w[keep])]
        mode = (v[:, o] / root).reshape(-1, 3)
        mode /= np.linalg.norm(mode, axis=1).max()
        info[s] = {"lowest_eig_mw": float(w[o]), "n_negative": int((w[keep] < -1e-3).sum())}
        side_x += [starts[s] - STEP_A * mode, starts[s] + STEP_A * mode]
        side_of += [s, s]
    mins = minimize(atoms, side_x, ev, config, ledger, "shoot|sides",
                    fmax=config.quench_fmax_eV_A, max_steps=3000)  # fmt: skip
    for k, s in enumerate(names):
        sd = mins[2 * k : 2 * k + 2]
        labs = [name(m.edges, ref_edges) for m in sd]
        dcb = [float(np.linalg.norm(m.positions[CARBENE] - m.positions[CB])) for m in sd]
        react = [dcb[q] for q in range(2) if labs[q].split("+")[0] == "none"]
        info[s] |= {"sides": labs, "sides_converged": [bool(m.converged) for m in sd],
                    "sides_C:-Cb": dcb, "d_R": min(react) if react else None}  # fmt: skip
        print(s, json.dumps(info[s]), flush=True)

    # shooting: all starts x N pairs x (+v, -v) in one batch
    n = args.n
    kT = units.kB * args.temp
    sig = np.sqrt(kT / masses)[None, :, None]
    x_list, v_list, tag = [], [], []
    for s in names:
        v = rng.normal(size=(n, len(numbers), 3)) * sig
        v -= (v * masses[None, :, None]).sum(1, keepdims=True) / masses.sum()
        for sign in (+1, -1):
            x_list.append(np.repeat(starts[s][None], n, axis=0))
            v_list.append(sign * v)
            tag += [(s, sign, i) for i in range(n)]
    x = np.concatenate(x_list)
    v = np.concatenate(v_list)
    dt = args.dt_fs * units.fs
    steps = int(round(args.fs / args.dt_fs))

    def forces(xs):
        e, f = _evaluate(ev, atoms, list(xs), ledger)
        return np.asarray(e, float), np.asarray(f, float)

    e, f = forces(x)
    etot0 = e + 0.5 * (masses[None, :, None] * v * v).sum((1, 2))
    rec = []
    ts = time.monotonic()
    for step in range(1, steps + 1):
        v += 0.5 * dt * f / masses[None, :, None]
        x += dt * v
        e, f = forces(x)
        v += 0.5 * dt * f / masses[None, :, None]
        if step % args.every == 0:
            d = np.stack(
                [np.linalg.norm(x[:, CARBENE] - x[:, j], axis=1) for j in (CA, CB, O_ALD)], 1
            )
            rec.append(d)
        if step % 200 == 0:
            print(f"step {step}/{steps}, wall {time.monotonic() - ts:.0f} s", flush=True)
    etot1 = e + 0.5 * (masses[None, :, None] * v * v).sum((1, 2))
    dist = np.stack(rec)  # (frames, B, 3)
    labels = []
    for b in range(len(x)):
        s = tag[b][0]
        lab = name(edges_of(numbers, x[b], config.bond_scale), ref_edges)
        base = lab.split("+")[0]
        if base == "none":
            d_r = info[s]["d_R"]
            dcb = float(np.linalg.norm(x[b, CARBENE] - x[b, CB]))
            lab = ("reactant" if d_r is not None and dcb >= d_r else "undecided") + lab[4:]
        labels.append(lab)
    np.savez_compressed(out / "shoot_traj.npz", dist=dist.astype(np.float32),
                        final=x.astype(np.float32), tags=np.array([f"{a}|{b}|{c}" for a, b, c in tag]))  # fmt: skip

    report = {"args": vars(args), "starts": info, "per_start": {}, "forwards": int(ledger.spent),
              "wall_s": round(time.monotonic() - t0, 1),
              "energy_drift_eV_max": float(np.abs(etot1 - etot0).max())}  # fmt: skip
    for s in names:
        idx = {
            sign: [b for b, t in enumerate(tag) if t[0] == s and t[1] == sign]
            for sign in (1, -1)
        }
        pairs = Counter()
        for i in range(n):
            a_, b_ = labels[idx[1][i]], labels[idx[-1][i]]
            pairs[" | ".join(sorted((a_.split("+")[0], b_.split("+")[0])))] += 1
        halves = Counter(labels[b] for b in idx[1] + idx[-1])
        reactive = {
            k: c for k, c in pairs.items() if "reactant" in k and k != "reactant | reactant"
        }
        report["per_start"][s] = {"pairs": pairs.most_common(), "halves": halves.most_common(),
                                  "reactive_pairs": reactive}  # fmt: skip
        print(f"== {s}: pairs {pairs.most_common()}", flush=True)
        print(f"   halves {halves.most_common(8)}", flush=True)
    (out / "shoot.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({k: report[k] for k in ("forwards", "wall_s", "energy_drift_eV_max")}),
          flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
