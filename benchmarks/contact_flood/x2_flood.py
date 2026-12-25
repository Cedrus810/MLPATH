"""X2 of docs/CONTACT_FLOOD_DRAFT_2026-12-02.md §5 (2026-12-06, user "好的我们搞一搞"):
contact-space repulsive bowl with a linearly growing height, batched Langevin, E/F only.

V_eff(x) = V_MLP(x) + A(t) exp(-|B(x) - B(x0)|^2 / (2 sigma^2)),
B = (b_ij)_{i<j}, b_ij = 1/(1+(r_ij/r0_ij)^6), r0_ij = 1.5 (R_i+R_j) (Cordero; as X0 / X1),
x0 = E/F minimum of the system input. A(t) grows linearly from 0 to A_max over --steps
(A_max default = the AFIR gamma of the frozen rules, 106.9 kJ/mol); sigma default 0.5 (draft
§4: same-graph changes saturate at d <= 0.30, X0). N walkers from x0 with Maxwell-Boltzmann
velocities (centre-of-mass momentum removed), BAOAB as x1_langevin.py, one batched forward per
step for the active walkers (fast_macepolar JAX evaluator, float32). No confinement, no dam.

Every --every steps each active walker's bond graph (explore edges_of, config.bond_scale) is
compared with x0's; at the first change the walker is recorded and removed: step, A, d,
unbiased E - E(x0), bias, formed / broken pairs, fragment centre distance, max |F_MLP|, total
forwards spent so far, its positions now and the last 20 checkpoints (input for X3).
Answers (draft §5): what leaves the bowl first, at which A, for how many forwards.

    python x2_flood.py OUT_DIR --system n1 [--n 64] [--steps 4000] [--every 10] [--temp 300]
        [--dt-fs 0.5] [--gamma-per-fs 0.01] [--sigma 0.5] [--a-max-kj 106.9]
        [--max-wall-s 1800] [--seed 20261206]

Not resumable (smoke scale). Writes OUT_DIR/x2.json and OUT_DIR/x2_events.npz.
"""

import argparse
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "benchmarks" / "afir_mc"))
sys.path.insert(0, str(HERE))

import run_mc_afir_batch as R  # noqa: E402  (sets sys.path; does not initialise CUDA)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from ase import units  # noqa: E402

from explore.afir_batch import _evaluate, edges_of, minimize  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from x0_contact_geometry import RAD, components  # noqa: E402

KJ_PER_MOL_EV = 96.485332  # kJ/mol per eV


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--system", required=True)
    ap.add_argument("--n", type=int, default=64)
    ap.add_argument("--steps", type=int, default=4000)
    ap.add_argument("--every", type=int, default=10)
    ap.add_argument("--temp", type=float, default=300.0)
    ap.add_argument("--dt-fs", type=float, default=0.5)
    ap.add_argument("--gamma-per-fs", type=float, default=0.01)
    ap.add_argument("--sigma", type=float, default=0.5)
    ap.add_argument("--a-max-kj", type=float, default=106.9)
    ap.add_argument("--max-wall-s", type=float, default=1800.0)
    ap.add_argument("--seed", type=int, default=20261206)
    # 2026-12-06 tip test T5 (user "给你对话留的 一大堆tips和开脑洞都可以试试"): switching
    # exponent p (b = 1/(1+(r/r0)^p)) and starts at the SC nodes of an AFIR run (walker w on
    # node w mod #nodes, each with its own bowl centre / reference graph / start energy).
    # Defaults (p 6, no --start-run) = the X2 run of 2026-12-06 morning.
    ap.add_argument("--p", type=float, default=6.0)
    ap.add_argument("--start-run", default=None)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    t_start = time.monotonic()
    ev = R.make_evaluator(None, "jax")  # before anything initialises torch CUDA

    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    ledger = Ledger(out / "x2.ledger.jsonl", arm="x2", replay=False)
    numbers = atoms.numbers
    sym = atoms.get_chemical_symbols()
    m = minimize(atoms, [atoms.positions], ev, config, ledger, "x2|min",
                 fmax=config.quench_fmax_eV_A, max_steps=3000)[0]  # fmt: skip
    x0 = np.asarray(m.positions, float)
    e0 = float(m.energy_eV)
    if args.start_run:
        nodes = {}
        run = Path(args.start_run)
        for f in sorted(set(run.glob("wave_*.json"))):
            for r in json.loads(f.read_text())["paths"]:
                st = (r.get("mins") or {}).get("start") or {}
                nd = r["label"].split("|")[0]
                if st.get("from_node") and nd not in nodes:
                    nodes[nd] = np.asarray(st["positions"], float)
        node_names = sorted(nodes, key=lambda q: int(q[1:]))
        X0 = np.stack([nodes[node_names[w % len(node_names)]] for w in range(args.n)])
        print(f"starts: {len(node_names)} SC nodes of {run}", flush=True)
    else:
        node_names = None
        X0 = np.repeat(x0[None], args.n, axis=0)
    min_forwards = int(ledger.spent)
    print(f"minimum: converged {m.converged}, E {e0:.4f} eV, {min_forwards} forwards, "
          f"{time.monotonic() - t_start:.1f} s", flush=True)  # fmt: skip

    rad = np.array([RAD[s] for s in sym])
    iu = np.triu_indices(len(sym), 1)
    r0 = 1.5 * (rad[:, None] + rad[None, :])[iu]
    g0 = {tuple(sorted(map(int, e))) for e in edges_of(numbers, x0, config.bond_scale)}
    frags = components(len(sym), g0)
    masses = atoms.get_masses()

    def bvec(x):  # x (B, n, 3) -> b (B, P), r (B, P), u = x_i - x_j (B, P, 3)
        u = x[:, iu[0]] - x[:, iu[1]]
        r = np.linalg.norm(u, axis=-1)
        return 1.0 / (1.0 + (r / r0) ** args.p), r, u

    B0 = bvec(X0)[0]  # (n, P): each walker's bowl centre
    G0 = [
        {tuple(sorted(map(int, e))) for e in edges_of(numbers, xw, config.bond_scale)}
        for xw in X0
    ]
    sig2 = args.sigma**2

    def bias(x, a_ev, b0):
        """V_bias (B,), F_bias (B, n, 3), d (B,); b0 (B, P) bowl centres."""
        b, r, u = bvec(x)
        db = b - b0
        d2 = (db * db).sum(1)
        v = a_ev * np.exp(-0.5 * d2 / sig2)
        dbdr = -args.p * b * b * (r / r0) ** args.p / r  # d b / d r
        # F = -dV/dx = (V / sigma^2) sum_p db_p * d b_p / d x
        coef = (v / sig2)[:, None] * db * dbdr / r  # (B, P)
        gpair = coef[:, :, None] * u  # contribution to atom i; atom j gets the negative
        f = np.zeros_like(x)
        np.add.at(f, (slice(None), iu[0]), gpair)
        np.add.at(f, (slice(None), iu[1]), -gpair)
        return v, f, np.sqrt(d2)

    def com_dist(x):
        if len(frags) < 2:
            return None
        c = [
            (x[list(fr)] * masses[list(fr), None]).sum(0) / masses[list(fr)].sum()
            for fr in frags[:2]
        ]
        return float(np.linalg.norm(c[0] - c[1]))

    n = args.n
    kT = units.kB * args.temp
    dt = args.dt_fs * units.fs
    gam = args.gamma_per_fs / units.fs
    c1 = math.exp(-gam * dt)
    c2 = math.sqrt(1.0 - c1 * c1)
    sig = np.sqrt(kT / masses)[None, :, None]
    x = X0.copy()
    v = rng.normal(size=x.shape) * sig
    v -= (v * masses[None, :, None]).sum(1, keepdims=True) / masses.sum()
    a_max = args.a_max_kj / KJ_PER_MOL_EV
    active = np.arange(n)
    hist = [[] for _ in range(n)]  # last 20 checkpoints per walker
    d_max = np.zeros(n)
    events = []

    def forces(xs, a_ev):
        e, f = _evaluate(ev, atoms, list(xs), ledger)
        vb, fb, d = bias(xs, a_ev, B0[active])
        f = np.asarray(f, float)
        return np.asarray(e, float), f, f + fb, vb, d

    e, f_mlp, f, vb, d = forces(x, 0.0)
    e_start = e.copy()  # per walker (= E(x0) for the input start)
    ts = time.monotonic()
    step_times = []
    done = 0
    for step in range(1, args.steps + 1):
        s0 = time.perf_counter()
        a_ev = a_max * step / args.steps
        v += 0.5 * dt * f / masses[None, :, None]
        x += 0.5 * dt * v
        v = c1 * v + c2 * sig * rng.normal(size=x.shape)
        x += 0.5 * dt * v
        e, f_mlp, f, vb, d = forces(x, a_ev)
        v += 0.5 * dt * f / masses[None, :, None]
        step_times.append(time.perf_counter() - s0)
        done = step
        d_max[active] = np.maximum(d_max[active], d)
        if step % args.every == 0:
            keep = []
            for k, w in enumerate(active):
                hist[w] = (hist[w] + [x[k].copy()])[-20:]
                g = {
                    tuple(sorted(map(int, q)))
                    for q in edges_of(numbers, x[k], config.bond_scale)
                }
                if g == G0[w]:
                    keep.append(k)
                    continue
                lab = lambda p: f"{sym[p[0]]}{p[0]}-{sym[p[1]]}{p[1]}"  # noqa: E731
                events.append({
                    "walker": int(w), "step": step, "t_ps": round(step * args.dt_fs / 1000, 4),
                    "A_eV": round(a_ev, 4), "d": round(float(d[k]), 3),
                    "dE_eV": round(float(e[k] - e_start[w]), 3), "V_bias_eV": round(float(vb[k]), 3),
                    "formed": sorted(lab(p) for p in g - G0[w]),
                    "broken": sorted(lab(p) for p in G0[w] - g),
                    "node": None if node_names is None else node_names[w % len(node_names)],
                    "com_dist": com_dist(x[k]),
                    "max_F_mlp": round(float(np.linalg.norm(f_mlp[k], axis=1).max()), 2),
                    "forwards_total": int(ledger.spent),
                    "positions": x[k].copy(), "history": np.stack(hist[w]),
                })  # fmt: skip
            if len(keep) < len(active):
                active = active[keep]
                x, v, f, f_mlp, e, d = x[keep], v[keep], f[keep], f_mlp[keep], e[keep], d[keep]
        if step % 200 == 0:
            print(f"step {step}: A {a_ev:.3f} eV, active {len(active)}, events {len(events)}, "
                  f"{np.mean(step_times[-200:]):.3f} s/step, wall {time.monotonic() - ts:.0f} s",
                  flush=True)  # fmt: skip
        if len(active) == 0:
            print(f"all walkers left the bowl by step {step}", flush=True)
            break
        if time.monotonic() - ts > args.max_wall_s:
            print(f"stopped at step {step}: --max-wall-s {args.max_wall_s}", flush=True)
            break
    wall = time.monotonic() - ts

    kinds = Counter(
        (" + ".join(ev_["formed"]) or "-") + " / " + (" + ".join(ev_["broken"]) or "-")
        for ev_ in events
    )
    np.savez_compressed(
        out / "x2_events.npz",
        walker=np.array([q["walker"] for q in events], int),
        positions=np.array([q["positions"] for q in events]),
        history=np.array([q["history"] for q in events], dtype=object),
        x0=x0,
        numbers=numbers,
    )
    report = {
        "args": vars(args), "system": args.system, "x0_energy_eV": e0,
        "x0_converged": bool(m.converged), "fragments": [list(map(int, fr)) for fr in frags],
        "steps_done": done, "wall_md_s": round(wall, 1), "wall_total_s": round(time.monotonic() - t_start, 1),
        "s_per_step_median": round(float(np.median(step_times)), 4),
        "forwards_min": min_forwards, "forwards_total": int(ledger.spent),
        "walkers": n, "walkers_left_bowl": len(events),
        "walkers_still_in_bowl": int(len(active)),
        "d_max_still_in_bowl": [round(float(q), 3) for q in np.sort(d_max[active])[::-1][:10]],
        "event_kinds": kinds.most_common(),
        "events": [{k: v_ for k, v_ in q.items() if k not in ("positions", "history")} for q in events],
    }  # fmt: skip
    (out / "x2.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
    print(json.dumps({k: report[k] for k in ("system", "steps_done", "wall_md_s", "forwards_total",
                                             "walkers_left_bowl", "walkers_still_in_bowl")}),
          flush=True)  # fmt: skip
    for kind, c in kinds.most_common():
        print(f"  {c:3d}  {kind}", flush=True)
    for q in events[:64]:
        print(f"  w{q['walker']:02d} step {q['step']} A {q['A_eV']:.3f} d {q['d']:.2f} "
              f"dE {q['dE_eV']:+.2f} Vb {q['V_bias_eV']:.2f} fwd {q['forwards_total']} "
              f"formed {q['formed']} broken {q['broken']} com {q['com_dist']}", flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
