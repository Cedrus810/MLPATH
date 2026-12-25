"""X1 of docs/CONTACT_FLOOD_DRAFT_2026-12-02.md §5: unbiased batched Langevin on the N1
reactant complex, POLAR-1 float32, E/F only. Per temperature, N trajectories from the E/F
minimum of the input (Maxwell-Boltzmann velocities, centre-of-mass momentum removed), BAOAB,
one batched forward per step for all trajectories of all temperatures. Every `--every`
steps, per trajectory: contact distance d to the minimum (as x0_contact_geometry: b_ij =
1/(1+(r/1.5(R_i+R_j))^6), L2 over i<j), split into pairs bonded / not bonded in the
minimum; acrolein O=C-C=C dihedral; bond graph (explore edges_of, config.bond_scale)
changed or not; fragment centre-of-mass distance; potential energy. Answers: how far does
thermal motion go in d (vs X0: same-graph minima <= 0.30, reactant -> DA saddle 0.90-0.92),
does acrolein reach s-cis, and what does one batched step cost. No bias, no confinement.

    python x1_langevin.py OUT_DIR [--temps 300 1000] [--n 64] [--steps 2000] [--every 10]
        [--dt-fs 0.5] [--gamma-per-fs 0.01] [--max-wall-s 900] [--seed 20261202]

Not resumable (smoke scale). Writes OUT_DIR/x1.json and OUT_DIR/x1_frames.npz.
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "benchmarks" / "afir_mc"))
sys.path.insert(0, str(HERE))

from run_mc_afir import prepare  # noqa: E402,F401  (sets sys.path like the runner)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from ase import units  # noqa: E402

from benchmarks.b04_sn2_chloride.calculator import polar1  # noqa: E402
from explore.afir_batch import _evaluate, edges_of, minimize  # noqa: E402
from explore.ledger import Ledger  # noqa: E402
from explore.parallel import MACEBatchEvaluator  # noqa: E402
from x0_contact_geometry import RAD, components, dihed  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--temps", type=float, nargs="+", default=[300.0, 1000.0])
    ap.add_argument("--n", type=int, default=64)
    ap.add_argument("--steps", type=int, default=2000)
    ap.add_argument("--every", type=int, default=10)
    ap.add_argument("--dt-fs", type=float, default=0.5)
    ap.add_argument("--gamma-per-fs", type=float, default=0.01)
    ap.add_argument("--max-wall-s", type=float, default=900.0)
    ap.add_argument("--seed", type=int, default=20261202)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    system = SYSTEMS["n1"]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    calc = polar1("cuda", "float32")
    ev = MACEBatchEvaluator(calc)
    ledger = Ledger(out / "x1.ledger.jsonl", arm="x1", replay=False)
    numbers = atoms.numbers
    sym = atoms.get_chemical_symbols()

    t0 = time.monotonic()
    m = minimize(atoms, [atoms.positions], ev, config, ledger, "x1|min",
                 fmax=config.quench_fmax_eV_A, max_steps=3000)[0]  # fmt: skip
    x_min = np.asarray(m.positions, float)
    e_min = float(m.energy_eV)
    print(f"minimum: converged {m.converged}, E {e_min:.4f} eV, {time.monotonic() - t0:.1f} s",
          flush=True)  # fmt: skip

    # contacts
    rad = np.array([RAD[s] for s in sym])
    iu = np.triu_indices(len(sym), 1)
    r0 = 1.5 * (rad[:, None] + rad[None, :])[iu]
    e0 = {tuple(e) for e in edges_of(numbers, x_min, config.bond_scale)}
    bonded = np.array([(int(i), int(j)) in e0 for i, j in zip(*iu)])

    def bvec(x):  # x: (..., n, 3)
        d = np.linalg.norm(x[..., :, None, :] - x[..., None, :, :], axis=-1)[..., iu[0], iu[1]]
        return 1.0 / (1.0 + (d / r0) ** 6)

    b0 = bvec(x_min)
    frags = components(len(sym), e0)
    acro = frags[0]
    o = [i for i in acro if sym[i] == "O"][0]
    c_o = [k for k in acro if sym[k] == "C" and ((min(o, k), max(o, k)) in e0)][0]
    c_mid = [k for k in acro if sym[k] == "C" and k != c_o and (min(c_o, k), max(c_o, k)) in e0][0]
    c_end = [k for k in acro if sym[k] == "C" and k not in (c_o, c_mid)][0]
    tors = (o, c_o, c_mid, c_end)
    print(f"fragments {frags}; torsion {tors} at minimum {dihed(x_min, *tors):.1f} deg", flush=True)

    masses = atoms.get_masses()
    nt, n = len(args.temps), args.n
    temps = np.repeat(np.array(args.temps), n)  # (nt*n,)
    kT = units.kB * temps
    dt = args.dt_fs * units.fs
    gamma = args.gamma_per_fs / units.fs
    c1 = math.exp(-gamma * dt)
    c2 = math.sqrt(1.0 - c1 * c1)
    sig = np.sqrt(kT[:, None, None] / masses[None, :, None])  # (B, n_atoms, 1)
    x = np.repeat(x_min[None], nt * n, axis=0)
    v = rng.normal(size=x.shape) * sig
    p = (v * masses[None, :, None]).sum(1, keepdims=True)
    v -= p / masses.sum()

    def forces(xs):
        e, f = _evaluate(ev, atoms, list(xs), ledger)
        return np.asarray(e, float), np.asarray(f, float)

    ts = time.monotonic()
    e, f = forces(x)
    step_times = []
    rec = {k: [] for k in ("step", "d", "d_bonded", "d_nonbonded", "dihedral", "graph_changed",
                           "com_dist", "epot")}  # fmt: skip
    a_frag = [list(acro), [i for i in range(len(sym)) if i not in acro]]
    done = 0
    for step in range(1, args.steps + 1):
        s0 = time.perf_counter()
        v += 0.5 * dt * f / masses[None, :, None]
        x += 0.5 * dt * v
        v = c1 * v + c2 * sig * rng.normal(size=x.shape)
        x += 0.5 * dt * v
        e, f = forces(x)
        v += 0.5 * dt * f / masses[None, :, None]
        step_times.append(time.perf_counter() - s0)
        done = step
        if step % args.every == 0:
            bb = bvec(x)
            db = bb - b0
            rec["step"].append(step)
            rec["d"].append(np.linalg.norm(db, axis=1))
            rec["d_bonded"].append(np.linalg.norm(db[:, bonded], axis=1))
            rec["d_nonbonded"].append(np.linalg.norm(db[:, ~bonded], axis=1))
            rec["dihedral"].append([dihed(xi, *tors) for xi in x])
            rec["graph_changed"].append(
                [{tuple(q) for q in edges_of(numbers, xi, config.bond_scale)} != e0 for xi in x]
            )
            com = [
                np.linalg.norm(
                    (xi[a_frag[0]] * masses[a_frag[0], None]).sum(0) / masses[a_frag[0]].sum()
                    - (xi[a_frag[1]] * masses[a_frag[1], None]).sum(0) / masses[a_frag[1]].sum()
                )
                for xi in x
            ]
            rec["com_dist"].append(com)
            rec["epot"].append(e - e_min)
        if step % 200 == 0:
            print(f"step {step}: {np.mean(step_times[-200:]):.3f} s/step, "
                  f"wall {time.monotonic() - ts:.0f} s", flush=True)  # fmt: skip
        if time.monotonic() - ts > args.max_wall_s:
            print(f"stopped at step {step}: --max-wall-s {args.max_wall_s}", flush=True)
            break
    wall = time.monotonic() - ts
    arr = {k: np.asarray(v_) for k, v_ in rec.items()}  # (frames, B) except step
    np.savez_compressed(out / "x1_frames.npz", temps=temps, **arr)

    report = {"args": vars(args), "steps_done": done, "wall_md_s": round(wall, 1),
              "s_per_step": round(float(np.median(step_times)), 4),
              "structures_per_step": int(nt * n),
              "ms_per_forward": round(1000 * float(np.median(step_times)) / (nt * n), 3),
              "atoms_per_call_cap": __import__("explore.afir_batch", fromlist=["x"]).MAX_ATOMS_PER_CALL,
              "forwards_total": int(ledger.spent), "minimum_converged": bool(m.converged),
              "torsion_atoms": tors, "per_temperature": {}}  # fmt: skip
    burn = len(arr["step"]) // 10
    for ti, T in enumerate(args.temps):
        cols = slice(ti * n, (ti + 1) * n)
        d = arr["d"][burn:, cols]
        dih = np.abs(arr["dihedral"][:, cols])
        cis = dih < 45.0
        gc = arr["graph_changed"][:, cols]
        com = arr["com_dist"][:, cols]
        trans_to_cis = int(((~cis[:-1]) & cis[1:]).sum())
        r = {
            "time_per_traj_ps": round(done * args.dt_fs / 1000, 3),
            "d_p50_p95_p99_max": [round(float(q), 3) for q in np.percentile(d, [50, 95, 99])]
            + [round(float(arr["d"][:, cols].max()), 3)],
            "d_bonded_p95_max": [round(float(np.percentile(arr["d_bonded"][burn:, cols], 95)), 3),
                                 round(float(arr["d_bonded"][:, cols].max()), 3)],  # fmt: skip
            "d_nonbonded_p95_max": [
                round(float(np.percentile(arr["d_nonbonded"][burn:, cols], 95)), 3),
                round(float(arr["d_nonbonded"][:, cols].max()), 3)],  # fmt: skip
            "frac_frames_d_gt_0.30": round(float((arr["d"][:, cols] > 0.30).mean()), 4),
            "trajs_ever_d_gt_0.30": int((arr["d"][:, cols] > 0.30).any(0).sum()),
            "trajs_ever_s_cis": int(cis.any(0).sum()),
            "frames_s_cis_frac": round(float(cis.mean()), 4),
            "trans_to_cis_transitions": trans_to_cis,
            "trajs_graph_changed_ever": int(gc.any(0).sum()),
            "frac_frames_graph_changed": round(float(gc.mean()), 4),
            "com_dist_min_start_max": [round(float(com.min()), 2), round(float(com[0].mean()), 2),
                                       round(float(com.max()), 2)],  # fmt: skip
            "trajs_com_gt_start_plus_3A": int((com.max(0) > com[0] + 3.0).sum()),
            "epot_mean_eV": round(float(arr["epot"][burn:, cols].mean()), 3),
        }
        report["per_temperature"][str(int(T))] = r
        print(f"T={T:.0f} K: {json.dumps(r)}", flush=True)
    (out / "x1.json").write_text(json.dumps(report, indent=1))
    print(json.dumps({k: v_ for k, v_ in report.items() if k != "per_temperature"}), flush=True)


if __name__ == "__main__":
    main()
