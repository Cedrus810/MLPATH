"""Where does one batched POLAR-1 forward spend its time (2026-12-02, user "继续 搞定这些问题";
X1 measured 19.8 ms / forward for N1 on a 2080 Ti at <= 512 atoms per call). Measurement
only, no code change: for each system and batch size, --reps calls of
explore.parallel.MACEBatchEvaluator on copies of the input structure with small random
displacements (0.05 A), after one warm-up call; the evaluator's own split (prepare = graph
building + collate + host->device on CPU; model = model call incl. forces and stress;
return = device->host). Then one torch.profiler pass over a single call at the largest batch,
top operators by self CUDA time and by self CPU time.

    python forward_profile.py OUT_JSON [--systems n1 b09] [--sizes 1 8 26] [--reps 10]
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from run_mc_afir import prepare  # noqa: E402,F401  (sets sys.path)
from run_d2 import make_atoms, make_config  # noqa: E402
from systems import SYSTEMS  # noqa: E402

from benchmarks.b04_sn2_chloride.calculator import polar1  # noqa: E402
from explore.parallel import MACEBatchEvaluator  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--systems", nargs="+", default=["n1", "b09"])
    ap.add_argument("--sizes", type=int, nargs="+", default=[1, 8, 26])
    ap.add_argument("--reps", type=int, default=10)
    args = ap.parse_args()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    calc = polar1("cuda", "float32")
    ev = MACEBatchEvaluator(calc)
    rng = np.random.default_rng(20261202)
    report = {"device": __import__("torch").cuda.get_device_name(0), "rows": [], "profile": {}}
    for name in args.systems:
        system = SYSTEMS[name]
        atoms, _ = make_atoms(system, make_config(system))
        n_at = len(atoms)

        def frames(k):
            fs = []
            for _ in range(k):
                a = atoms.copy()
                a.set_constraint()
                a.positions = atoms.positions + rng.normal(scale=0.05, size=atoms.positions.shape)
                fs.append(a)
            return fs

        ev(frames(1))
        for k in args.sizes:
            ev.calls.clear()
            t0 = time.perf_counter()
            for _ in range(args.reps):
                ev(frames(k))
            wall = (time.perf_counter() - t0) / args.reps
            c = ev.calls
            row = {"system": name, "atoms": n_at, "batch": k, "atoms_per_call": k * n_at,
                   "wall_ms_per_call": round(1000 * wall, 2),
                   "ms_per_forward": round(1000 * wall / k, 3),
                   "prepare_ms": round(1000 * float(np.median([x["prepare_s"] for x in c])), 2),
                   "model_ms": round(1000 * float(np.median([x["model_s"] for x in c])), 2),
                   "return_ms": round(1000 * float(np.median([x["return_s"] for x in c])), 2)}  # fmt: skip
            report["rows"].append(row)
            print(json.dumps(row), flush=True)
        import torch
        from torch.profiler import ProfilerActivity, profile

        k = max(args.sizes)
        fs = frames(k)
        with profile(activities=[ProfilerActivity.CPU, ProfilerActivity.CUDA]) as prof:
            ev(fs)
        ka = prof.key_averages()
        top_cuda = sorted(ka, key=lambda e: -e.self_device_time_total)[:15]
        top_cpu = sorted(ka, key=lambda e: -e.self_cpu_time_total)[:15]
        report["profile"][name] = {
            "batch": k,
            "self_cuda_ms_total": round(sum(e.self_device_time_total for e in ka) / 1000, 2),
            "self_cpu_ms_total": round(sum(e.self_cpu_time_total for e in ka) / 1000, 2),
            "top_cuda": [(e.key, round(e.self_device_time_total / 1000, 3), e.count) for e in top_cuda],
            "top_cpu": [(e.key, round(e.self_cpu_time_total / 1000, 3), e.count) for e in top_cpu],
        }
        print(f"== profile {name} batch {k}: self CUDA {report['profile'][name]['self_cuda_ms_total']} ms,"
              f" self CPU {report['profile'][name]['self_cpu_ms_total']} ms", flush=True)  # fmt: skip
        for key, ms, cnt in report["profile"][name]["top_cuda"][:10]:
            print(f"   cuda {ms:9.3f} ms  x{cnt:<5d} {key[:90]}")
        for key, ms, cnt in report["profile"][name]["top_cpu"][:10]:
            print(f"   cpu  {ms:9.3f} ms  x{cnt:<5d} {key[:90]}")
        torch.cuda.synchronize()
    out.write_text(json.dumps(report, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
