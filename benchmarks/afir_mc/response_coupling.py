"""Response-coupled two-pair test (2026-12-06, user "好的我们搞一搞"): when the single-pair
layer pushes (i, j), does the partner pair of a reference-producing two-pair item move among
the first K atom pairs?

For every order-1 reference match from a two-pair item in an AFIR-W1 run (validate.json
ts_rows, layer double, match or mirror_match; e.g. N1 n6|0-12+3-11), both halves are pushed
alone on the same SC node and the other half is ranked by its contact response. The single
items are rebuilt exactly as the runner builds them (run_mc_afir_batch.sc_items): node
positions from the run record (mins.start with from_node), perturbed_structure with the
runner's seed, push_coordinate --sc-coord pair, PathSettings from the run manifest. Paths are
replayed in one batch with every frame kept (fast_macepolar JAX evaluator, float32), so the
replay can differ from the recorded torch path at the float32 rounding level; recorded
status / steps are printed next to the replay.

Response of pair (k, l) on a path: max over frames of |b_kl(t) - b_kl(0)|, b = 1/(1+(r/r0)^6),
r0 = 1.5 (R_k + R_l) (Cordero; as contact_flood/x0_contact_geometry.py). Rank 1 = largest.
Two rankings: over all pairs except the pushed one; and also excluding pairs bonded at frame 0
(edges_of, config.bond_scale). No threshold: coverage is reported for every K <= 30 together
with the candidate count it implies (single paths x K) and the run's planned two-pair items.

--extra P:Q (e.g. b09 2-15:2-13): on every node with a recorded single path of P, push P and
rank Q (shared atoms allowed; W1 two-pair items never share an atom).

    python response_coupling.py --run RUN_DIR --system n1 --validate VALIDATE_JSON --key n1_sA
        --out OUT_DIR [--extra 2-15:2-13 ...] [--limit N]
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
from systems import SYSTEMS  # noqa: E402

from explore.afir_batch import edges_of, run_paths  # noqa: E402
from explore.afir_fragments import perturbed_structure, sc_fragments  # noqa: E402
from explore.afir_path import PathSettings  # noqa: E402
from explore.ledger import Ledger  # noqa: E402

RAD = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "Cl": 1.02}  # Cordero 2008 (= ase)
KMAX = 30


def pair_of(s):
    i, j = (int(v) for v in s.split("-"))
    return (min(i, j), max(i, j))


def load_run(run):
    """Single-path records by label and node positions by node name (from_node starts)."""
    singles, nodes = {}, {}
    files = sorted(set(run.glob("wave_*.json")) | set(run.glob("rwave_*.json")))
    files += sorted(set(run.glob("dwave_*.json")))
    for f in files:
        for r in json.loads(f.read_text())["paths"]:
            node = r["label"].split("|")[0]
            st = (r.get("mins") or {}).get("start") or {}
            if st.get("from_node") and node not in nodes:
                nodes[node] = np.asarray(st["positions"], float)
            if "+" not in r["label"] and not f.name.startswith("dwave"):
                singles[r["label"]] = r
    return singles, nodes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--system", required=True)
    ap.add_argument("--validate", default=None)
    ap.add_argument("--key", default=None)
    ap.add_argument("--extra", nargs="*", default=[])
    ap.add_argument("--limit", type=int, default=0, help="smoke: first N tests only")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    run, out = Path(args.run), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    batch = R.make_evaluator(None, "jax")  # before anything initialises torch CUDA
    manifest = json.loads((run / "manifest.json").read_text())
    margs = manifest["args"]
    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    numbers = atoms.numbers
    sym = atoms.get_chemical_symbols()
    settings = PathSettings(**manifest["path_settings"])
    singles, nodes = load_run(run)

    # tests: (node, pushed pair, partner pair, source)
    tests, seen = [], set()
    if args.validate:
        rows = json.loads(Path(args.validate).read_text())[args.key]["ts_rows"]
        for r in rows:
            if r["layer"] != "double" or r["order"] != 1:
                continue
            ref = r.get("match") or r.get("mirror_match")
            if not ref:
                continue
            node, pp = r["label"].split("|")
            p1, p2 = (pair_of(s) for s in pp.split("+"))
            for a, b in ((p1, p2), (p2, p1)):
                key = (node, a, b)
                if key not in seen:
                    seen.add(key)
                    tests.append({"node": node, "push": a, "partner": b,
                                  "source": f"{r['label']} -> {ref}"})  # fmt: skip
    for spec in args.extra:
        p, q = (pair_of(s) for s in spec.split(":"))
        for label in sorted(singles):
            node, pp = label.split("|")
            if pair_of(pp) == p and (node, p, q) not in seen:
                seen.add((node, p, q))
                tests.append({"node": node, "push": p, "partner": q, "source": f"extra {spec}"})
    if args.limit:
        tests = tests[: args.limit]

    # rebuild the runner's single items
    starts, coords, kept = [], [], []
    for t in tests:
        x = nodes.get(t["node"])
        if x is None:
            t["skipped"] = "no node positions in the run record"
            continue
        i, j = t["push"]
        px = perturbed_structure(numbers, x, i, j, sign=+1, seed=margs["seed"] + i * 97 + j)
        try:
            a_grp, b_grp = sc_fragments(numbers, px, i, j)
        except ValueError as exc:
            t["skipped"] = f"sc_fragments: {exc}"
            continue
        starts.append(px)
        coords.append(R.push_coordinate(numbers, i, j, a_grp, b_grp, px, margs["sc_coord"]))
        kept.append(t)
    print(f"{len(tests)} tests, {len(kept)} replayed; nodes in record {len(nodes)}; "
          f"setup {time.monotonic() - t0:.1f} s", flush=True)  # fmt: skip

    ledger = Ledger(out / "replay.ledger.jsonl", arm="AFIR", replay=False)
    tp = time.monotonic()
    paths = run_paths(atoms, starts, coords, batch, config, settings, ledger, "replay|paths")
    ledger.close()
    wall_paths = time.monotonic() - tp

    rad = np.array([RAD[s] for s in sym])
    iu = np.triu_indices(len(sym), 1)
    r0 = 1.5 * (rad[:, None] + rad[None, :])[iu]
    index = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(*iu))}
    frames_out = {}
    for t, p in zip(kept, paths):
        X = np.stack([np.asarray(f["positions"], float) for f in p.frames])
        d = np.linalg.norm(X[:, :, None] - X[:, None, :], axis=-1)[:, iu[0], iu[1]]
        b = 1.0 / (1.0 + (d / r0) ** 6)
        resp = np.abs(b - b[0]).max(0)
        e0 = {tuple(sorted(map(int, e))) for e in edges_of(numbers, X[0], config.bond_scale)}
        bonded = np.array([(int(a), int(c)) in e0 for a, c in zip(*iu)])
        ip, iq = index[t["push"]], index[t["partner"]]
        others = np.ones(len(resp), bool)
        others[ip] = False

        def rank(mask):
            if not mask[iq]:
                return None
            return int((resp[mask] > resp[iq]).sum()) + 1

        order = np.argsort(-np.where(others, resp, -1.0))[:6]
        rec = singles.get(f"{t['node']}|{t['push'][0]}-{t['push'][1]}")
        t.update({
            "status": p.status, "steps": len(p.frames),
            "recorded": None if rec is None else {"status": rec["status"], "steps": rec["steps"]},
            "edges_changed": {tuple(map(int, e)) for e in edges_of(numbers, X[-1], config.bond_scale)}
            != {tuple(map(int, e)) for e in e0},
            "partner_response": round(float(resp[iq]), 3),
            "partner_bonded_at_start": bool(bonded[iq]),
            "rank_all": rank(others),
            "rank_nonbonded": rank(others & ~bonded),
            "pairs_all": int(others.sum()), "pairs_nonbonded": int((others & ~bonded).sum()),
            "partner_r_start_end_min": [round(float(d[0, iq]), 2), round(float(d[-1, iq]), 2),
                                        round(float(d[:, iq].min()), 2)],
            "top": [f"{sym[iu[0][k]]}{iu[0][k]}-{sym[iu[1][k]]}{iu[1][k]} {resp[k]:.2f}"
                    for k in order],
        })  # fmt: skip
        frames_out[f"{t['node']}|{t['push'][0]}-{t['push'][1]}"] = X.astype(np.float32)
    np.savez_compressed(out / "frames.npz", **frames_out)

    def coverage(key):
        # a reference two-pair item is covered at K when either half ranks the other <= K
        by_item = {}
        for t in kept:
            item = t["source"].split(" -> ")[0] if not t["source"].startswith("extra") else (
                f"{t['node']}|{t['push']}:{t['partner']}")  # fmt: skip
            r = t.get(key)
            by_item.setdefault(item, []).append(r if r is not None else 10**9)
        best = {k: min(v) for k, v in by_item.items()}
        return {K: sum(v <= K for v in best.values()) for K in range(1, KMAX + 1)}, len(best)

    n_single = len(singles)
    summary = {
        "run": str(run), "system": args.system, "tests": len(tests), "replayed": len(kept),
        "single_paths_in_run": n_single,
        "double_paths_planned": manifest.get("double_paths_planned"),
        "candidates_at_K": {K: n_single * K for K in (1, 2, 3, 5, 10, 20, 30)},
        "coverage_rank_all": coverage("rank_all"),
        "coverage_rank_nonbonded": coverage("rank_nonbonded"),
        "forwards": int(ledger.spent), "wall_paths_s": round(wall_paths, 1),
        "wall_s": round(time.monotonic() - t0, 1),
    }  # fmt: skip
    (out / "response.json").write_text(
        json.dumps({"summary": summary, "tests": tests}, indent=1, default=str) + "\n"
    )
    for t in tests:
        if "skipped" in t:
            print(f"SKIP {t['node']} {t['push']} -> {t['partner']}: {t['skipped']}", flush=True)
            continue
        print(f"{t['node']:5s} push {t['push']} partner {t['partner']} | {t['status']:>14s} "
              f"({t['steps']} st; rec {t['recorded']}) | resp {t['partner_response']:.3f} "
              f"rank all {t['rank_all']}/{t['pairs_all']} nonbonded {t['rank_nonbonded']}/"
              f"{t['pairs_nonbonded']} | r {t['partner_r_start_end_min']} | {t['source']}",
              flush=True)  # fmt: skip
        print(f"      top: {t['top']}", flush=True)
    print(json.dumps(summary, default=str), flush=True)


if __name__ == "__main__":
    main()
