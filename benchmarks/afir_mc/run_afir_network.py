"""Multi-generation AFIR network runner, M2 (docs/DESIGN_LINE2_NETWORK_AND_KINETICS_2026-12-15.md
§1.4-1.6; user 2026-12-15「你写 M1 M2」). E/F only; the JAX evaluator (fast_macepolar).

Gen 0 (--import-gen0 RUN, a finished run_mc_afir_batch directory, e.g. W2-a): read at zero
cost. Its reactant-complex nodes (path starts with from_node) enter the MIN table as
expanded (gen0); converged single-component path ends and the sides of converged window
candidates enter with the table's dedup; converged candidates enter the TS table. Multi-
component path ends (reactant-complex conformers, thousands on b09) are not imported: they
are never expanded by default (design §1.4 note) and only the nodes stand for them.

Gen >= 1: select_next (resume -> species breadth -> GRRM17 mu_i) picks an unexpanded single-
component MIN; its expansion runs, in waves of --wave paths, the layers of --layers:
  U1  single-pair push, gamma 1x (the W1 single-pair rule: candidate_pairs, SC-AFIR perturbed
      start, sc_fragments, pair coordinate alpha r_ij);
  U2  three-center push-pull a...b-c (afir_fragments.three_center_pushpull, heavy-only class
      first, each class shuffled with the seed), PairSumDistance([push, pull], [+1, -1]/sqrt 2)
      at gamma x --u2-gamma-mult. Start (--u2-perturb): 0 = the MIN + 1e-3 A jitter (as
      b09_p21_diag, where pushpull_g3 gave 17/20); 1 = signed 20 % perturbation
      (perturbed_structure_pairs, push shortened, pull stretched; design §1.1).
Per wave: AFIR paths -> E/F descent of the last frames -> ends not yet in the table get
confirm_minima -> confirmed ends added; bond-changing paths -> locate_windows (ceiling MIN
+ 3 eV, --wide-side-step flat-ridge remedy, window_frames kept) -> converged candidates in the
TS table, their converged sides (confirmed when new) in the MIN table; the GRRM17 stop counter
observes every path. Tables are written before the wave file, so a rerun skips finished
waves (a wave redone after a crash only adds aliases).

Stops: --budget (all ledgers under OUT), GRRM17 counter, nothing left to expand, or
--max-expansions. Resume: same command, on the host that wrote OUT (NFS cache).

    python run_afir_network.py --system b09 --out OUT --import-gen0 RUN --budget B
        [--layers U1,U2] [--u2-gamma-mult 3.0] [--u2-perturb 0] [--wide-side-step 0.20]
        [--wave 32] [--max-expansions K] [--limit-paths N]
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

from explore.afir import PairSumDistance  # noqa: E402
from explore.afir_batch import confirm_minima, edges_of, minimize, run_paths  # noqa: E402
from explore.afir_fragments import (  # noqa: E402
    candidate_pairs,
    perturbed_structure,
    perturbed_structure_pairs,
    sc_fragments,
    three_center_pushpull,
)
from explore.afir_network import (  # noqa: E402
    MinTable,
    StopCounter,
    components,
    TsTable,
    identity_of,
    load_network,
    save_network,
    select_next,
)
from explore.afir_path import PathSettings  # noqa: E402
from explore.afir_window import locate_windows  # noqa: E402
from explore.ledger import BudgetExhausted, Ledger, tally  # noqa: E402
from explore.poses import _jsonable  # noqa: E402

S2 = 1.0 / np.sqrt(2.0)


def parse():
    ap = argparse.ArgumentParser()
    ap.add_argument("--system", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--import-gen0", required=True, help="finished run_mc_afir_batch dir")
    ap.add_argument("--budget", type=int, required=True, help="forwards of Gen >= 1")
    ap.add_argument("--seed", type=int, default=None, help="default: the gen0 run's seed")
    ap.add_argument("--layers", default="U1,U2")
    ap.add_argument("--u2-gamma-mult", type=float, default=3.0)
    ap.add_argument("--u2-perturb", type=int, choices=(0, 1), default=0)
    ap.add_argument("--wide-side-step", type=float, default=0.20, help="0 = off")
    ap.add_argument("--retry-nodes", type=int, default=3,
                    help="locate_windows climb retries (2026-12-16 test: 0 -> 3 took b09 "
                         "push-pull windows from 6 to 23 converged)")  # fmt: skip
    ap.add_argument("--grrm-stop", type=int, choices=(0, 1), default=1,
                    help="0 = no GRRM17 stop (one expansion is ~500 paths > p_L = 10 N_T)")
    ap.add_argument("--wave", type=int, default=32)
    ap.add_argument("--window-k", type=int, default=10)
    ap.add_argument("--species-cap", type=float, default=2.0, help="eV above the reactant")
    ap.add_argument("--nav", choices=("rotation", "access"), default="rotation",
                    help="species order: rotation = MIN energy x xi; access = lowest TS route "
                         "from the reactant (afir_network module doc)")  # fmt: skip
    ap.add_argument("--evaluator", choices=("jax", "jax_fast"), default="jax")
    ap.add_argument("--expand-complex", type=int, choices=(0, 1), default=0)
    ap.add_argument("--max-expansions", type=int, default=0, help="0 = no cap")
    ap.add_argument("--limit-paths", type=int, default=0, help="smoke: paths per layer")
    ap.add_argument("--force-expand", default="",
                    help="diagnostic: comma-separated MIN ids expanded first, in this order "
                         "(navigation tier 'forced'), then normal navigation")  # fmt: skip
    return ap.parse_args()


def graph(edges):
    return frozenset(tuple(sorted(map(int, e))) for e in edges)


def spent(out):
    return sum(sum(r["forwards"] for r in tally(f).values())
               for f in sorted(set(Path(out).rglob("*.ledger.jsonl"))))  # fmt: skip


def at(template, x):
    a = template.copy()
    a.positions = np.asarray(x, float)
    return a


# --- Gen 0 import ---------------------------------------------------------------------


def import_gen0(run, atoms, config, mins, tss):
    numbers = atoms.numbers
    t0 = time.monotonic()
    files = ([f for f in sorted(set(run.glob("wave_*.json")))]
             + [f for f in sorted(set(run.glob("rwave_*.json")))]
             + [f for f in sorted(set(run.glob("dwave_*.json")))])  # fmt: skip
    nodes, n_paths, n_ends, n_ts = {}, 0, 0, 0
    for f in files:
        for r in json.loads(f.read_text())["paths"]:
            n_paths += 1
            m = r.get("mins") or {}
            st = m.get("start") or {}
            node = r["label"].split("|")[0]
            if st.get("from_node") and node not in nodes:
                n, _ = mins.add(st["positions"], st["energy_eV"], f"gen0_reactant:{f.name}:{node}",
                                identity=st.get("identity"), edges=st["edges"], dedup=False)  # fmt: skip
                n.expanded_layers, n.expansion_done, n.selected_step = ["gen0"], True, -1
                nodes[node] = n.min_id
    for f in files:
        for r in json.loads(f.read_text())["paths"]:
            en = (r.get("mins") or {}).get("end") or {}
            if en.get("status") == "converged" and en.get("positions") is not None:
                if components(len(numbers), graph(en["edges"])) == 1:
                    mins.add(en["positions"], en["energy_eV"], f"gen0_end:{f.name}:{r['label']}",
                             identity=en.get("identity"), edges=en["edges"])  # fmt: skip
                    n_ends += 1
            for t in r.get("ts", []):
                if t.get("status") != "converged_candidate":
                    continue
                link = t.get("link") or {}
                ends = link.get("ends") or {}
                side_ids = None
                if len(ends) == 2:
                    side_ids = []
                    for side in ("low", "high"):
                        e = ends[side]
                        eg = edges_of(numbers, e["positions"], config.bond_scale)
                        if components(len(numbers), eg) > 1:
                            # a complex side: the lowest gen0 node of its identity stands for
                            # it (complexes are not expanded; RMSD dedup against ~10^3 nodes
                            # made the import take > 7 min, smoke 2026-12-15)
                            ident = e.get("identity") or identity_of(numbers, e["positions"], config)
                            same = [n for n in mins.nodes if n.identity == ident]
                            if same:
                                side_ids.append(min(same, key=lambda q: q.energy_eV).min_id)
                                continue
                        n, _ = mins.add(e["positions"], e["energy_eV"],
                                        f"gen0_ts_side:{f.name}:{r['label']}",
                                        identity=e.get("identity"), edges=eg)  # fmt: skip
                        side_ids.append(n.min_id)
                tss.add(t["positions"], t["energy_eV"], min_sides=side_ids,
                        link_status=link.get("status", "unknown"), source_exp="gen0",
                        source_layer=f.stem.split("_")[0], source_label=r["label"])  # fmt: skip
                n_ts += 1
    return {"wall_s": round(time.monotonic() - t0, 1), "files": len(files), "paths": n_paths, "nodes": len(nodes),
            "single_component_ends": n_ends, "ts_candidates": n_ts,
            "mins": len(mins), "ts": len(tss)}  # fmt: skip


# --- items of one expansion -----------------------------------------------------------


def u1_items(node, atoms, config, seed):
    numbers = atoms.numbers
    x0 = np.asarray(node.positions, float)
    out = []
    for i, j in candidate_pairs(at(atoms, x0), config):
        px = perturbed_structure(numbers, x0, i, j, sign=+1, seed=seed + i * 97 + j)
        try:
            a_grp, b_grp = sc_fragments(numbers, px, i, j)
        except ValueError:
            continue
        out.append({"label": f"{node.min_id}|{i}-{j}", "start": px,
                    "coord": R.push_coordinate(numbers, i, j, a_grp, b_grp, px, "pair")})  # fmt: skip
    return out


def u2_items(node, atoms, config, seed, perturb):
    numbers = atoms.numbers
    x0 = np.asarray(node.positions, float)
    tc = three_center_pushpull(at(atoms, x0), config)
    heavy = [t for t in tc if 1 not in (numbers[t[0][0]], numbers[t[0][1]], numbers[t[1][1]])]
    light = [t for t in tc if t not in heavy]
    rng = np.random.default_rng([seed, int(node.min_id[1:]), 2])
    order = [heavy[k] for k in rng.permutation(len(heavy))] + \
        [light[k] for k in rng.permutation(len(light))]  # fmt: skip
    out = []
    for push, pull in order:
        s = seed + 97 * push[0] + push[1] + 7 * pull[1]
        if perturb:
            px = perturbed_structure_pairs(numbers, x0, [push, pull], seed=s, signs=[+1, -1])
        else:
            px = x0 + np.random.default_rng(s).normal(0.0, 1e-3, x0.shape)
        out.append({"label": f"{node.min_id}|{push[0]}-{push[1]}~{pull[0]}-{pull[1]}",
                    "start": px,
                    "coord": PairSumDistance.build([push, pull], weights=[S2, -S2])})  # fmt: skip
    return out


# --- one wave -------------------------------------------------------------------------


def run_wave(w, layer, items, node, ctx):
    atoms, config, ev, args = ctx["atoms"], ctx["config"], ctx["ev"], ctx["args"]
    mins, tss, stop = ctx["mins"], ctx["tss"], ctx["stop"]
    exp = ctx["exp"]
    left = args.budget - spent(ctx["out"])
    if left <= 0:
        raise BudgetExhausted("network budget")
    led = Ledger(exp / f"{layer.lower()}wave_{w:04d}.ledger.jsonl", arm=layer, budget=left,
                 replay=False)  # fmt: skip
    t0 = time.monotonic()
    settings = ctx["settings"][layer]
    paths = run_paths(atoms, [it["start"] for it in items], [it["coord"] for it in items], ev,
                      config, settings, led, f"{node.min_id}|{layer}|{w}|paths")  # fmt: skip
    g0 = graph(node.edges)
    live = [k for k, p in enumerate(paths) if p.frames]
    ends = minimize(atoms, [paths[k].frames[-1]["positions"] for k in live], ev, config, led,
                    f"{node.min_id}|{layer}|{w}|ends", fmax=config.quench_fmax_eV_A,
                    max_steps=2000)  # fmt: skip
    end_of = dict(zip(live, ends))
    # bond-changing paths -> windows
    sel = [k for k in live if end_of[k].converged and graph(end_of[k].edges) != g0]
    found = locate_windows(
        atoms,
        [{"frames": np.stack([f["positions"] for f in paths[k].frames]),
          "frame_energies": [f["energy_eV"] for f in paths[k].frames],
          "start": {"positions": np.asarray(node.positions), "energy_eV": node.energy_eV},
          "end": {"positions": end_of[k].positions, "energy_eV": end_of[k].energy_eV}}
         for k in sel],
        ev, config, led, f"{node.min_id}|{layer}|{w}|window", k=args.window_k,
        ceiling_rise=R.CEILING_RISE_EV,
        wide_side_step=args.wide_side_step or None, keep_frames=True,
        retry_nodes=args.retry_nodes,
    ) if sel else []  # fmt: skip
    win_of = dict(zip(sel, found))
    # minima to place: converged path ends and converged candidate sides
    cand = []  # (k, kind, idx, positions, energy, edges, identity)
    for k in live:
        m = end_of[k]
        if m.converged:
            cand.append((k, "end", 0, m.positions, m.energy_eV, m.edges))
        for q, wr in enumerate(win_of.get(k, [])):
            if wr["ci"]["ci_status"] == "converged" and all(s.converged for s in wr["sides"]):
                for si, s in enumerate(wr["sides"]):
                    cand.append((k, f"side{q}", si, s.positions, s.energy_eV, s.edges))
    cand = [c + (identity_of(atoms.numbers, c[3], config),) for c in cand]
    known = [mins.match(c[3], c[4], c[6]) for c in cand]
    todo = [i for i, n in enumerate(known) if n is None]
    conf = {}
    if todo:
        rng = np.random.default_rng([ctx["seed"], int(node.min_id[1:]), w, len(layer)])
        res = confirm_minima(atoms, [cand[i][3] for i in todo], ev, config, led,
                             f"{node.min_id}|{layer}|{w}|confirm", rng=rng)  # fmt: skip
        conf = dict(zip(todo, res))
    led.close()
    # per path: place its minima and TSs, then let the stop counter observe it
    by_path = {}
    for i, c in enumerate(cand):
        by_path.setdefault(c[0], []).append(i)
    recs, stop_hit = [], False
    for k, it in enumerate(items):
        p = paths[k]
        rec = {"k": k, "label": it["label"], "status": p.status, "steps": len(p.frames),
               "forwards_path": p.spent, "mins": {}, "ts": []}  # fmt: skip
        placed = {}
        for i in by_path.get(k, []):
            c = cand[i]
            n = known[i]
            new = False
            if n is None:
                cf = conf.get(i) or {}
                if cf.get("status") == "confirmed":
                    n, new = mins.add(cf["positions"], cf["energy_eV"],
                                      f"{node.min_id}:{layer}:{it['label']}:{c[1]}",
                                      edges=cf["edges"])  # fmt: skip
            else:
                n.alias_sources.append(f"{node.min_id}:{layer}:{it['label']}:{c[1]}")
            placed[(c[1], c[2])] = None if n is None else n.min_id
            if c[1] == "end":
                rec["mins"]["end"] = {"min_id": placed[(c[1], c[2])], "new": new,
                                      "energy_eV": c[4], "bond_change": graph(c[5]) != g0,
                                      "confirmation": (conf.get(i) or {}).get("status")}  # fmt: skip
        for q, wr in enumerate(win_of.get(k, [])):
            ci = wr["ci"]
            t = {"status": "converged_candidate" if ci["ci_status"] == "converged"
                 else f"window:{ci['ci_status']}", "energy_eV": ci["ci_energy_eV"],
                 "forwards": ci["ci_forwards"]}  # fmt: skip
            if ci["ci_status"] == "converged":
                sd = wr["sides"]
                link = ("side_unconverged" if not all(s.converged for s in sd)
                        else "connected" if graph(sd[0].edges) != graph(sd[1].edges)
                        else "same_basin")  # fmt: skip
                sides = [placed.get((f"side{q}", si)) for si in (0, 1)]
                node_t, new_t = tss.add(
                    ci["ci_positions"], ci["ci_energy_eV"],
                    min_sides=sides if all(sides) else None, link_status=link,
                    source_exp=node.min_id, source_layer=layer, source_label=it["label"],
                    window_frames=wr.get("window_frames"),
                )  # fmt: skip
                t.update(ts_id=node_t.ts_id, new=new_t, link=link, sides=sides,
                         side_step_used=wr.get("side_step_used"))  # fmt: skip
            rec["ts"].append(t)
        recs.append(rec)
        if stop.observe(mins):
            stop_hit = True
    return recs, {"wave": w, "layer": layer, "paths": len(items), "forwards": led.spent,
                  "bond_changing": len(sel), "wall_s": round(time.monotonic() - t0, 1)}, stop_hit  # fmt: skip


# --- main ---------------------------------------------------------------------------


def main():
    args = parse()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    ev = R.make_evaluator(None, args.evaluator)  # before anything initialises torch CUDA
    system = SYSTEMS[args.system]
    config = make_config(system)
    atoms, _ = make_atoms(system, config)
    run = Path(args.import_gen0)
    manifest = json.loads((run / "manifest.json").read_text())
    seed = args.seed if args.seed is not None else int(manifest["args"]["seed"])
    base = manifest["path_settings"]
    gamma = float(base["gamma_kJ"])
    settings = {"U1": PathSettings(**base),
                "U2": PathSettings(**{**base, "gamma_kJ": gamma * args.u2_gamma_mult})}  # fmt: skip
    layers = [x.strip() for x in args.layers.split(",") if x.strip()]
    if any(x not in settings for x in layers):
        raise SystemExit(f"--layers: U1 / U2, got {layers}")
    (out / "manifest.json").write_text(json.dumps({
        "args": vars(args), "seed": seed, "host": socket.gethostname(),
        "gen0_manifest": str(run / "manifest.json"),
        "gamma_kJ": {k: v.gamma_kJ for k, v in settings.items()},
    }, indent=1) + "\n")  # fmt: skip

    state = load_network(out, atoms.numbers, config)
    if state is None:
        mins, tss = MinTable(atoms.numbers, config), TsTable(atoms.numbers, config)
        info = import_gen0(run, atoms, config, mins, tss)
        stop = StopCounter(len(atoms))
        stop.observe(mins)
        step = 0
        save_network(out, mins, tss, stop, step)
        (out / "gen0_import.json").write_text(json.dumps(info, indent=1) + "\n")
        print(f"gen0 import {json.dumps(info)} ({time.monotonic() - t0:.0f} s)", flush=True)
    else:
        mins, tss, stop, step = state
        print(f"resume: {len(mins)} MINs, {len(tss)} TSs, step {step}", flush=True)
    ref = min(n.energy_eV for n in mins.nodes if n.source.startswith("gen0_reactant"))
    ref_ids = {n.identity for n in mins.nodes if n.source.startswith("gen0_reactant")}
    ctx = {"atoms": atoms, "config": config, "ev": ev, "args": args, "mins": mins, "tss": tss,
           "stop": stop, "out": out, "settings": settings, "seed": seed}  # fmt: skip
    nav = out / "navigation.jsonl"
    reason = None
    expansions = sum(1 for n in mins.nodes if n.expansion_done and n.selected_step not in (None, -1))
    while reason is None:
        if args.max_expansions and expansions >= args.max_expansions:
            reason = "max_expansions"
            break
        if args.grrm_stop and stop.since >= stop.p_limit:
            reason = "grrm17_stop"
            break
        forced = [m for m in args.force_expand.split(",") if m]
        pend = [m for m in forced if not mins.get(m).expansion_done]
        if pend and not any(n.selected_step is not None and not n.expansion_done
                            for n in mins.nodes):  # fmt: skip
            pick = {"min_id": pend[0], "tier": "forced", "step": step}
        else:
            pick = None
        pick = pick or select_next(mins, seed=seed, step=step, ref_energy_eV=ref,
                           species_cap_eV=args.species_cap,
                           expand_complex=bool(args.expand_complex), ts_table=tss,
                           nav=args.nav, ref_identities=ref_ids)  # fmt: skip
        if pick is None:
            reason = "nothing_to_expand"
            break
        node = mins.get(pick["min_id"])
        if pick["tier"] != "resume":
            node.selected_step = step
            save_network(out, mins, tss, stop, step)
        with open(nav, "a", encoding="utf-8") as fh:
            fh.write(json.dumps({**pick, "energy_eV": node.energy_eV,
                                 "identity": node.identity}) + "\n")  # fmt: skip
        print(f"[step {step}] expand {node.min_id} ({pick['tier']}, E {node.energy_eV:.3f}, "
              f"source {node.source})", flush=True)  # fmt: skip
        exp = out / f"exp_{node.min_id}"
        exp.mkdir(exist_ok=True)
        ctx["exp"] = exp
        try:
            for layer in layers:
                items = (u1_items(node, atoms, config, seed) if layer == "U1"
                         else u2_items(node, atoms, config, seed, args.u2_perturb))  # fmt: skip
                if args.limit_paths:
                    items = items[: args.limit_paths]
                print(f"  {layer}: {len(items)} paths", flush=True)
                for w in range(0, (len(items) + args.wave - 1) // args.wave):
                    f = exp / f"{layer.lower()}wave_{w:04d}.json"
                    if f.exists():
                        continue
                    recs, summ, stop_hit = run_wave(
                        w, layer, items[w * args.wave : (w + 1) * args.wave], node, ctx
                    )
                    save_network(out, mins, tss, stop, step)
                    f.write_text(json.dumps(_jsonable({**summ, "spent_total": spent(out),
                                                       "paths": recs}), default=str) + "\n")  # fmt: skip
                    print(f"  {layer} wave {w}: {json.dumps(summ)} MINs {len(mins)} TSs "
                          f"{len(tss)} stop {stop.since}/{stop.p_limit}", flush=True)  # fmt: skip
                    if stop_hit and args.grrm_stop:
                        reason = "grrm17_stop"
                        break
                if reason:
                    break
        except BudgetExhausted:
            reason = "budget_exhausted"
        if reason is None:
            node.expansion_done = True
            node.expanded_layers = layers
            node.forwards_spent = spent(exp)
            expansions += 1
            step += 1
        save_network(out, mins, tss, stop, step)
    summary = {
        "stop": reason, "expansions": expansions, "mins": len(mins), "ts": len(tss),
        "single_component_mins": sum(n.n_components == 1 for n in mins.nodes),
        "species": len({n.identity for n in mins.nodes}),
        "ts_connected": sum(t.link_status == "connected" for t in tss.nodes),
        "forwards_gen1": spent(out), "wall_s": round(time.monotonic() - t0, 1),
    }  # fmt: skip
    (out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
