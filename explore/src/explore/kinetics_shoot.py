"""General multi-basin E/F-only NVE shooting engine (design
docs/DESIGN_LINE2_NETWORK_AND_KINETICS_2026-12-15.md §2.1).

Strictly E/F-only during dynamics (no Hessian calls). Builds basin cores
automatically from a network's ``min_table`` (unique bond-graph species), runs
batched Velocity-Verlet NVE trajectories with Maxwell-Boltzmann velocities
(COM linear + rigid-body angular momentum removed), detects first basin entry
with configurable online hysteresis while continuing to ``total_fs``, and
records compact observables + sparse 3D snapshots for trajectory recycling and
MSM/TPT analysis.
"""

from __future__ import annotations

import json
import math
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
from ase import units

from .afir_batch import edges_of
from .afir_network import components

TRANSITION_LABEL = "transition"


def _canon_edges(edges) -> tuple[tuple[int, int], ...]:
    return tuple(sorted((min(int(i), int(j)), max(int(i), int(j))) for i, j in edges))


def _component_of_atom(n_atoms: int, edges) -> list[int]:
    parent = list(range(n_atoms))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i, j in edges:
        parent[find(int(i))] = find(int(j))
    roots = {}
    comp = []
    for a in range(n_atoms):
        r = find(a)
        if r not in roots:
            roots[r] = len(roots)
        comp.append(roots[r])
    return comp


@dataclass
class BasinSpec:
    basin_id: str
    identity: str
    edges: tuple[tuple[int, int], ...]
    n_components: int
    min_energy_eV: float
    min_ids: list[str] = field(default_factory=list)
    d_R: float | None = None
    cross_pairs: list[tuple[int, int]] = field(default_factory=list)


class BasinCatalog:
    """Automatic basin-core classifier built from ``min_table`` nodes."""

    def __init__(
        self,
        numbers,
        bond_scale: float,
        basins: list[BasinSpec],
        *,
        active_pairs: list[tuple[int, int]] | None = None,
    ):
        self.numbers = np.asarray(numbers, dtype=int)
        self.bond_scale = float(bond_scale)
        self.basins = list(basins)
        self.by_id = {b.basin_id: b for b in self.basins}
        self._by_edges = {b.edges: b for b in self.basins}
        self.active_pairs = list(active_pairs or [])

    @classmethod
    def from_min_nodes(
        cls,
        numbers,
        bond_scale: float,
        min_nodes,
        *,
        d_R_override: dict[str, float] | None = None,
        label_map: dict[str, str] | None = None,
    ) -> "BasinCatalog":
        """Aggregate ``MinNode`` objects (or dicts) by canonical bond graph."""
        n_atoms = len(numbers)
        grouped: dict[tuple[tuple[int, int], ...], list] = {}
        for node in min_nodes:
            d = node if isinstance(node, dict) else node.__dict__
            e = _canon_edges(d["edges"])
            grouped.setdefault(e, []).append(d)

        all_edge_sets = list(grouped.keys())
        changing_pairs: set[tuple[int, int]] = set()
        if all_edge_sets:
            union_e = set().union(*all_edge_sets)
            inter_e = set(all_edge_sets[0]).intersection(*all_edge_sets[1:])
            changing_pairs = union_e - inter_e

        # Order basins deterministically by lowest member energy
        ordered = sorted(
            grouped.items(),
            key=lambda kv: (min(float(m["energy_eV"]) for m in kv[1]), kv[0]),
        )
        basins: list[BasinSpec] = []
        d_R_override = d_R_override or {}
        label_map = label_map or {}
        for idx, (e_tuple, members) in enumerate(ordered):
            low = min(members, key=lambda m: float(m["energy_eV"]))
            ident = str(low.get("identity", f"sp{idx:02d}"))
            n_comp = int(low.get("n_components", components(n_atoms, e_tuple)))
            bid = label_map.get(ident) or (f"R{idx:02d}" if n_comp > 1 else f"B{idx:02d}")
            cross_pairs: list[tuple[int, int]] = []
            d_r_val = d_R_override.get(bid, d_R_override.get(ident))
            if n_comp > 1:
                comp = _component_of_atom(n_atoms, e_tuple)
                cross_pairs = sorted(
                    p for p in changing_pairs if comp[p[0]] != comp[p[1]]
                )
                if not cross_pairs:
                    # Fallback: all cross-component heavy-atom pairs
                    heavy = [a for a in range(n_atoms) if int(numbers[a]) > 1]
                    cross_pairs = [
                        (a, b)
                        for ii, a in enumerate(heavy)
                        for b in heavy[ii + 1 :]
                        if comp[a] != comp[b]
                    ]
                if d_r_val is None and cross_pairs:
                    # Auto-estimate d_R from the minimum cross-pair distance across
                    # this complex's minima (slightly conservative: 0.95 * median min-dist)
                    dists = []
                    for m in members:
                        pos = np.asarray(m["positions"], dtype=float)
                        dmin = min(
                            float(np.linalg.norm(pos[i] - pos[j])) for i, j in cross_pairs
                        )
                        dists.append(dmin)
                    if dists:
                        d_r_val = float(0.95 * np.median(dists))
            basins.append(
                BasinSpec(
                    basin_id=bid,
                    identity=ident,
                    edges=e_tuple,
                    n_components=n_comp,
                    min_energy_eV=float(low["energy_eV"]),
                    min_ids=[str(m["min_id"]) for m in members],
                    d_R=d_r_val,
                    cross_pairs=cross_pairs,
                )
            )
        active = active_pairs_from_edges(numbers, all_edge_sets)
        return cls(numbers, bond_scale, basins, active_pairs=active)

    def classify_positions(
        self,
        positions: np.ndarray,
        *,
        d_R_scale: float = 1.0,
        detail_other: bool = False,
    ) -> str:
        """Classify a single frame (N, 3) into a basin_id or TRANSITION_LABEL."""
        pos = np.asarray(positions, dtype=float)
        e = _canon_edges(edges_of(self.numbers, pos, self.bond_scale))
        b = self._by_edges.get(e)
        if b is None:
            if detail_other:
                return f"other:{len(e)}"
            return TRANSITION_LABEL
        if b.n_components > 1 and b.d_R is not None and b.cross_pairs:
            dmin = min(
                float(np.linalg.norm(pos[i] - pos[j])) for i, j in b.cross_pairs
            )
            if dmin < b.d_R * d_R_scale:
                return TRANSITION_LABEL
        return b.basin_id

    def classify_batch(
        self,
        positions_batch: np.ndarray,
        *,
        d_R_scale: float = 1.0,
        detail_other: bool = False,
    ) -> list[str]:
        return [
            self.classify_positions(x, d_R_scale=d_R_scale, detail_other=detail_other)
            for x in positions_batch
        ]


def active_pairs_from_edges(
    numbers,
    edge_sets: list[tuple[tuple[int, int], ...]],
    *,
    include_one_hop_heavy: bool = True,
    max_pairs: int = 128,
) -> list[tuple[int, int]]:
    """Extract all bond-changing atom pairs plus 1-hop heavy-atom contacts."""
    nums = np.asarray(numbers, dtype=int)
    n_atoms = len(nums)
    if not edge_sets:
        return []
    union_e: set[tuple[int, int]] = set().union(*edge_sets)
    inter_e: set[tuple[int, int]] = set(edge_sets[0]).intersection(*edge_sets[1:])
    changing = sorted(union_e - inter_e)
    pairs: list[tuple[int, int]] = list(changing)
    seen = set(pairs)
    if include_one_hop_heavy and changing:
        active_atoms = {a for i, j in changing for a in (i, j) if nums[a] > 1}
        adj: dict[int, set[int]] = {a: set() for a in range(n_atoms)}
        for i, j in union_e:
            adj[i].add(j)
            adj[j].add(i)
        one_hop = sorted(
            {
                (min(a, b), max(a, b))
                for a in active_atoms
                for b in adj[a]
                if nums[b] > 1 and a != b
            }
            | {
                (min(a, b), max(a, b))
                for a in active_atoms
                for b in active_atoms
                if a < b
            }
        )
        for p in one_hop:
            if p not in seen and len(pairs) < max_pairs:
                seen.add(p)
                pairs.append(p)
    if not pairs:
        # Single-species fallback: heavy-atom bonded pairs
        pairs = sorted(
            (i, j) for i, j in union_e if nums[i] > 1 and nums[j] > 1
        )[:max_pairs]
    return pairs


def remove_rigid_body_motion(
    positions: np.ndarray, velocities: np.ndarray, masses: np.ndarray
) -> np.ndarray:
    """Remove center-of-mass linear velocity and rigid-body angular velocity."""
    pos = np.asarray(positions, dtype=float)
    vel = np.asarray(velocities, dtype=float).copy()
    m = np.asarray(masses, dtype=float)
    mtot = float(m.sum())
    r_com = (m[:, None] * pos).sum(axis=0) / mtot
    v_com = (m[:, None] * vel).sum(axis=0) / mtot
    vel -= v_com[None, :]
    r = pos - r_com[None, :]
    L = np.sum(m[:, None] * np.cross(r, vel), axis=0)
    # Inertia tensor I = sum m_i (|r_i|^2 E - r_i r_i^T)
    r2 = np.sum(r * r, axis=1)
    inertia = np.sum(m * r2) * np.eye(3) - (r.T * m) @ r
    # Guard against linear / single-atom molecules via eigendecomposition
    w, u = np.linalg.eigh(inertia)
    inv_w = np.where(w > 1e-8, 1.0 / np.where(w > 1e-8, w, 1.0), 0.0)
    omega = u @ (inv_w * (u.T @ L))
    vel -= np.cross(omega[None, :], r)
    return vel


def sample_velocities(
    positions: np.ndarray,
    masses: np.ndarray,
    temp_K: float,
    n_samples: int,
    rng: np.random.Generator,
    *,
    remove_rotation: bool = True,
) -> np.ndarray:
    """Draw ``(n_samples, N, 3)`` Maxwell-Boltzmann velocities in ASE units."""
    m = np.asarray(masses, dtype=float)
    kT = units.kB * float(temp_K)
    sig = np.sqrt(kT / m)[None, :, None]
    v = rng.normal(size=(int(n_samples), len(m), 3)) * sig
    for k in range(int(n_samples)):
        if remove_rotation:
            v[k] = remove_rigid_body_motion(positions, v[k], m)
        else:
            v[k] -= (m[:, None] * v[k]).sum(axis=0, keepdims=True) / m.sum()
    return v


def first_entry_with_hysteresis(
    basin_seq: list[str],
    dt_rec_fs: float,
    hysteresis_fs: float,
    *,
    transition_label: str = TRANSITION_LABEL,
) -> tuple[str | None, float | None]:
    """Return ``(basin_id, entry_time_fs)`` once ``basin_id != transition_label``
    holds consecutively for at least ``hysteresis_fs``."""
    need = max(1, int(math.ceil(float(hysteresis_fs) / float(dt_rec_fs) - 1e-9)))
    cur: str | None = None
    run = 0
    for idx, lab in enumerate(basin_seq):
        if lab == transition_label or lab.startswith("other:"):
            cur, run = None, 0
            continue
        if lab == cur:
            run += 1
        else:
            cur, run = lab, 1
        if run >= need:
            return cur, float((idx + 1) * dt_rec_fs)
    return None, None


def rescore_hysteresis(
    basin_sequences: list[list[str]],
    dt_rec_fs: float,
    hysteresis_list: tuple[float, ...] = (5.0, 10.0, 20.0),
) -> dict[str, dict[str, int]]:
    """Post-hoc sensitivity table of first-entry counts across hysteresis windows."""
    out: dict[str, dict[str, int]] = {}
    for h in hysteresis_list:
        c = Counter()
        for seq in basin_sequences:
            b, _ = first_entry_with_hysteresis(seq, dt_rec_fs, h)
            c[b if b is not None else TRANSITION_LABEL] += 1
        out[f"{h:g}fs"] = dict(sorted(c.items()))
    return out


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Two-sided Wilson score confidence interval (default 95%)."""
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)
    return (max(0.0, center - half), min(1.0, center + half))


def zero_count_upper_bound(n: int, alpha: float = 0.05) -> float:
    """Exact one-sided (1 - alpha) upper bound when 0 events are observed in n trials."""
    if n <= 0:
        return 1.0
    return float(1.0 - alpha ** (1.0 / n))


@dataclass
class ShotRequest:
    start_id: str
    shot_id: int
    positions: np.ndarray
    mode: str = "paired"  # "paired" (+v/-v) or "single" (+v)
    source: str = ""


def _compute_pair_dists(x_batch: np.ndarray, pairs: list[tuple[int, int]]) -> np.ndarray:
    if not pairs:
        return np.zeros((len(x_batch), 0), dtype=np.float32)
    idx_i = np.array([p[0] for p in pairs], dtype=int)
    idx_j = np.array([p[1] for p in pairs], dtype=int)
    diff = x_batch[:, idx_i, :] - x_batch[:, idx_j, :]
    return np.linalg.norm(diff, axis=2).astype(np.float32)


def run_shooting_batch(
    requests: list[ShotRequest],
    masses: np.ndarray,
    catalog: BasinCatalog,
    force_fn: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]],
    *,
    temp_K: float = 384.0,
    dt_fs: float = 0.5,
    total_fs: float = 500.0,
    record_every_fs: float = 5.0,
    snapshot_every_fs: float = 25.0,
    hysteresis_fs: float = 10.0,
    seed: int = 20261216,
    remove_rotation: bool = True,
    pre_entry_window_fs: float = 20.0,
    progress_cb: Callable[[int, int], None] | None = None,
) -> dict:
    """Run a batch of NVE shooting trajectories (strictly E/F-only).

    Returns a dictionary containing:
      - ``records``: per-trajectory metadata & outcomes (one per half-trajectory)
      - ``pair_dists``: float32 array ``(n_rec, B, n_pairs)``
      - ``basin_seqs``: list of length ``B`` of basin labels at each recorded frame
      - ``e_pot``, ``e_kin``, ``e_tot``: float32 arrays ``(n_rec, B)``
      - ``snapshots``: list of dicts with sparse 3D coordinates (every
        ``snapshot_every_fs`` + pre-entry window + final frame) for recycling
      - ``final_positions``: float32 array ``(B, N, 3)``
      - ``max_energy_drift_eV``: float
      - ``hysteresis_sensitivity``: 5/10/20 fs sensitivity counts
    """
    if not requests:
        return {
            "records": [],
            "pair_dists": np.zeros((0, 0, len(catalog.active_pairs)), dtype=np.float32),
            "basin_seqs": [],
            "e_pot": np.zeros((0, 0), dtype=np.float32),
            "e_kin": np.zeros((0, 0), dtype=np.float32),
            "e_tot": np.zeros((0, 0), dtype=np.float32),
            "snapshots": [],
            "final_positions": np.zeros((0, len(masses), 3), dtype=np.float32),
            "max_energy_drift_eV": 0.0,
            "hysteresis_sensitivity": {},
        }

    m = np.asarray(masses, dtype=float)
    x_list, v_list, meta = [], [], []
    for req in requests:
        rng = np.random.default_rng([int(seed), hash(req.start_id) & 0xFFFFFFFF, int(req.shot_id)])
        v0 = sample_velocities(
            req.positions, m, temp_K, 1, rng, remove_rotation=remove_rotation
        )[0]
        signs = (+1, -1) if req.mode == "paired" else (+1,)
        for sgn in signs:
            x_list.append(np.asarray(req.positions, dtype=float).copy())
            v_list.append(float(sgn) * v0)
            meta.append(
                {
                    "start_id": req.start_id,
                    "shot_id": int(req.shot_id),
                    "sign": int(sgn),
                    "mode": req.mode,
                    "source": req.source,
                }
            )

    x = np.stack(x_list, axis=0)  # (B, N, 3)
    v = np.stack(v_list, axis=0)  # (B, N, 3)
    B = len(x)
    dt = float(dt_fs) * units.fs
    steps = max(1, int(round(float(total_fs) / float(dt_fs))))
    rec_every = max(1, int(round(float(record_every_fs) / float(dt_fs))))
    snap_every = max(1, int(round(float(snapshot_every_fs) / float(dt_fs))))
    dt_rec_actual = rec_every * float(dt_fs)
    need_hyst = max(1, int(math.ceil(float(hysteresis_fs) / dt_rec_actual - 1e-9)))
    pre_slots = max(1, int(math.ceil(float(pre_entry_window_fs) / dt_rec_actual)))

    e, f = force_fn(x)
    e = np.asarray(e, dtype=float)
    f = np.asarray(f, dtype=float)
    ekin0 = 0.5 * np.sum(m[None, :, None] * v * v, axis=(1, 2))
    etot0 = e + ekin0

    pair_dists_rec = []
    e_pot_rec = []
    e_kin_rec = []
    e_tot_rec = []
    basin_seqs: list[list[str]] = [[] for _ in range(B)]

    # Online hysteresis & pre-entry ring buffer
    cur_lab: list[str | None] = [None] * B
    run_len = [0] * B
    first_basin: list[str | None] = [None] * B
    first_time_fs: list[float | None] = [None] * B
    ring_buf: list[list[tuple[float, np.ndarray]]] = [[] for _ in range(B)]
    snapshots: list[list[tuple[float, str, np.ndarray]]] = [[] for _ in range(B)]

    # Record initial t=0 snapshot as starting point
    init_labs = catalog.classify_batch(x)
    for b in range(B):
        snapshots[b].append((0.0, init_labs[b], x[b].astype(np.float32).copy()))

    for step in range(1, steps + 1):
        v += 0.5 * dt * f / m[None, :, None]
        x += dt * v
        e, f = force_fn(x)
        e = np.asarray(e, dtype=float)
        f = np.asarray(f, dtype=float)
        v += 0.5 * dt * f / m[None, :, None]

        if step % rec_every == 0 or step == steps:
            t_fs = step * float(dt_fs)
            ekin = 0.5 * np.sum(m[None, :, None] * v * v, axis=(1, 2))
            etot = e + ekin
            pair_dists_rec.append(_compute_pair_dists(x, catalog.active_pairs))
            e_pot_rec.append(e.astype(np.float32))
            e_kin_rec.append(ekin.astype(np.float32))
            e_tot_rec.append(etot.astype(np.float32))
            labs = catalog.classify_batch(x)
            for b in range(B):
                lab = labs[b]
                basin_seqs[b].append(lab)
                if first_basin[b] is None:
                    ring_buf[b].append((t_fs, x[b].astype(np.float32).copy()))
                    if len(ring_buf[b]) > pre_slots + need_hyst:
                        ring_buf[b].pop(0)
                    if lab == TRANSITION_LABEL or lab.startswith("other:"):
                        cur_lab[b], run_len[b] = None, 0
                    elif lab == cur_lab[b]:
                        run_len[b] += 1
                    else:
                        cur_lab[b], run_len[b] = lab, 1
                    if run_len[b] >= need_hyst:
                        first_basin[b] = cur_lab[b]
                        first_time_fs[b] = t_fs
                        # Persist pre-entry frames into snapshots
                        for rt, rx in ring_buf[b]:
                            snapshots[b].append((rt, "pre_entry", rx))
                        ring_buf[b].clear()
                if step % snap_every == 0 or step == steps:
                    snapshots[b].append((t_fs, lab, x[b].astype(np.float32).copy()))

        if progress_cb is not None and (step % 200 == 0 or step == steps):
            progress_cb(step, steps)

    etot1 = e + 0.5 * np.sum(m[None, :, None] * v * v, axis=(1, 2))
    drifts = np.abs(etot1 - etot0)

    records = []
    for b in range(B):
        rec = dict(meta[b])
        rec["first_basin"] = first_basin[b]
        rec["first_time_fs"] = first_time_fs[b]
        rec["final_basin"] = basin_seqs[b][-1] if basin_seqs[b] else TRANSITION_LABEL
        rec["energy_drift_eV"] = float(drifts[b])
        rec["n_snapshots"] = len(snapshots[b])
        records.append(rec)

    return {
        "records": records,
        "pair_dists": np.stack(pair_dists_rec, axis=0),
        "basin_seqs": basin_seqs,
        "e_pot": np.stack(e_pot_rec, axis=0),
        "e_kin": np.stack(e_kin_rec, axis=0),
        "e_tot": np.stack(e_tot_rec, axis=0),
        "snapshots": snapshots,
        "final_positions": x.astype(np.float32),
        "max_energy_drift_eV": float(drifts.max()) if B else 0.0,
        "hysteresis_sensitivity": rescore_hysteresis(basin_seqs, dt_rec_actual),
    }


def summarize_paired_shots(
    records: list[dict],
    *,
    reactant_basins: set[str] | None = None,
) -> dict:
    """Group paired (+1/-1) shots by ``(start_id, shot_id)`` into 5-class
    conservation statistics + Wilson CIs and zero-count upper bounds."""
    by_start: dict[str, dict[int, dict[int, dict]]] = {}
    for r in records:
        if r.get("mode") != "paired":
            continue
        by_start.setdefault(r["start_id"], {}).setdefault(int(r["shot_id"]), {})[
            int(r["sign"])
        ] = r

    reactants = set(reactant_basins or set())
    summary = {}
    for sid, shots in sorted(by_start.items()):
        pair_counts = Counter()
        classes = Counter()
        product_counts = Counter()
        n_pairs = 0
        for sh_id, halves in sorted(shots.items()):
            if 1 not in halves or -1 not in halves:
                continue
            n_pairs += 1
            a = halves[1]["first_basin"] or TRANSITION_LABEL
            b = halves[-1]["first_basin"] or TRANSITION_LABEL
            pair_key = " | ".join(sorted((a, b)))
            pair_counts[pair_key] += 1
            if a == TRANSITION_LABEL or b == TRANSITION_LABEL:
                classes["timeout_undecided"] += 1
            elif a.startswith("other:") or b.startswith("other:"):
                classes["other_new_channel"] += 1
            elif a == b:
                if a in reactants:
                    classes["recrossing_R_R"] += 1
                else:
                    classes["recrossing_P_P"] += 1
            else:
                classes["reactive"] += 1
                if reactants:
                    if a in reactants and b not in reactants:
                        product_counts[b] += 1
                    elif b in reactants and a not in reactants:
                        product_counts[a] += 1
                    else:
                        product_counts[pair_key] += 1
                else:
                    product_counts[pair_key] += 1

        n_prod = sum(product_counts.values())
        branching = {}
        for pk, cnt in sorted(product_counts.items()):
            lo, hi = wilson_ci(cnt, n_prod)
            branching[pk] = {
                "count": int(cnt),
                "fraction": float(cnt / n_prod) if n_prod else 0.0,
                "wilson_95": [round(lo, 4), round(hi, 4)],
            }
        summary[sid] = {
            "n_pairs": n_pairs,
            "classes": dict(classes),
            "pairs": dict(pair_counts),
            "reactive_branching": branching,
            "zero_count_95_upper": round(zero_count_upper_bound(n_prod), 4)
            if n_prod > 0
            else 1.0,
        }
    return summary


def load_completed_keys(jsonl_path: Path) -> set[tuple[str, int]]:
    """Load already-completed ``(start_id, shot_id)`` keys from ``shots.jsonl``."""
    p = Path(jsonl_path)
    if not p.exists():
        return set()
    done: set[tuple[str, int]] = set()
    for line in p.read_text().splitlines():
        if not line.strip():
            continue
        r = json.loads(line)
        done.add((str(r["start_id"]), int(r["shot_id"])))
    return done


def append_shot_records(jsonl_path: Path, records: list[dict]) -> None:
    p = Path(jsonl_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("a", encoding="utf-8") as fh:
        for r in records:
            fh.write(json.dumps(r) + "\n")
