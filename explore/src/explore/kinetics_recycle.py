"""Automatic CV construction, microstate binning, AFIR window-frame seeding,
and inverse-count trajectory recycling (design
docs/DESIGN_LINE2_NETWORK_AND_KINETICS_2026-12-15.md §2.2).

Pure numpy + ASE covalent radii; zero extra third-party dependencies.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from ase.data import covalent_radii

from .kinetics_shoot import TRANSITION_LABEL, BasinCatalog, ShotRequest


def active_dihedrals_from_edges(
    numbers,
    edge_sets: list[tuple[tuple[int, int], ...]],
    active_pairs: list[tuple[int, int]],
    *,
    max_dihedrals: int = 16,
) -> list[tuple[int, int, int, int]]:
    """Extract canonical heavy-atom 4-tuples (i, j, k, l) along bonded 3-edge
    paths touching at least one active heavy atom."""
    nums = np.asarray(numbers, dtype=int)
    n_atoms = len(nums)
    if not edge_sets or not active_pairs:
        return []
    union_e = set().union(*edge_sets)
    active_heavy = {a for i, j in active_pairs for a in (i, j) if nums[a] > 1}
    adj: dict[int, set[int]] = {a: set() for a in range(n_atoms)}
    for i, j in union_e:
        if nums[i] > 1 and nums[j] > 1:
            adj[i].add(j)
            adj[j].add(i)
    quads: set[tuple[int, int, int, int]] = set()
    for j in sorted(active_heavy):
        for k in sorted(adj[j]):
            if j >= k:
                continue
            for i in sorted(adj[j]):
                if i == k:
                    continue
                for l_atom in sorted(adj[k]):
                    if l_atom in (i, j):
                        continue
                    q = (i, j, k, l_atom)
                    rev = (l_atom, k, j, i)
                    quads.add(min(q, rev))
    return sorted(quads)[:max_dihedrals]


def _dihedral_sincos(positions: np.ndarray, quads: list[tuple[int, int, int, int]]) -> np.ndarray:
    """Compute [sin(theta), cos(theta)] for each quadruple across batch (B, N, 3)."""
    B = len(positions)
    if not quads:
        return np.zeros((B, 0), dtype=float)
    q = np.asarray(quads, dtype=int)
    p0 = positions[:, q[:, 0], :]
    p1 = positions[:, q[:, 1], :]
    p2 = positions[:, q[:, 2], :]
    p3 = positions[:, q[:, 3], :]
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = np.linalg.norm(b1, axis=2, keepdims=True)
    b1_unit = b1 / np.maximum(b1_norm, 1e-8)
    v = b0 - np.sum(b0 * b1_unit, axis=2, keepdims=True) * b1_unit
    w = b2 - np.sum(b2 * b1_unit, axis=2, keepdims=True) * b1_unit
    x = np.sum(v * w, axis=2)
    y = np.sum(np.cross(b1_unit, v) * w, axis=2)
    norm = np.maximum(np.hypot(x, y), 1e-8)
    sin_t = y / norm
    cos_t = x / norm
    return np.concatenate([sin_t, cos_t], axis=1)


class FeatureSpace:
    """Automatic smooth-contact + dihedral PCA collective-variable space."""

    def __init__(
        self,
        numbers,
        active_pairs: list[tuple[int, int]],
        active_dihedrals: list[tuple[int, int, int, int]] | None = None,
        *,
        r0_scale: float = 1.25,
        var_threshold: float = 0.95,
        max_dim: int = 10,
    ):
        self.numbers = np.asarray(numbers, dtype=int)
        self.active_pairs = list(active_pairs)
        self.active_dihedrals = list(active_dihedrals or [])
        self.r0_scale = float(r0_scale)
        self.var_threshold = float(var_threshold)
        self.max_dim = int(max_dim)
        self._r0 = np.array(
            [
                self.r0_scale * (covalent_radii[self.numbers[i]] + covalent_radii[self.numbers[j]])
                for i, j in self.active_pairs
            ],
            dtype=float,
        )
        self.mean_: np.ndarray | None = None
        self.std_: np.ndarray | None = None
        self.components_: np.ndarray | None = None
        self.explained_variance_ratio_: np.ndarray | None = None

    def raw_features(self, positions: np.ndarray) -> np.ndarray:
        """Compute raw feature matrix ``(B, D_raw)`` from ``(B, N, 3)`` coordinates."""
        pos = np.asarray(positions, dtype=float)
        if pos.ndim == 2:
            pos = pos[None, :, :]
        parts = []
        if self.active_pairs:
            idx_i = np.array([p[0] for p in self.active_pairs], dtype=int)
            idx_j = np.array([p[1] for p in self.active_pairs], dtype=int)
            r = np.linalg.norm(pos[:, idx_i, :] - pos[:, idx_j, :], axis=2)
            ratio = r / np.maximum(self._r0[None, :], 1e-6)
            contact = 1.0 / (1.0 + np.power(ratio, 6))
            parts.append(contact)
        if self.active_dihedrals:
            parts.append(_dihedral_sincos(pos, self.active_dihedrals))
        if not parts:
            return np.zeros((len(pos), 1), dtype=float)
        return np.concatenate(parts, axis=1)

    def fit(self, positions: np.ndarray) -> "FeatureSpace":
        raw = self.raw_features(positions)
        self.mean_ = raw.mean(axis=0)
        std = raw.std(axis=0)
        self.std_ = np.where(std > 1e-6, std, 1.0)
        z = (raw - self.mean_) / self.std_
        # SVD PCA
        _, s, vt = np.linalg.svd(z, full_matrices=False)
        var = s * s
        tot = float(var.sum())
        if tot <= 1e-12:
            k = min(len(vt), max(1, self.max_dim))
            self.components_ = vt[:k]
            self.explained_variance_ratio_ = np.ones(k) / k
        else:
            ratio = var / tot
            cum = np.cumsum(ratio)
            k = int(np.searchsorted(cum, self.var_threshold) + 1)
            k = max(1, min(k, self.max_dim, len(vt)))
            self.components_ = vt[:k]
            self.explained_variance_ratio_ = ratio[:k]
        return self

    def transform(self, positions: np.ndarray) -> np.ndarray:
        if self.mean_ is None or self.std_ is None or self.components_ is None:
            raise RuntimeError("FeatureSpace must be fit() before transform().")
        raw = self.raw_features(positions)
        z = (raw - self.mean_) / self.std_
        return z @ self.components_.T

    def fit_transform(self, positions: np.ndarray) -> np.ndarray:
        return self.fit(positions).transform(positions)


def kmeans_pp(
    X: np.ndarray,
    n_clusters: int,
    *,
    seed: int = 20261216,
    max_iter: int = 50,
    tol: float = 1e-5,
) -> tuple[np.ndarray, np.ndarray]:
    """Deterministic pure-numpy k-means++ clustering.

    Returns ``(centers, labels)`` where ``centers`` has shape ``(K, D)`` and
    ``labels`` has shape ``(N,)`` with integer cluster indices in ``[0, K)``.
    """
    data = np.asarray(X, dtype=float)
    n = len(data)
    if n == 0:
        return np.zeros((0, data.shape[1] if data.ndim == 2 else 0), dtype=float), np.zeros(
            0, dtype=int
        )
    k = max(1, min(int(n_clusters), n))
    rng = np.random.default_rng(int(seed))

    # k-means++ seeding
    centers = np.empty((k, data.shape[1]), dtype=float)
    first = int(rng.integers(0, n))
    centers[0] = data[first]
    min_d2 = np.sum((data - centers[0]) ** 2, axis=1)
    for c in range(1, k):
        tot = float(min_d2.sum())
        if tot <= 1e-15:
            idx = int(rng.integers(0, n))
        else:
            probs = min_d2 / tot
            idx = int(rng.choice(n, p=probs))
        centers[c] = data[idx]
        d2 = np.sum((data - centers[c]) ** 2, axis=1)
        min_d2 = np.minimum(min_d2, d2)

    labels = np.zeros(n, dtype=int)
    for _ in range(max_iter):
        # Assign to nearest center
        d2 = np.sum((data[:, None, :] - centers[None, :, :]) ** 2, axis=2)
        new_labels = np.argmin(d2, axis=1)
        new_centers = centers.copy()
        for c in range(k):
            mask = new_labels == c
            if np.any(mask):
                new_centers[c] = data[mask].mean(axis=0)
            else:
                # Re-seed empty cluster to farthest point from current centers
                farthest = int(np.argmax(d2[np.arange(n), new_labels]))
                new_centers[c] = data[farthest]
        shift = float(np.max(np.linalg.norm(new_centers - centers, axis=1)))
        centers = new_centers
        labels = new_labels
        if shift <= tol:
            break
    return centers, labels


def assign_microstates(X: np.ndarray, centers: np.ndarray) -> np.ndarray:
    """Assign each row of ``X`` to the nearest cluster center."""
    data = np.asarray(X, dtype=float)
    c = np.asarray(centers, dtype=float)
    d2 = np.sum((data[:, None, :] - c[None, :, :]) ** 2, axis=2)
    return np.argmin(d2, axis=1)


@dataclass
class FrameRecord:
    positions: np.ndarray
    basin: str
    time_fs: float
    traj_id: str
    traj_outcome: str  # e.g. "reactive", "recrossing_R_R", "timeout", "window"


def filter_transition_pool(
    frames: list[FrameRecord],
    *,
    deep_basin_cutoff_fs: float = 50.0,
    first_entry_by_traj: dict[str, float | None] | None = None,
) -> list[FrameRecord]:
    """Keep transition/boundary/recrossing/timeout frames and discard deep-basin
    frames that have already been settled inside a product basin for more than
    ``deep_basin_cutoff_fs``."""
    first_entry_by_traj = first_entry_by_traj or {}
    kept: list[FrameRecord] = []
    for fr in frames:
        if fr.basin == TRANSITION_LABEL or fr.basin.startswith("other:") or fr.basin == "pre_entry":
            kept.append(fr)
            continue
        t_enter = first_entry_by_traj.get(fr.traj_id)
        if t_enter is None or (fr.time_fs - t_enter) <= deep_basin_cutoff_fs:
            kept.append(fr)
    return kept if kept else list(frames)


def select_reseed_frames(
    frames: list[FrameRecord],
    feature_space: FeatureSpace,
    *,
    n_seeds: int,
    n_clusters: int = 40,
    seed: int = 20261216,
    wave_idx: int = 1,
    transition_boost: float = 1.0,
) -> tuple[list[ShotRequest], dict]:
    """Cluster pooled frames into microstates and sample ``n_seeds`` new single-shot
    origins with inverse-count weights ``w_s ~ c_s^{-1}``."""
    if not frames or n_seeds <= 0:
        return [], {"n_pool": 0, "n_occupied_clusters": 0, "counts": {}}
    pos = np.stack([fr.positions for fr in frames], axis=0)
    proj = feature_space.transform(pos)
    centers, labels = kmeans_pp(proj, n_clusters=n_clusters, seed=seed)
    K = len(centers)

    members: dict[int, list[int]] = {c: [] for c in range(K)}
    for idx, lab in enumerate(labels):
        members[int(lab)].append(idx)

    occupied = [c for c in range(K) if members[c]]
    counts = np.array([len(members[c]) for c in occupied], dtype=float)
    weights = 1.0 / np.maximum(counts, 1.0)
    if transition_boost != 1.0:
        for pos_i, c in enumerate(occupied):
            has_trans = any(
                frames[j].basin == TRANSITION_LABEL or frames[j].basin == "pre_entry"
                for j in members[c]
            )
            if has_trans:
                weights[pos_i] *= float(transition_boost)
    probs = weights / weights.sum()

    rng = np.random.default_rng([int(seed), int(wave_idx)])
    chosen_clusters = rng.choice(occupied, size=int(n_seeds), replace=True, p=probs)
    requests: list[ShotRequest] = []
    outcome_sources: dict[str, int] = {}
    for k, c in enumerate(chosen_clusters):
        c_int = int(c)
        f_idx = int(rng.choice(members[c_int]))
        fr = frames[f_idx]
        outcome_sources[fr.traj_outcome] = outcome_sources.get(fr.traj_outcome, 0) + 1
        requests.append(
            ShotRequest(
                start_id=f"recycle_w{wave_idx}_s{c_int:02d}",
                shot_id=k,
                positions=np.asarray(fr.positions, dtype=float).copy(),
                mode="single",
                source=f"recycle:w{wave_idx}:c{c_int}:from={fr.traj_id}:t={fr.time_fs:g}:{fr.traj_outcome}",
            )
        )

    info = {
        "n_pool": len(frames),
        "n_clusters": K,
        "n_occupied_clusters": len(occupied),
        "min_cluster_count": int(counts.min()) if len(counts) else 0,
        "max_cluster_count": int(counts.max()) if len(counts) else 0,
        "selected_by_outcome": outcome_sources,
        "centers": centers,
    }
    return requests, info


def extract_window_seeds(
    ts_nodes,
    catalog: BasinCatalog,
    *,
    exclude_basin_cores: bool = True,
) -> list[dict]:
    """Extract non-basin-core AFIR ``window_frames`` from TS nodes for Wave 0 seeding."""
    seeds = []
    for node in ts_nodes:
        d = node if isinstance(node, dict) else node.__dict__
        ts_id = str(d["ts_id"])
        wframes = d.get("window_frames")
        if not wframes:
            continue
        for idx, frame in enumerate(wframes):
            pos = np.asarray(frame, dtype=float)
            lab = catalog.classify_positions(pos)
            if exclude_basin_cores and lab != TRANSITION_LABEL:
                continue
            seeds.append(
                {
                    "start_id": f"{ts_id}_wf{idx:02d}",
                    "ts_id": ts_id,
                    "frame_idx": idx,
                    "basin": lab,
                    "positions": pos,
                }
            )
    return seeds
