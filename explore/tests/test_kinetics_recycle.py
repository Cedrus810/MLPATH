"""CPU unit tests for explore.kinetics_recycle."""

from __future__ import annotations

import numpy as np

from explore.kinetics_recycle import (
    FeatureSpace,
    FrameRecord,
    active_dihedrals_from_edges,
    assign_microstates,
    extract_window_seeds,
    filter_transition_pool,
    kmeans_pp,
    select_reseed_frames,
)
from explore.kinetics_shoot import TRANSITION_LABEL, BasinCatalog


def test_feature_space_and_dihedrals():
    numbers = np.array([6, 6, 6, 6])
    edge_sets = [
        ((0, 1), (1, 2), (2, 3)),
        ((0, 1), (1, 2), (2, 3), (0, 3)),
    ]
    active_pairs = [(0, 3), (0, 1), (2, 3)]
    dih = active_dihedrals_from_edges(numbers, edge_sets, active_pairs)
    assert (0, 1, 2, 3) in dih

    rng = np.random.default_rng(7)
    base = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [1.5, 1.5, 0.0], [0.0, 1.5, 0.3]])
    frames = base[None, :, :] + 0.15 * rng.normal(size=(40, 4, 3))
    fs = FeatureSpace(numbers, active_pairs, dih, var_threshold=0.95, max_dim=6)
    Z = fs.fit_transform(frames)
    assert Z.shape[0] == 40
    assert 1 <= Z.shape[1] <= 6
    assert np.allclose(Z, fs.transform(frames))


def test_kmeans_and_inverse_count_sampling():
    # Two well-separated clusters: 100 frames in cluster A (basin), 4 frames in cluster B (sparse transition)
    numbers = np.array([6, 1, 6])
    rng = np.random.default_rng(99)
    pos_A = np.array([[-1.5, 0.0, 0.0], [-0.5, 0.0, 0.0], [1.5, 0.0, 0.0]])
    pos_B = np.array([[-1.5, 0.0, 0.0], [0.05, 0.0, 0.0], [1.5, 0.0, 0.0]])

    frames = []
    for i in range(100):
        frames.append(
            FrameRecord(
                positions=pos_A + 0.01 * rng.normal(size=(3, 3)),
                basin="L",
                time_fs=10.0,
                traj_id=f"a{i}",
                traj_outcome="recrossing_R_R",
            )
        )
    for i in range(4):
        frames.append(
            FrameRecord(
                positions=pos_B + 0.01 * rng.normal(size=(3, 3)),
                basin=TRANSITION_LABEL,
                time_fs=20.0,
                traj_id=f"b{i}",
                traj_outcome="timeout",
            )
        )

    fs = FeatureSpace(numbers, [(0, 1), (1, 2)], max_dim=2)
    fs.fit(np.stack([f.positions for f in frames], axis=0))
    proj = fs.transform(np.stack([f.positions for f in frames], axis=0))
    centers, labels = kmeans_pp(proj, n_clusters=2, seed=42)
    assert len(set(labels.tolist())) == 2
    assert np.array_equal(assign_microstates(proj, centers), labels)

    # With inverse-count weights w_s ~ 1/c_s, P(B) = (1/4) / (1/4 + 1/100) = 25/26 (~96.2%)
    reqs, info = select_reseed_frames(frames, fs, n_seeds=200, n_clusters=2, seed=42, wave_idx=1)
    assert len(reqs) == 200
    assert all(r.mode == "single" for r in reqs)
    n_timeout = info["selected_by_outcome"].get("timeout", 0)
    assert 175 <= n_timeout <= 200, f"expected ~192 sparse transition seeds, got {n_timeout}"


def test_filter_transition_pool_and_window_seeds():
    x_left = np.array([[-1.5, 0.0, 0.0], [-0.5, 0.0, 0.0], [1.5, 0.0, 0.0]])
    x_right = np.array([[-1.5, 0.0, 0.0], [0.5, 0.0, 0.0], [1.5, 0.0, 0.0]])
    x_ts = np.array([[-1.5, 0.0, 0.0], [0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])
    frames = [
        FrameRecord(x_ts, TRANSITION_LABEL, 10.0, "t0", "reactive"),
        FrameRecord(x_left, "L", 30.0, "t0", "reactive"),
        FrameRecord(x_left, "L", 120.0, "t0", "reactive"),  # deep basin (> 50 fs after entry at 20 fs)
    ]
    kept = filter_transition_pool(
        frames, deep_basin_cutoff_fs=50.0, first_entry_by_traj={"t0": 20.0}
    )
    assert len(kept) == 2
    assert all(f.time_fs < 100.0 for f in kept)

    cat = BasinCatalog.from_min_nodes(
        np.array([6, 1, 6]),
        1.25,
        [
            {"min_id": "M0", "identity": "L", "edges": [(0, 1)], "n_components": 2, "energy_eV": 0.0, "positions": x_left.tolist()},
            {"min_id": "M1", "identity": "R", "edges": [(1, 2)], "n_components": 2, "energy_eV": 0.0, "positions": x_right.tolist()},
        ],
    )
    ts_nodes = [{"ts_id": "T0000", "window_frames": [x_left.tolist(), x_ts.tolist(), x_right.tolist()]}]
    wseeds = extract_window_seeds(ts_nodes, cat, exclude_basin_cores=True)
    assert len(wseeds) == 1
    assert wseeds[0]["start_id"] == "T0000_wf01"
