"""CPU unit tests for explore.kinetics_shoot."""

from __future__ import annotations

import numpy as np

from explore.kinetics_shoot import (
    TRANSITION_LABEL,
    BasinCatalog,
    ShotRequest,
    append_shot_records,
    first_entry_with_hysteresis,
    load_completed_keys,
    remove_rigid_body_motion,
    rescore_hysteresis,
    run_shooting_batch,
    sample_velocities,
    summarize_paired_shots,
    wilson_ci,
    zero_count_upper_bound,
)


def _double_well_force(x_batch: np.ndarray):
    """Analytic 3-atom double-well along bond (0,1) vs (1,2) in 3D.
    Atoms 0 and 2 are pinned weakly at (-1.5, 0, 0) and (+1.5, 0, 0);
    atom 1 moves in a symmetric double well along x: V(x1) = 0.4*(x1^2 - 0.5^2)^2 + 2*(y1^2 + z1^2).
    """
    x = np.asarray(x_batch, dtype=float)
    B = len(x)
    e = np.zeros(B, dtype=float)
    f = np.zeros_like(x)
    k_pin = 20.0
    p0 = np.array([-1.5, 0.0, 0.0])
    p2 = np.array([1.5, 0.0, 0.0])
    d0 = x[:, 0] - p0
    d2 = x[:, 2] - p2
    e += 0.5 * k_pin * (np.sum(d0 * d0, axis=1) + np.sum(d2 * d2, axis=1))
    f[:, 0] -= k_pin * d0
    f[:, 2] -= k_pin * d2

    x1 = x[:, 1, 0]
    y1 = x[:, 1, 1]
    z1 = x[:, 1, 2]
    a = 0.5
    c = 0.4
    e += c * (x1 * x1 - a * a) ** 2 + 2.0 * (y1 * y1 + z1 * z1)
    f[:, 1, 0] -= 4.0 * c * x1 * (x1 * x1 - a * a)
    f[:, 1, 1] -= 4.0 * y1
    f[:, 1, 2] -= 4.0 * z1
    return e, f


def test_rigid_body_removal_and_linear_molecule():
    rng = np.random.default_rng(42)
    masses = np.array([12.0, 16.0, 1.0, 12.0])
    pos = np.array(
        [[0.0, 0.0, 0.0], [1.2, 0.3, -0.2], [-0.5, 1.1, 0.4], [0.4, -0.8, 0.9]]
    )
    vs = sample_velocities(pos, masses, 384.0, 5, rng, remove_rotation=True)
    r_com = (masses[:, None] * pos).sum(0) / masses.sum()
    r = pos - r_com
    for v in vs:
        v_com = (masses[:, None] * v).sum(0) / masses.sum()
        L = np.sum(masses[:, None] * np.cross(r, v), axis=0)
        assert np.linalg.norm(v_com) < 1e-12
        assert np.linalg.norm(L) < 1e-12

    # Linear molecule (inertia has 1 zero eigenvalue) must not produce NaN
    pos_lin = np.array([[-1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    v_lin = remove_rigid_body_motion(pos_lin, rng.normal(size=(3, 3)), np.array([12.0, 12.0, 12.0]))
    assert np.all(np.isfinite(v_lin))


def test_hysteresis_and_stats():
    # dt_rec = 5 fs; transient spike of 1 frame in B00 should be ignored for 10 fs hysteresis
    seq = [TRANSITION_LABEL, "B00", TRANSITION_LABEL, "B01", "B01", "B01", "B00", "B00"]
    assert first_entry_with_hysteresis(seq, 5.0, 5.0) == ("B00", 10.0)
    assert first_entry_with_hysteresis(seq, 5.0, 10.0) == ("B01", 25.0)
    assert first_entry_with_hysteresis(seq, 5.0, 20.0) == (None, None)

    sens = rescore_hysteresis([seq], 5.0, (5.0, 10.0, 20.0))
    assert sens["5fs"] == {"B00": 1}
    assert sens["10fs"] == {"B01": 1}
    assert sens["20fs"] == {TRANSITION_LABEL: 1}

    lo, hi = wilson_ci(50, 100)
    assert 0.40 < lo < 0.50 < hi < 0.60
    assert abs(zero_count_upper_bound(100, 0.05) - (1.0 - 0.05 ** 0.01)) < 1e-12


def test_basin_catalog_and_shooting_nve_conservation(tmp_path):
    numbers = np.array([6, 1, 6])
    masses = np.array([12.0, 1.008, 12.0])
    # Left well: H bonded to C0 (dist 1.0 A); Right well: H bonded to C2 (dist 1.0 A)
    x_left = np.array([[-1.5, 0.0, 0.0], [-0.5, 0.0, 0.0], [1.5, 0.0, 0.0]])
    x_right = np.array([[-1.5, 0.0, 0.0], [0.5, 0.0, 0.0], [1.5, 0.0, 0.0]])
    x_ts = np.array([[-1.5, 0.0, 0.0], [0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])

    min_nodes = [
        {
            "min_id": "M0000",
            "identity": "left",
            "edges": [(0, 1)],
            "n_components": 2,
            "energy_eV": 0.0,
            "positions": x_left.tolist(),
        },
        {
            "min_id": "M0001",
            "identity": "right",
            "edges": [(1, 2)],
            "n_components": 2,
            "energy_eV": 0.0,
            "positions": x_right.tolist(),
        },
    ]
    cat = BasinCatalog.from_min_nodes(
        numbers, bond_scale=1.25, min_nodes=min_nodes, label_map={"left": "L", "right": "R"}
    )
    assert cat.classify_positions(x_left) == "L"
    assert cat.classify_positions(x_right) == "R"
    assert cat.classify_positions(x_ts) == TRANSITION_LABEL
    assert (0, 1) in cat.active_pairs and (1, 2) in cat.active_pairs

    reqs = [
        ShotRequest(start_id="TS0", shot_id=i, positions=x_ts, mode="paired")
        for i in range(6)
    ]
    res = run_shooting_batch(
        reqs,
        masses,
        cat,
        _double_well_force,
        temp_K=384.0,
        dt_fs=0.25,
        total_fs=80.0,
        record_every_fs=5.0,
        snapshot_every_fs=20.0,
        hysteresis_fs=10.0,
        seed=1234,
        remove_rotation=False,
    )
    assert len(res["records"]) == 12
    assert res["max_energy_drift_eV"] < 5e-3
    assert res["pair_dists"].shape[1] == 12
    assert res["final_positions"].shape == (12, 3, 3)

    summary = summarize_paired_shots(res["records"], reactant_basins={"L"})
    assert summary["TS0"]["n_pairs"] == 6
    assert sum(summary["TS0"]["classes"].values()) == 6

    # Resume persistence test
    jsonl = tmp_path / "shots.jsonl"
    append_shot_records(jsonl, res["records"])
    done = load_completed_keys(jsonl)
    assert done == {("TS0", i) for i in range(6)}
