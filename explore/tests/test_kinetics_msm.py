"""CPU unit tests for explore.kinetics_msm."""

from __future__ import annotations

import numpy as np

from explore.kinetics_msm import (
    ChannelSpec,
    build_rate_matrix,
    chapman_kolmogorov_test,
    count_matrix,
    estimate_reversible_msm,
    implied_timescales,
    propagate_master_equation,
    tpt_committor_and_flux,
    tst_rate_s_inv,
)


def _simulate_markov(T: np.ndarray, n_traj: int, length: int, seed: int = 123):
    rng = np.random.default_rng(seed)
    n = T.shape[0]
    cdf = np.cumsum(T, axis=1)
    trajs = []
    for k in range(n_traj):
        s = k % n
        seq = np.empty(length, dtype=int)
        for t in range(length):
            seq[t] = s
            s = int(np.searchsorted(cdf[s], rng.random()))
            s = min(s, n - 1)
        trajs.append(seq)
    return trajs


def test_reversible_msm_its_ck_and_tpt_on_analytic_3state():
    # Exact reversible 3-state chain: 0 <-> 1 <-> 2 (state 1 is transition intermediate)
    # Detailed balance with pi = [0.4, 0.2, 0.4]
    T_true = np.array(
        [
            [0.90, 0.10, 0.00],
            [0.20, 0.50, 0.30],
            [0.00, 0.15, 0.85],
        ],
        dtype=float,
    )
    # Verify T_true is reversible: pi = [1/3, 1/6, 1/2]? Wait:
    # 0.10 * pi0 = 0.20 * pi1 -> pi0 = 2 pi1
    # 0.30 * pi1 = 0.15 * pi2 -> pi2 = 2 pi1
    # Wait: let's check: 0.10 * 0.4 = 0.04 = 0.20 * 0.2; 0.30 * 0.2 = 0.06 = 0.15 * 0.4! Exact!
    pi_true = np.array([0.4, 0.2, 0.4])
    assert np.allclose(pi_true[:, None] * T_true, pi_true[None, :] * T_true.T)

    # Exact eigenvalues and implied timescales (dt = 10 fs)
    eigs_true = np.sort(np.linalg.eigvals(T_true).real)[::-1]
    dt_fs = 10.0
    its_true = -dt_fs / np.log(eigs_true[1:])

    # Exact TPT forward committor for A={0}, B={2}:
    # q1 = 0.20*0 + 0.50*q1 + 0.30*1  => 0.50*q1 = 0.30 => q1 = 0.60
    q_exact = np.array([0.0, 0.6, 1.0])

    # Check exact TPT directly on T_true
    tpt_exact = tpt_committor_and_flux(T_true, pi_true, [0], [2], tau_fs=dt_fs)
    assert np.allclose(tpt_exact["q_plus"], q_exact, atol=1e-12)
    assert np.allclose(tpt_exact["q_minus"], 1.0 - q_exact, atol=1e-12)
    assert tpt_exact["total_flux"] > 0.0

    # Simulate finite trajectories and verify recovery
    dtrajs = _simulate_markov(T_true, n_traj=120, length=400, seed=2026)
    C1 = count_matrix(dtrajs, lag_steps=1, n_states=3)
    msm = estimate_reversible_msm(C1)
    assert msm.converged
    assert msm.detailed_balance_err < 1e-12
    assert np.allclose(msm.T_rev, T_true, atol=0.02)
    assert np.allclose(msm.pi, pi_true, atol=0.03)

    its = implied_timescales(dtrajs, [1, 2, 3], n_states=3, dt_fs=dt_fs, n_its=2)
    assert np.allclose(its["timescales_fs"][0], its_true, rtol=0.12)
    assert np.allclose(its["timescales_fs"][1], its_true, rtol=0.15)

    ck = chapman_kolmogorov_test(
        dtrajs,
        lag_steps=1,
        n_states=3,
        state_to_macro=np.array([0, 1, 2]),
        n_macro=3,
        multiples=(1, 2, 3),
        n_bootstrap=40,
        seed=7,
    )
    for mult in (1, 2, 3):
        diff = np.max(np.abs(ck["predicted"][mult] - ck["observed"][mult]))
        assert diff < 0.03

    tpt_est = tpt_committor_and_flux(msm.T_rev, msm.pi, [0], [2], tau_fs=dt_fs)
    assert abs(tpt_est["q_plus"][1] - 0.6) < 0.03


def test_master_equation_kinetic_to_thermodynamic_crossover():
    # R -> P2 (fast kinetic barrier 21 kcal/mol), P2 -> P4 (rearrangement barrier 18 kcal/mol),
    # P4 -> P2 (high reverse barrier 32 kcal/mol) at 384 K.
    states = ["R", "P2", "P4"]
    channels = [
        ChannelSpec("entry_hc", "R", barrier=21.4, product_probs={"P2": 1.0}),
        ChannelSpec("entry_boat", "R", barrier=26.8, product_probs={"P2": 0.56, "P4": 0.44}),
        ChannelSpec("rearr_fwd", "P2", barrier=18.0, product_probs={"P4": 1.0}),
        ChannelSpec("rearr_rev", "P4", barrier=32.0, product_probs={"P2": 1.0}),
    ]
    K = build_rate_matrix(states, channels, temp_K=384.0)
    # Columns must sum to 0
    assert np.allclose(K.sum(axis=0), 0.0, atol=1e-12)
    assert tst_rate_s_inv(21.4, 384.0) > tst_rate_s_inv(26.8, 384.0) > 0.0

    times = np.logspace(-6, 5, 30)
    p = propagate_master_equation(K, np.array([1.0, 0.0, 0.0]), times)
    assert np.allclose(p.sum(axis=1), 1.0, atol=1e-12)
    # At t = 1e5 s (~28 h), almost all population should have converted to P4
    assert p[-1, 2] > 0.99
    assert p[0, 0] > 0.99
