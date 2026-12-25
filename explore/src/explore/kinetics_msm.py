"""Lightweight pure numpy/scipy MSM, TPT, and dynamic-corrected master equation
(design docs/DESIGN_LINE2_NETWORK_AND_KINETICS_2026-12-15.md §2.3).

Zero extra dependencies beyond numpy and scipy (compatible with frozen
``openmm_dev`` environment).

Layer 1 (fast fs-ps transition zone / bifurcation):
  - Lag-time count matrix C(tau) without cross-trajectory stitching
  - Largest strongly connected component (SCC)
  - Reversible MLE transition matrix T(tau) (Prinz et al. 2011 fixed-point)
  - Validation gates: Implied Timescales (ITS), Chapman-Kolmogorov (CK) with
    trajectory bootstrap CI, and discrete TPT forward committor & flux

Layer 2 (slow ms-h macroscopic selectivity):
  - Dynamic-corrected Eyring rate network k_{I->J} = sum_a k^TST * kappa * P_dyn
  - Exact matrix-exponential master equation p(t) = expm(K * t) p(0)
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import linalg
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

# Physical constants (CODATA 2018)
KB_J_K = 1.380649e-23
H_J_S = 6.62607015e-34
R_KCAL_MOL_K = 1.98720425864083e-3
KB_EV_K = 8.617333262e-5
EV_TO_KCAL_MOL = 23.06054783061903


def count_matrix(
    dtrajs: list[np.ndarray], lag_steps: int, n_states: int
) -> np.ndarray:
    """Count microstate transitions at ``lag_steps`` strictly within each trajectory."""
    lag = int(lag_steps)
    if lag <= 0:
        raise ValueError("lag_steps must be >= 1")
    C = np.zeros((int(n_states), int(n_states)), dtype=np.float64)
    for traj in dtrajs:
        arr = np.asarray(traj, dtype=int)
        if len(arr) <= lag:
            continue
        src = arr[:-lag]
        dst = arr[lag:]
        valid = (src >= 0) & (src < n_states) & (dst >= 0) & (dst < n_states)
        np.add.at(C, (src[valid], dst[valid]), 1.0)
    return C


def largest_scc(C: np.ndarray) -> np.ndarray:
    """Return sorted state indices belonging to the largest strongly connected
    component of directed count matrix ``C``."""
    n = C.shape[0]
    if n == 0:
        return np.zeros(0, dtype=int)
    n_comp, labels = connected_components(
        csr_matrix(C > 0), directed=True, connection="strong"
    )
    best_idx = np.zeros(0, dtype=int)
    for comp_id in range(n_comp):
        idx = np.where(labels == comp_id)[0]
        # Require at least one outgoing transition inside the component
        if len(idx) > len(best_idx) and C[np.ix_(idx, idx)].sum() > 0:
            best_idx = idx
    return np.sort(best_idx)


@dataclass
class MSMResult:
    active_states: np.ndarray
    C_active: np.ndarray
    T_rev: np.ndarray
    T_nonrev: np.ndarray
    pi: np.ndarray
    detailed_balance_err: float
    converged: bool
    n_iter: int


def estimate_reversible_msm(
    C: np.ndarray,
    *,
    max_iter: int = 100000,
    tol: float = 1e-9,
) -> MSMResult:
    """Estimate the reversible MLE transition matrix on the largest SCC of ``C``
    using the Prinz et al. (2011) self-consistent fixed-point iteration."""
    active = largest_scc(C)
    if len(active) == 0:
        raise ValueError("Count matrix has no strongly connected component with transitions.")
    Ca = np.asarray(C[np.ix_(active, active)], dtype=np.float64)
    c_out = Ca.sum(axis=1)
    T_nonrev = Ca / np.maximum(c_out[:, None], 1e-30)

    if len(active) == 1:
        return MSMResult(
            active_states=active,
            C_active=Ca,
            T_rev=np.ones((1, 1)),
            T_nonrev=np.ones((1, 1)),
            pi=np.ones(1),
            detailed_balance_err=0.0,
            converged=True,
            n_iter=0,
        )

    Csym = Ca + Ca.T
    x = 0.5 * (c_out + Ca.sum(axis=0))
    x = np.maximum(x, 1e-15)
    x /= x.sum()

    converged = False
    n_iter = 0
    for it in range(1, max_iter + 1):
        n_iter = it
        ratio = c_out / np.maximum(x, 1e-30)
        denom = ratio[:, None] + ratio[None, :]
        x_new = np.sum(Csym / np.maximum(denom, 1e-30), axis=1)
        x_new = np.maximum(x_new, 1e-30)
        x_new /= x_new.sum()
        if float(np.max(np.abs(x_new - x))) < tol:
            x = x_new
            converged = True
            break
        x = x_new

    ratio = c_out / np.maximum(x, 1e-30)
    denom = ratio[:, None] + ratio[None, :]
    X = Csym / np.maximum(denom, 1e-30)
    pi = X.sum(axis=1)
    pi /= pi.sum()
    T_rev = X / np.maximum(X.sum(axis=1, keepdims=True), 1e-30)
    db_err = float(np.max(np.abs(pi[:, None] * T_rev - pi[None, :] * T_rev.T)))

    return MSMResult(
        active_states=active,
        C_active=Ca,
        T_rev=T_rev,
        T_nonrev=T_nonrev,
        pi=pi,
        detailed_balance_err=db_err,
        converged=converged,
        n_iter=n_iter,
    )


def implied_timescales(
    dtrajs: list[np.ndarray],
    lags_steps: list[int],
    n_states: int,
    *,
    dt_fs: float = 5.0,
    n_its: int = 5,
) -> dict:
    """Compute implied timescales t_k(tau) = -tau / ln(|lambda_k(tau)|) across lags."""
    lags = [int(l) for l in lags_steps]
    ts_mat = np.full((len(lags), int(n_its)), np.nan, dtype=float)
    active_sizes = []
    db_errs = []
    for i, lag in enumerate(lags):
        C = count_matrix(dtrajs, lag, n_states)
        try:
            msm = estimate_reversible_msm(C)
        except ValueError:
            active_sizes.append(0)
            db_errs.append(np.nan)
            continue
        active_sizes.append(len(msm.active_states))
        db_errs.append(msm.detailed_balance_err)
        # Symmetrized similarity matrix S = diag(sqrt(pi)) T diag(1/sqrt(pi)) has real eigs
        sq = np.sqrt(np.maximum(msm.pi, 1e-30))
        S = (sq[:, None] * msm.T_rev) / sq[None, :]
        S = 0.5 * (S + S.T)
        eigs = np.sort(np.linalg.eigvalsh(S))[::-1]
        tau_fs = lag * float(dt_fs)
        for k in range(1, min(len(eigs), int(n_its) + 1)):
            lam = float(eigs[k])
            if 0.0 < lam < 1.0 - 1e-12:
                ts_mat[i, k - 1] = -tau_fs / np.log(lam)
    return {
        "lags_steps": lags,
        "lags_fs": [l * float(dt_fs) for l in lags],
        "timescales_fs": ts_mat,
        "active_sizes": active_sizes,
        "detailed_balance_errs": db_errs,
    }


def _macro_transition_from_msm(
    T: np.ndarray, pi: np.ndarray, micro_to_macro: np.ndarray, n_macro: int
) -> np.ndarray:
    """Coarse-grain a microstate transition matrix T^n onto macrostates weighted by pi."""
    M = np.zeros((n_macro, n_macro), dtype=float)
    for a in range(n_macro):
        idx_a = np.where(micro_to_macro == a)[0]
        if len(idx_a) == 0:
            continue
        w_a = pi[idx_a]
        ws = float(w_a.sum())
        if ws <= 0:
            continue
        w_a = w_a / ws
        for b in range(n_macro):
            idx_b = np.where(micro_to_macro == b)[0]
            if len(idx_b) == 0:
                continue
            M[a, b] = float(w_a @ T[np.ix_(idx_a, idx_b)].sum(axis=1))
    return M


def chapman_kolmogorov_test(
    dtrajs: list[np.ndarray],
    lag_steps: int,
    n_states: int,
    state_to_macro: np.ndarray,
    n_macro: int,
    *,
    multiples: tuple[int, ...] = (1, 2, 3, 4),
    n_bootstrap: int = 50,
    seed: int = 20261216,
) -> dict:
    """Chapman-Kolmogorov validation: compare MSM predictions T(tau)^k vs direct
    macrostate transitions at lag k*tau with trajectory-level bootstrap 95% CI."""
    C0 = count_matrix(dtrajs, lag_steps, n_states)
    msm0 = estimate_reversible_msm(C0)
    active_macro = np.asarray(state_to_macro, dtype=int)[msm0.active_states]

    pred = {}
    obs = {}
    obs_ci_lo = {}
    obs_ci_hi = {}
    rng = np.random.default_rng(int(seed))
    n_traj = len(dtrajs)

    # Pre-map trajectories to macrostate trajectories
    s2m = np.asarray(state_to_macro, dtype=int)
    mdtrajs = [s2m[np.asarray(t, dtype=int)] for t in dtrajs]

    for k in multiples:
        Tk = np.linalg.matrix_power(msm0.T_rev, int(k))
        pred[int(k)] = _macro_transition_from_msm(Tk, msm0.pi, active_macro, n_macro)

        Ck = count_matrix(mdtrajs, int(k) * int(lag_steps), n_macro)
        rs = Ck.sum(axis=1, keepdims=True)
        obs[int(k)] = np.where(rs > 0, Ck / np.maximum(rs, 1.0), np.nan)

        boots = np.full((n_bootstrap, n_macro, n_macro), np.nan, dtype=float)
        if n_traj > 0 and n_bootstrap > 0:
            for b in range(n_bootstrap):
                idx = rng.integers(0, n_traj, size=n_traj)
                Cb = count_matrix([mdtrajs[j] for j in idx], int(k) * int(lag_steps), n_macro)
                rsb = Cb.sum(axis=1, keepdims=True)
                boots[b] = np.where(rsb > 0, Cb / np.maximum(rsb, 1.0), np.nan)
            obs_ci_lo[int(k)] = np.nanpercentile(boots, 2.5, axis=0)
            obs_ci_hi[int(k)] = np.nanpercentile(boots, 97.5, axis=0)
        else:
            obs_ci_lo[int(k)] = obs[int(k)]
            obs_ci_hi[int(k)] = obs[int(k)]

    return {
        "lag_steps": int(lag_steps),
        "multiples": [int(k) for k in multiples],
        "predicted": pred,
        "observed": obs,
        "observed_ci95_lo": obs_ci_lo,
        "observed_ci95_hi": obs_ci_hi,
    }


def tpt_committor_and_flux(
    T: np.ndarray,
    pi: np.ndarray,
    source_A: list[int] | np.ndarray,
    sink_B: list[int] | np.ndarray,
    *,
    tau_fs: float = 1.0,
) -> dict:
    """Discrete Transition Path Theory (TPT) forward/backward committors,
    reactive flux matrix, net flux, and effective rate ``k_AB`` (in fs^-1)."""
    n = T.shape[0]
    A = np.array(sorted(set(int(i) for i in source_A)), dtype=int)
    B = np.array(sorted(set(int(i) for i in sink_B)), dtype=int)
    if np.intersect1d(A, B).size > 0:
        raise ValueError("Source A and sink B must be disjoint.")
    all_idx = np.arange(n, dtype=int)
    I = np.setdiff1d(all_idx, np.union1d(A, B))

    q_plus = np.zeros(n, dtype=float)
    q_plus[B] = 1.0
    if len(I) > 0:
        lhs = np.eye(len(I)) - T[np.ix_(I, I)]
        rhs = T[np.ix_(I, B)].sum(axis=1)
        q_plus[I] = linalg.solve(lhs, rhs)
        q_plus = np.clip(q_plus, 0.0, 1.0)

    # For reversible MSM, q^- = 1 - q^+
    q_minus = 1.0 - q_plus
    q_minus[A] = 1.0
    q_minus[B] = 0.0

    flux = (pi * q_minus)[:, None] * T * q_plus[None, :]
    np.fill_diagonal(flux, 0.0)
    net_flux = np.maximum(0.0, flux - flux.T)
    total_flux = float(flux[A, :].sum())
    pi_A_eff = float(np.sum(pi * q_minus))
    rate_fs_inv = total_flux / max(float(tau_fs) * pi_A_eff, 1e-30)

    return {
        "q_plus": q_plus,
        "q_minus": q_minus,
        "flux": flux,
        "net_flux": net_flux,
        "total_flux": total_flux,
        "rate_fs_inv": rate_fs_inv,
        "mfpt_fs": float(1.0 / rate_fs_inv) if rate_fs_inv > 0 else float("inf"),
    }


def tst_rate_s_inv(
    barrier: float,
    temp_K: float,
    *,
    unit: str = "kcal/mol",
) -> float:
    """Eyring TST rate constant k = (k_B T / h) exp(-dG^ddagger / RT) in s^-1."""
    T = float(temp_K)
    pref = (KB_J_K * T) / H_J_S
    if unit == "kcal/mol":
        expo = -float(barrier) / (R_KCAL_MOL_K * T)
    elif unit == "eV":
        expo = -float(barrier) / (KB_EV_K * T)
    else:
        raise ValueError(f"Unsupported unit: {unit}")
    # Guard against numerical underflow/overflow
    expo = max(-700.0, min(700.0, expo))
    return float(pref * np.exp(expo))


@dataclass
class ChannelSpec:
    """One TS channel connecting reactant state ``source`` to one or more product
    states with dynamic branching weights ``product_probs`` (summing <= 1; any
    remainder is recrossing ``1 - kappa``)."""

    name: str
    source: str
    barrier: float  # dG^ddagger(source -> TS)
    product_probs: dict[str, float]  # {dest_state: kappa * P_dyn(TS -> dest)}
    unit: str = "kcal/mol"


def build_rate_matrix(
    states: list[str],
    channels: list[ChannelSpec],
    temp_K: float,
) -> np.ndarray:
    """Build column-stochastic generator matrix K (s^-1) where dp/dt = K p.

    Off-diagonal K[j, i] = k_{i -> j} >= 0, diagonal K[i, i] = -sum_{j != i} K[j, i].
    """
    idx = {s: i for i, s in enumerate(states)}
    n = len(states)
    K = np.zeros((n, n), dtype=np.float64)
    for ch in channels:
        i = idx[ch.source]
        k_tst = tst_rate_s_inv(ch.barrier, temp_K, unit=ch.unit)
        for dest, eff_prob in ch.product_probs.items():
            if dest == ch.source or eff_prob <= 0.0:
                continue
            j = idx[dest]
            K[j, i] += k_tst * float(eff_prob)
    for i in range(n):
        K[i, i] = -float(np.sum(K[:, i]) - K[i, i])
    return K


def propagate_master_equation(
    K: np.ndarray,
    p0: np.ndarray,
    times_s: np.ndarray,
) -> np.ndarray:
    """Exact master-equation integration p(t) = expm(K * t) p(0).

    Returns array of shape ``(len(times_s), len(p0))``.
    """
    p_init = np.asarray(p0, dtype=np.float64)
    times = np.asarray(times_s, dtype=np.float64)
    out = np.zeros((len(times), len(p_init)), dtype=np.float64)
    for idx, t in enumerate(times):
        pt = linalg.expm(K * float(t)) @ p_init
        # Clip tiny negative floating-point noise and renormalize
        pt = np.maximum(pt, 0.0)
        s = float(pt.sum())
        out[idx] = pt / s if s > 0 else pt
    return out
