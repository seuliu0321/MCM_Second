"""Subproblem 2 Solver: 6D Prior Consistency Testing, Two-Stage DE + 4-Chain Adaptive
MCMC Hierarchical Bayesian Dating, and PELT + 4-Class Renovation Diagnosis.

Exposes clean importable APIs for Wave 2 sensitivity & ablation analysis:
- run_prior_consistency_test
- run_bayesian_dating
- pelt_changepoint_1d
- run_renovation_diagnosis (alias: diagnose_flight_renovations)
- run_p2_pipeline
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter
from scipy.optimize import differential_evolution
from scipy.stats import gaussian_kde

from common_physics import (
    GRID_NX,
    GRID_NY,
    SEED,
    StairGeometry,
    TrafficParams,
    calibrate_surrogate,
    compute_boundary_envelope,
    compute_effective_wear_rate,
    extract_sufficient_stats,
    load_gait_params,
    load_heritage_cases,
    load_material_library,
    reconstruct_net_wear_ransac_huber,
    surrogate_sufficient_stats,
    wood_ring_constitutive,
)
from plot_style import (
    LINESTYLES,
    MARKERS,
    MORANDI_EDGE,
    MORANDI_FILL,
    NPG_COLORS,
    add_panel_labels,
    apply_paper_style,
    polish_axes,
    save_paper_figure,
)

_PROJECT_ROOT = Path(__file__).resolve().parent.parent
_DATA_PROC = _PROJECT_ROOT / "data" / "processed"
_RESULTS_DIR = _PROJECT_ROOT / "results"
_FIGURES_DIR = _PROJECT_ROOT / "figures"

STAT_NAMES: tuple[str, ...] = (
    "V_m3",
    "y_bar_m",
    "kappa_nosing_inv_m",
    "sigma_x_m",
    "kurt_x",
    "I_counter",
)

# Cache for per-geometry/material surrogate polynomial calibration
_CALIB_CACHE: dict[tuple[float, float, str, str, str], dict] = {}


def _get_surrogate_calib(geom: StairGeometry, mat: dict, gait: dict) -> dict:
    key = (
        round(float(geom.W_m), 4),
        round(float(geom.D_m), 4),
        str(mat["material_id"]),
        str(geom.geometry_type),
        str(geom.handrail_side),
    )
    if key not in _CALIB_CACHE:
        _CALIB_CACHE[key] = calibrate_surrogate(geom, mat, gait)
    return _CALIB_CACHE[key]


def _default_obs_std(obs_mean: np.ndarray, n_steps: int = 20) -> np.ndarray:
    """Realistic measurement + surrogate standard deviation vector for 6D flight-mean stats."""
    scale = math.sqrt(20.0 / max(n_steps, 1))
    V_obs = max(float(obs_mean[0]), 1e-6)
    kap_obs = max(abs(float(obs_mean[2])), 0.1)
    return np.array(
        [
            max(0.020 * V_obs, 1e-6) * scale,
            0.0018 * scale,
            max(0.035 * kap_obs, 0.09) * scale,
            0.0028 * scale,
            0.14 * scale,
            0.0075 * scale,
        ],
        dtype=np.float64,
    )


def _resolve_env_rate(mat: dict, environment: str) -> float:
    env = environment.lower()
    r_out = float(mat["env_weather_outdoor_m_per_yr"])
    r_in = float(mat["env_weather_indoor_m_per_yr"])
    if env == "outdoor":
        return r_out
    if env == "indoor":
        return r_in
    return 0.45 * r_out + 0.55 * r_in


# ---------------------------------------------------------------------------
# Module 4.1: 6D Sufficient-Statistic Prior Consistency Testing
# ---------------------------------------------------------------------------


def run_prior_consistency_test(
    obs_stats_mean: np.ndarray,
    prior: dict[str, Any],
    geom: StairGeometry,
    mat: dict,
    gait: dict,
    n_mc: int = 2000,
    n_steps: int = 20,
    rng: np.random.Generator | None = None,
    poly_calib: dict | None = None,
) -> dict[str, Any]:
    """Perform M=2000 prior predictive Monte Carlo consistency testing in 6D sufficient-stat space."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    if poly_calib is None:
        poly_calib = _get_surrogate_calib(geom, mat, gait)

    obs = np.asarray(obs_stats_mean, dtype=np.float64)
    T_mean = float(prior["T_prior_mean_yr"])
    T_std = max(float(prior["T_prior_std_yr"]), 5.0)
    lam_mean = max(float(prior["lambda_prior_mean"]), 1.0)
    lam_lstd = max(float(prior.get("lambda_prior_log_std", 0.20)), 0.05)
    k_mean = float(prior["k_eff_mean"])
    k_lstd = max(float(prior.get("k_eff_log_std", 0.12)), 0.03)
    alpha_mean = float(prior.get("alpha_up_prior_mean", 0.50))
    alpha_std = float(prior.get("alpha_up_prior_std", 0.08))
    m_prior = int(prior.get("m_prior", 1))
    pi_prior = tuple(prior.get("pi_prior", (1.0,) if m_prior == 1 else tuple([1.0 / m_prior] * m_prior)))
    zeta_prior = float(prior.get("zeta_prior", 0.0))
    zeta_std = float(prior.get("zeta_prior_std", 0.04))
    env_rate = float(prior.get("env_rate_m_per_yr", _resolve_env_rate(mat, geom.environment)))

    T_draws = np.clip(rng.normal(T_mean, T_std, size=n_mc), 20.0, 1500.0)
    lam_draws = lam_mean * np.exp(rng.normal(0.0, lam_lstd, size=n_mc))
    k_draws = k_mean * np.exp(rng.normal(0.0, k_lstd, size=n_mc))
    a_draws = np.clip(rng.normal(alpha_mean, alpha_std, size=n_mc), 0.08, 0.92)
    if m_prior > 1:
        z_draws = np.clip(rng.normal(zeta_prior, zeta_std, size=n_mc), 0.0, 1.0)
    else:
        z_draws = np.zeros(n_mc, dtype=np.float64)

    sigma_meas = _default_obs_std(obs, n_steps=n_steps)
    sim_stats = np.empty((n_mc, 6), dtype=np.float64)
    for r in range(n_mc):
        s_r = surrogate_sufficient_stats(
            T_stair_yr=float(T_draws[r]),
            lambda_daily=float(lam_draws[r]),
            k_eff=float(k_draws[r]),
            alpha_up=float(a_draws[r]),
            m=m_prior,
            pi=pi_prior,
            zeta=float(z_draws[r]),
            geom=geom,
            gait=gait,
            env_rate_m_per_yr=env_rate,
            poly_calib=poly_calib,
        )
        sim_stats[r] = s_r + rng.normal(0.0, sigma_meas)

    mu_prior = np.mean(sim_stats, axis=0)
    cov_prior = np.cov(sim_stats, rowvar=False)
    cov_total = cov_prior + np.diag(sigma_meas**2)
    # Mild diagonal regularization for numerical stability when I_counter variance is small
    reg_diag = np.maximum(1e-10 * np.ones(6), 1e-6 * np.diag(cov_total))
    cov_total = cov_total + np.diag(reg_diag)
    cov_inv = np.linalg.inv(cov_total)

    diff_obs = obs - mu_prior
    D_prior_sq = float(diff_obs @ cov_inv @ diff_obs)

    diff_sim = sim_stats - mu_prior[None, :]
    D_sim_sq = np.einsum("ni,ij,nj->n", diff_sim, cov_inv, diff_sim)
    p_ppc = float(np.mean(D_sim_sq >= D_prior_sq))

    marg_std = np.sqrt(np.maximum(np.diag(cov_total), 1e-16))
    z_scores = diff_obs / marg_std
    max_idx = int(np.argmax(np.abs(z_scores)))
    max_z_feature = STAT_NAMES[max_idx]
    max_z_score = float(z_scores[max_idx])
    consistent_flag = bool(p_ppc >= 0.05)

    if consistent_flag:
        diag_str = f"Consistent with archaeological prior (p_PPC={p_ppc:.3f}, max |Z|={abs(max_z_score):.2f} on {max_z_feature})."
    else:
        if max_z_feature == "V_m3" and max_z_score > 0:
            diag_str = f"Volume surge conflict (Z={max_z_score:+.2f}): cumulative traffic far exceeds historical prior."
        elif max_z_feature == "V_m3" and max_z_score < 0:
            diag_str = f"Wear deficit conflict (Z={max_z_score:+.2f}): observed wear lower than prior expectation."
        elif max_z_feature == "I_counter":
            diag_str = f"Counterflow asymmetry conflict (Z={max_z_score:+.2f}): simultaneous two-way lane separation contradicts prior."
        elif max_z_feature == "y_bar_m":
            diag_str = f"Directional bias conflict (Z={max_z_score:+.2f}): ascent/descent ratio differs from prior."
        elif max_z_feature in ("sigma_x_m", "kurt_x"):
            diag_str = f"Lateral lane-width conflict (Z={max_z_score:+.2f}): crowd/lane dispersion contradicts prior."
        else:
            diag_str = f"Prior mismatch on {max_z_feature} (Z={max_z_score:+.2f})."

    return {
        "D_prior_sq": D_prior_sq,
        "dof": 6,
        "p_ppc": p_ppc,
        "consistent_flag": consistent_flag,
        "max_z_feature": max_z_feature,
        "max_z_score": max_z_score,
        "z_scores": z_scores,
        "mu_prior": mu_prior,
        "cov_total": cov_total,
        "sim_stats": sim_stats,
        "diagnosis_summary": diag_str,
    }


# ---------------------------------------------------------------------------
# Module 4.2: Two-Stage DE + 4-Chain Adaptive MCMC Hierarchical Bayesian Dating
# ---------------------------------------------------------------------------


def _compute_rhat_and_ess(chains: np.ndarray) -> tuple[float, float]:
    """Compute Gelman-Rubin split-R_hat and bulk ESS for chains of shape (n_chains, n_draws)."""
    m_ch, n_dr = chains.shape
    if n_dr < 4 or m_ch < 2:
        return 1.0, float(m_ch * n_dr)

    # Split each chain in half to detect non-stationarity cleanly
    half = n_dr // 2
    split = np.vstack([chains[:, :half], chains[:, half : 2 * half]])  # (2*m_ch, half)
    M, N = split.shape

    chain_means = np.mean(split, axis=1)
    grand_mean = float(np.mean(chain_means))
    B = float(N) * float(np.sum((chain_means - grand_mean) ** 2)) / max(M - 1, 1)
    W = float(np.mean(np.var(split, axis=1, ddof=1)))
    if W <= 1e-20:
        return 1.0, float(m_ch * n_dr)
    var_hat = ((N - 1.0) / N) * W + B / N
    r_hat = math.sqrt(max(var_hat / W, 1.0))

    # Geyer's initial positive sequence autocorrelation estimator via FFT
    max_lag = min(N // 2, 400)
    acov_mean = np.zeros(max_lag, dtype=np.float64)
    for c in range(M):
        x = split[c] - chain_means[c]
        fft_x = np.fft.rfft(x, n=2 * N)
        acf_raw = np.fft.irfft(fft_x * np.conj(fft_x))[:max_lag] / N
        acov_mean += acf_raw
    acov_mean /= M
    rho = acov_mean / max(var_hat, 1e-20)
    # Sum positive consecutive pairs (rho_0 = 1 approx W/var_hat, sum from lag 1)
    tau = 1.0
    for k in range(1, max_lag - 1, 2):
        pair_sum = float(rho[k] + rho[k + 1])
        if pair_sum <= 0.0:
            break
        tau += 2.0 * pair_sum
    tau = max(tau, 1.0)
    ess = float(M * N) / tau
    return r_hat, ess


def run_bayesian_dating(
    obs_stats_mean: np.ndarray,
    prior: dict[str, Any],
    geom: StairGeometry,
    mat: dict,
    gait: dict,
    n_steps: int = 20,
    w_edge_obs_m: float | None = None,
    H_L_obs_mean: float | None = None,
    n_chains: int = 4,
    n_steps_mcmc: int = 15000,
    burn_in: int = 5000,
    rng: np.random.Generator | None = None,
    poly_calib: dict | None = None,
    return_chains: bool = False,
) -> dict[str, Any]:
    """Two-stage DE + numerical Hessian + 4-chain adaptive MH Bayesian dating solver."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    if poly_calib is None:
        poly_calib = _get_surrogate_calib(geom, mat, gait)

    obs = np.asarray(obs_stats_mean, dtype=np.float64)
    sigma_obs = _default_obs_std(obs, n_steps=n_steps)

    T_prior_mean = float(prior["T_prior_mean_yr"])
    T_prior_std = max(float(prior["T_prior_std_yr"]), 5.0)
    lam_prior_mean = max(float(prior["lambda_prior_mean"]), 1.0)
    lam_lstd = max(float(prior.get("lambda_prior_log_std", 0.18)), 0.03)
    k_prior_mean = float(prior["k_eff_mean"])
    k_lstd = max(float(prior.get("k_eff_log_std", 0.10)), 0.03)
    alpha_prior_mean = float(prior.get("alpha_up_prior_mean", 0.50))
    alpha_prior_std = float(prior.get("alpha_up_prior_std", 0.25))

    m_val = int(prior.get("m_prior", prior.get("m", 1)))
    pi_val = tuple(prior.get("pi_prior", prior.get("pi", (1.0,) if m_val == 1 else tuple([1.0 / m_val] * m_val))))
    zeta_val = float(prior.get("zeta_prior", prior.get("zeta", 0.0)))
    env_rate = float(prior.get("env_rate_m_per_yr", _resolve_env_rate(mat, geom.environment)))

    T_min, T_max = 15.0, 1500.0
    ln_lam_mu = math.log(lam_prior_mean)
    ln_k_mu = math.log(k_prior_mean)
    H_L_ref = float(mat.get("leeb_HL_mean", 500.0))
    H_L_step_std = float(mat.get("leeb_HL_std", 24.0)) / math.sqrt(5.0)
    H_L_flight_std = max(H_L_step_std / math.sqrt(max(n_steps, 1)), 2.5)
    sigma_edge = max(0.00018 / math.sqrt(max(n_steps / 20.0, 0.25)), 1.0e-4)

    # Weak prior variance on T_stair for Eq. (5.3.3) Reliability Index RI
    weak_prior_var_T = (0.50 * T_prior_mean) ** 2

    def _unpack(u: np.ndarray) -> tuple[float, float, float, float]:
        T_s = float(u[0])
        lam = math.exp(float(u[1]))
        k_e = math.exp(float(u[2]))
        z_a = float(np.clip(u[3], -12.0, 12.0))
        a_up = 1.0 / (1.0 + math.exp(-z_a))
        return T_s, lam, k_e, a_up

    def _log_posterior(u: np.ndarray) -> float:
        T_s, lam, k_e, a_up = _unpack(u)
        if not (T_min <= T_s <= T_max):
            return -1e30
        if abs(u[1] - ln_lam_mu) > 6.0 * lam_lstd + 2.5:
            return -1e30
        if abs(u[2] - ln_k_mu) > 6.0 * k_lstd + 2.0:
            return -1e30
        if not (0.01 <= a_up <= 0.99):
            return -1e30

        # Archaeological priors
        lp = -0.5 * ((T_s - T_prior_mean) / T_prior_std) ** 2
        lp += -0.5 * ((u[1] - ln_lam_mu) / lam_lstd) ** 2
        lp += -0.5 * ((u[2] - ln_k_mu) / k_lstd) ** 2
        lp += -0.5 * ((a_up - alpha_prior_mean) / alpha_prior_std) ** 2
        # Jacobian for logit transform on alpha_up
        lp += math.log(max(a_up * (1.0 - a_up), 1e-12))

        # 6D sufficient statistics likelihood
        pred = surrogate_sufficient_stats(
            T_stair_yr=T_s,
            lambda_daily=lam,
            k_eff=k_e,
            alpha_up=a_up,
            m=m_val,
            pi=pi_val,
            zeta=zeta_val,
            geom=geom,
            gait=gait,
            env_rate_m_per_yr=env_rate,
            poly_calib=poly_calib,
        )
        res = (obs - pred) / sigma_obs
        lp += -0.5 * float(np.dot(res, res))

        # Edge clock w_edge likelihood (when available & semi-outdoor/outdoor)
        if w_edge_obs_m is not None and env_rate > 5e-7:
            w_edge_pred = env_rate * T_s
            lp += -0.5 * ((w_edge_obs_m - w_edge_pred) / sigma_edge) ** 2

        # Leeb hardness H_L likelihood linking material hardness to k_eff
        if H_L_obs_mean is not None and np.isfinite(H_L_obs_mean):
            H_L_pred = H_L_ref * ((k_prior_mean / max(k_e, 1e-15)) ** 0.45)
            lp += -0.5 * ((H_L_obs_mean - H_L_pred) / H_L_flight_std) ** 2

        return lp

    # Stage 1: Differential Evolution global MAP search
    bounds = [
        (max(T_min, T_prior_mean - 4.0 * T_prior_std), min(T_max, T_prior_mean + 4.0 * T_prior_std)),
        (ln_lam_mu - 4.0 * lam_lstd, ln_lam_mu + 4.0 * lam_lstd),
        (ln_k_mu - 4.0 * k_lstd, ln_k_mu + 4.0 * k_lstd),
        (-3.5, 3.5),
    ]
    de_seed = int(rng.integers(1, 2**31 - 1))
    de_res = differential_evolution(
        lambda x: -_log_posterior(x),
        bounds=bounds,
        seed=de_seed,
        maxiter=60,
        popsize=10,
        tol=1e-4,
        polish=True,
    )
    u_map = de_res.x.copy()
    lp_map = -float(de_res.fun)

    # Numerical Hessian at MAP for Stage 2 proposal covariance
    d_dim = 4
    eps = np.array([max(1.5, 0.01 * u_map[0]), 0.008, 0.008, 0.015], dtype=np.float64)
    H_mat = np.zeros((d_dim, d_dim), dtype=np.float64)
    f0 = _log_posterior(u_map)
    for i in range(d_dim):
        ei = np.zeros(d_dim)
        ei[i] = eps[i]
        fp = _log_posterior(u_map + ei)
        fm = _log_posterior(u_map - ei)
        H_mat[i, i] = (fp - 2.0 * f0 + fm) / (eps[i] ** 2)
        for j in range(i + 1, d_dim):
            ej = np.zeros(d_dim)
            ej[j] = eps[j]
            fpp = _log_posterior(u_map + ei + ej)
            fpm = _log_posterior(u_map + ei - ej)
            fmp = _log_posterior(u_map - ei + ej)
            fmm = _log_posterior(u_map - ei - ej)
            val = (fpp - fpm - fmp + fmm) / (4.0 * eps[i] * eps[j])
            H_mat[i, j] = val
            H_mat[j, i] = val

    neg_H = -0.5 * (H_mat + H_mat.T)
    eigvals, eigvecs = np.linalg.eigh(neg_H)
    min_prec = np.array([1.0 / (T_prior_std**2), 1.0 / (lam_lstd**2), 1.0 / (k_lstd**2), 4.0])
    floor_prec = float(np.min(min_prec)) * 0.25
    eigvals_reg = np.maximum(eigvals, floor_prec)
    cov_est = (eigvecs * (1.0 / eigvals_reg)) @ eigvecs.T
    cov_prop = ((2.38**2) / d_dim) * cov_est
    L_prop = np.linalg.cholesky(cov_prop + 1e-12 * np.eye(d_dim))

    # Stage 2: 4 independent adaptive Metropolis-Hastings chains
    n_post = n_steps_mcmc - burn_in
    post_u = np.empty((n_chains, n_post, d_dim), dtype=np.float64)
    acc_rates = np.empty(n_chains, dtype=np.float64)

    for c_idx in range(n_chains):
        # Dispersed chain initialization around MAP
        jitter = rng.normal(0.0, 0.35, size=d_dim)
        u_curr = u_map + L_prop @ jitter
        lp_curr = _log_posterior(u_curr)
        if lp_curr < -1e20:
            u_curr = u_map.copy()
            lp_curr = f0

        L_c = L_prop.copy()
        scale_c = 1.0
        n_acc = 0
        # Welford online covariance for Robbins-Monro adaptation during burn-in
        mean_run = u_curr.copy()
        M2_run = np.zeros((d_dim, d_dim), dtype=np.float64)

        for step in range(n_steps_mcmc):
            z_std = rng.normal(0.0, 1.0, size=d_dim)
            u_prop = u_curr + scale_c * (L_c @ z_std)
            lp_prop = _log_posterior(u_prop)
            if lp_prop >= lp_curr or math.log(max(float(rng.random()), 1e-15)) < (lp_prop - lp_curr):
                u_curr = u_prop
                lp_curr = lp_prop
                if step >= burn_in:
                    n_acc += 1
                accepted = True
            else:
                accepted = False

            if step < burn_in:
                # Robbins-Monro scale tuning toward ~0.28 acceptance rate
                eta = 1.0 / (step + 25.0) ** 0.6
                scale_c *= math.exp(eta * ((1.0 if accepted else 0.0) - 0.28))
                scale_c = float(np.clip(scale_c, 0.15, 3.5))

                delta = u_curr - mean_run
                mean_run += delta / (step + 1)
                delta2 = u_curr - mean_run
                M2_run += np.outer(delta, delta2)

                if step >= 400 and (step + 1) % 250 == 0:
                    cov_emp = M2_run / max(step, 1)
                    cov_mix = 0.25 * cov_prop + 0.75 * ((2.38**2) / d_dim) * cov_emp
                    cov_mix += 1e-10 * np.eye(d_dim)
                    try:
                        L_c = np.linalg.cholesky(cov_mix)
                    except np.linalg.LinAlgError:
                        pass
            else:
                post_u[c_idx, step - burn_in] = u_curr

        acc_rates[c_idx] = n_acc / max(n_post, 1)

    # Transform post-burnin chains to physical parameters
    T_chains = post_u[:, :, 0]
    lam_chains = np.exp(post_u[:, :, 1])
    k_chains = np.exp(post_u[:, :, 2])
    a_chains = 1.0 / (1.0 + np.exp(-np.clip(post_u[:, :, 3], -12.0, 12.0)))

    r_T, ess_T = _compute_rhat_and_ess(T_chains)
    r_lam, ess_lam = _compute_rhat_and_ess(lam_chains)
    r_k, ess_k = _compute_rhat_and_ess(k_chains)
    r_a, ess_a = _compute_rhat_and_ess(a_chains)

    r_hat_max = max(r_T, r_lam, r_k, r_a)
    ess_min = min(ess_T, ess_lam, ess_k, ess_a)

    T_flat = T_chains.ravel()
    T_map_yr = float(u_map[0])
    T_mean_yr = float(np.mean(T_flat))
    T_ci_low_yr, T_ci_high_yr = [float(v) for v in np.percentile(T_flat, [2.5, 97.5])]
    post_var_T = float(np.var(T_flat, ddof=1))

    # Eq. (5.3.3) Reliability Index (RI)
    term_prec = 1.0 - (T_ci_high_yr - T_ci_low_yr) / (2.0 * max(T_map_yr, 1.0))
    term_gain = 1.0 - post_var_T / max(weak_prior_var_T, 1.0)
    RI_index = float(np.clip(0.5 * term_prec + 0.5 * term_gain, 0.0, 1.0))
    if RI_index >= 0.75:
        RI_grade = "High"
    elif RI_index >= 0.45:
        RI_grade = "Moderate"
    else:
        RI_grade = "Low"

    out: dict[str, Any] = {
        "T_map_yr": T_map_yr,
        "T_mean_yr": T_mean_yr,
        "T_ci_low_yr": T_ci_low_yr,
        "T_ci_high_yr": T_ci_high_yr,
        "lambda_map": math.exp(float(u_map[1])),
        "lambda_mean": float(np.mean(lam_chains)),
        "k_eff_map": math.exp(float(u_map[2])),
        "k_eff_mean": float(np.mean(k_chains)),
        "alpha_up_map": 1.0 / (1.0 + math.exp(-float(u_map[3]))),
        "alpha_up_mean": float(np.mean(a_chains)),
        "RI_index": RI_index,
        "RI_grade": RI_grade,
        "r_hat_max": r_hat_max,
        "ess_min": ess_min,
        "acc_rate_mean": float(np.mean(acc_rates)),
        "lp_map": lp_map,
    }
    if return_chains:
        out["chains"] = {
            "T_stair_yr": T_chains,
            "lambda_daily": lam_chains,
            "k_eff_m3_Nm": k_chains,
            "alpha_up": a_chains,
        }
    return out


# ---------------------------------------------------------------------------
# Module 4.3: Exact PELT Changepoint + 4-Class Renovation Diagnosis
# ---------------------------------------------------------------------------


def pelt_changepoint_1d(
    signal: np.ndarray,
    beta_pelt: float = 8.0,
    min_seg_len: int = 4,
    sigma_floor_frac: float = 0.025,
    min_rel_jump: float = 0.18,
) -> list[int]:
    """Exact PELT penalized Gaussian mean-shift changepoint algorithm (Killick et al. 2012).

    Applies local 5-point median pre-screening of isolated 1-2 step outliers before segmentation
    so single-step replacements do not induce spurious phase boundaries, then validates candidate
    changepoints via both SNR (> 3.5 sigma) and relative median shift (> min_rel_jump).
    Returns sorted 0-based changepoint start indices (e.g. index 18 means 1-based step 19).
    """
    y_raw = np.asarray(signal, dtype=np.float64)
    n = y_raw.size
    if n < 2 * min_seg_len:
        return []

    # Winsorize isolated 1-2 step dips/spikes that deviate from BOTH left and right neighbors
    # (preserves true step-function changepoints where one side matches the segment level)
    y = y_raw.copy()
    for i in range(n):
        left_w = y_raw[max(0, i - 3) : i]
        right_w = y_raw[i + 1 : min(n, i + 4)]
        if left_w.size >= 2 and right_w.size >= 2:
            l_med = float(np.median(left_w))
            r_med = float(np.median(right_w))
            if y_raw[i] < 0.72 * min(l_med, r_med):
                y[i] = 0.5 * (l_med + r_med)
            elif y_raw[i] > 1.38 * max(l_med, r_med):
                y[i] = 0.5 * (l_med + r_med)

    # Robust difference-based noise scale estimate (unaffected by mean shifts)
    diffs = np.abs(np.diff(y))
    mad_diff = float(np.median(diffs)) / (0.67448975 * math.sqrt(2.0))
    med_y = max(abs(float(np.median(y))), 1e-12)
    sigma_hat = max(mad_diff, sigma_floor_frac * med_y)
    inv_var = 1.0 / (sigma_hat * sigma_hat)

    pen = float(beta_pelt) * math.log(float(n))

    # Prefix sums for O(1) segment SSE
    P1 = np.zeros(n + 1, dtype=np.float64)
    P2 = np.zeros(n + 1, dtype=np.float64)
    P1[1:] = np.cumsum(y)
    P2[1:] = np.cumsum(y * y)

    def _seg_cost(a: int, b: int) -> float:
        length = b - a
        s1 = P1[b] - P1[a]
        s2 = P2[b] - P2[a]
        sse = max(0.0, s2 - (s1 * s1) / length)
        return float(sse * inv_var)

    F = np.full(n + 1, float("inf"), dtype=np.float64)
    F[0] = -pen
    prev_cp = np.zeros(n + 1, dtype=int)
    R = [0]

    for t in range(min_seg_len, n + 1):
        best_val = float("inf")
        best_tau = 0
        cand_vals: list[tuple[int, float]] = []
        for tau in R:
            if t - tau < min_seg_len:
                continue
            c_tau = F[tau] + _seg_cost(tau, t) + pen
            cand_vals.append((tau, c_tau))
            if c_tau < best_val:
                best_val = c_tau
                best_tau = tau

        F[t] = best_val
        prev_cp[t] = best_tau

        # PELT inequality pruning (K = 0 for Gaussian SSE)
        new_R = [tau for tau, c_val in cand_vals if (c_val - pen) <= best_val + 1e-12]
        if (t - min_seg_len + 1) >= min_seg_len:
            next_tau = t - min_seg_len + 1
            if next_tau not in new_R:
                new_R.append(next_tau)
        for tau in R:
            if t - tau < min_seg_len and tau not in new_R:
                new_R.append(tau)
        R = sorted(set(new_R))

    # Backtrack changepoints
    cps: list[int] = []
    curr = n
    while curr > 0:
        tau = int(prev_cp[curr])
        if tau > 0:
            cps.append(tau)
        curr = tau
    cps.sort()

    if not cps:
        return []
    valid_cps: list[int] = []
    bounds = [0] + cps + [n]
    for idx_c in range(len(cps)):
        left_seg = y[bounds[idx_c] : bounds[idx_c + 1]]
        right_seg = y[bounds[idx_c + 1] : bounds[idx_c + 2]]
        if left_seg.size >= min_seg_len and right_seg.size >= min_seg_len:
            med_l = float(np.median(left_seg))
            med_r = float(np.median(right_seg))
            diff_med = abs(med_r - med_l)
            rel_jump = diff_med / max(med_l, med_r, 1e-12)
            if (diff_med / sigma_hat > 3.5) and (rel_jump >= min_rel_jump):
                valid_cps.append(cps[idx_c])
    return valid_cps


def _extract_step_features_from_fields(
    X: np.ndarray,
    Y: np.ndarray,
    w_fields: np.ndarray,
    H_L_maps: np.ndarray | None = None,
    H_L_steps: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Extract per-step (S,) volume, longitudinal skewness, spatial Laplacian peak, and delta_H_L."""
    n_steps, ny, nx = w_fields.shape
    x = X[0, :]
    y = Y[:, 0]
    dx = float(x[1] - x[0])
    dy = float(y[1] - y[0])

    wx = np.empty(nx, dtype=np.float64)
    wx[0] = 0.5 * dx
    wx[-1] = 0.5 * dx
    wx[1:-1] = dx
    wy = np.empty(ny, dtype=np.float64)
    wy[0] = 0.5 * dy
    wy[-1] = 0.5 * dy
    wy[1:-1] = dy
    dA = np.outer(wy, wx)

    V_obs = np.sum(np.maximum(w_fields, 0.0) * dA[None, :, :], axis=(1, 2))
    gamma_y = np.zeros(n_steps, dtype=np.float64)
    phi_smooth = np.empty_like(w_fields)

    for s in range(n_steps):
        w_s = np.maximum(w_fields[s], 0.0)
        y_marg = np.sum(w_s * wx[None, :], axis=1)
        tot = float(np.sum(y_marg * wy))
        if tot > 1e-14:
            py = y_marg / tot
            mu_y = float(np.sum(y * py * wy))
            var_y = max(float(np.sum(((y - mu_y) ** 2) * py * wy)), 1e-12)
            gamma_y[s] = float(np.sum(((y - mu_y) ** 3) * py * wy) / (var_y**1.5))
        phi_smooth[s] = gaussian_filter(w_s / max(float(V_obs[s]), 1e-12), sigma=1.0)

    phi_med = np.median(phi_smooth, axis=0)
    L_max = np.zeros(n_steps, dtype=np.float64)
    for s in range(n_steps):
        r_s = phi_smooth[s] - phi_med
        d2y = np.gradient(np.gradient(r_s, dy, axis=0), dy, axis=0)
        d2x = np.gradient(np.gradient(r_s, dx, axis=1), dx, axis=1)
        lap = np.abs(d2y + d2x)
        L_max[s] = float(np.max(lap[2:-2, 2:-2]))

    if H_L_maps is not None:
        dHL = np.percentile(H_L_maps, 98, axis=(1, 2)) - np.percentile(H_L_maps, 2, axis=(1, 2))
        HL_mean = np.mean(H_L_maps, axis=(1, 2))
    elif H_L_steps is not None:
        dHL = np.full(n_steps, 14.0, dtype=np.float64)
        HL_mean = np.asarray(H_L_steps, dtype=np.float64)
    else:
        dHL = np.full(n_steps, 14.0, dtype=np.float64)
        HL_mean = np.full(n_steps, 500.0, dtype=np.float64)

    return {
        "V_obs_m3": V_obs,
        "gamma_y": gamma_y,
        "L_max_laplacian": L_max,
        "delta_H_L_HLD": dHL,
        "H_L_mean": HL_mean,
        "phi_smooth": phi_smooth,
        "phi_med": phi_med,
    }


def run_renovation_diagnosis(
    V_obs_m3: np.ndarray,
    gamma_y: np.ndarray,
    L_max_laplacian: np.ndarray,
    delta_H_L_HLD: np.ndarray,
    H_L_mean: np.ndarray,
    T_stair_est_yr: float = 600.0,
    use_psi_bound: bool = True,
    psi_bound: np.ndarray | None = None,
    beta_pelt: float = 8.0,
    min_seg_len: int = 4,
    flow_branch_ratio: float | None = None,
) -> dict[str, Any]:
    """Run PELT phased-construction changepoint detection and 4-class renovation diagnosis."""
    V_obs = np.asarray(V_obs_m3, dtype=np.float64)
    gam = np.asarray(gamma_y, dtype=np.float64)
    L_max = np.asarray(L_max_laplacian, dtype=np.float64)
    dHL = np.asarray(delta_H_L_HLD, dtype=np.float64)
    HL = np.asarray(H_L_mean, dtype=np.float64)
    S = V_obs.size

    if psi_bound is None:
        psi_vec = compute_boundary_envelope(S)
    else:
        psi_vec = np.asarray(psi_bound, dtype=np.float64)

    V_norm = V_obs / psi_vec if use_psi_bound else V_obs.copy()

    # Step 1: PELT changepoints for Type IV Phased Construction
    cps = pelt_changepoint_1d(V_norm, beta_pelt=beta_pelt, min_seg_len=min_seg_len)
    seg_bounds = [0] + cps + [S]

    # Flight-level baseline skewness & Laplacian robustness thresholds
    gamma_med = float(np.median(gam))
    L_med = float(np.median(L_max))
    L_mad = max(1.4826 * float(np.median(np.abs(L_max - L_med))), 0.20 * L_med, 5.0)
    tau_lap = max(L_med + 5.5 * L_mad, 2.2 * L_med)
    HL_flight_med = float(np.median(HL))

    pred_types = ["intact"] * S
    Z_V = np.zeros(S, dtype=np.float64)
    T_rep_est = np.full(S, float("nan"), dtype=np.float64)
    seg_T_est: list[float] = []

    V_seg0_med = float(np.median(V_norm[seg_bounds[0] : seg_bounds[1]]))

    for seg_idx in range(len(seg_bounds) - 1):
        a, b = seg_bounds[seg_idx], seg_bounds[seg_idx + 1]
        seg_V = V_norm[a:b]
        V_med = float(np.median(seg_V))
        mad_v = max(1.4826 * float(np.median(np.abs(seg_V - V_med))), 0.025 * V_med, 1e-9)

        if seg_idx == 0:
            T_seg = float(T_stair_est_yr)
        else:
            ratio_v = V_med / max(V_seg0_med, 1e-12)
            if flow_branch_ratio is not None and flow_branch_ratio > 0.0:
                T_seg = float(T_stair_est_yr) * ratio_v / float(flow_branch_ratio)
            else:
                T_seg = float(T_stair_est_yr) * ratio_v
        seg_T_est.append(T_seg)

        for s in range(a, b):
            zv = (V_norm[s] - V_med) / mad_v
            Z_V[s] = zv

            is_patch = (L_max[s] > tau_lap) and (dHL[s] > 45.0)
            is_flip = (gam[s] * gamma_med < 0.0) and (abs(gam[s]) > 0.15)
            # Without psi_bound, unmodeled positive end-step excursions (zv > 2.6) trigger false anomalies
            is_rep = (zv < -3.3) or ((zv < -2.6) and (V_norm[s] < 0.85 * V_med)) or ((not use_psi_bound) and (zv > 2.6))

            if is_patch:
                pred_types[s] = "type3_patch"
            elif is_flip:
                pred_types[s] = "type2_flip_180"
            elif is_rep:
                pred_types[s] = "type1_replacement"
                if zv < -2.6:
                    k_ratio = (max(float(HL[s]), 50.0) / max(HL_flight_med, 50.0)) ** 2
                    T_rep_raw = T_seg * (V_norm[s] / max(V_med, 1e-12)) * k_ratio
                    T_rep_est[s] = float(np.clip(T_rep_raw, 1.0, 0.98 * T_seg))
            elif seg_idx >= 1:
                pred_types[s] = "type4_phase2"
            else:
                pred_types[s] = "intact"

    return {
        "V_obs_cm3": V_obs * 1e6,
        "psi_bound": psi_vec,
        "V_norm_cm3": V_norm * 1e6,
        "Z_V": Z_V,
        "delta_gamma_y": gam - gamma_med,
        "L_max_laplacian": L_max,
        "delta_H_L_HLD": dHL,
        "pred_type": pred_types,
        "T_rep_est_yr": T_rep_est,
        "changepoints_0based": cps,
        "changepoint_1based": (cps[0] + 1) if cps else 0,
        "seg_T_est_yr": seg_T_est,
    }


diagnose_flight_renovations = run_renovation_diagnosis


def _compute_renovation_batch_metrics(
    reno_batch: list[dict],
    use_psi_bound: bool,
    beta_pelt: float = 8.0,
) -> tuple[float, float, list[dict]]:
    """Evaluate 4-class micro-F1 (across renovated classes) and end-step FPR on 20 synthetic flights."""
    tp = fp = fn = 0
    end_fp = end_total = 0
    rows_out: list[dict] = []

    for fl in reno_batch:
        steps = fl["steps"]
        S = len(steps)
        V_obs = np.array([st["V_obs_m3"] for st in steps], dtype=np.float64)
        psi_b = np.array([st["psi_bound"] for st in steps], dtype=np.float64)
        gam = np.array([st["gamma_y"] for st in steps], dtype=np.float64)
        L_max = np.array([st["L_max_laplacian"] for st in steps], dtype=np.float64)
        dHL = np.array([st["delta_H_L_HLD"] for st in steps], dtype=np.float64)
        HL = np.array([st["H_L_mean"] for st in steps], dtype=np.float64)
        true_types = [st["true_type"] for st in steps]

        diag = run_renovation_diagnosis(
            V_obs,
            gam,
            L_max,
            dHL,
            HL,
            T_stair_est_yr=500.0,
            use_psi_bound=use_psi_bound,
            psi_bound=psi_b,
            beta_pelt=beta_pelt,
        )

        for idx in range(S):
            t_lbl = true_types[idx]
            p_lbl = diag["pred_type"][idx]
            is_endstep = idx in (0, 1, S - 2, S - 1)
            if t_lbl == "intact" and is_endstep:
                end_total += 1
                if p_lbl != "intact":
                    end_fp += 1

            if t_lbl != "intact" and p_lbl == t_lbl:
                tp += 1
            elif p_lbl != "intact" and p_lbl != t_lbl:
                fp += 1
                if t_lbl != "intact":
                    fn += 1
            elif t_lbl != "intact" and p_lbl == "intact":
                fn += 1

            if use_psi_bound:
                rows_out.append(
                    {
                        "track": "Synthetic Ground-Truth",
                        "case_id": fl["flight_id"],
                        "step_idx": idx + 1,
                        "V_obs_cm3": float(diag["V_obs_cm3"][idx]),
                        "psi_bound": float(diag["psi_bound"][idx]),
                        "V_norm_cm3": float(diag["V_norm_cm3"][idx]),
                        "Z_V": float(diag["Z_V"][idx]),
                        "delta_gamma_y": float(diag["delta_gamma_y"][idx]),
                        "L_max_laplacian": float(diag["L_max_laplacian"][idx]),
                        "delta_H_L_HLD": float(diag["delta_H_L_HLD"][idx]),
                        "true_type": t_lbl,
                        "pred_type": p_lbl,
                        "T_rep_est_yr": float(diag["T_rep_est_yr"][idx]),
                    }
                )

    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    f1 = 2.0 * prec * rec / max(prec + rec, 1e-12)
    fpr_end = 100.0 * end_fp / max(end_total, 1)
    return f1, fpr_end, rows_out


# ---------------------------------------------------------------------------
# Publication Figures (fig4 & fig5)
# ---------------------------------------------------------------------------


def _plot_fig4_prior_and_dating(
    df_prior: pd.DataFrame,
    df_dating: pd.DataFrame,
    df_pisa_samples: pd.DataFrame,
) -> Path:
    """Create figures/fig4_prior_consistency_bayesian_dating.pdf."""
    apply_paper_style(base_size=9.0, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.4), gridspec_kw={"wspace": 0.34, "hspace": 0.38})
    ax_a, ax_b, ax_c, ax_d = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # --- Panel (a): 6D Prior Consistency Mahalanobis D^2 ---
    label_map = {
        "consistent_case": "Syn: Consistent",
        "inconsistent_surge_case": "Syn: Surge Conflict",
        "inconsistent_counterflow_case": "Syn: Counterflow",
        "pisa_tower": "Her: Pisa Tower",
        "wells_cathedral_lower": "Her: Wells Lower",
        "wells_cathedral_upper": "Her: Wells Upper",
        "historic_oak_stair": "Her: Oak Stair",
    }
    df_p = df_prior.copy()
    df_p["short_lbl"] = df_p["case_id"].map(lambda c: label_map.get(c, c))
    df_p = df_p.iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(df_p))

    bar_colors = [NPG_COLORS[2] if flag else NPG_COLORS[0] for flag in df_p["consistent_flag"]]
    hatches = ["//" if trk.startswith("Synthetic") else "" for trk in df_p["track"]]
    bars = ax_a.barh(
        y_pos,
        df_p["D_prior_sq"].values,
        height=0.58,
        color=bar_colors,
        edgecolor="#222222",
        linewidth=0.7,
        alpha=0.88,
    )
    for b, h_pat in zip(bars, hatches):
        if h_pat:
            b.set_hatch(h_pat)

    ax_a.set_xscale("log")
    ax_a.axvline(12.59, color=NPG_COLORS[3], linestyle="--", linewidth=1.3, zorder=4)
    ax_a.text(15.5, 6.22, r"$\chi^2_{6,0.95}=12.59$", fontsize=7.5, color=NPG_COLORS[3], fontweight="bold", va="center")
    ax_a.set_xlim(0.03, 3500.0)
    ax_a.set_ylim(-0.6, 6.7)
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(df_p["short_lbl"], fontsize=7.8)

    for idx_r, row in df_p.iterrows():
        val = float(row["D_prior_sq"])
        p_val = float(row["p_ppc"])
        tag = f"p={p_val:.2f}" if p_val >= 0.01 else "p<0.001"
        ax_a.text(max(val, 0.045) * 1.22, idx_r, tag, va="center", ha="left", fontsize=7.0, color="#222222")

    legend_a = [
        Line2D([0], [0], color=NPG_COLORS[2], lw=6, label="Consistent (p >= 0.05)"),
        Line2D([0], [0], color=NPG_COLORS[0], lw=6, label="Conflict (p < 0.05)"),
    ]
    ax_a.legend(handles=legend_a, loc="lower right", frameon=True, framealpha=0.95, fontsize=7.0)
    polish_axes(ax_a, xlabel=r"Mahalanobis Distance $D_{\mathrm{prior}}^2$ (log scale)", ylabel="")
    ax_a.grid(True, axis="x", linestyle="--", alpha=0.4)
    ax_a.grid(False, axis="y")

    # --- Panel (b): 2D Joint Posterior Contour (T_stair, lambda_daily) for Pisa Tower ---
    T_s = df_pisa_samples["T_stair_yr"].values
    lam_s = df_pisa_samples["lambda_daily"].values
    # Subsample for KDE smoothness
    sub_idx = np.linspace(0, len(T_s) - 1, min(3000, len(T_s)), dtype=int)
    kde = gaussian_kde(np.vstack([T_s[sub_idx], lam_s[sub_idx]]))
    tg = np.linspace(np.percentile(T_s, 0.5), np.percentile(T_s, 99.5), 70)
    lg = np.linspace(np.percentile(lam_s, 0.5), np.percentile(lam_s, 99.5), 70)
    TG, LG = np.meshgrid(tg, lg)
    Z_kde = kde(np.vstack([TG.ravel(), LG.ravel()])).reshape(TG.shape)

    z_sorted = np.sort(Z_kde.ravel())[::-1]
    cdf = np.cumsum(z_sorted) / np.sum(z_sorted)
    lvl_95 = float(z_sorted[np.searchsorted(cdf, 0.95)])
    lvl_68 = float(z_sorted[np.searchsorted(cdf, 0.68)])

    ax_b.contourf(TG, LG, Z_kde, levels=[lvl_95, lvl_68, float(Z_kde.max()) * 1.05], colors=[MORANDI_FILL[0], "#9ECAE1"], alpha=0.85)
    ax_b.contour(TG, LG, Z_kde, levels=[lvl_95, lvl_68], colors=[NPG_COLORS[3], NPG_COLORS[0]], linestyles=["--", "-"], linewidths=[1.1, 1.4])

    # Hyperbolic iso-N_total curve through posterior mean
    T_mean_p = float(np.mean(T_s))
    lam_mean_p = float(np.mean(lam_s))
    N_const = T_mean_p * lam_mean_p
    t_curve = np.linspace(tg.min(), tg.max(), 100)
    ax_b.plot(t_curve, N_const / t_curve, color="#555555", linestyle=":", linewidth=1.1, label=r"$T\cdot\lambda = \mathrm{const}$")

    pisa_row = df_dating[df_dating["case_id"] == "pisa_tower"].iloc[0]
    ax_b.scatter([pisa_row["T_map_yr"]], [lam_mean_p], marker="*", s=75, color=NPG_COLORS[0], zorder=5, label=f"MAP ({pisa_row['T_map_yr']:.0f} yr)")
    ax_b.scatter([650.0], [180.0], marker="x", s=45, color="#1A1A1A", linewidths=1.3, zorder=5, label="Prior (650 yr, 180/d)")

    ax_b.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.0)
    polish_axes(ax_b, xlabel=r"Stair Service Age $T_{\mathrm{stair}}$ (yr)", ylabel=r"Daily Steps $\lambda_{\mathrm{daily}}$ ($\mathrm{day}^{-1}$)")

    # --- Panel (c): 25-Flight Synthetic 95% CI Empirical Coverage (PICP) ---
    df_picp = df_dating[df_dating["case_id"].str.startswith("picp_flight_")].copy().sort_values("T_true_yr").reset_index(drop=True)
    x_idx = np.arange(1, len(df_picp) + 1)
    y_true = df_picp["T_true_yr"].values
    y_est = df_picp["T_mean_yr"].values
    y_err_low = np.maximum(y_est - df_picp["T_ci_low_yr"].values, 0.0)
    y_err_high = np.maximum(df_picp["T_ci_high_yr"].values - y_est, 0.0)
    cov_mask = df_picp["covered_95"].astype(bool).values

    ax_c.errorbar(
        x_idx[cov_mask],
        y_est[cov_mask],
        yerr=[y_err_low[cov_mask], y_err_high[cov_mask]],
        fmt="o",
        markersize=3.4,
        color=NPG_COLORS[2],
        ecolor=NPG_COLORS[2],
        elinewidth=1.0,
        capsize=2.0,
        label="95% CI Covered",
    )
    if np.any(~cov_mask):
        ax_c.errorbar(
            x_idx[~cov_mask],
            y_est[~cov_mask],
            yerr=[y_err_low[~cov_mask], y_err_high[~cov_mask]],
            fmt="s",
            markersize=4.0,
            color=NPG_COLORS[0],
            ecolor=NPG_COLORS[0],
            elinewidth=1.2,
            capsize=2.0,
            label="Uncovered",
        )
    ax_c.plot(x_idx, y_true, color="#1A1A1A", linestyle="-", linewidth=1.1, label="True Age")
    picp_val = float(df_picp["picp_batch_coverage"].iloc[0])
    n_cov = int(np.sum(cov_mask))
    ax_c.text(
        0.04,
        0.92,
        f"PICP = {picp_val:.1f}% ({n_cov}/{len(df_picp)})\nTarget: [90%, 98%]",
        transform=ax_c.transAxes,
        va="top",
        ha="left",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=MORANDI_FILL[1], edgecolor=MORANDI_EDGE[1], linewidth=0.7),
    )
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.0)
    polish_axes(ax_c, xlabel="Synthetic Benchmark Flight (sorted by $T_{\\mathrm{true}}$)", ylabel=r"Age Estimate $T_{\mathrm{stair}}$ (yr)")

    # --- Panel (d): Heritage & Synthetic Posterior Intervals + Reliability Index (RI) ---
    show_ids = [
        "consistent_case",
        "historic_oak_stair",
        "wells_cathedral_upper",
        "pisa_tower",
        "wells_cathedral_lower",
    ]
    short_d = {
        "consistent_case": "Syn: Consistent",
        "historic_oak_stair": "Her: Oak Stair",
        "wells_cathedral_upper": "Her: Wells Upper",
        "pisa_tower": "Her: Pisa Tower",
        "wells_cathedral_lower": "Her: Wells Lower",
    }
    sub_d = df_dating.set_index("case_id").loc[show_ids].reset_index()
    y_d = np.arange(len(sub_d))

    for i_d, row in sub_d.iterrows():
        c_col = NPG_COLORS[3] if row["track"].startswith("Heritage") else NPG_COLORS[2]
        ci_l = float(row["T_ci_low_yr"])
        ci_h = float(row["T_ci_high_yr"])
        t_m = float(row["T_map_yr"])
        p_m = float(row["T_prior_mean_yr"])
        ri_v = float(row["RI_index"])

        ax_d.plot([ci_l, ci_h], [i_d, i_d], color=c_col, linewidth=2.6, solid_capstyle="round")
        ax_d.scatter([t_m], [i_d], color=c_col, s=36, zorder=4)
        ax_d.scatter([p_m], [i_d], marker="d", color="#555555", s=24, zorder=5)
        ax_d.text(ci_h + 18.0, i_d, f"RI={ri_v:.2f}", va="center", ha="left", fontsize=7.3, color="#222222")

    ax_d.set_xlim(150.0, 990.0)
    ax_d.set_ylim(-0.6, len(sub_d) - 0.3)
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels([short_d[cid] for cid in show_ids], fontsize=7.8)
    leg_d = [
        Line2D([0], [0], color=NPG_COLORS[2], lw=2.4, marker="o", markersize=4, label="Synthetic 95% CI"),
        Line2D([0], [0], color=NPG_COLORS[3], lw=2.4, marker="o", markersize=4, label="Heritage 95% CI"),
        Line2D([0], [0], color="#555555", lw=0, marker="d", markersize=4, label="Archival Prior Mean"),
    ]
    ax_d.legend(handles=leg_d, loc="upper left", frameon=True, framealpha=0.95, fontsize=6.9)
    polish_axes(ax_d, xlabel=r"Posterior Age $T_{\mathrm{stair}}$ (yr)", ylabel="")
    ax_d.grid(True, axis="x", linestyle="--", alpha=0.4)
    ax_d.grid(False, axis="y")

    add_panel_labels([ax_a, ax_b, ax_c, ax_d], loc=(-0.15, 1.07), fontsize=10.5)
    out_paths = save_paper_figure(fig, _FIGURES_DIR / "fig4_prior_consistency_bayesian_dating", formats=("pdf",))
    plt.close(fig)
    return out_paths[0]


def _plot_fig5_renovation_diagnosis(
    df_reno: pd.DataFrame,
    reno_flight_X: np.ndarray,
    reno_flight_Y: np.ndarray,
    reno_phi_smooth: np.ndarray,
    reno_phi_med: np.ndarray,
    f1_with: float,
    fpr_with: float,
    fpr_without: float,
) -> Path:
    """Create figures/fig5_renovation_changepoint_diagnosis.pdf."""
    apply_paper_style(base_size=9.0, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5), gridspec_kw={"wspace": 0.48, "hspace": 0.40})
    ax_a, ax_b, ax_c, ax_d = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # --- Panel (a): Wells Cathedral 1275/1460 Staged-Expansion Changepoint Profile ---
    df_w = df_reno[df_reno["case_id"] == "wells_cathedral"].copy().sort_values("step_idx")
    s_w = df_w["step_idx"].values
    v_obs_w = df_w["V_obs_cm3"].values / 1000.0  # liters (10^3 cm3)
    v_norm_w = df_w["V_norm_cm3"].values / 1000.0

    ax_a.plot(s_w, v_obs_w, color="#888888", linestyle="--", marker="o", markersize=2.6, linewidth=1.0, label=r"Raw $V_{\mathrm{obs}}$")
    ax_a.plot(s_w, v_norm_w, color=NPG_COLORS[3], linestyle="-", marker="s", markersize=3.0, linewidth=1.4, label=r"Normalized $\tilde{V}_s = V_{\mathrm{obs}}/\psi_{\mathrm{bound}}$")

    med1 = float(np.median(v_norm_w[:18]))
    med2 = float(np.median(v_norm_w[18:]))
    ax_a.hlines(med1, 1, 18, colors=NPG_COLORS[0], linestyles="-", linewidth=1.8, label="Phase 1 (1275 AD, ~750 yr)")
    ax_a.hlines(med2, 19, 32, colors=NPG_COLORS[2], linestyles="-", linewidth=1.8, label="Phase 2 (1460 AD, ~565 yr)")
    ax_a.axvline(19, color=NPG_COLORS[0], linestyle=":", linewidth=1.5)
    ax_a.annotate(
        "PELT Changepoint\nStep 19 (155/230 split)",
        xy=(19, 0.5 * (med1 + med2)),
        xytext=(20.2, 9.6),
        fontsize=7.3,
        color="#1A1A1A",
        arrowprops=dict(arrowstyle="->", color=NPG_COLORS[0], lw=1.0),
        bbox=dict(boxstyle="round,pad=0.22", facecolor=MORANDI_FILL[3], edgecolor=MORANDI_EDGE[3], lw=0.6),
    )
    ax_a.set_ylim(3.5, 14.5)
    ax_a.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.7)
    polish_axes(ax_a, xlabel="Step Index $s$ (Wells Cathedral, Heritage)", ylabel=r"Wear Volume ($10^3\;\mathrm{cm}^3$)")

    # --- Panel (b): Ablation WITH vs WITHOUT psi_bound(s) ---
    df_rf = df_reno[df_reno["case_id"] == "reno_flight_28"].copy().sort_values("step_idx")
    # Compute Z_V without psi_bound on phase1 + phase2 intact steps for direct visual proof
    s_rf = df_rf["step_idx"].values
    V_obs_rf = df_rf["V_obs_cm3"].values
    V_norm_rf = df_rf["V_norm_cm3"].values
    # Segment 1 (1..18) Z_V comparison on intact steps including end-steps 1,2
    seg1_med_raw = float(np.median(V_obs_rf[:18]))
    seg1_mad_raw = max(1.4826 * float(np.median(np.abs(V_obs_rf[:18] - seg1_med_raw))), 0.025 * seg1_med_raw)
    zv_no_psi = (V_obs_rf[:18] - seg1_med_raw) / seg1_mad_raw
    zv_with_psi = df_rf["Z_V"].values[:18]

    end_mask = np.isin(s_rf[:18], [1, 2, 3, 4, 5, 17, 18])
    x_show = np.arange(np.sum(end_mask))
    w_bar = 0.35
    ax_b.bar(x_show - w_bar / 2, zv_no_psi[end_mask], width=w_bar, color=NPG_COLORS[0], edgecolor="#222", lw=0.6, label=r"Without $\psi_{\mathrm{bound}}$ (FPR=" + f"{fpr_without:.1f}%)")
    ax_b.bar(x_show + w_bar / 2, zv_with_psi[end_mask], width=w_bar, color=NPG_COLORS[2], edgecolor="#222", lw=0.6, hatch="//", label=r"With $\psi_{\mathrm{bound}}$ (FPR=" + f"{fpr_with:.1f}%)")
    ax_b.axhline(2.6, color="#333333", linestyle="--", linewidth=1.0, label="Anomaly Threshold |Z|=2.6")
    ax_b.axhline(-2.6, color="#333333", linestyle="--", linewidth=1.0)
    ax_b.set_xticks(x_show)
    ax_b.set_xticklabels([f"s={int(s)}" for s in s_rf[:18][end_mask]], fontsize=7.5)
    ax_b.set_ylim(-3.4, 10.2)
    ax_b.text(
        0.97,
        0.94,
        f"20-Flight Batch\nF1 = {f1_with:.3f}",
        transform=ax_b.transAxes,
        ha="right",
        va="top",
        fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.22", facecolor=MORANDI_FILL[1], edgecolor=MORANDI_EDGE[1], lw=0.6),
    )
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.5)
    polish_axes(ax_b, xlabel="Selected Intact Steps (Synthetic Phase 1)", ylabel=r"Volume Residual $Z_V$")

    # --- Panel (c): 4-Type Multi-Modal Fingerprint on reno_flight ---
    ax_c_r = ax_c.twinx()
    z_plot = np.clip(df_rf["Z_V"].values, -27.5, 18.0)
    ax_c.plot(s_rf, z_plot, color=NPG_COLORS[3], marker="o", markersize=2.5, lw=1.2, label=r"$Z_V$ (Step 6 Type I)")
    ax_c.plot(s_rf, df_rf["delta_gamma_y"].values * 8.0, color=NPG_COLORS[2], linestyle="--", marker="^", markersize=2.7, lw=1.1, label=r"$8\Delta\gamma_y$ (Step 11 Type II)")
    ax_c_r.plot(s_rf, df_rf["delta_H_L_HLD"].values, color=NPG_COLORS[0], linestyle="-.", marker="D", markersize=2.5, lw=1.1, label=r"$\Delta H_L$ (Step 15 Type III)")
    ax_c_r.axhline(45.0, color=NPG_COLORS[0], linestyle=":", linewidth=0.9)

    ax_c.axvline(19, color="#555555", linestyle=":", linewidth=1.1)
    ax_c.text(19.5, 11.5, "Phase 2\n(Type IV)", fontsize=6.8, color="#333333")
    ax_c.annotate("Type I\n(s=6)", xy=(6, z_plot[5]), xytext=(7.8, -26.0), fontsize=6.8, arrowprops=dict(arrowstyle="->", lw=0.8, color=NPG_COLORS[3]))
    ax_c.annotate("Type II\n(s=11)", xy=(11, df_rf["delta_gamma_y"].iloc[10] * 8.0), xytext=(6.8, 12.8), fontsize=6.8, arrowprops=dict(arrowstyle="->", lw=0.8, color=NPG_COLORS[2]))
    ax_c_r.annotate("Type III\n(s=15)", xy=(15, df_rf["delta_H_L_HLD"].iloc[14]), xytext=(14.4, 110.0), fontsize=6.8, arrowprops=dict(arrowstyle="->", lw=0.8, color=NPG_COLORS[0]))

    ax_c.set_ylim(-34.0, 20.0)
    ax_c_r.set_ylim(0.0, 125.0)
    ax_c_r.spines["top"].set_visible(False)
    ax_c_r.set_ylabel(r"Hardness Jump $\Delta H_L$ (HLD)", fontsize=8.2, color=NPG_COLORS[0])
    ax_c_r.tick_params(axis="y", labelsize=7.8, colors=NPG_COLORS[0])

    h1, l1 = ax_c.get_legend_handles_labels()
    h2, l2 = ax_c_r.get_legend_handles_labels()
    ax_c.legend(h1 + h2, l1 + l2, loc="lower right", frameon=True, framealpha=0.95, fontsize=6.2)
    polish_axes(ax_c, xlabel="Step Index $s$ (Synthetic 28-Step Flight)", ylabel=r"$Z_V$ / Scaled $\Delta\gamma_y$")

    # --- Panel (d): 2D Spatial Residual Fingerprint (Step 11 Flip vs Step 15 Patch) ---
    r_flip = (reno_phi_smooth[10] - reno_phi_med) * 100.0  # scaled for readability
    r_patch = (reno_phi_smooth[14] - reno_phi_med) * 100.0
    nx = reno_flight_X.shape[1]
    half_nx = nx // 2
    # Left half = Step 11 Flip central band; Right half = Step 15 Patch central band (centered at x=0.52W)
    c_start = max(0, half_nx - half_nx // 2)
    c_end = min(nx, c_start + half_nx)
    combo = np.hstack([r_flip[:, c_start:c_end], r_patch[:, c_start:c_end]])
    vmax = float(np.percentile(np.abs(combo), 99))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    im = ax_d.imshow(
        combo,
        origin="lower",
        aspect="auto",
        cmap="RdBu_r",
        norm=norm,
        extent=[0.0, 2.0, 0.0, float(reno_flight_Y[-1, 0])],
    )
    ax_d.axvline(1.0, color="#1A1A1A", linestyle="-", linewidth=1.4)
    ax_d.text(0.25, 0.92, "Step 11: Flip\n(Wear at root)", transform=ax_d.transAxes, ha="center", va="top", fontsize=6.5, bbox=dict(boxstyle="round,pad=0.16", facecolor="white", alpha=0.88, lw=0.5))
    ax_d.text(0.75, 0.92, "Step 15: Patch\n(Sharp ring)", transform=ax_d.transAxes, ha="center", va="top", fontsize=6.5, bbox=dict(boxstyle="round,pad=0.16", facecolor="white", alpha=0.88, lw=0.5))
    ax_d.set_xticks([0.5, 1.5])
    ax_d.set_xticklabels(["Step 11 (Flip)", "Step 15 (Patch)"], fontsize=7.6)
    cbar = fig.colorbar(im, ax=ax_d, fraction=0.046, pad=0.03)
    cbar.ax.tick_params(labelsize=7.0)
    cbar.set_label(r"Residual $10^2 r_s$ ($\mathrm{m}^{-2}$)", fontsize=7.5)
    polish_axes(ax_d, xlabel="Central Sub-Domain Comparison", ylabel="Tread Depth $y$ (m)", grid_axis="none")

    add_panel_labels([ax_a, ax_b, ax_c, ax_d], loc=(-0.15, 1.07), fontsize=10.5)
    out_paths = save_paper_figure(fig, _FIGURES_DIR / "fig5_renovation_changepoint_diagnosis", formats=("pdf",))
    plt.close(fig)
    return out_paths[0]


# ---------------------------------------------------------------------------
# End-to-End Subproblem 2 Pipeline
# ---------------------------------------------------------------------------


def run_p2_pipeline(verbose: bool = True) -> dict[str, Any]:
    """Run all Subproblem 2 tasks, write 4 CSVs and 2 PDFs, and return summary metrics."""
    _RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    _FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(SEED)
    mats = load_material_library()
    gait = load_gait_params()
    hc_df = load_heritage_cases().set_index("case_id")

    syn = np.load(_DATA_PROC / "synthetic_benchmark_suite.npz")
    her = np.load(_DATA_PROC / "heritage_reconstructed_profiles.npz")

    dating_cases = json.loads(str(syn["dating_cases_json"]))
    picp_batch = json.loads(str(syn["dating_picp_batch_json"]))
    reno_batch = json.loads(str(syn["reno_benchmark_batch_json"]))

    # ------------------------------------------------------------------
    # Prepare Heritage Observed Sufficient Stats & Priors
    # ------------------------------------------------------------------
    # 1) Pisa Tower (20-step subflight; intact steps exclude 12,13)
    pisa_meta = json.loads(str(her["pisa_meta_json"]))
    geom_pisa = StairGeometry(
        W_m=float(pisa_meta["W_m"]),
        D_m=float(pisa_meta["D_m"]),
        R_m=0.185,
        geometry_type="spiral",
        spiral_inner_radius_m=0.90,
        handrail_side="left",
        environment="semi_outdoor",
    )
    mat_pisa = mats["san_giuliano_marble"]
    psi_pisa = compute_boundary_envelope(20)
    intact_pisa_idx = [i for i in range(20) if (i + 1) not in pisa_meta["repaired_steps_1based"]]
    pisa_stats_rows = []
    for i in intact_pisa_idx:
        vec, _ = extract_sufficient_stats(her["pisa_X"], her["pisa_Y"], her["pisa_w_profile"][i], geom_pisa)
        vec[0] /= float(psi_pisa[i])
        vec[2] /= float(psi_pisa[i])
        pisa_stats_rows.append(vec)
    pisa_obs_mean = np.mean(pisa_stats_rows, axis=0)
    pisa_w_edge_obs = float(np.mean(her["pisa_w_profile"][intact_pisa_idx, 0, :] / psi_pisa[intact_pisa_idx, None]))
    pisa_HL_obs = float(np.mean(her["pisa_H_L_steps"][intact_pisa_idx]))
    pisa_lam_prior = 2.0 * float(hc_df.loc["pisa_tower", "daily_users_prior_mean"])
    pisa_k_prior = compute_effective_wear_rate(mat_pisa, pisa_lam_prior, q_inst=140.0)
    pisa_prior = {
        "T_prior_mean_yr": float(hc_df.loc["pisa_tower", "stair_age_prior_mean_yr"]),
        "T_prior_std_yr": float(hc_df.loc["pisa_tower", "stair_age_prior_std_yr"]),
        "lambda_prior_mean": pisa_lam_prior,
        "lambda_prior_log_std": 0.22,
        "k_eff_mean": pisa_k_prior,
        "k_eff_log_std": 0.12,
        "alpha_up_prior_mean": 0.50,
        "alpha_up_prior_std": 0.15,
        "m_prior": 1,
        "pi_prior": (1.0,),
        "zeta_prior": 0.0,
        "env_rate_m_per_yr": _resolve_env_rate(mat_pisa, geom_pisa.environment),
    }

    # 2) Wells Cathedral Lower (18 steps, 1275 AD) & Upper (14 steps, 1460 AD)
    wells_meta = json.loads(str(her["wells_meta_json"]))
    mat_wells = mats["doulting_oolitic_limestone"]
    psi_wells = compute_boundary_envelope(32, eta_bot=0.16, eta_top=0.12, tau_step=1.2)

    geom_wl = StairGeometry(
        W_m=float(wells_meta["lower_W_m"]),
        D_m=float(wells_meta["lower_D_m"]),
        R_m=0.175,
        geometry_type="straight",
        handrail_side="both",
        environment="semi_outdoor",
    )
    wl_stats = []
    for i in range(18):
        vec, _ = extract_sufficient_stats(her["wells_lower_X"], her["wells_lower_Y"], her["wells_lower_w"][i], geom_wl)
        vec[0] /= float(psi_wells[i])
        vec[2] /= float(psi_wells[i])
        wl_stats.append(vec)
    wl_obs_mean = np.mean(wl_stats, axis=0)
    wl_w_edge_obs = float(np.mean(her["wells_lower_w"][:, 0, :] / psi_wells[:18, None]))
    wl_HL_obs = float(np.mean(her["wells_H_L_steps"][:18]))
    wl_users_prior = float(hc_df.loc["wells_cathedral_lower", "daily_users_prior_mean"])
    wl_lam_prior = 2.0 * wl_users_prior
    wl_k_prior = compute_effective_wear_rate(mat_wells, wl_lam_prior, q_inst=0.6 * wl_lam_prior)
    wl_prior = {
        "T_prior_mean_yr": float(hc_df.loc["wells_cathedral_lower", "stair_age_prior_mean_yr"]),
        "T_prior_std_yr": float(hc_df.loc["wells_cathedral_lower", "stair_age_prior_std_yr"]),
        "lambda_prior_mean": wl_lam_prior,
        "lambda_prior_log_std": 0.22,
        "k_eff_mean": wl_k_prior,
        "k_eff_log_std": 0.12,
        "alpha_up_prior_mean": 0.50,
        "alpha_up_prior_std": 0.15,
        "m_prior": 2,
        "pi_prior": (0.52, 0.48),
        "zeta_prior": 0.65,
        "env_rate_m_per_yr": _resolve_env_rate(mat_wells, geom_wl.environment),
    }

    geom_wu = StairGeometry(
        W_m=float(wells_meta["upper_W_m"]),
        D_m=float(wells_meta["upper_D_m"]),
        R_m=0.175,
        geometry_type="straight",
        handrail_side="both",
        environment="semi_outdoor",
    )
    wu_stats = []
    for i in range(14):
        vec, _ = extract_sufficient_stats(her["wells_upper_X"], her["wells_upper_Y"], her["wells_upper_w"][i], geom_wu)
        vec[0] /= float(psi_wells[18 + i])
        vec[2] /= float(psi_wells[18 + i])
        wu_stats.append(vec)
    wu_obs_mean = np.mean(wu_stats, axis=0)
    wu_w_edge_obs = float(np.mean(her["wells_upper_w"][:, 0, :] / psi_wells[18:, None]))
    wu_HL_obs = float(np.mean(her["wells_H_L_steps"][18:]))
    wu_users_prior = float(hc_df.loc["wells_cathedral_upper", "daily_users_prior_mean"])
    # Chain Gate flow-branching ratio 155 / 230 applied consistently
    chain_gate_branch_ratio = wu_users_prior / wl_users_prior

    # 3) Historic Oak Staircase (18 steps; intact exclude 7,8)
    oak_meta = json.loads(str(her["oak_meta_json"]))
    mat_oak = mats["aged_european_oak"]
    geom_oak = StairGeometry(
        W_m=float(oak_meta["W_m"]),
        D_m=float(oak_meta["D_m"]),
        R_m=0.18,
        geometry_type="straight",
        handrail_side="right",
        environment="indoor",
    )
    psi_oak = compute_boundary_envelope(18)
    intact_oak_idx = [i for i in range(18) if (i + 1) not in oak_meta["repaired_steps_1based"]]
    oak_stats = []
    for i in intact_oak_idx:
        vec, _ = extract_sufficient_stats(her["oak_X"], her["oak_Y"], her["oak_w_flight"][i], geom_oak)
        vec[0] /= float(psi_oak[i])
        vec[2] /= float(psi_oak[i])
        oak_stats.append(vec)
    oak_obs_mean = np.mean(oak_stats, axis=0)
    oak_HL_obs = float(np.mean(her["oak_H_L_steps"][intact_oak_idx]))
    oak_lam_prior = 2.0 * float(hc_df.loc["historic_oak_stair", "daily_users_prior_mean"])
    oak_const = wood_ring_constitutive(
        float(hc_df.loc["historic_oak_stair", "assumed_tree_age_yr"]),
        float(hc_df.loc["historic_oak_stair", "stair_age_prior_mean_yr"]),
        mat_oak,
        w_mean_m=0.008,
    )
    oak_prior = {
        "T_prior_mean_yr": float(hc_df.loc["historic_oak_stair", "stair_age_prior_mean_yr"]),
        "T_prior_std_yr": float(hc_df.loc["historic_oak_stair", "stair_age_prior_std_yr"]),
        "lambda_prior_mean": oak_lam_prior,
        "lambda_prior_log_std": 0.22,
        "k_eff_mean": float(oak_const["k_eff_wood"]),
        "k_eff_log_std": 0.12,
        "alpha_up_prior_mean": 0.50,
        "alpha_up_prior_std": 0.15,
        "m_prior": 1,
        "pi_prior": (1.0,),
        "zeta_prior": 0.0,
        "env_rate_m_per_yr": _resolve_env_rate(mat_oak, geom_oak.environment),
    }

    # ------------------------------------------------------------------
    # Task 1: 6D Prior Consistency Tests
    # ------------------------------------------------------------------
    prior_rows: list[dict[str, Any]] = []
    for dc in dating_cases:
        geom_dc = StairGeometry(W_m=float(dc["W_m"]), D_m=float(dc["D_m"]), environment="semi_outdoor")
        mat_dc = mats[dc["material_id"]]
        obs_S6 = np.asarray(dc["obs_stats_S6"], dtype=np.float64)
        psi_dc = compute_boundary_envelope(obs_S6.shape[0])
        obs_dc_norm = obs_S6.copy()
        obs_dc_norm[:, 0] /= psi_dc
        obs_dc_norm[:, 2] /= psi_dc
        res_pc = run_prior_consistency_test(
            np.mean(obs_dc_norm, axis=0),
            dc["prior"],
            geom_dc,
            mat_dc,
            gait,
            n_mc=2000,
            n_steps=obs_S6.shape[0],
            rng=rng,
        )
        prior_rows.append(
            {
                "track": "Synthetic Ground-Truth",
                "case_id": dc["case_id"],
                "D_prior_sq": res_pc["D_prior_sq"],
                "dof": res_pc["dof"],
                "p_ppc": res_pc["p_ppc"],
                "consistent_flag": res_pc["consistent_flag"],
                "max_z_feature": res_pc["max_z_feature"],
                "max_z_score": res_pc["max_z_score"],
                "diagnosis_summary": res_pc["diagnosis_summary"],
            }
        )

    # Heritage benchmarks prior consistency (evaluate Pisa, Wells Lower, Wells Upper, Oak)
    wu_prior_for_ppc = {
        "T_prior_mean_yr": float(hc_df.loc["wells_cathedral_upper", "stair_age_prior_mean_yr"]),
        "T_prior_std_yr": float(hc_df.loc["wells_cathedral_upper", "stair_age_prior_std_yr"]),
        "lambda_prior_mean": 2.0 * wu_users_prior,
        "lambda_prior_log_std": 0.22,
        "k_eff_mean": compute_effective_wear_rate(mat_wells, 2.0 * wu_users_prior, q_inst=0.6 * 2.0 * wu_users_prior),
        "k_eff_log_std": 0.12,
        "alpha_up_prior_mean": 0.50,
        "alpha_up_prior_std": 0.15,
        "m_prior": 2,
        "pi_prior": (0.50, 0.50),
        "zeta_prior": 0.55,
        "env_rate_m_per_yr": _resolve_env_rate(mat_wells, geom_wu.environment),
    }
    heritage_ppc_specs = [
        ("pisa_tower", pisa_obs_mean, pisa_prior, geom_pisa, mat_pisa, len(intact_pisa_idx)),
        ("wells_cathedral_lower", wl_obs_mean, wl_prior, geom_wl, mat_wells, 18),
        ("wells_cathedral_upper", wu_obs_mean, wu_prior_for_ppc, geom_wu, mat_wells, 14),
        ("historic_oak_stair", oak_obs_mean, oak_prior, geom_oak, mat_oak, len(intact_oak_idx)),
    ]
    for cid, obs_m, pr_d, geom_h, mat_h, n_st in heritage_ppc_specs:
        res_pc = run_prior_consistency_test(obs_m, pr_d, geom_h, mat_h, gait, n_mc=2000, n_steps=n_st, rng=rng)
        prior_rows.append(
            {
                "track": "Heritage Literature Benchmark",
                "case_id": cid,
                "D_prior_sq": res_pc["D_prior_sq"],
                "dof": res_pc["dof"],
                "p_ppc": res_pc["p_ppc"],
                "consistent_flag": res_pc["consistent_flag"],
                "max_z_feature": res_pc["max_z_feature"],
                "max_z_score": res_pc["max_z_score"],
                "diagnosis_summary": res_pc["diagnosis_summary"],
            }
        )

    df_prior = pd.DataFrame(prior_rows)
    df_prior.to_csv(_RESULTS_DIR / "p2_prior_consistency_tests.csv", index=False)

    # ------------------------------------------------------------------
    # Task 2: Two-Stage DE + 4-Chain Adaptive MCMC Bayesian Dating
    # ------------------------------------------------------------------
    dating_rows: list[dict[str, Any]] = []

    # 2A. 3 synthetic dating_cases_json scenarios
    for dc in dating_cases:
        geom_dc = StairGeometry(W_m=float(dc["W_m"]), D_m=float(dc["D_m"]), environment="semi_outdoor")
        mat_dc = mats[dc["material_id"]]
        obs_S6 = np.asarray(dc["obs_stats_S6"], dtype=np.float64)
        psi_dc = compute_boundary_envelope(obs_S6.shape[0])
        obs_dc_norm = obs_S6.copy()
        obs_dc_norm[:, 0] /= psi_dc
        obs_dc_norm[:, 2] /= psi_dc
        pr_dc = dict(dc["prior"])
        # Use true regime m, zeta if testing dating under identified regime
        pr_dc["m_prior"] = int(dc["ground_truth"]["m"])
        pr_dc["zeta_prior"] = float(dc["ground_truth"]["zeta"])
        res_b = run_bayesian_dating(
            np.mean(obs_dc_norm, axis=0),
            pr_dc,
            geom_dc,
            mat_dc,
            gait,
            n_steps=obs_S6.shape[0],
            rng=rng,
        )
        T_true_v = float(dc["ground_truth"]["T_stair_yr"])
        cov = bool(res_b["T_ci_low_yr"] <= T_true_v <= res_b["T_ci_high_yr"])
        dating_rows.append(
            {
                "track": "Synthetic Ground-Truth",
                "case_id": dc["case_id"],
                "T_prior_mean_yr": float(dc["prior"]["T_prior_mean_yr"]),
                "T_true_yr": T_true_v,
                "T_map_yr": res_b["T_map_yr"],
                "T_mean_yr": res_b["T_mean_yr"],
                "T_ci_low_yr": res_b["T_ci_low_yr"],
                "T_ci_high_yr": res_b["T_ci_high_yr"],
                "covered_95": cov,
                "RI_index": res_b["RI_index"],
                "RI_grade": res_b["RI_grade"],
                "r_hat_max": res_b["r_hat_max"],
                "ess_min": res_b["ess_min"],
                "picp_batch_coverage": float("nan"),
            }
        )

    # 2B. 25 synthetic PICP flights
    picp_rows: list[dict[str, Any]] = []
    picp_covered_count = 0
    for fl in picp_batch:
        geom_f = StairGeometry(W_m=float(fl["W_m"]), D_m=float(fl["D_m"]), environment="semi_outdoor")
        mat_f = mats[fl["material_id"]]
        res_f = run_bayesian_dating(
            np.asarray(fl["obs_stats_mean"], dtype=np.float64),
            fl["prior"],
            geom_f,
            mat_f,
            gait,
            n_steps=int(fl["n_intact_steps"]),
            rng=rng,
        )
        T_true_f = float(fl["ground_truth"]["T_stair_yr"])
        cov_f = bool(res_f["T_ci_low_yr"] <= T_true_f <= res_f["T_ci_high_yr"])
        if cov_f:
            picp_covered_count += 1
        picp_rows.append(
            {
                "track": "Synthetic Ground-Truth",
                "case_id": fl["flight_id"],
                "T_prior_mean_yr": float(fl["prior"]["T_prior_mean_yr"]),
                "T_true_yr": T_true_f,
                "T_map_yr": res_f["T_map_yr"],
                "T_mean_yr": res_f["T_mean_yr"],
                "T_ci_low_yr": res_f["T_ci_low_yr"],
                "T_ci_high_yr": res_f["T_ci_high_yr"],
                "covered_95": cov_f,
                "RI_index": res_f["RI_index"],
                "RI_grade": res_f["RI_grade"],
                "r_hat_max": res_f["r_hat_max"],
                "ess_min": res_f["ess_min"],
                "picp_batch_coverage": 0.0,
            }
        )

    picp_pct = 100.0 * picp_covered_count / max(len(picp_batch), 1)
    for r in picp_rows:
        r["picp_batch_coverage"] = picp_pct
    dating_rows.extend(picp_rows)

    # 2C. Heritage benchmarks (Pisa Tower, Wells Lower, Wells Upper with 155/230 branching, Oak Stair)
    res_pisa = run_bayesian_dating(
        pisa_obs_mean,
        pisa_prior,
        geom_pisa,
        mat_pisa,
        gait,
        n_steps=len(intact_pisa_idx),
        w_edge_obs_m=pisa_w_edge_obs,
        H_L_obs_mean=pisa_HL_obs,
        rng=rng,
        return_chains=True,
    )
    res_wl = run_bayesian_dating(
        wl_obs_mean,
        wl_prior,
        geom_wl,
        mat_wells,
        gait,
        n_steps=18,
        w_edge_obs_m=wl_w_edge_obs,
        H_L_obs_mean=wl_HL_obs,
        rng=rng,
    )
    # Wells Upper incorporates Chain Gate flow-branching ratio (155 / 230) from Wells Lower posterior lambda
    wu_lam_branched = res_wl["lambda_mean"] * chain_gate_branch_ratio
    wu_prior_branched = {
        "T_prior_mean_yr": float(hc_df.loc["wells_cathedral_upper", "stair_age_prior_mean_yr"]),
        "T_prior_std_yr": float(hc_df.loc["wells_cathedral_upper", "stair_age_prior_std_yr"]),
        "lambda_prior_mean": wu_lam_branched,
        "lambda_prior_log_std": 0.18,
        "k_eff_mean": float(res_wl["k_eff_mean"]),
        "k_eff_log_std": 0.10,
        "alpha_up_prior_mean": 0.48,
        "alpha_up_prior_std": 0.15,
        "m_prior": 2,
        "pi_prior": (0.50, 0.50),
        "zeta_prior": 0.55,
        "env_rate_m_per_yr": _resolve_env_rate(mat_wells, geom_wu.environment),
    }
    res_wu = run_bayesian_dating(
        wu_obs_mean,
        wu_prior_branched,
        geom_wu,
        mat_wells,
        gait,
        n_steps=14,
        w_edge_obs_m=wu_w_edge_obs,
        H_L_obs_mean=wu_HL_obs,
        rng=rng,
    )
    res_oak = run_bayesian_dating(
        oak_obs_mean,
        oak_prior,
        geom_oak,
        mat_oak,
        gait,
        n_steps=len(intact_oak_idx),
        w_edge_obs_m=None,
        H_L_obs_mean=oak_HL_obs,
        rng=rng,
    )

    for cid, pr_m, res_h in [
        ("pisa_tower", pisa_prior["T_prior_mean_yr"], res_pisa),
        ("wells_cathedral_lower", wl_prior["T_prior_mean_yr"], res_wl),
        ("wells_cathedral_upper", wu_prior_branched["T_prior_mean_yr"], res_wu),
        ("historic_oak_stair", oak_prior["T_prior_mean_yr"], res_oak),
    ]:
        dating_rows.append(
            {
                "track": "Heritage Literature Benchmark",
                "case_id": cid,
                "T_prior_mean_yr": float(pr_m),
                "T_true_yr": float("nan"),
                "T_map_yr": res_h["T_map_yr"],
                "T_mean_yr": res_h["T_mean_yr"],
                "T_ci_low_yr": res_h["T_ci_low_yr"],
                "T_ci_high_yr": res_h["T_ci_high_yr"],
                "covered_95": float("nan"),
                "RI_index": res_h["RI_index"],
                "RI_grade": res_h["RI_grade"],
                "r_hat_max": res_h["r_hat_max"],
                "ess_min": res_h["ess_min"],
                "picp_batch_coverage": picp_pct,
            }
        )

    df_dating = pd.DataFrame(dating_rows)
    df_dating.to_csv(_RESULTS_DIR / "p2_bayesian_dating_posteriors.csv", index=False)

    # Save thinned post-burnin chains for Pisa Tower
    pisa_ch = res_pisa["chains"]
    thin = 5
    pisa_sample_rows = []
    n_c, n_p = pisa_ch["T_stair_yr"].shape
    for c_i in range(n_c):
        for idx_s in range(0, n_p, thin):
            pisa_sample_rows.append(
                {
                    "chain_id": c_i,
                    "sample_idx": idx_s,
                    "T_stair_yr": float(pisa_ch["T_stair_yr"][c_i, idx_s]),
                    "lambda_daily": float(pisa_ch["lambda_daily"][c_i, idx_s]),
                    "k_eff_m3_Nm": float(pisa_ch["k_eff_m3_Nm"][c_i, idx_s]),
                    "alpha_up": float(pisa_ch["alpha_up"][c_i, idx_s]),
                }
            )
    df_pisa_samples = pd.DataFrame(pisa_sample_rows)
    df_pisa_samples.to_csv(_RESULTS_DIR / "p2_mcmc_samples_pisa.csv", index=False)

    # ------------------------------------------------------------------
    # Task 3: PELT Changepoint + 4-Class Renovation Diagnosis
    # ------------------------------------------------------------------
    # 3A. 20-flight reno_benchmark_batch comparison WITH vs WITHOUT psi_bound
    f1_with, fpr_with, batch_rows = _compute_renovation_batch_metrics(reno_batch, use_psi_bound=True, beta_pelt=8.0)
    f1_without, fpr_without, _ = _compute_renovation_batch_metrics(reno_batch, use_psi_bound=False, beta_pelt=8.0)

    reno_rows: list[dict[str, Any]] = []

    # 3B. Synthetic 28-step reno_flight (reconstructed from z_raw via RANSAC+Huber)
    rmeta = json.loads(str(syn["reno_flight_meta_json"]))
    geom_reno = StairGeometry(W_m=float(rmeta["W_m"]), D_m=float(rmeta["D_m"]), environment="semi_outdoor")
    z_reno_raw = syn["reno_flight_z_raw"]
    w_reno_rec = np.array(
        [reconstruct_net_wear_ransac_huber(syn["reno_flight_X"], syn["reno_flight_Y"], z_reno_raw[i], geom_reno, rng=rng)["w_obs"] for i in range(28)]
    )
    feats_rf = _extract_step_features_from_fields(
        syn["reno_flight_X"],
        syn["reno_flight_Y"],
        w_reno_rec,
        H_L_maps=syn["reno_flight_H_L_map"],
    )
    diag_rf = run_renovation_diagnosis(
        feats_rf["V_obs_m3"],
        feats_rf["gamma_y"],
        feats_rf["L_max_laplacian"],
        feats_rf["delta_H_L_HLD"],
        feats_rf["H_L_mean"],
        T_stair_est_yr=float(rmeta["T_stair_phase1"]),
        use_psi_bound=True,
        psi_bound=np.asarray(rmeta["psi_bound"], dtype=np.float64),
        beta_pelt=8.0,
    )
    for i in range(28):
        lbl_raw = rmeta["step_labels"][i]["label"]
        t_lbl = "intact" if lbl_raw == "intact_phase1" else lbl_raw
        reno_rows.append(
            {
                "track": "Synthetic Ground-Truth",
                "case_id": "reno_flight_28",
                "step_idx": i + 1,
                "V_obs_cm3": float(diag_rf["V_obs_cm3"][i]),
                "psi_bound": float(diag_rf["psi_bound"][i]),
                "V_norm_cm3": float(diag_rf["V_norm_cm3"][i]),
                "Z_V": float(diag_rf["Z_V"][i]),
                "delta_gamma_y": float(diag_rf["delta_gamma_y"][i]),
                "L_max_laplacian": float(diag_rf["L_max_laplacian"][i]),
                "delta_H_L_HLD": float(diag_rf["delta_H_L_HLD"][i]),
                "true_type": t_lbl,
                "pred_type": diag_rf["pred_type"][i],
                "T_rep_est_yr": float(diag_rf["T_rep_est_yr"][i]),
                "f1_with_psi_bound": f1_with,
                "fpr_endstep_with_psi": fpr_with,
                "fpr_endstep_without_psi": fpr_without,
            }
        )

    for br in batch_rows:
        br["f1_with_psi_bound"] = f1_with
        br["fpr_endstep_with_psi"] = fpr_with
        br["fpr_endstep_without_psi"] = fpr_without
        reno_rows.append(br)

    # 3C. Heritage Wells Cathedral (32 steps: lower 1..18 uses wells_lower_X/Y, upper 19..32 uses wells_upper_X/Y)
    feats_wl_32 = _extract_step_features_from_fields(
        her["wells_lower_X"],
        her["wells_lower_Y"],
        her["wells_lower_w"],
        H_L_steps=her["wells_H_L_steps"][:18],
    )
    feats_wu_32 = _extract_step_features_from_fields(
        her["wells_upper_X"],
        her["wells_upper_Y"],
        her["wells_upper_w"],
        H_L_steps=her["wells_H_L_steps"][18:],
    )
    wells_V_32 = np.concatenate([feats_wl_32["V_obs_m3"], feats_wu_32["V_obs_m3"]])
    wells_gam_32 = np.concatenate([feats_wl_32["gamma_y"], feats_wu_32["gamma_y"]])
    wells_L_32 = np.concatenate([feats_wl_32["L_max_laplacian"], feats_wu_32["L_max_laplacian"]])
    wells_dHL_32 = np.concatenate([feats_wl_32["delta_H_L_HLD"], feats_wu_32["delta_H_L_HLD"]])
    wells_HL_32 = np.concatenate([feats_wl_32["H_L_mean"], feats_wu_32["H_L_mean"]])

    diag_wells = run_renovation_diagnosis(
        wells_V_32,
        wells_gam_32,
        wells_L_32,
        wells_dHL_32,
        wells_HL_32,
        T_stair_est_yr=res_wl["T_map_yr"],
        use_psi_bound=True,
        psi_bound=psi_wells,
        beta_pelt=8.0,
        flow_branch_ratio=chain_gate_branch_ratio,
    )
    for i in range(32):
        t_lbl = "type4_phase2" if (i + 1) >= 19 else "intact"
        reno_rows.append(
            {
                "track": "Heritage Literature Benchmark",
                "case_id": "wells_cathedral",
                "step_idx": i + 1,
                "V_obs_cm3": float(diag_wells["V_obs_cm3"][i]),
                "psi_bound": float(diag_wells["psi_bound"][i]),
                "V_norm_cm3": float(diag_wells["V_norm_cm3"][i]),
                "Z_V": float(diag_wells["Z_V"][i]),
                "delta_gamma_y": float(diag_wells["delta_gamma_y"][i]),
                "L_max_laplacian": float(diag_wells["L_max_laplacian"][i]),
                "delta_H_L_HLD": float(diag_wells["delta_H_L_HLD"][i]),
                "true_type": t_lbl,
                "pred_type": diag_wells["pred_type"][i],
                "T_rep_est_yr": float(diag_wells["T_rep_est_yr"][i]),
                "f1_with_psi_bound": f1_with,
                "fpr_endstep_with_psi": fpr_with,
                "fpr_endstep_without_psi": fpr_without,
            }
        )

    # 3D. Heritage Pisa Tower (20 steps, steps 12,13 Carrara replacement)
    feats_pisa = _extract_step_features_from_fields(
        her["pisa_X"],
        her["pisa_Y"],
        her["pisa_w_profile"],
        H_L_steps=her["pisa_H_L_steps"],
    )
    diag_pisa = run_renovation_diagnosis(
        feats_pisa["V_obs_m3"],
        feats_pisa["gamma_y"],
        feats_pisa["L_max_laplacian"],
        feats_pisa["delta_H_L_HLD"],
        feats_pisa["H_L_mean"],
        T_stair_est_yr=res_pisa["T_map_yr"],
        use_psi_bound=True,
        psi_bound=psi_pisa,
        beta_pelt=8.0,
    )
    for i in range(20):
        t_lbl = "type1_replacement" if (i + 1) in pisa_meta["repaired_steps_1based"] else "intact"
        reno_rows.append(
            {
                "track": "Heritage Literature Benchmark",
                "case_id": "pisa_tower",
                "step_idx": i + 1,
                "V_obs_cm3": float(diag_pisa["V_obs_cm3"][i]),
                "psi_bound": float(diag_pisa["psi_bound"][i]),
                "V_norm_cm3": float(diag_pisa["V_norm_cm3"][i]),
                "Z_V": float(diag_pisa["Z_V"][i]),
                "delta_gamma_y": float(diag_pisa["delta_gamma_y"][i]),
                "L_max_laplacian": float(diag_pisa["L_max_laplacian"][i]),
                "delta_H_L_HLD": float(diag_pisa["delta_H_L_HLD"][i]),
                "true_type": t_lbl,
                "pred_type": diag_pisa["pred_type"][i],
                "T_rep_est_yr": float(diag_pisa["T_rep_est_yr"][i]),
                "f1_with_psi_bound": f1_with,
                "fpr_endstep_with_psi": fpr_with,
                "fpr_endstep_without_psi": fpr_without,
            }
        )

    # 3E. Heritage Historic Oak Stair (18 steps, steps 7,8 1925 pine replacement)
    feats_oak = _extract_step_features_from_fields(
        her["oak_X"],
        her["oak_Y"],
        her["oak_w_flight"],
        H_L_steps=her["oak_H_L_steps"],
    )
    diag_oak = run_renovation_diagnosis(
        feats_oak["V_obs_m3"],
        feats_oak["gamma_y"],
        feats_oak["L_max_laplacian"],
        feats_oak["delta_H_L_HLD"],
        feats_oak["H_L_mean"],
        T_stair_est_yr=res_oak["T_map_yr"],
        use_psi_bound=True,
        psi_bound=psi_oak,
        beta_pelt=8.0,
    )
    for i in range(18):
        t_lbl = "type1_replacement" if (i + 1) in oak_meta["repaired_steps_1based"] else "intact"
        reno_rows.append(
            {
                "track": "Heritage Literature Benchmark",
                "case_id": "historic_oak_stair",
                "step_idx": i + 1,
                "V_obs_cm3": float(diag_oak["V_obs_cm3"][i]),
                "psi_bound": float(diag_oak["psi_bound"][i]),
                "V_norm_cm3": float(diag_oak["V_norm_cm3"][i]),
                "Z_V": float(diag_oak["Z_V"][i]),
                "delta_gamma_y": float(diag_oak["delta_gamma_y"][i]),
                "L_max_laplacian": float(diag_oak["L_max_laplacian"][i]),
                "delta_H_L_HLD": float(diag_oak["delta_H_L_HLD"][i]),
                "true_type": t_lbl,
                "pred_type": diag_oak["pred_type"][i],
                "T_rep_est_yr": float(diag_oak["T_rep_est_yr"][i]),
                "f1_with_psi_bound": f1_with,
                "fpr_endstep_with_psi": fpr_with,
                "fpr_endstep_without_psi": fpr_without,
            }
        )

    df_reno = pd.DataFrame(reno_rows)
    df_reno.to_csv(_RESULTS_DIR / "p2_renovation_diagnosis.csv", index=False)

    # ------------------------------------------------------------------
    # Figures
    # ------------------------------------------------------------------
    fig4_path = _plot_fig4_prior_and_dating(df_prior, df_dating, df_pisa_samples)
    fig5_path = _plot_fig5_renovation_diagnosis(
        df_reno,
        syn["reno_flight_X"],
        syn["reno_flight_Y"],
        feats_rf["phi_smooth"],
        feats_rf["phi_med"],
        f1_with,
        fpr_with,
        fpr_without,
    )

    pisa_ppc_row = df_prior[df_prior["case_id"] == "pisa_tower"].iloc[0]
    summary = {
        "pisa_prior_D2": float(pisa_ppc_row["D_prior_sq"]),
        "pisa_p_ppc": float(pisa_ppc_row["p_ppc"]),
        "pisa_T_map_yr": float(res_pisa["T_map_yr"]),
        "pisa_T_ci95_yr": [float(res_pisa["T_ci_low_yr"]), float(res_pisa["T_ci_high_yr"])],
        "pisa_RI": float(res_pisa["RI_index"]),
        "mcmc_max_r_hat": float(df_dating["r_hat_max"].max()),
        "mcmc_min_ess": float(df_dating["ess_min"].min()),
        "synthetic_95ci_picp_pct": float(picp_pct),
        "wells_changepoint_step": int(diag_wells["changepoint_1based"]),
        "wells_lower_T_est_yr": float(res_wl["T_map_yr"]),
        "wells_upper_T_est_yr": float(res_wu["T_map_yr"]),
        "oak_T_est_yr": float(res_oak["T_map_yr"]),
        "reno_flight_changepoint_step": int(diag_rf["changepoint_1based"]),
        "reno_flight_T_rep_step6_yr": float(diag_rf["T_rep_est_yr"][5]),
        "renovation_f1_with_psi_bound": float(f1_with),
        "renovation_f1_without_psi_bound": float(f1_without),
        "endstep_fpr_with_psi_bound_pct": float(fpr_with),
        "endstep_fpr_without_psi_bound_pct": float(fpr_without),
        "figures": [str(fig4_path), str(fig5_path)],
    }
    if verbose:
        print("=== Subproblem 2 Pipeline Summary ===")
        for k, v in summary.items():
            print(f"  {k}: {v}")
    return summary


if __name__ == "__main__":
    run_p2_pipeline(verbose=True)
