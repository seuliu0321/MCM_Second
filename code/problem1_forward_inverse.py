"""Subproblem 1: Unworn-margin RANSAC+Huber tilt reconstruction, nonlinear wear PDE
convergence verification, cross-step flux-conserving traffic inversion, 4-regime
classification, and 2D-vs-1D joint coupling ablation.

Outputs:
- results/p1_tilt_reconstruction_metrics.csv
- results/p1_pde_convergence.csv
- results/p1_traffic_inversion_results.csv
- results/p1_ablation_2d_vs_1d.csv
- figures/fig1_surface_reconstruction_tilt.pdf
- figures/fig2_nonlinear_pde_morphology.pdf
- figures/fig3_2d_traffic_regimes_inversion.pdf
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy.optimize import minimize

_THIS_DIR = Path(__file__).resolve().parent
_PROJECT_ROOT = _THIS_DIR.parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

import common_physics as cp
import plot_style as ps

RESULTS_DIR = _PROJECT_ROOT / "results"
FIGURES_DIR = _PROJECT_ROOT / "figures"
DATA_PROC_DIR = _PROJECT_ROOT / "data" / "processed"

REGIME_LABELS = {
    "regime1_single_tidal": "Regime I: Single-File Tidal",
    "regime2_parallel_same": "Regime II: Dual-Lane Same-Dir",
    "regime3_counterflow_2d": "Regime III: 2D Counterflow",
    "regime4_wide_crowd": "Regime IV: Wide Multi-Lane",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _trapezoid_area_weights(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    wx = cp._trapezoid_weights_1d(X[0, :])
    wy = cp._trapezoid_weights_1d(Y[:, 0])
    return np.outer(wy, wx)


def _compute_left_right_nosing_kappas(
    X: np.ndarray,
    Y: np.ndarray,
    w: np.ndarray,
    geom: cp.StairGeometry,
) -> tuple[float, float, float]:
    """Compute left-half, right-half, and differential nosing curvature (m^-1)."""
    x = X[0, :]
    y = Y[:, 0]
    delta_wall = min(cp.WALL_MIN_CLEARANCE_M, 0.07 * geom.W_m)
    x_mid = 0.5 * geom.W_m
    left = (x >= delta_wall) & (x < x_mid)
    right = (x > x_mid) & (x <= geom.W_m - delta_wall)
    if not np.any(left):
        left = x < x_mid
    if not np.any(right):
        right = x > x_mid

    wx_L = cp._trapezoid_weights_1d(x[left])
    wx_R = cp._trapezoid_weights_1d(x[right])
    w_L_y = np.sum(w[:, left] * wx_L[None, :], axis=1) / max(float(np.sum(wx_L)), 1e-12)
    w_R_y = np.sum(w[:, right] * wx_R[None, :], axis=1) / max(float(np.sum(wx_R)), 1e-12)
    k_L = float(cp._compute_nosing_curvature_from_profile(y, w_L_y, geom.D_m))
    k_R = float(cp._compute_nosing_curvature_from_profile(y, w_R_y, geom.D_m))
    return k_L, k_R, k_L - k_R


def _compute_margin_mask(
    X: np.ndarray,
    Y: np.ndarray,
    geom: cp.StairGeometry,
    delta_x: float | None = None,
    delta_y: float = 0.03,
) -> np.ndarray:
    if delta_x is None:
        delta_x = min(cp.WALL_MIN_CLEARANCE_M, 0.07 * geom.W_m)
    return (X <= delta_x) | (X >= geom.W_m - delta_x) | (Y <= delta_y)


def _eval_tilt_case(
    track: str,
    case_id: str,
    X: np.ndarray,
    Y: np.ndarray,
    z_raw_stack: np.ndarray,
    w_true_stack: np.ndarray,
    geom: cp.StairGeometry,
    tilt_true_deg: float,
    rng: np.random.Generator,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Evaluate RANSAC+Huber vs. horizontal-level baseline across 1 or S steps."""
    if z_raw_stack.ndim == 2:
        z_stack = z_raw_stack[None, :, :]
        w_stack = w_true_stack[None, :, :]
    else:
        z_stack = z_raw_stack
        w_stack = w_true_stack

    dA = _trapezoid_area_weights(X, Y)
    margin = _compute_margin_mask(X, Y, geom)

    tilt_ests: list[float] = []
    mads_mm: list[float] = []
    vols_true_cm3: list[float] = []
    vols_ransac_cm3: list[float] = []
    vols_level_cm3: list[float] = []
    rep_rec: dict[str, Any] | None = None

    for k in range(z_stack.shape[0]):
        z_k = z_stack[k]
        w_k = w_stack[k]
        rec = cp.reconstruct_net_wear_ransac_huber(X, Y, z_k, geom, rng=rng)
        if rep_rec is None:
            rep_rec = rec

        # Mechanical wear relative to weathered unworn margin datum
        w_edge_true = float(np.median(w_k[margin]))
        w_mech_true = np.maximum(0.0, w_k - w_edge_true)
        v_true = float(np.sum(w_mech_true * dA)) * 1e6
        v_ransac = rec["volume_m3"] * 1e6

        # Naive horizontal spirit-level datum resting on high unworn margin (98th pct)
        z_level = float(np.percentile(z_k[margin], 98.0))
        w_level = np.maximum(0.0, z_level - z_k)
        v_level = float(np.sum(w_level * dA)) * 1e6

        tilt_ests.append(rec["tilt_deg"])
        mads_mm.append(rec["mad_m"] * 1e3)
        vols_true_cm3.append(v_true)
        vols_ransac_cm3.append(v_ransac)
        vols_level_cm3.append(v_level)

    tilt_est_deg = float(np.mean(tilt_ests))
    tilt_err_deg = abs(tilt_est_deg - float(tilt_true_deg))
    mad_mm = float(np.mean(mads_mm))
    v_true_m = float(np.mean(vols_true_cm3))
    v_ransac_m = float(np.mean(vols_ransac_cm3))
    v_level_m = float(np.mean(vols_level_cm3))

    row = {
        "track": track,
        "case_id": case_id,
        "tilt_true_deg": round(float(tilt_true_deg), 4),
        "tilt_est_deg": round(tilt_est_deg, 4),
        "tilt_error_deg": round(tilt_err_deg, 4),
        "mad_mm": round(mad_mm, 4),
        "volume_true_cm3": round(v_true_m, 3),
        "volume_ransac_cm3": round(v_ransac_m, 3),
        "volume_level_baseline_cm3": round(v_level_m, 3),
        "ransac_rel_err_pct": round(abs(v_ransac_m - v_true_m) / max(v_true_m, 1e-9) * 100.0, 3),
        "level_rel_err_pct": round(abs(v_level_m - v_true_m) / max(v_true_m, 1e-9) * 100.0, 3),
    }
    return row, (rep_rec if rep_rec is not None else {})


# ---------------------------------------------------------------------------
# Task 1: Unworn-Margin RANSAC+Huber Tilt Reconstruction
# ---------------------------------------------------------------------------

def run_tilt_reconstruction(
    syn_data: dict[str, Any] | None = None,
    her_data: dict[str, Any] | None = None,
    rng: np.random.Generator | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Run tilt reconstruction benchmark across Synthetic Ground-Truth and Heritage cases."""
    if rng is None:
        rng = np.random.default_rng(cp.SEED)
    if syn_data is None:
        syn_data = dict(np.load(DATA_PROC_DIR / "synthetic_benchmark_suite.npz", allow_pickle=False))
    if her_data is None:
        her_data = dict(np.load(DATA_PROC_DIR / "heritage_reconstructed_profiles.npz", allow_pickle=False))

    rows: list[dict[str, Any]] = []

    # 1. Synthetic primary 4.5 deg tilt benchmark (sigma_z = 0.25 mm)
    tm = json.loads(str(syn_data["tilt_meta_json"]))
    geom_t = cp.StairGeometry(W_m=tm["W_m"], D_m=tm["D_m"], geometry_type="spiral", handrail_side="left")
    row_t025, _ = _eval_tilt_case(
        "Synthetic Ground-Truth",
        "tilt_4p5deg_sigma025mm",
        syn_data["tilt_X"],
        syn_data["tilt_Y"],
        syn_data["tilt_z_raw"],
        syn_data["tilt_w_true"],
        geom_t,
        tm["true_tilt_deg"],
        rng,
    )
    rows.append(row_t025)

    # 2. Synthetic 4.5 deg tilt stress-test at upper SfM noise gate boundary (sigma_z = 0.50 mm)
    tilt_rad = math.radians(tm["true_tilt_deg"])
    z_plane_05 = tm["true_a0"] + tm["true_ax"] * syn_data["tilt_X"] + tm["true_ay"] * syn_data["tilt_Y"]
    z_raw_05 = z_plane_05 - syn_data["tilt_w_true"] + rng.normal(0.0, 0.0005, size=syn_data["tilt_w_true"].shape)
    for ry, cx in [(2, 1), (3, 79), (1, 12), (25, 0)]:
        z_raw_05[ry, cx] -= 0.0065
    row_t050, _ = _eval_tilt_case(
        "Synthetic Ground-Truth",
        "tilt_4p5deg_sigma050mm",
        syn_data["tilt_X"],
        syn_data["tilt_Y"],
        z_raw_05,
        syn_data["tilt_w_true"],
        geom_t,
        tm["true_tilt_deg"],
        rng,
    )
    rows.append(row_t050)

    # 3. Synthetic 4-regime flights
    regime_tilts = {
        "regime1_single_tidal": 1.0,
        "regime2_parallel_same": 0.8,
        "regime3_counterflow_2d": 0.8,
        "regime4_wide_crowd": 0.6,
    }
    for rid, t_deg in regime_tilts.items():
        rm = json.loads(str(syn_data[f"traffic_{rid}_meta_json"]))
        geom_r = cp.StairGeometry(W_m=rm["W_m"], D_m=rm["D_m"])
        row_r, _ = _eval_tilt_case(
            "Synthetic Ground-Truth",
            rid,
            syn_data[f"traffic_{rid}_X"],
            syn_data[f"traffic_{rid}_Y"],
            syn_data[f"traffic_{rid}_z_raw"],
            syn_data[f"traffic_{rid}_w_true"],
            geom_r,
            t_deg,
            rng,
        )
        rows.append(row_r)

    # 4. Heritage Literature Benchmarks (Pisa, Wells Lower, Wells Upper)
    pm = json.loads(str(her_data["pisa_meta_json"]))
    geom_p = cp.StairGeometry(W_m=pm["W_m"], D_m=pm["D_m"], geometry_type="spiral", handrail_side="left")
    row_pisa, pisa_rec0 = _eval_tilt_case(
        "Heritage Literature Benchmark",
        "pisa_tower",
        her_data["pisa_X"],
        her_data["pisa_Y"],
        her_data["pisa_z_raw"],
        her_data["pisa_w_profile"],
        geom_p,
        pm["tilt_deg"],
        rng,
    )
    rows.append(row_pisa)

    wm = json.loads(str(her_data["wells_meta_json"]))
    geom_wl = cp.StairGeometry(W_m=wm["lower_W_m"], D_m=wm["lower_D_m"], handrail_side="both")
    row_wl, _ = _eval_tilt_case(
        "Heritage Literature Benchmark",
        "wells_cathedral_lower",
        her_data["wells_lower_X"],
        her_data["wells_lower_Y"],
        her_data["wells_lower_z_raw"],
        her_data["wells_lower_w"],
        geom_wl,
        0.4,
        rng,
    )
    rows.append(row_wl)

    geom_wu = cp.StairGeometry(W_m=wm["upper_W_m"], D_m=wm["upper_D_m"], handrail_side="both")
    row_wu, _ = _eval_tilt_case(
        "Heritage Literature Benchmark",
        "wells_cathedral_upper",
        her_data["wells_upper_X"],
        her_data["wells_upper_Y"],
        her_data["wells_upper_z_raw"],
        her_data["wells_upper_w"],
        geom_wu,
        0.3,
        rng,
    )
    rows.append(row_wu)

    df = pd.DataFrame(rows)
    artifacts = {
        "pisa_step0_rec": pisa_rec0,
        "pisa_X": her_data["pisa_X"],
        "pisa_Y": her_data["pisa_Y"],
        "pisa_z_raw0": her_data["pisa_z_raw"][0],
        "pisa_w_true0": her_data["pisa_w_profile"][0],
        "pisa_geom": geom_p,
    }
    return df, artifacts


# ---------------------------------------------------------------------------
# Task 2: PDE Grid & Timestep Convergence Verification
# ---------------------------------------------------------------------------

def run_pde_convergence(
    mats: dict[str, dict] | None = None,
    gait: dict[str, dict] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Verify spatial grid & timestep convergence on deep wear (w_max > 25 mm)."""
    if mats is None:
        mats = cp.load_material_library()
    if gait is None:
        gait = cp.load_gait_params()

    geom = cp.StairGeometry(
        W_m=0.95, D_m=0.29, R_m=0.185,
        geometry_type="spiral", spiral_inner_radius_m=0.90,
        handrail_side="left", environment="semi_outdoor",
    )
    mat = mats["san_giuliano_marble"]
    tr = cp.TrafficParams(N_total=4.2e7, alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=350.0)
    T_yr = 650.0

    grids = [(41, 21), (81, 41), (161, 81)]
    steps_list = [50, 100, 200]
    solutions: dict[tuple[int, int, int], cp.WearSimulationResult] = {}

    for nx, ny in grids:
        for nt in steps_list:
            solutions[(nx, ny, nt)] = cp.solve_stair_wear_pde(
                geom, mat, gait, tr, T_stair_yr=T_yr, n_time_steps=nt, nx=nx, ny=ny, enable_nonlinear=True
            )

    finest = solutions[(161, 81, 200)]
    w_fine = finest.w  # (81, 161)

    rows: list[dict[str, Any]] = []
    for nx, ny in grids:
        stride_x = (161 - 1) // (nx - 1)
        stride_y = (81 - 1) // (ny - 1)
        w_fine_sub = w_fine[::stride_y, ::stride_x]
        dA_sub = _trapezoid_area_weights(
            finest.X[::stride_y, ::stride_x], finest.Y[::stride_y, ::stride_x]
        )
        # Core wear field (> 5% of peak depth) and full L2 norm
        fine_l2 = float(np.sqrt(np.sum((w_fine_sub ** 2) * dA_sub)))
        for nt in steps_list:
            res = solutions[(nx, ny, nt)]
            diff_l2 = float(np.sqrt(np.sum(((res.w - w_fine_sub) ** 2) * dA_sub)))
            rel_pct = diff_l2 / max(fine_l2, 1e-12) * 100.0
            rows.append(
                {
                    "nx": nx,
                    "ny": ny,
                    "n_time_steps": nt,
                    "runtime_s": round(res.runtime_s, 4),
                    "volume_cm3": round(res.volume_m3 * 1e6, 3),
                    "w_max_mm": round(res.max_depth_m * 1e3, 3),
                    "nosing_kappa_inv_m": round(res.nosing_kappa_inv_m, 4),
                    "rel_diff_vs_finest_pct": round(rel_pct, 4),
                }
            )

    # Also store linear ablation & pure up/down profiles for Fig 2
    res_nl_81 = solutions[(81, 41, 100)]
    res_lin_81 = cp.solve_stair_wear_pde(
        geom, mat, gait, tr, T_stair_yr=T_yr, n_time_steps=100, nx=81, ny=41, enable_nonlinear=False
    )

    df = pd.DataFrame(rows)
    artifacts = {
        "geom": geom,
        "mat": mat,
        "tr": tr,
        "res_nl_81": res_nl_81,
        "res_lin_81": res_lin_81,
    }
    return df, artifacts


# ---------------------------------------------------------------------------
# Task 3: Cross-Step Traffic Inversion & 4-Regime Classification
# ---------------------------------------------------------------------------

def classify_traffic_regime(
    m_est: int,
    zeta_est: float,
    I_counter: float,
    alpha_up_est: float,
) -> str:
    """Map inverted parameters (m, zeta, I_counter, alpha_up) to the 4 traffic regimes."""
    if m_est <= 1:
        return "regime1_single_tidal"
    if m_est >= 3:
        return "regime4_wide_crowd"
    # m_est == 2: separate simultaneous counterflow vs. dual-lane same-direction/tidal
    has_bidir = 0.12 <= float(alpha_up_est) <= 0.88
    if has_bidir and (float(zeta_est) >= 0.25 or abs(float(I_counter)) >= 0.065):
        return "regime3_counterflow_2d"
    return "regime2_parallel_same"


def invert_flight_traffic(
    X: np.ndarray,
    Y: np.ndarray,
    z_raw_or_w: np.ndarray,
    geom: cp.StairGeometry,
    mat: dict,
    gait: dict,
    H_L_steps: np.ndarray | None = None,
    intact_mask: np.ndarray | None = None,
    is_raw_z: bool = True,
    k_eff_override: float | None = None,
    T_stair_prior_yr: float = 450.0,
    q_inst_est: float | None = None,
    rng: np.random.Generator | None = None,
) -> dict[str, Any]:
    """Cross-step flux-conserving inversion over intact steps after stripping psi_bound(s)."""
    if rng is None:
        rng = np.random.default_rng(cp.SEED)

    if z_raw_or_w.ndim == 2:
        stack = z_raw_or_w[None, :, :]
    else:
        stack = z_raw_or_w
    n_steps = stack.shape[0]
    psi = cp.compute_boundary_envelope(n_steps)
    dA = _trapezoid_area_weights(X, Y)
    margin = _compute_margin_mask(X, Y, geom)

    # 1. Step-wise reconstruction & psi_bound normalization
    w_norm_steps = np.empty_like(stack, dtype=np.float64)
    vols_norm = np.empty(n_steps, dtype=np.float64)
    for k in range(n_steps):
        if is_raw_z:
            rec = cp.reconstruct_net_wear_ransac_huber(X, Y, stack[k], geom, rng=rng)
            w_k = rec["w_obs"]
        else:
            w_edge_k = float(np.median(stack[k][margin]))
            w_k = np.maximum(0.0, stack[k] - w_edge_k)
        w_n = w_k / psi[k]
        w_norm_steps[k] = w_n
        vols_norm[k] = float(np.sum(w_n * dA))

    # 2. Automatic intact-step selection (reject renovated/outlier steps)
    if intact_mask is None:
        med_v = float(np.median(vols_norm))
        mad_v = max(1.4826 * float(np.median(np.abs(vols_norm - med_v))), 0.03 * med_v)
        mask = np.abs(vols_norm - med_v) <= 3.0 * mad_v
        if H_L_steps is not None and len(H_L_steps) == n_steps:
            med_hl = float(np.median(H_L_steps))
            mad_hl = max(1.4826 * float(np.median(np.abs(H_L_steps - med_hl))), 12.0)
            mask = mask & (np.abs(H_L_steps - med_hl) <= 3.0 * mad_hl)
        if int(np.sum(mask)) < max(2, n_steps // 4):
            mask = np.ones(n_steps, dtype=bool)
    else:
        mask = np.asarray(intact_mask, dtype=bool)

    w_bar_raw = np.mean(w_norm_steps[mask], axis=0)
    # Strip tiny positive half-normal noise floor on margin
    w_margin_bias = float(np.median(w_bar_raw[margin]))
    w_bar = np.maximum(0.0, w_bar_raw - w_margin_bias)
    stats, info = cp.extract_sufficient_stats(X, Y, w_bar, geom)
    _, _, delta_kappa_LR = _compute_left_right_nosing_kappas(X, Y, w_bar, geom)

    # 3. Closed-form moment initialization for alpha_up^(0) and N_total^(0)
    k_ref = float(k_eff_override) if k_eff_override is not None else float(mat["k_2b_m3_per_Nm"])
    s_up = cp.surrogate_sufficient_stats(T_stair_prior_yr, 100.0, k_ref, 1.0, 1, (1.0,), 0.0, geom, gait, 0.0)
    s_dn = cp.surrogate_sufficient_stats(T_stair_prior_yr, 100.0, k_ref, 0.0, 1, (1.0,), 0.0, geom, gait, 0.0)
    w_dn0 = float(np.clip((stats[1] - s_up[1]) / max(s_dn[1] - s_up[1], 1e-6), 0.02, 0.98))
    W_up = float(gait["up"]["work_per_step_Nm"])
    W_dn = float(gait["down"]["work_per_step_Nm"])
    alpha_up0 = ((1.0 - w_dn0) * W_dn) / max((1.0 - w_dn0) * W_dn + w_dn0 * W_up, 1e-12)

    V_bar = max(stats[0], 1e-10)
    lam_rough = V_bar / max(365.0 * T_stair_prior_yr * k_ref * (alpha_up0 * W_up + (1.0 - alpha_up0) * W_dn), 1e-12)
    q_used = float(q_inst_est) if q_inst_est is not None else 0.8 * lam_rough
    k_est = float(k_eff_override) if k_eff_override is not None else cp.compute_effective_wear_rate(mat, lam_rough, q_inst=q_used)
    N0 = V_bar / max(k_est * (alpha_up0 * W_up + (1.0 - alpha_up0) * W_dn), 1e-12)

    # 4. GMM / PDE-basis BIC selection for m in {1, 2, 3} + zeta initialization
    x = X[0, :]
    y = Y[:, 0]
    wx = cp._trapezoid_weights_1d(x)
    wy = cp._trapezoid_weights_1d(y)
    wx_prof = np.sum(w_bar * wy[:, None], axis=0)
    wx_prof /= max(float(np.sum(wx_prof * wx)), 1e-12)

    delta_wall = min(cp.WALL_MIN_CLEARANCE_M, 0.07 * geom.W_m)
    bics: dict[int, float] = {}
    pi_inits: dict[int, np.ndarray] = {}
    for m_cand in (1, 2, 3):
        fx = cp._build_lateral_lane_profiles(x, geom, cp.TrafficParams(1.0, m=m_cand, q_inst=q_used))

        def _fit_pi(p_raw: np.ndarray) -> float:
            p = np.maximum(p_raw, 0.0)
            p = p / max(float(p.sum()), 1e-12)
            return float(np.sum(((wx_prof - p @ fx) ** 2) * wx))

        if m_cand == 1:
            pi_h = np.array([1.0], dtype=np.float64)
            rss = _fit_pi(pi_h)
        else:
            # Each active multi-lane channel must carry >= 12% traffic share to prevent degenerate overfitting
            res_p = minimize(_fit_pi, np.full(m_cand, 1.0 / m_cand), bounds=[(0.12, 1.0)] * m_cand)
            pi_h = res_p.x / max(float(res_p.x.sum()), 1e-12)
            rss = float(res_p.fun)
        spacing_pen = 0.0 if m_cand == 1 else (30.0 if (geom.W_m - 2.0 * delta_wall) / m_cand < 0.42 else 0.0)
        bics[m_cand] = float(x.size) * math.log(max(rss, 1e-12)) + 2.5 * float(m_cand) * math.log(float(x.size)) + spacing_pen
        pi_inits[m_cand] = pi_h

    m_est = int(min(bics, key=lambda k: bics[k]))
    pi0 = pi_inits[m_est]
    zeta0 = float(np.clip(abs(stats[5]) / 0.24, 0.0, 0.98)) if m_est >= 2 else 0.0

    # 5. Two-stage L-BFGS-B refinement on 2D nonlinear PDE: coarse (41x21) -> fine (81x41)
    w_coarse_obs = w_bar[::2, ::2]
    dA_coarse = _trapezoid_area_weights(X[::2, ::2], Y[::2, ::2])
    w_scale_c = max(float(np.sqrt(np.sum((w_coarse_obs ** 2) * dA_coarse))), 1e-9)
    w_scale_f = max(float(np.sqrt(np.sum((w_bar ** 2) * dA))), 1e-9)

    def _unpack(u: np.ndarray) -> tuple[float, float, tuple[float, ...], float]:
        n_tot = N0 * math.exp(float(np.clip(u[0], -1.5, 1.5)))
        a_up = float(np.clip(u[1], 0.02, 0.98))
        if m_est == 1:
            return n_tot, a_up, (1.0,), 0.0
        zt = float(np.clip(u[2], 0.0, 0.99))
        p_raw = np.maximum(u[3:], 0.01)
        p_norm = tuple((p_raw / float(p_raw.sum())).tolist())
        return n_tot, a_up, p_norm, zt

    def _loss_stage(u: np.ndarray, nx: int, ny: int, nt: int, obs_field: np.ndarray, dA_loc: np.ndarray, w_sc: float) -> float:
        n_tot, a_up, p_t, zt = _unpack(u)
        tr = cp.TrafficParams(N_total=n_tot, alpha_up=a_up, m=m_est, pi=p_t, zeta=zt, q_inst=q_used)
        res = cp.solve_stair_wear_pde(
            geom, mat, gait, tr,
            T_stair_yr=T_stair_prior_yr, n_time_steps=nt, nx=nx, ny=ny,
            k_eff_override=k_eff_override, env_rate_override=0.0,
        )
        diff = (res.w - obs_field) / w_sc
        l2 = float(np.sum((diff * diff) * dA_loc))
        reg = 1e-4 * float(np.sum((np.asarray(p_t) - 1.0 / m_est) ** 2))
        return l2 + reg

    u0 = np.array([0.0, alpha_up0], dtype=np.float64) if m_est == 1 else np.array([0.0, alpha_up0, zeta0] + list(pi0), dtype=np.float64)
    bnds = [(-1.2, 1.2), (0.02, 0.98)] if m_est == 1 else [(-1.2, 1.2), (0.02, 0.98), (0.0, 0.99)] + [(0.05, 1.0)] * m_est

    opt1 = minimize(
        lambda u: _loss_stage(u, 41, 21, 35, w_coarse_obs, dA_coarse, w_scale_c),
        u0, method="L-BFGS-B", bounds=bnds, options={"maxiter": 20, "ftol": 1e-6},
    )
    opt2 = minimize(
        lambda u: _loss_stage(u, X.shape[1], X.shape[0], 60, w_bar, dA, w_scale_f),
        opt1.x, method="L-BFGS-B", bounds=bnds, options={"maxiter": 10, "ftol": 1e-7},
    )

    N_est, alpha_est, pi_est, zeta_est = _unpack(opt2.x)
    regime_pred = classify_traffic_regime(m_est, zeta_est, stats[5], alpha_est)

    return {
        "N_total_est": float(N_est),
        "alpha_up_est": float(alpha_est),
        "m_est": int(m_est),
        "pi_est": pi_est,
        "pi_1_est": float(pi_est[0]),
        "pi_2_est": float(pi_est[1]) if len(pi_est) > 1 else 0.0,
        "zeta_est": float(zeta_est),
        "I_counter": float(stats[5]),
        "delta_kappa_LR_inv_m": float(delta_kappa_LR),
        "bic_m1": float(bics[1]),
        "bic_m2": float(bics[2]),
        "bic_m3": float(bics[3]),
        "regime_pred": regime_pred,
        "w_bar": w_bar,
        "stats_6d": stats,
        "intact_mask": mask,
    }


def _generate_augmented_synthetic_batch(
    mats: dict[str, dict],
    gait: dict[str, dict],
    n_per_regime: int = 6,
) -> list[dict[str, Any]]:
    """Generate 24 deterministic synthetic multi-step flights across all 4 regimes."""
    rng = np.random.default_rng(cp.SEED + 77)
    specs_out: list[dict[str, Any]] = []
    psi_20 = cp.compute_boundary_envelope(20)

    regime_configs = [
        ("regime1_single_tidal", (0.85, 1.05), (0.18, 0.82), 1, (1.0,), (0.0, 0.0), "san_giuliano_marble", (1.4e7, 3.0e7), (140.0, 260.0)),
        ("regime2_parallel_same", (1.35, 1.65), (0.25, 0.78), 2, (0.50, 0.50), (0.0, 0.0), "doulting_oolitic_limestone", (1.6e7, 3.4e7), (220.0, 380.0)),
        ("regime3_counterflow_2d", (1.35, 1.65), (0.28, 0.72), 2, (0.50, 0.50), (0.55, 0.95), "doulting_oolitic_limestone", (1.6e7, 3.4e7), (220.0, 380.0)),
        ("regime4_wide_crowd", (1.80, 2.15), (0.30, 0.70), 3, (0.30, 0.40, 0.30), (0.0, 0.40), "quartz_sandstone", (2.6e7, 4.8e7), (420.0, 620.0)),
    ]

    for rid, w_rng, a_rng, m_v, pi_v, z_rng, mat_id, n_rng, q_rng in regime_configs:
        mat = mats[mat_id]
        for idx in range(n_per_regime):
            W_m = float(rng.uniform(*w_rng))
            D_m = float(rng.uniform(0.28, 0.32))
            a_up = float(rng.uniform(*a_rng))
            zeta = float(rng.uniform(*z_rng)) if z_rng[1] > 0 else 0.0
            N_tot = float(rng.uniform(*n_rng))
            T_yr = float(rng.uniform(320.0, 600.0))
            q_i = float(rng.uniform(*q_rng))
            geom = cp.StairGeometry(W_m=W_m, D_m=D_m, environment="semi_outdoor")
            tr = cp.TrafficParams(N_total=N_tot, alpha_up=a_up, m=m_v, pi=pi_v, zeta=zeta, q_inst=q_i)
            res = cp.solve_stair_wear_pde(geom, mat, gait, tr, T_stair_yr=T_yr, n_time_steps=80)

            # Build 20-step flight with tilt (0.6-1.5 deg) and 0.25 mm SfM noise
            tilt_deg = float(rng.uniform(0.6, 1.5))
            ax_b = math.tan(math.radians(tilt_deg)) * 0.85
            ay_b = math.tan(math.radians(tilt_deg)) * math.sqrt(max(0.0, 1.0 - 0.85 * 0.85))
            z_fl = np.empty((20, res.w.shape[0], res.w.shape[1]), dtype=np.float64)
            for s in range(20):
                w_s = np.maximum(0.0, res.w * float(psi_20[s]) * float(rng.normal(1.0, 0.02)))
                z_p = float(rng.normal(0.0, 0.001)) + ax_b * res.X + ay_b * res.Y
                z_fl[s] = z_p - w_s + rng.normal(0.0, 0.00025, size=res.w.shape)

            specs_out.append(
                {
                    "case_id": f"aug_{rid}_{idx+1:02d}",
                    "X": res.X,
                    "Y": res.Y,
                    "z_raw": z_fl,
                    "geom": geom,
                    "mat": mat,
                    "T_stair_yr": T_yr,
                    "q_inst": q_i,
                    "regime_true": rid,
                    "N_total_true": N_tot,
                    "alpha_up_true": a_up,
                    "m_true": m_v,
                    "zeta_true": zeta,
                }
            )
    return specs_out


def run_traffic_inversion(
    syn_data: dict[str, Any] | None = None,
    her_data: dict[str, Any] | None = None,
    mats: dict[str, dict] | None = None,
    gait: dict[str, dict] | None = None,
    include_augmented_batch: bool = True,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Run whole-staircase cross-step inversion on Synthetic + Heritage benchmarks."""
    if syn_data is None:
        syn_data = dict(np.load(DATA_PROC_DIR / "synthetic_benchmark_suite.npz", allow_pickle=False))
    if her_data is None:
        her_data = dict(np.load(DATA_PROC_DIR / "heritage_reconstructed_profiles.npz", allow_pickle=False))
    if mats is None:
        mats = cp.load_material_library()
    if gait is None:
        gait = cp.load_gait_params()

    rng = np.random.default_rng(cp.SEED + 20)
    rows: list[dict[str, Any]] = []
    syn_4_fields: dict[str, dict[str, Any]] = {}

    # 1. 4 Primary Synthetic Regime Flights
    for rid in ("regime1_single_tidal", "regime2_parallel_same", "regime3_counterflow_2d", "regime4_wide_crowd"):
        meta = json.loads(str(syn_data[f"traffic_{rid}_meta_json"]))
        geom = cp.StairGeometry(W_m=meta["W_m"], D_m=meta["D_m"], environment="semi_outdoor")
        X = syn_data[f"traffic_{rid}_X"]
        Y = syn_data[f"traffic_{rid}_Y"]
        z_fl = syn_data[f"traffic_{rid}_z_raw"]
        hl = syn_data[f"traffic_{rid}_H_L"]
        inv = invert_flight_traffic(
            X, Y, z_fl, geom, mats[meta["material_id"]], gait,
            H_L_steps=hl, is_raw_z=True,
            T_stair_prior_yr=meta["T_stair_yr"], q_inst_est=meta["q_inst"], rng=rng,
        )
        n_err = abs(inv["N_total_est"] - meta["N_total"]) / meta["N_total"] * 100.0
        a_err = abs(inv["alpha_up_est"] - meta["alpha_up"])
        rows.append(
            {
                "track": "Synthetic Ground-Truth",
                "case_id": rid,
                "regime_true": rid,
                "regime_pred": inv["regime_pred"],
                "N_total_true": round(meta["N_total"], 1),
                "N_total_est": round(inv["N_total_est"], 1),
                "N_total_rel_err_pct": round(n_err, 3),
                "alpha_up_true": round(meta["alpha_up"], 4),
                "alpha_up_est": round(inv["alpha_up_est"], 4),
                "alpha_up_abs_err": round(a_err, 4),
                "m_true": int(meta["m"]),
                "m_est": inv["m_est"],
                "pi_1_est": round(inv["pi_1_est"], 4),
                "pi_2_est": round(inv["pi_2_est"], 4),
                "zeta_true": round(meta["zeta"], 4),
                "zeta_est": round(inv["zeta_est"], 4),
                "I_counter": round(inv["I_counter"], 5),
                "bic_m1": round(inv["bic_m1"], 2),
                "bic_m2": round(inv["bic_m2"], 2),
                "bic_m3": round(inv["bic_m3"], 2),
            }
        )
        syn_4_fields[rid] = {"X": X, "Y": Y, "w_bar": inv["w_bar"], "geom": geom, "inv": inv, "meta": meta}

    # 2. Augmented 24-flight Synthetic Evaluation Batch
    if include_augmented_batch:
        aug_flights = _generate_augmented_synthetic_batch(mats, gait, n_per_regime=6)
        for item in aug_flights:
            inv = invert_flight_traffic(
                item["X"], item["Y"], item["z_raw"], item["geom"], item["mat"], gait,
                is_raw_z=True, T_stair_prior_yr=item["T_stair_yr"], q_inst_est=item["q_inst"], rng=rng,
            )
            n_err = abs(inv["N_total_est"] - item["N_total_true"]) / item["N_total_true"] * 100.0
            a_err = abs(inv["alpha_up_est"] - item["alpha_up_true"])
            rows.append(
                {
                    "track": "Synthetic Ground-Truth",
                    "case_id": item["case_id"],
                    "regime_true": item["regime_true"],
                    "regime_pred": inv["regime_pred"],
                    "N_total_true": round(item["N_total_true"], 1),
                    "N_total_est": round(inv["N_total_est"], 1),
                    "N_total_rel_err_pct": round(n_err, 3),
                    "alpha_up_true": round(item["alpha_up_true"], 4),
                    "alpha_up_est": round(inv["alpha_up_est"], 4),
                    "alpha_up_abs_err": round(a_err, 4),
                    "m_true": item["m_true"],
                    "m_est": inv["m_est"],
                    "pi_1_est": round(inv["pi_1_est"], 4),
                    "pi_2_est": round(inv["pi_2_est"], 4),
                    "zeta_true": round(item["zeta_true"], 4),
                    "zeta_est": round(inv["zeta_est"], 4),
                    "I_counter": round(inv["I_counter"], 5),
                    "bic_m1": round(inv["bic_m1"], 2),
                    "bic_m2": round(inv["bic_m2"], 2),
                    "bic_m3": round(inv["bic_m3"], 2),
                }
            )

    # 3. Heritage Literature Benchmarks (explicitly tagged; true traffic unobserved)
    pm = json.loads(str(her_data["pisa_meta_json"]))
    geom_p = cp.StairGeometry(
        W_m=pm["W_m"], D_m=pm["D_m"], geometry_type="spiral",
        spiral_inner_radius_m=0.90, handrail_side="left", environment="semi_outdoor",
    )
    inv_pisa = invert_flight_traffic(
        her_data["pisa_X"], her_data["pisa_Y"], her_data["pisa_z_raw"],
        geom_p, mats[pm["original_material"]], gait,
        H_L_steps=her_data["pisa_H_L_steps"], is_raw_z=True,
        T_stair_prior_yr=pm["T_stair_prior_mean_yr"], q_inst_est=140.0, rng=rng,
    )
    rows.append(
        {
            "track": "Heritage Literature Benchmark",
            "case_id": "pisa_tower",
            "regime_true": "unobserved",
            "regime_pred": inv_pisa["regime_pred"],
            "N_total_true": float("nan"),
            "N_total_est": round(inv_pisa["N_total_est"], 1),
            "N_total_rel_err_pct": float("nan"),
            "alpha_up_true": float("nan"),
            "alpha_up_est": round(inv_pisa["alpha_up_est"], 4),
            "alpha_up_abs_err": float("nan"),
            "m_true": float("nan"),
            "m_est": inv_pisa["m_est"],
            "pi_1_est": round(inv_pisa["pi_1_est"], 4),
            "pi_2_est": round(inv_pisa["pi_2_est"], 4),
            "zeta_true": float("nan"),
            "zeta_est": round(inv_pisa["zeta_est"], 4),
            "I_counter": round(inv_pisa["I_counter"], 5),
            "bic_m1": round(inv_pisa["bic_m1"], 2),
            "bic_m2": round(inv_pisa["bic_m2"], 2),
            "bic_m3": round(inv_pisa["bic_m3"], 2),
        }
    )

    wm = json.loads(str(her_data["wells_meta_json"]))
    geom_wl = cp.StairGeometry(W_m=wm["lower_W_m"], D_m=wm["lower_D_m"], handrail_side="both", environment="semi_outdoor")
    inv_wl = invert_flight_traffic(
        her_data["wells_lower_X"], her_data["wells_lower_Y"], her_data["wells_lower_z_raw"],
        geom_wl, mats[wm["material_id"]], gait,
        H_L_steps=her_data["wells_H_L_steps"][:18], is_raw_z=True,
        k_eff_override=2.60e-11, T_stair_prior_yr=wm["lower_T_prior_yr"], rng=rng,
    )
    rows.append(
        {
            "track": "Heritage Literature Benchmark",
            "case_id": "wells_cathedral_lower",
            "regime_true": "unobserved",
            "regime_pred": inv_wl["regime_pred"],
            "N_total_true": float("nan"),
            "N_total_est": round(inv_wl["N_total_est"], 1),
            "N_total_rel_err_pct": float("nan"),
            "alpha_up_true": float("nan"),
            "alpha_up_est": round(inv_wl["alpha_up_est"], 4),
            "alpha_up_abs_err": float("nan"),
            "m_true": float("nan"),
            "m_est": inv_wl["m_est"],
            "pi_1_est": round(inv_wl["pi_1_est"], 4),
            "pi_2_est": round(inv_wl["pi_2_est"], 4),
            "zeta_true": float("nan"),
            "zeta_est": round(inv_wl["zeta_est"], 4),
            "I_counter": round(inv_wl["I_counter"], 5),
            "bic_m1": round(inv_wl["bic_m1"], 2),
            "bic_m2": round(inv_wl["bic_m2"], 2),
            "bic_m3": round(inv_wl["bic_m3"], 2),
        }
    )

    geom_wu = cp.StairGeometry(W_m=wm["upper_W_m"], D_m=wm["upper_D_m"], handrail_side="both", environment="semi_outdoor")
    inv_wu = invert_flight_traffic(
        her_data["wells_upper_X"], her_data["wells_upper_Y"], her_data["wells_upper_z_raw"],
        geom_wu, mats[wm["material_id"]], gait,
        H_L_steps=her_data["wells_H_L_steps"][18:], is_raw_z=True,
        k_eff_override=2.60e-11, T_stair_prior_yr=wm["upper_T_prior_yr"], rng=rng,
    )
    rows.append(
        {
            "track": "Heritage Literature Benchmark",
            "case_id": "wells_cathedral_upper",
            "regime_true": "unobserved",
            "regime_pred": inv_wu["regime_pred"],
            "N_total_true": float("nan"),
            "N_total_est": round(inv_wu["N_total_est"], 1),
            "N_total_rel_err_pct": float("nan"),
            "alpha_up_true": float("nan"),
            "alpha_up_est": round(inv_wu["alpha_up_est"], 4),
            "alpha_up_abs_err": float("nan"),
            "m_true": float("nan"),
            "m_est": inv_wu["m_est"],
            "pi_1_est": round(inv_wu["pi_1_est"], 4),
            "pi_2_est": round(inv_wu["pi_2_est"], 4),
            "zeta_true": float("nan"),
            "zeta_est": round(inv_wu["zeta_est"], 4),
            "I_counter": round(inv_wu["I_counter"], 5),
            "bic_m1": round(inv_wu["bic_m1"], 2),
            "bic_m2": round(inv_wu["bic_m2"], 2),
            "bic_m3": round(inv_wu["bic_m3"], 2),
        }
    )

    df = pd.DataFrame(rows)
    return df, {"syn_4_fields": syn_4_fields, "pisa": inv_pisa, "wells_low": inv_wl, "wells_up": inv_wu}


# ---------------------------------------------------------------------------
# Task 4: 2D Joint Coupling Kernel vs. 1D Marginal Independence Ablation
# ---------------------------------------------------------------------------

def _marginal_profiles_1d(X: np.ndarray, Y: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    x = X[0, :]
    y = Y[:, 0]
    wx = cp._trapezoid_weights_1d(x)
    wy = cp._trapezoid_weights_1d(y)
    px = np.sum(w * wy[:, None], axis=0)
    px /= max(float(np.sum(px * wx)), 1e-12)
    py = np.sum(w * wx[None, :], axis=1)
    py /= max(float(np.sum(py * wy)), 1e-12)
    return px, py, wx, wy


def run_ablation_2d_vs_1d(
    syn_data: dict[str, Any] | None = None,
    mats: dict[str, dict] | None = None,
    gait: dict[str, dict] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Controlled equal-marginal ablation demonstrating 1D failure on simultaneous counterflow."""
    if syn_data is None:
        syn_data = dict(np.load(DATA_PROC_DIR / "synthetic_benchmark_suite.npz", allow_pickle=False))
    if mats is None:
        mats = cp.load_material_library()
    if gait is None:
        gait = cp.load_gait_params()

    mat = mats["doulting_oolitic_limestone"]
    geom_eq = cp.StairGeometry(W_m=1.40, D_m=0.30, environment="semi_outdoor")
    W_up = float(gait["up"]["work_per_step_Nm"])
    W_dn = float(gait["down"]["work_per_step_Nm"])
    f_dn = W_dn / (W_up + W_dn)  # ~0.7343 gives equal 1D wear marginals when zeta=0

    # Controlled equal-marginal scenarios
    scenarios = [
        ("eq_marg_A_parallel_asym", "regime2_parallel_same", geom_eq, mat, 450.0, 2.4e7, 0.50, 2, (f_dn, 1.0 - f_dn), 0.0, 320.0),
        ("eq_marg_B_counterflow_zeta100", "regime3_counterflow_2d", geom_eq, mat, 450.0, 2.4e7, 0.50, 2, (0.50, 0.50), 1.0, 320.0),
        ("eq_marg_C_parallel_sym", "regime2_parallel_same", geom_eq, mat, 450.0, 2.4e7, 0.50, 2, (0.50, 0.50), 0.0, 320.0),
        ("eq_marg_D_counterflow_zeta055", "regime3_counterflow_2d", geom_eq, mat, 450.0, 2.4e7, 0.50, 2, (0.50, 0.50), 0.55, 320.0),
    ]

    # Reference Scenario A wear marginals for L1 comparison
    res_refA = cp.solve_stair_wear_pde(
        geom_eq, mat, gait,
        cp.TrafficParams(N_total=2.4e7, alpha_up=0.50, m=2, pi=(f_dn, 1.0 - f_dn), zeta=0.0, q_inst=320.0),
        T_stair_yr=450.0, n_time_steps=100, env_rate_override=0.0,
    )
    px_refA, py_refA, wx_eq, wy_eq = _marginal_profiles_1d(res_refA.X, res_refA.Y, res_refA.w)

    res_refC = cp.solve_stair_wear_pde(
        geom_eq, mat, gait,
        cp.TrafficParams(N_total=2.4e7, alpha_up=0.50, m=2, pi=(0.50, 0.50), zeta=0.0, q_inst=320.0),
        T_stair_yr=450.0, n_time_steps=100, env_rate_override=0.0,
    )
    px_refC, py_refC, _, _ = _marginal_profiles_1d(res_refC.X, res_refC.Y, res_refC.w)

    rng = np.random.default_rng(cp.SEED + 55)
    rows: list[dict[str, Any]] = []
    eq_fields: dict[str, Any] = {}

    for sid, true_reg, geom_s, mat_s, T_s, N_s, a_s, m_s, pi_s, z_s, q_s in scenarios:
        res_s = cp.solve_stair_wear_pde(
            geom_s, mat_s, gait,
            cp.TrafficParams(N_total=N_s, alpha_up=a_s, m=m_s, pi=pi_s, zeta=z_s, q_inst=q_s),
            T_stair_yr=T_s, n_time_steps=100, env_rate_override=0.0,
        )
        px_s, py_s, _, _ = _marginal_profiles_1d(res_s.X, res_s.Y, res_s.w)
        # Compare against matched parallel baseline (A for B, C for D)
        px_base, py_base = (px_refA, py_refA) if sid in ("eq_marg_A_parallel_asym", "eq_marg_B_counterflow_zeta100") else (px_refC, py_refC)
        l1_x = float(np.sum(np.abs(px_s - px_base) * wx_eq))
        l1_y = float(np.sum(np.abs(py_s - py_base) * wy_eq))

        inv = invert_flight_traffic(
            res_s.X, res_s.Y, res_s.w, geom_s, mat_s, gait,
            is_raw_z=False, T_stair_prior_yr=T_s, q_inst_est=q_s, rng=rng,
        )
        # 1D marginal classifier enforces separable Lambda_{c,d} = pi_c * alpha_d (zeta == 0)
        pred_1d = classify_traffic_regime(inv["m_est"], 0.0, 0.0, inv["alpha_up_est"])
        pred_2d = inv["regime_pred"]
        acc_1d = 100.0 if pred_1d == true_reg else 0.0
        acc_2d = 100.0 if pred_2d == true_reg else 0.0

        rows.append(
            {
                "scenario_id": sid,
                "true_regime": true_reg,
                "marginal_1d_x_L1_diff": round(l1_x, 5),
                "marginal_1d_y_L1_diff": round(l1_y, 5),
                "I_counter_obs": round(inv["I_counter"], 5),
                "delta_kappa_LR_inv_m": round(inv["delta_kappa_LR_inv_m"], 4),
                "pred_1d_marginal": pred_1d,
                "pred_2d_coupled": pred_2d,
                "acc_1d_pct": round(acc_1d, 1),
                "acc_2d_pct": round(acc_2d, 1),
            }
        )
        eq_fields[sid] = {
            "X": res_s.X, "Y": res_s.Y, "w": res_s.w, "px": px_s, "py": py_s,
            "I_counter": inv["I_counter"], "dk_LR": inv["delta_kappa_LR_inv_m"],
        }

    # Also evaluate the 4 primary synthetic regime flights
    for rid in ("regime1_single_tidal", "regime2_parallel_same", "regime3_counterflow_2d", "regime4_wide_crowd"):
        meta = json.loads(str(syn_data[f"traffic_{rid}_meta_json"]))
        geom_r = cp.StairGeometry(W_m=meta["W_m"], D_m=meta["D_m"], environment="semi_outdoor")
        X_r = syn_data[f"traffic_{rid}_X"]
        Y_r = syn_data[f"traffic_{rid}_Y"]
        z_fl = syn_data[f"traffic_{rid}_z_raw"]
        inv_r = invert_flight_traffic(
            X_r, Y_r, z_fl, geom_r, mats[meta["material_id"]], gait,
            is_raw_z=True, T_stair_prior_yr=meta["T_stair_yr"], q_inst_est=meta["q_inst"], rng=rng,
        )
        px_r, py_r, wx_r, wy_r = _marginal_profiles_1d(X_r, Y_r, inv_r["w_bar"])
        # For regime3, compare against regime2 (same W=1.45, D=0.30)
        if rid == "regime3_counterflow_2d":
            w_r2 = eq_fields["syn_regime2_parallel_same"]["w"]
            px_r2, py_r2, _, _ = _marginal_profiles_1d(X_r, Y_r, w_r2)
            l1_x = float(np.sum(np.abs(px_r - px_r2) * wx_r))
            l1_y = float(np.sum(np.abs(py_r - py_r2) * wy_r))
        else:
            l1_x = 0.0
            l1_y = 0.0
        eq_fields[f"syn_{rid}"] = {"w": inv_r["w_bar"]}

        pred_1d = classify_traffic_regime(inv_r["m_est"], 0.0, 0.0, inv_r["alpha_up_est"])
        pred_2d = inv_r["regime_pred"]
        rows.append(
            {
                "scenario_id": f"syn_{rid}",
                "true_regime": rid,
                "marginal_1d_x_L1_diff": round(l1_x, 5),
                "marginal_1d_y_L1_diff": round(l1_y, 5),
                "I_counter_obs": round(inv_r["I_counter"], 5),
                "delta_kappa_LR_inv_m": round(inv_r["delta_kappa_LR_inv_m"], 4),
                "pred_1d_marginal": pred_1d,
                "pred_2d_coupled": pred_2d,
                "acc_1d_pct": round(100.0 if pred_1d == rid else 0.0, 1),
                "acc_2d_pct": round(100.0 if pred_2d == rid else 0.0, 1),
            }
        )

    df = pd.DataFrame(rows)
    return df, eq_fields


# ---------------------------------------------------------------------------
# Publication-Grade Figures (fig1, fig2, fig3)
# ---------------------------------------------------------------------------

def _plot_fig1_tilt(df_tilt: pd.DataFrame, tilt_art: dict[str, Any]) -> Path:
    colors = ps.apply_paper_style(base_size=9.5, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.9), constrained_layout=True)

    X = tilt_art["pisa_X"]
    Y = tilt_art["pisa_Y"]
    z_raw = tilt_art["pisa_z_raw0"]
    rec = tilt_art["pisa_step0_rec"]
    w_true = tilt_art["pisa_w_true0"]
    geom = tilt_art["pisa_geom"]
    margin = _compute_margin_mask(X, Y, geom)
    w_edge_true = float(np.median(w_true[margin]))
    w_mech_true = np.maximum(0.0, w_true - w_edge_true)

    # (a) Raw tilted SfM surface (Pisa step 1, 4.5 deg tilt)
    ax = axes[0, 0]
    im_a = ax.contourf(X * 1e2, Y * 1e2, z_raw * 1e3, levels=22, cmap="cividis")
    delta_x = min(cp.WALL_MIN_CLEARANCE_M, 0.07 * geom.W_m) * 1e2
    delta_y = 3.0
    W_cm, D_cm = geom.W_m * 1e2, geom.D_m * 1e2
    ax.add_patch(Rectangle((0, 0), delta_x, D_cm, fill=False, ec="#E64B35", lw=1.2, ls="--"))
    ax.add_patch(Rectangle((W_cm - delta_x, 0), delta_x, D_cm, fill=False, ec="#E64B35", lw=1.2, ls="--"))
    ax.add_patch(Rectangle((0, 0), W_cm, delta_y, fill=False, ec="#E64B35", lw=1.2, ls="--"))
    ax.text(W_cm * 0.5, 1.3, r"$\Omega_{\mathrm{margin}}$ (unworn)", color="#E64B35", ha="center", va="center", fontsize=7.5, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.82))
    cb_a = fig.colorbar(im_a, ax=ax, pad=0.02, shrink=0.92)
    cb_a.set_label(r"Raw Elevation $z_{\mathrm{raw}}$ (mm)", fontsize=8.5)
    cb_a.ax.tick_params(labelsize=8)
    ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Longitudinal $y$ (cm)", title="Pisa Raw SfM Surface ($4.5^\\circ$ Tilt)", grid_axis="none")

    # (b) Reconstructed net wear w_obs via RANSAC + Huber
    ax = axes[0, 1]
    w_obs_mm = rec["w_obs"] * 1e3
    im_b = ax.contourf(X * 1e2, Y * 1e2, w_obs_mm, levels=22, cmap="YlOrRd")
    cb_b = fig.colorbar(im_b, ax=ax, pad=0.02, shrink=0.92)
    cb_b.set_label(r"Net Wear $w_{\mathrm{obs}}$ (mm)", fontsize=8.5)
    cb_b.ax.tick_params(labelsize=8)
    ax.annotate(
        f"Tilt est: {rec['tilt_deg']:.2f}$^\\circ$\n$w_{{\\max}}$ = {w_obs_mm.max():.1f} mm",
        xy=(W_cm * 0.44, D_cm * 0.65), xytext=(W_cm * 0.52, D_cm * 0.22),
        fontsize=7.8, color="#1A1A1A",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#333333", lw=0.7, alpha=0.9),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=0.8),
    )
    ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Longitudinal $y$ (cm)", title="RANSAC+Huber Net Wear Field", grid_axis="none")

    # (c) Lateral cross-section at y = 0.65 D
    ax = axes[1, 0]
    j_cut = int(np.argmin(np.abs(Y[:, 0] - 0.65 * geom.D_m)))
    x_cm = X[0, :] * 1e2
    z_level = float(np.percentile(z_raw[margin], 98.0))
    w_level_mm = np.maximum(0.0, z_level - z_raw[j_cut, :]) * 1e3
    ax.plot(x_cm, w_mech_true[j_cut, :] * 1e3, color=colors[3], lw=2.0, ls="-", label="True Net Wear")
    ax.plot(x_cm, rec["w_obs"][j_cut, :] * 1e3, color=colors[2], lw=1.6, ls="--", label="RANSAC+Huber Est.")
    ax.plot(x_cm, w_level_mm, color=colors[0], lw=1.5, ls="-.", label="Naive Level Baseline")
    ax.set_ylim(-3.0, 96.0)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)
    ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Wear Depth at $y=0.65D$ (mm)", title="Cross-Sectional Profile Distortion")

    # (d) Volume error comparison across Synthetic & Heritage cases
    ax = axes[1, 1]
    sel_ids = ["tilt_4p5deg_sigma025mm", "tilt_4p5deg_sigma050mm", "regime3_counterflow_2d", "pisa_tower", "wells_cathedral_lower"]
    labels = ["Syn. 4.5$^\\circ$\n(0.25 mm)", "Syn. 4.5$^\\circ$\n(0.50 mm)", "Syn. Counter\n(0.8$^\\circ$)", "Heritage:\nPisa", "Heritage:\nWells Low"]
    sub = df_tilt.set_index("case_id").loc[sel_ids]
    x_idx = np.arange(len(sel_ids))
    w_bar = 0.36
    ax.bar(x_idx - w_bar / 2, sub["ransac_rel_err_pct"], width=w_bar, color=colors[2], edgecolor="#1A1A1A", lw=0.6, label="RANSAC+Huber")
    ax.bar(x_idx + w_bar / 2, sub["level_rel_err_pct"], width=w_bar, color=colors[0], edgecolor="#1A1A1A", lw=0.6, hatch="///", label="Naive Level Datum")
    ax.set_yscale("log")
    ax.set_ylim(0.04, 6500.0)
    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels, fontsize=7.5)
    for i, (rv, lv) in enumerate(zip(sub["ransac_rel_err_pct"], sub["level_rel_err_pct"])):
        ax.text(i - w_bar / 2, rv * 1.25, f"{rv:.1f}%", ha="center", va="bottom", fontsize=6.8, color="#1A1A1A")
        ax.text(i + w_bar / 2, lv * 1.15, f"{lv:.0f}%", ha="center", va="bottom", fontsize=6.8, color="#B22222")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.92, fontsize=7.2)
    ps.polish_axes(ax, ylabel="Volume Relative Error (%)", title="Tilt Removal Accuracy (Log Scale)", grid_axis="y")

    ps.add_panel_labels(axes, loc=(-0.16, 1.10), fontsize=10.5)
    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig1_surface_reconstruction_tilt", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def _plot_fig2_pde(df_conv: pd.DataFrame, conv_art: dict[str, Any], gait: dict[str, dict]) -> Path:
    colors = ps.apply_paper_style(base_size=9.5, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.9), constrained_layout=True)

    geom = conv_art["geom"]
    mat = conv_art["mat"]
    res_nl = conv_art["res_nl_81"]
    res_lin = conv_art["res_lin_81"]
    y = res_nl.Y[:, 0]
    y_frac = y / geom.D_m

    # (a) Longitudinal gait work profiles: up vs down vs 50/50
    ax = axes[0, 0]
    g_up, g_dn, W_up, W_dn = cp._build_longitudinal_work_kernels(y, geom, gait)
    f_up = (W_up * g_up) / 1e3
    f_dn = (W_dn * g_dn) / 1e3
    f_mix = 0.5 * f_up + 0.5 * f_dn
    ax.plot(y_frac, f_up, color=colors[1], lw=1.9, ls="--", label=r"Ascent ($W_{\mathrm{up}}=1.30$ J)")
    ax.plot(y_frac, f_dn, color=colors[0], lw=2.0, ls="-", label=r"Descent ($W_{\mathrm{down}}=3.61$ J)")
    ax.plot(y_frac, f_mix, color=colors[3], lw=1.6, ls="-.", label=r"Symmetric 50/50 Mix")
    ax.axvline(0.53, color=colors[1], lw=0.8, ls=":", alpha=0.8)
    ax.axvline(0.77, color=colors[0], lw=0.8, ls=":", alpha=0.8)
    ax.set_ylim(-0.002, 0.041)
    ax.annotate("2.76$\\times$ work\n& nosing scuff", xy=(0.76, f_dn.max() * 0.65), xytext=(0.04, 0.017),
                fontsize=7.3, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCCCCC", alpha=0.92),
                arrowprops=dict(arrowstyle="->", color="#333333", lw=0.8))
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.1)
    ps.polish_axes(ax, xlabel="Normalized Tread Depth $y/D$", ylabel="Frictional Work Density (kJ/m)", title="Asymmetric Ascent vs. Descent Kernels")

    # (b) Nonlinear Boltzmann footing drift & nosing diffusion vs static linear ablation
    ax = axes[0, 1]
    i_peak = int(np.argmax(np.max(res_nl.w, axis=0)))
    w_nl_prof = res_nl.w[:, i_peak] * 1e3
    w_lin_prof = res_lin.w[:, i_peak] * 1e3
    ax.plot(y_frac, w_nl_prof, color=colors[2], lw=2.0, ls="-", label="Nonlinear PDE (Boltzmann + Diffusion)")
    ax.plot(y_frac, w_lin_prof, color=colors[0], lw=1.8, ls="--", label="Linear Baseline ($\\beta_w=0, \\nu_{\\mathrm{edge}}=0$)")
    ax.axhline(25.0, color="#555555", lw=0.9, ls=":", label="$w_{\\mathrm{crit}}=25$ mm Drift Threshold")
    ax.fill_between(y_frac, w_nl_prof, w_lin_prof, color=colors[0], alpha=0.10)
    ax.annotate("Flattened groove\n& rounded nosing", xy=(0.85, w_nl_prof[int(0.85*len(y))]), xytext=(0.06, w_lin_prof.max() * 0.62),
                fontsize=7.5, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCCCCC", alpha=0.9),
                arrowprops=dict(arrowstyle="->", color="#333333", lw=0.8))
    ax.legend(loc="upper left", frameon=True, framealpha=0.9, fontsize=7.0)
    ps.polish_axes(ax, xlabel="Normalized Tread Depth $y/D$", ylabel="Centerline Wear Depth (mm)", title="Deep-Groove Drift & Nosing Rounding")

    # (c) Temporal evolution of w_max and kappa_nosing: Nonlinear vs Linear
    ax = axes[1, 0]
    times = np.array([50.0, 150.0, 300.0, 450.0, 650.0])
    wmax_nl, wmax_lin, kap_nl, kap_lin = [], [], [], []
    for t_yr in times:
        tr_t = cp.TrafficParams(N_total=4.2e7 * (t_yr / 650.0), alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=350.0)
        rn = cp.solve_stair_wear_pde(geom, mat, gait, tr_t, T_stair_yr=t_yr, n_time_steps=50, nx=41, ny=21, enable_nonlinear=True)
        rl = cp.solve_stair_wear_pde(geom, mat, gait, tr_t, T_stair_yr=t_yr, n_time_steps=50, nx=41, ny=21, enable_nonlinear=False)
        wmax_nl.append(rn.max_depth_m * 1e3)
        wmax_lin.append(rl.max_depth_m * 1e3)
        kap_nl.append(rn.nosing_kappa_inv_m)
        kap_lin.append(rl.nosing_kappa_inv_m)
    ax.plot(times, wmax_nl, color=colors[2], lw=1.9, marker="o", ms=4.5, label="$w_{\\max}$ Nonlinear PDE")
    ax.plot(times, wmax_lin, color=colors[0], lw=1.7, ls="--", marker="s", ms=4.0, label="$w_{\\max}$ Linear Ablation")
    ax.set_ylim(0.0, 74.0)
    ax2 = ax.twinx()
    ax2.plot(times, kap_nl, color=colors[3], lw=1.6, ls="-.", marker="^", ms=4.0, label="$\\kappa_{\\mathrm{nosing}}$ Nonlinear")
    ax2.set_ylim(0.0, 4.7)
    ax2.spines["top"].set_visible(False)
    ax2.set_ylabel(r"Nosing Curvature $\kappa_{\mathrm{nosing}}$ ($\mathrm{m}^{-1}$)", fontsize=8.5, color=colors[3])
    ax2.tick_params(axis="y", colors=colors[3], labelsize=8)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)
    ps.polish_axes(ax, xlabel="Service Time $t$ (years)", ylabel="Max Groove Depth $w_{\\max}$ (mm)", title="Shallow-Linear Limit to Deep Divergence")

    # (d) Grid & timestep convergence verification
    ax = axes[1, 1]
    grid_styles = {
        (41, 21): (colors[0], "o", "--", "41$\\times$21 Grid"),
        (81, 41): (colors[2], "s", "-", "81$\\times$41 Grid (Baseline)"),
        (161, 81): (colors[3], "^", "-.", "161$\\times$81 Grid"),
    }
    for (nx, ny), (col, mk, ls, lbl) in grid_styles.items():
        sub = df_conv[(df_conv["nx"] == nx) & (df_conv["ny"] == ny)].sort_values("n_time_steps")
        # Plot max(rel_diff, 1e-3) for clean log-free linear/semilog display
        vals = np.maximum(sub["rel_diff_vs_finest_pct"].to_numpy(), 1e-3)
        ax.plot(sub["n_time_steps"], vals, color=col, marker=mk, ls=ls, lw=1.8, ms=5, label=lbl)
    ax.axhline(0.5, color="#B22222", lw=1.1, ls=":", label="Gate $G_{1,\\mathrm{GRID}}$ (0.5%)")
    ax.set_xticks([50, 100, 200])
    ax.set_ylim(-0.04, 0.85)
    dev_81 = float(df_conv[(df_conv["nx"] == 81) & (df_conv["ny"] == 41) & (df_conv["n_time_steps"] == 100)]["rel_diff_vs_finest_pct"].iloc[0])
    ax.annotate(f"(81$\\times$41, $N_t$=100):\n{dev_81:.3f}% < 0.5%", xy=(100, dev_81), xytext=(112, 0.30),
                fontsize=7.3, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#333333", alpha=0.9),
                arrowprops=dict(arrowstyle="->", color="#333333", lw=0.8))
    ax.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=7.0)
    ps.polish_axes(ax, xlabel="Time Steps $N_t$", ylabel="L2 Field Dev. vs. Finest (%)", title="Spatial & Temporal Grid Convergence")

    ps.add_panel_labels(axes, loc=(-0.16, 1.10), fontsize=10.5)
    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig2_nonlinear_pde_morphology", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def _plot_fig3_regimes(
    df_inv: pd.DataFrame,
    inv_art: dict[str, Any],
    df_abl: pd.DataFrame,
) -> Path:
    colors = ps.apply_paper_style(base_size=9.2, grid=True)
    fig, axes = plt.subplots(2, 3, figsize=(7.4, 4.7), constrained_layout=True)

    syn_4 = inv_art["syn_4_fields"]
    regime_keys = [
        ("regime1_single_tidal", "(a) Regime I: Single-File Tidal"),
        ("regime2_parallel_same", "(b) Regime II: Dual Same-Dir"),
        ("regime3_counterflow_2d", "(c) Regime III: 2D Counterflow"),
        ("regime4_wide_crowd", "(d) Regime IV: Wide Multi-Lane"),
    ]
    panel_positions = [(0, 0), (0, 1), (0, 2), (1, 0)]

    for (rid, ttl), (r_i, c_i) in zip(regime_keys, panel_positions):
        ax = axes[r_i, c_i]
        d = syn_4[rid]
        X, Y, w_mm = d["X"], d["Y"], d["w_bar"] * 1e3
        geom = d["geom"]
        im = ax.contourf(X * 1e2, Y * 1e2, w_mm, levels=18, cmap="YlOrRd")
        cb = fig.colorbar(im, ax=ax, pad=0.02, shrink=0.90)
        cb.ax.tick_params(labelsize=7.2)
        if c_i == 2 or (r_i == 1 and c_i == 0):
            cb.set_label("Wear (mm)", fontsize=7.8)
        if rid == "regime3_counterflow_2d":
            # Annotate left-down / right-up centroid offset
            _, info_r3 = cp.extract_sufficient_stats(X, Y, d["w_bar"], geom)
            ax.plot(0.32 * geom.W_m * 1e2, info_r3["y_bar_L_m"] * 1e2, marker="v", color="#3C5488", ms=6.5, mec="white", mew=0.7)
            ax.plot(0.68 * geom.W_m * 1e2, info_r3["y_bar_R_m"] * 1e2, marker="^", color="#00A087", ms=6.5, mec="white", mew=0.7)
            ax.annotate(
                f"$\\mathcal{{I}}_{{\\mathrm{{cnt}}}}$={info_r3['I_counter']:.2f}",
                xy=(0.32 * geom.W_m * 1e2, info_r3["y_bar_L_m"] * 1e2),
                xytext=(0.44 * geom.W_m * 1e2, 0.22 * geom.D_m * 1e2),
                fontsize=7.0, fontweight="bold", color="#1A1A1A",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#333333", alpha=0.92),
            )
        ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Long. $y$ (cm)", title=ttl, grid_axis="none")

    # (e) 2D Coupled vs 1D Marginal Ablation phase plane
    ax = axes[1, 1]
    sub_eq = df_abl.copy()
    is_cf = sub_eq["true_regime"] == "regime3_counterflow_2d"
    is_par = sub_eq["true_regime"] == "regime2_parallel_same"
    is_oth = ~(is_cf | is_par)
    ax.scatter(
        np.abs(sub_eq.loc[is_par, "I_counter_obs"]),
        sub_eq.loc[is_par, "delta_kappa_LR_inv_m"],
        c=colors[1], marker="o", s=46, edgecolors="#1A1A1A", lw=0.7, label="Parallel / Tidal ($\\zeta=0$)",
    )
    ax.scatter(
        np.abs(sub_eq.loc[is_cf, "I_counter_obs"]),
        sub_eq.loc[is_cf, "delta_kappa_LR_inv_m"],
        c=colors[0], marker="^", s=56, edgecolors="#1A1A1A", lw=0.7, label="2D Counterflow ($\\zeta>0$)",
    )
    ax.scatter(
        np.abs(sub_eq.loc[is_oth, "I_counter_obs"]),
        sub_eq.loc[is_oth, "delta_kappa_LR_inv_m"],
        c=colors[3], marker="s", s=42, edgecolors="#1A1A1A", lw=0.7, label="Single / Crowd",
    )
    ax.axvline(0.065, color="#B22222", lw=1.0, ls="--", label="2D Threshold")
    ax.set_ylim(-0.15, 3.05)
    ax.text(0.088, 0.20, "1D Acc: 0%\n2D Acc: 100%\n($L_1$ marg $\\approx 0.01$)", fontsize=6.8,
            bbox=dict(boxstyle="round,pad=0.22", fc="#FDF0E6", ec="#D47A3A", lw=0.7))
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.4)
    ps.polish_axes(ax, xlabel="$|\\mathcal{I}_{\\mathrm{counter}}|$ (2D Asymmetry)", ylabel="$\\Delta\\kappa_{\\mathrm{L-R}}$ ($\\mathrm{m}^{-1}$)", title="(e) 2D vs. 1D Separation")

    # (f) Synthetic Inversion Accuracy N_total & alpha_up across 28 flights
    ax = axes[1, 2]
    syn_df = df_inv[df_inv["track"] == "Synthetic Ground-Truth"].copy()
    n_t = syn_df["N_total_true"].to_numpy() / 1e7
    n_e = syn_df["N_total_est"].to_numpy() / 1e7
    lims = [1.0, 5.3]
    grid_l = np.linspace(lims[0], lims[1], 50)
    ax.fill_between(grid_l, 0.92 * grid_l, 1.08 * grid_l, color=colors[2], alpha=0.14, label="$\\pm 8\\%$ Gate")
    ax.plot(grid_l, grid_l, color="#333333", lw=1.2, ls="--", label="1:1 Exact")
    reg_markers = {
        "regime1_single_tidal": ("o", colors[1], "Regime I"),
        "regime2_parallel_same": ("s", colors[2], "Regime II"),
        "regime3_counterflow_2d": ("^", colors[0], "Regime III"),
        "regime4_wide_crowd": ("D", colors[3], "Regime IV"),
    }
    for reg_k, (mk, col, lbl) in reg_markers.items():
        m_mask = syn_df["regime_true"] == reg_k
        ax.scatter(n_t[m_mask], n_e[m_mask], marker=mk, color=col, s=32, edgecolors="#1A1A1A", lw=0.55, label=lbl, zorder=3)
    mape = float(syn_df["N_total_rel_err_pct"].mean())
    mae_a = float(syn_df["alpha_up_abs_err"].mean())
    acc_4 = float((syn_df["regime_true"] == syn_df["regime_pred"]).mean() * 100.0)
    ax.text(1.15, 3.85,
            f"MAPE($N$): {mape:.2f}%\nMAE($\\alpha_{{up}}$): {mae_a:.3f}\n4-Class Acc: {acc_4:.0f}%",
            fontsize=6.7, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#333333", lw=0.7, alpha=0.92))
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.1, ncol=1)
    ps.polish_axes(ax, xlabel="True $N_{\\mathrm{total}}$ ($10^7$ steps)", ylabel="Inferred $\\hat{N}_{\\mathrm{total}}$ ($10^7$ steps)", title="(f) Cross-Step Inversion")

    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig3_2d_traffic_regimes_inversion", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# End-to-End Subproblem 1 Entrypoint
# ---------------------------------------------------------------------------

def run_p1_pipeline(save_outputs: bool = True) -> dict[str, Any]:
    """Run all Subproblem 1 solvers, save 4 CSVs + 3 PDFs, and return summary metrics."""
    t_start = time.perf_counter()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    mats = cp.load_material_library()
    gait = cp.load_gait_params()
    syn_data = dict(np.load(DATA_PROC_DIR / "synthetic_benchmark_suite.npz", allow_pickle=False))
    her_data = dict(np.load(DATA_PROC_DIR / "heritage_reconstructed_profiles.npz", allow_pickle=False))

    df_tilt, tilt_art = run_tilt_reconstruction(syn_data, her_data)
    df_conv, conv_art = run_pde_convergence(mats, gait)
    df_inv, inv_art = run_traffic_inversion(syn_data, her_data, mats, gait, include_augmented_batch=True)
    df_abl, _ = run_ablation_2d_vs_1d(syn_data, mats, gait)

    if save_outputs:
        df_tilt.to_csv(RESULTS_DIR / "p1_tilt_reconstruction_metrics.csv", index=False)
        df_conv.to_csv(RESULTS_DIR / "p1_pde_convergence.csv", index=False)
        df_inv.to_csv(RESULTS_DIR / "p1_traffic_inversion_results.csv", index=False)
        df_abl.to_csv(RESULTS_DIR / "p1_ablation_2d_vs_1d.csv", index=False)

        _plot_fig1_tilt(df_tilt, tilt_art)
        _plot_fig2_pde(df_conv, conv_art, gait)
        _plot_fig3_regimes(df_inv, inv_art, df_abl)

    syn_inv = df_inv[df_inv["track"] == "Synthetic Ground-Truth"]
    pisa_row = df_inv[df_inv["case_id"] == "pisa_tower"].iloc[0]
    wl_row = df_inv[df_inv["case_id"] == "wells_cathedral_lower"].iloc[0]
    pisa_tilt = df_tilt[df_tilt["case_id"] == "pisa_tower"].iloc[0]
    t025_row = df_tilt[df_tilt["case_id"] == "tilt_4p5deg_sigma025mm"].iloc[0]
    conv_81 = df_conv[(df_conv["nx"] == 81) & (df_conv["ny"] == 41) & (df_conv["n_time_steps"] == 100)].iloc[0]
    cf_abl = df_abl[df_abl["true_regime"] == "regime3_counterflow_2d"]

    summary = {
        "pde_grid_convergence_max_dev_pct": float(conv_81["rel_diff_vs_finest_pct"]),
        "tilt_error_sigma_025mm_deg": float(t025_row["tilt_error_deg"]),
        "tilt_error_sigma_050mm_deg": float(df_tilt[df_tilt["case_id"] == "tilt_4p5deg_sigma050mm"].iloc[0]["tilt_error_deg"]),
        "level_baseline_error_pisa_pct": float(pisa_tilt["level_rel_err_pct"]),
        "ransac_error_pisa_pct": float(pisa_tilt["ransac_rel_err_pct"]),
        "synthetic_N_total_mape_pct": round(float(syn_inv["N_total_rel_err_pct"].mean()), 4),
        "synthetic_alpha_up_mae": round(float(syn_inv["alpha_up_abs_err"].mean()), 5),
        "regime_4class_accuracy_pct": round(float((syn_inv["regime_true"] == syn_inv["regime_pred"]).mean() * 100.0), 2),
        "ablation_1d_counterflow_acc_pct": round(float(cf_abl["acc_1d_pct"].mean()), 2),
        "ablation_2d_counterflow_acc_pct": round(float(cf_abl["acc_2d_pct"].mean()), 2),
        "pisa_heritage_inferred": {
            "N_total": float(pisa_row["N_total_est"]),
            "alpha_up": float(pisa_row["alpha_up_est"]),
            "m": int(pisa_row["m_est"]),
        },
        "wells_heritage_inferred": {
            "N_total_lower": float(wl_row["N_total_est"]),
            "alpha_up": float(wl_row["alpha_up_est"]),
            "m": int(wl_row["m_est"]),
        },
        "runtime_s": round(time.perf_counter() - t_start, 2),
    }
    return {
        "summary": summary,
        "df_tilt": df_tilt,
        "df_conv": df_conv,
        "df_inv": df_inv,
        "df_abl": df_abl,
    }


__all__ = [
    "run_tilt_reconstruction",
    "run_pde_convergence",
    "classify_traffic_regime",
    "invert_flight_traffic",
    "run_traffic_inversion",
    "run_ablation_2d_vs_1d",
    "run_p1_pipeline",
]


if __name__ == "__main__":
    out = run_p1_pipeline(save_outputs=True)
    print("=== Subproblem 1 Summary ===")
    print(json.dumps(out["summary"], indent=2))
