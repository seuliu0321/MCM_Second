"""Shared physical constants, data loaders, nonlinear wear PDE, RANSAC/Huber
surface reconstruction, 6D sufficient statistics, fast calibrated surrogate,
wood-ring constitutive equations, and 4D regime-decoupling observables.

All internal quantities strictly follow SI units:
- length: m
- pressure / hardness: Pa
- force: N
- specific wear rate k_eff: m^3 / (N * m)
- angles: rad (degrees only where explicitly suffixed `_deg`)
- time: yr (days where explicitly suffixed `_days`)
"""

from __future__ import annotations

import functools
import math
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
from scipy.optimize import minimize

SEED: int = 2025
GRID_NX: int = 81
GRID_NY: int = 41

_PROJECT_ROOT = Path(__file__).resolve().parent.parent
_RAW_DIR = _PROJECT_ROOT / "data" / "raw"

# Nonlinear PDE physical constants (ANALYSIS_MODELING_REPORT.md Sec. 4.3)
W_CRIT_M: float = 0.025
BETA_W: float = 0.65
BETA_G: float = 1.20
NU_WEAR_EDGE_M: float = 0.004  # Effective nosing diffusion length scale (m)
WALL_MIN_CLEARANCE_M: float = 0.06

# Interval softening & 3-body grit transition constants (Sec. 6.2)
ETA_SOFT_DEFAULT: float = 0.35
TAU_C_DAYS_DEFAULT: float = 0.02  # ~29 min surface moisture/carbonation film timescale
Q0_GRIT_DEFAULT: float = 250.0
NU_GRIT_DEFAULT: float = 1.80

# Wood washboard bridging constants (Sec. 6.1.2)
WOOD_C_BRIDGE: float = 0.2237
WOOD_W_SAT_M: float = 0.004


@dataclass
class StairGeometry:
    W_m: float
    D_m: float
    R_m: float = 0.18
    geometry_type: str = "straight"
    spiral_inner_radius_m: float = 0.0
    handrail_side: str = "none"
    environment: str = "semi_outdoor"


@dataclass
class TrafficParams:
    N_total: float
    alpha_up: float = 0.5
    m: int = 1
    pi: tuple[float, ...] = (1.0,)
    zeta: float = 0.0
    mu_x_frac: tuple[float, ...] | None = None
    sigma_x_frac: tuple[float, ...] | None = None
    q_inst: float = 0.0


@dataclass
class WearSimulationResult:
    X: np.ndarray
    Y: np.ndarray
    w: np.ndarray
    volume_m3: float
    max_depth_m: float
    nosing_kappa_inv_m: float
    runtime_s: float


# ---------------------------------------------------------------------------
# CSV Loaders
# ---------------------------------------------------------------------------

def load_material_library(csv_path: Path | None = None) -> dict[str, dict]:
    """Load material tribology, weathering, and wood-ring parameters keyed by material_id."""
    path = Path(csv_path) if csv_path is not None else (_RAW_DIR / "material_tribology_params.csv")
    df = pd.read_csv(path)
    library: dict[str, dict] = {}
    str_cols = {"material_id", "material_name", "category", "reference_citation"}
    for _, row in df.iterrows():
        entry: dict = {}
        for col in df.columns:
            val = row[col]
            if col in str_cols:
                entry[col] = str(val)
            else:
                entry[col] = float(val) if pd.notna(val) else float("nan")
        library[entry["material_id"]] = entry
    return library


def load_gait_params(csv_path: Path | None = None) -> dict[str, dict]:
    """Load ascending ('up') and descending ('down') gait biomechanics parameters."""
    path = Path(csv_path) if csv_path is not None else (_RAW_DIR / "gait_biomechanics_params.csv")
    df = pd.read_csv(path)
    gait: dict[str, dict] = {}
    str_cols = {"direction", "reference_citation"}
    for _, row in df.iterrows():
        entry: dict = {}
        for col in df.columns:
            val = row[col]
            if col in str_cols:
                entry[col] = str(val)
            else:
                entry[col] = float(val)
        gait[entry["direction"]] = entry
    return gait


def load_heritage_cases(csv_path: Path | None = None) -> pd.DataFrame:
    """Load literature-grounded heritage stair benchmark metadata."""
    path = Path(csv_path) if csv_path is not None else (_RAW_DIR / "heritage_stair_cases.csv")
    return pd.read_csv(path)


def load_field_kit_sop(csv_path: Path | None = None) -> pd.DataFrame:
    """Load low-cost (<$350) nondestructive field measurement kit SOP."""
    path = Path(csv_path) if csv_path is not None else (_RAW_DIR / "field_kit_sop.csv")
    return pd.read_csv(path)


# ---------------------------------------------------------------------------
# Core Mathematical & Physical Operators
# ---------------------------------------------------------------------------

def compute_boundary_envelope(
    n_steps: int,
    eta_bot: float = 0.18,
    eta_top: float = 0.14,
    tau_step: float = 1.2,
) -> np.ndarray:
    """Return end-step gait transition multiplier psi_bound(s) for s = 1..n_steps."""
    if n_steps <= 0:
        raise ValueError("n_steps must be positive")
    s = np.arange(1, n_steps + 1, dtype=np.float64)
    return 1.0 + eta_bot * np.exp(-(s - 1.0) / tau_step) + eta_top * np.exp(-(n_steps - s) / tau_step)


def build_lane_direction_tensor(
    alpha_up: float,
    m: int,
    pi: Sequence[float],
    zeta: float,
) -> np.ndarray:
    """Construct (m, 2) lane-direction joint probability tensor Lambda_{c, d} (cols: [up, down])."""
    if m < 1:
        raise ValueError("m must be >= 1")
    alpha = float(np.clip(alpha_up, 0.0, 1.0))
    zeta_c = float(np.clip(zeta, 0.0, 1.0))

    pi_arr = np.asarray(list(pi), dtype=np.float64)
    if pi_arr.size != m:
        if m == 1:
            pi_arr = np.array([1.0], dtype=np.float64)
        else:
            pi_arr = np.full(m, 1.0 / m, dtype=np.float64)
    pi_arr = np.maximum(pi_arr, 0.0)
    pi_sum = float(pi_arr.sum())
    pi_arr = pi_arr / pi_sum if pi_sum > 0.0 else np.full(m, 1.0 / m, dtype=np.float64)

    if m == 1:
        return np.array([[alpha, 1.0 - alpha]], dtype=np.float64)

    alpha_vec = np.array([alpha, 1.0 - alpha], dtype=np.float64)
    ind_mat = np.outer(pi_arr, alpha_vec)

    if m == 2:
        # Exact Eq. (4.3.2): keep-right counterflow places down on c=0 (left) and up on c=1 (right)
        counter_mat = np.array([[0.0, 1.0 - alpha], [alpha, 0.0]], dtype=np.float64)
        return (1.0 - zeta_c) * ind_mat + zeta_c * counter_mat

    counter_mat = np.zeros((m, 2), dtype=np.float64)
    counter_mat[0, 1] = 1.0 - alpha
    counter_mat[-1, 0] = alpha
    return (1.0 - zeta_c) * ind_mat + zeta_c * counter_mat


def compute_effective_wear_rate(
    mat: dict,
    lambda_daily: float,
    q_inst: float = 0.0,
    eta_soft: float = ETA_SOFT_DEFAULT,
    tau_c_days: float = TAU_C_DAYS_DEFAULT,
    q0_grit: float = Q0_GRIT_DEFAULT,
    nu_grit: float = NU_GRIT_DEFAULT,
) -> float:
    """Eq. (6.2.2): interval-dependent 2-body softening + 3-body grit transition."""
    k_2b = float(mat["k_2b_m3_per_Nm"])
    k_3b = float(mat["k_3b_m3_per_Nm"])
    lam = max(float(lambda_daily), 1e-9)
    soft_term = 1.0 + eta_soft * (1.0 - math.exp(-1.0 / (lam * tau_c_days)))
    if q_inst > 0.0:
        ratio = (float(q_inst) / q0_grit) ** nu_grit
        theta_grit = ratio / (1.0 + ratio)
    else:
        theta_grit = 0.0
    return k_2b * soft_term + (k_3b - k_2b) * theta_grit


def _resolve_env_rate(mat: dict, geom: StairGeometry, env_rate_override: float | None) -> float:
    if env_rate_override is not None:
        return float(env_rate_override)
    env = geom.environment.lower()
    r_out = float(mat["env_weather_outdoor_m_per_yr"])
    r_in = float(mat["env_weather_indoor_m_per_yr"])
    if env == "outdoor":
        return r_out
    if env == "indoor":
        return r_in
    return 0.45 * r_out + 0.55 * r_in


def _trapezoid_weights_1d(coords: np.ndarray) -> np.ndarray:
    w = np.empty_like(coords, dtype=np.float64)
    dx = np.diff(coords)
    w[0] = 0.5 * dx[0]
    w[-1] = 0.5 * dx[-1]
    if coords.size > 2:
        w[1:-1] = 0.5 * (dx[:-1] + dx[1:])
    return w


def _build_lateral_lane_profiles(
    x: np.ndarray,
    geom: StairGeometry,
    traffic: TrafficParams,
) -> np.ndarray:
    """Return (m, nx) unit-integral lateral foot-center distributions f_X^{(c)}(x)."""
    W = geom.W_m
    m = traffic.m
    delta_wall = min(WALL_MIN_CLEARANCE_M, 0.07 * W)
    # Smooth wall-avoidance envelope vanishing at x=0 and x=W
    taper_scale = max(0.015, 0.35 * delta_wall)
    wall_mask = 0.5 * (1.0 + np.tanh((x - delta_wall) / taper_scale)) * 0.5 * (
        1.0 + np.tanh((W - delta_wall - x) / taper_scale)
    )

    if traffic.mu_x_frac is not None and len(traffic.mu_x_frac) == m:
        mu_x = np.asarray(traffic.mu_x_frac, dtype=np.float64) * W
    else:
        if m == 1:
            center = 0.50 * W
            if geom.geometry_type == "spiral" or geom.handrail_side == "left":
                center -= 0.055 * W
            elif geom.handrail_side == "right":
                center += 0.055 * W
            mu_x = np.array([center], dtype=np.float64)
        elif m == 2:
            mu_x = np.array([0.32 * W, 0.68 * W], dtype=np.float64)
        elif m == 3:
            mu_x = np.array([0.24 * W, 0.50 * W, 0.76 * W], dtype=np.float64)
        else:
            mu_x = np.linspace(0.24, 0.76, m) * W

    if traffic.sigma_x_frac is not None and len(traffic.sigma_x_frac) == m:
        sigma_x = np.asarray(traffic.sigma_x_frac, dtype=np.float64) * W
    else:
        base_sig = min(0.105, 0.135 * W) if m == 1 else min(0.115, 0.11 * W)
        if traffic.q_inst > 0.0 and W > 0.90:
            cong_var = (0.045 * (W - 0.55)) ** 2 * (traffic.q_inst / (traffic.q_inst + 300.0))
            base_sig = math.sqrt(base_sig ** 2 + cong_var)
        sigma_x = np.full(m, base_sig, dtype=np.float64)

    wx = _trapezoid_weights_1d(x)
    fx = np.empty((m, x.size), dtype=np.float64)
    for c in range(m):
        raw = np.exp(-0.5 * ((x - mu_x[c]) / max(sigma_x[c], 1e-4)) ** 2) * wall_mask
        norm = float(np.sum(raw * wx))
        if norm <= 1e-15:
            raw = np.ones_like(x)
            norm = float(np.sum(raw * wx))
        fx[c] = raw / norm
    return fx


def _build_longitudinal_work_kernels(
    y: np.ndarray,
    geom: StairGeometry,
    gait: dict,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Return unit-integral g_up(y), g_down(y) and step work W_up, W_down (N*m)."""
    D = geom.D_m
    wy = _trapezoid_weights_1d(y)

    up = gait["up"]
    mu_up = float(up["mu_y_frac_D"]) * D
    sig_up = float(up["sigma_y_frac_D"]) * D
    amp_up = float(up["nosing_stress_amp"])
    ell_up = float(up["ell_rim_m"])
    phi_up = 1.0 + (amp_up - 1.0) * np.exp(-(D - y) / ell_up)
    g_up_raw = np.exp(-0.5 * ((y - mu_up) / sig_up) ** 2) * phi_up
    g_up = g_up_raw / float(np.sum(g_up_raw * wy))
    W_up = float(up["work_per_step_Nm"])

    dn = gait["down"]
    mu_dn = float(dn["mu_y_frac_D"]) * D
    sig_dn = float(dn["sigma_y_frac_D"]) * D
    eta_rim = float(dn["eta_rim"])
    ell_dn = float(dn["ell_rim_m"])
    amp_dn = float(dn["nosing_stress_amp"])
    phi_dn = 1.0 + (amp_dn - 1.0) * np.exp(-(D - y) / ell_dn)
    g_dn_raw = (np.exp(-0.5 * ((y - mu_dn) / sig_dn) ** 2) + eta_rim * np.exp(-(D - y) / ell_dn)) * phi_dn
    g_dn = g_dn_raw / float(np.sum(g_dn_raw * wy))
    W_dn = float(dn["work_per_step_Nm"])

    return g_up, g_dn, W_up, W_dn


def _compute_nosing_curvature_from_profile(y: np.ndarray, w_mean_y: np.ndarray, D: float) -> float:
    """Compute longitudinal nosing curvature |d^2 w / dy^2| via trapezoidal-weighted quadratic fit on y >= 0.80D."""
    mask = y >= 0.80 * D - 1e-12
    if int(np.sum(mask)) < 4:
        mask = slice(-5, None)
    y_seg = y[mask]
    w_seg = w_mean_y[mask]
    wy_seg = np.sqrt(_trapezoid_weights_1d(y_seg))
    yc = y_seg - y_seg.mean()
    coeffs = np.polyfit(yc, w_seg, deg=2, w=wy_seg)
    c2 = float(coeffs[0])
    c1 = float(coeffs[1])
    return abs(2.0 * c2) / ((1.0 + c1 * c1) ** 1.5)


def compute_nosing_curvature(
    Y: np.ndarray,
    w: np.ndarray,
    geom: StairGeometry,
) -> float:
    """Compute longitudinal nosing curvature over active central tread width."""
    y = Y[:, 0]
    x = Y[0, :]
    # Use X if passed via meshgrid, else derive from w.shape
    nx = w.shape[1]
    x_coords = np.linspace(0.0, geom.W_m, nx)
    delta_wall = min(WALL_MIN_CLEARANCE_M, 0.07 * geom.W_m)
    active = (x_coords >= delta_wall) & (x_coords <= geom.W_m - delta_wall)
    if not np.any(active):
        active = np.ones(nx, dtype=bool)
    wx = _trapezoid_weights_1d(x_coords[active])
    w_mean_y = np.sum(w[:, active] * wx[None, :], axis=1) / float(np.sum(wx))
    return float(_compute_nosing_curvature_from_profile(y, w_mean_y, geom.D_m))


def _thomas_solve_batch_x(
    a_lower: np.ndarray,
    b_diag: np.ndarray,
    c_upper: np.ndarray,
    rhs: np.ndarray,
) -> np.ndarray:
    """Vectorized Thomas tridiagonal solver along axis=1 (rows solved simultaneously).
    a_lower, b_diag, c_upper have shape (ny, nx); rhs has shape (ny, nx).
    """
    ny, nx = rhs.shape
    c_prime = np.empty((ny, nx), dtype=np.float64)
    d_prime = np.empty((ny, nx), dtype=np.float64)

    inv_b = 1.0 / b_diag[:, 0]
    c_prime[:, 0] = c_upper[:, 0] * inv_b
    d_prime[:, 0] = rhs[:, 0] * inv_b

    for i in range(1, nx):
        denom = b_diag[:, i] - a_lower[:, i] * c_prime[:, i - 1]
        inv_d = 1.0 / denom
        if i < nx - 1:
            c_prime[:, i] = c_upper[:, i] * inv_d
        d_prime[:, i] = (rhs[:, i] - a_lower[:, i] * d_prime[:, i - 1]) * inv_d

    out = np.empty((ny, nx), dtype=np.float64)
    out[:, -1] = d_prime[:, -1]
    for i in range(nx - 2, -1, -1):
        out[:, i] = d_prime[:, i] - c_prime[:, i] * out[:, i + 1]
    return out


def _thomas_solve_batch_y(
    a_lower: np.ndarray,
    b_diag: np.ndarray,
    c_upper: np.ndarray,
    rhs: np.ndarray,
) -> np.ndarray:
    """Vectorized Thomas tridiagonal solver along axis=0 (cols solved simultaneously).
    a_lower, b_diag, c_upper have shape (ny, nx); rhs has shape (ny, nx).
    """
    ny, nx = rhs.shape
    c_prime = np.empty((ny, nx), dtype=np.float64)
    d_prime = np.empty((ny, nx), dtype=np.float64)

    inv_b = 1.0 / b_diag[0, :]
    c_prime[0, :] = c_upper[0, :] * inv_b
    d_prime[0, :] = rhs[0, :] * inv_b

    for j in range(1, ny):
        denom = b_diag[j, :] - a_lower[j, :] * c_prime[j - 1, :]
        inv_d = 1.0 / denom
        if j < ny - 1:
            c_prime[j, :] = c_upper[j, :] * inv_d
        d_prime[j, :] = (rhs[j, :] - a_lower[j, :] * d_prime[j - 1, :]) * inv_d

    out = np.empty((ny, nx), dtype=np.float64)
    out[-1, :] = d_prime[-1, :]
    for j in range(ny - 2, -1, -1):
        out[j, :] = d_prime[j, :] - c_prime[j, :] * out[j + 1, :]
    return out


def solve_stair_wear_pde(
    geom: StairGeometry,
    mat: dict,
    gait: dict,
    traffic: TrafficParams,
    T_stair_yr: float,
    n_time_steps: int = 100,
    nx: int = GRID_NX,
    ny: int = GRID_NY,
    enable_nonlinear: bool = True,
    k_eff_override: float | None = None,
    env_rate_override: float | None = None,
    multilayer_delta_m: float | None = None,
    multilayer_k_sub: float | None = None,
) -> WearSimulationResult:
    """Solve the 2D nonlinear free-boundary stair wear PDE with semi-implicit ADI diffusion."""
    t_start = time.perf_counter()

    W, D = float(geom.W_m), float(geom.D_m)
    x = np.linspace(0.0, W, nx, dtype=np.float64)
    y = np.linspace(0.0, D, ny, dtype=np.float64)
    dx = x[1] - x[0]
    dy = y[1] - y[0]
    X, Y = np.meshgrid(x, y, indexing="xy")

    wx = _trapezoid_weights_1d(x)
    wy = _trapezoid_weights_1d(y)
    dA = np.outer(wy, wx)

    T_yr = max(float(T_stair_yr), 1e-6)
    dt = T_yr / float(n_time_steps)
    lambda_daily = float(traffic.N_total) / (365.0 * T_yr)

    if k_eff_override is not None:
        k_eff_base = float(k_eff_override)
    else:
        k_eff_base = compute_effective_wear_rate(mat, lambda_daily=lambda_daily, q_inst=traffic.q_inst)

    r_env = _resolve_env_rate(mat, geom, env_rate_override)
    gamma_deg = float(mat.get("aging_decay_gamma_per_yr", 0.0))

    Lambda = build_lane_direction_tensor(traffic.alpha_up, traffic.m, traffic.pi, traffic.zeta)
    fx = _build_lateral_lane_profiles(x, geom, traffic)  # (m, nx)
    g_up, g_dn, W_up, W_dn = _build_longitudinal_work_kernels(y, geom, gait)

    # Precompute static linear spatial kernel K_{c,d}(y, x) and annual rate per unit k_eff
    annual_steps = 365.0 * lambda_daily
    # Combined directional work-weighted spatial distributions:
    # S_up(y,x) = sum_c Lambda[c,0] * g_up(y) * fx[c,x] * W_up
    # S_dn(y,x) = sum_c Lambda[c,1] * g_dn(y) * fx[c,x] * W_dn
    fx_up_mix = Lambda[:, 0] @ fx  # (nx,)
    fx_dn_mix = Lambda[:, 1] @ fx  # (nx,)
    base_up = np.outer(g_up, fx_up_mix)  # integrates to alpha_up
    base_dn = np.outer(g_dn, fx_dn_mix)  # integrates to 1 - alpha_up

    # Total unmodulated energy density per year (J / m^2 / yr)
    E_base = annual_steps * (W_up * base_up + W_dn * base_dn)

    w = np.zeros((ny, nx), dtype=np.float64)

    if not enable_nonlinear:
        # Static linear ablation baseline: exact time integration with optional multilayer/aging/env
        if multilayer_delta_m is None and gamma_deg == 0.0:
            w = T_yr * (k_eff_base * E_base + r_env)
        else:
            for step in range(n_time_steps):
                t_mid = (step + 0.5) * dt
                age_fac = math.exp(gamma_deg * t_mid) if gamma_deg != 0.0 else 1.0
                if multilayer_delta_m is not None and multilayer_k_sub is not None:
                    sig = max(0.08 * multilayer_delta_m, 1e-4)
                    blend = 0.5 * (1.0 + np.tanh((w - multilayer_delta_m) / sig))
                    k_loc = (k_eff_base + (multilayer_k_sub - k_eff_base) * blend) * age_fac
                else:
                    k_loc = k_eff_base * age_fac
                w = w + dt * (k_loc * E_base + r_env)
        vol = float(np.sum(w * dA))
        w_max = float(np.max(w))
        kappa = compute_nosing_curvature(Y, w, geom)
        return WearSimulationResult(
            X=X,
            Y=Y,
            w=w,
            volume_m3=vol,
            max_depth_m=w_max,
            nosing_kappa_inv_m=kappa,
            runtime_s=time.perf_counter() - t_start,
        )

    # Precompute smooth nosing diffusion spatial envelope phi_edge(y)
    phi_edge_y = 0.5 * (1.0 + np.tanh((y - 0.80 * D) / (0.045 * D)))  # (ny,)
    mean_wear_rate = k_eff_base * float(np.sum(E_base * dA)) / (W * D)
    nu_y = NU_WEAR_EDGE_M * mean_wear_rate * phi_edge_y  # (ny,) m^2/yr
    nu_2d = nu_y[:, None] * np.ones((1, nx), dtype=np.float64)

    # Precompute half-point diffusivities and static ADI tridiagonal coefficients
    inv_dx2 = 1.0 / (dx * dx)
    inv_dy2 = 1.0 / (dy * dy)

    # X-direction tridiagonal (constant nu along each row)
    rx = dt * nu_2d * inv_dx2
    ax_l = -rx.copy()
    bx_d = 1.0 + 2.0 * rx
    cx_u = -rx.copy()
    # Mirror Neumann BC at x=0 and x=W: 2 * rx off-diagonal
    ax_l[:, 0] = 0.0
    cx_u[:, 0] = -2.0 * rx[:, 0]
    ax_l[:, -1] = -2.0 * rx[:, -1]
    cx_u[:, -1] = 0.0

    # Y-direction tridiagonal (nu varies with y)
    nu_half_y = 0.5 * (nu_y[:-1] + nu_y[1:])  # (ny-1,)
    ay_l = np.zeros((ny, nx), dtype=np.float64)
    by_d = np.ones((ny, nx), dtype=np.float64)
    cy_u = np.zeros((ny, nx), dtype=np.float64)

    # Interior j = 1..ny-2
    r_minus = (dt * inv_dy2) * nu_half_y[:-1, None]
    r_plus = (dt * inv_dy2) * nu_half_y[1:, None]
    ay_l[1:-1, :] = -r_minus
    cy_u[1:-1, :] = -r_plus
    by_d[1:-1, :] = 1.0 + r_minus + r_plus

    # Mirror Neumann BC at j=0 and j=ny-1 (conserves trapezoidal volume)
    r_bot = (dt * inv_dy2) * nu_half_y[0]
    by_d[0, :] = 1.0 + 2.0 * r_bot
    cy_u[0, :] = -2.0 * r_bot

    r_top = (dt * inv_dy2) * nu_half_y[-1]
    ay_l[-1, :] = -2.0 * r_top
    by_d[-1, :] = 1.0 + 2.0 * r_top

    # Precompute per-lane kernels for Boltzmann normalization
    # Each lane c and direction d preserves total traffic probability when modulated
    lane_masks_up = [np.outer(g_up, fx[c]) for c in range(traffic.m)]
    lane_masks_dn = [np.outer(g_dn, fx[c]) for c in range(traffic.m)]
    up_weights = Lambda[:, 0]
    dn_weights = Lambda[:, 1]

    inv_wcrit2 = 1.0 / (W_CRIT_M * W_CRIT_M)

    for step in range(n_time_steps):
        t_mid = (step + 0.5) * dt
        age_fac = math.exp(gamma_deg * t_mid) if gamma_deg != 0.0 else 1.0

        dw_dy, dw_dx = np.gradient(w, dy, dx)
        grad2 = dw_dx * dw_dx + dw_dy * dw_dy
        proj = np.sqrt(1.0 + grad2)

        w2_norm = (w * w) * inv_wcrit2
        boltz = np.exp(-BETA_W * (w2_norm / (1.0 + 0.25 * w2_norm)) - BETA_G * (grad2 / (1.0 + 0.5 * grad2)))

        # Modulated normalized contact kernels
        energy_field = np.zeros_like(w)
        for c in range(traffic.m):
            w_u = float(up_weights[c])
            if w_u > 0.0:
                ku = lane_masks_up[c] * boltz
                norm_u = float(np.sum(ku * dA))
                if norm_u > 1e-15:
                    energy_field += (annual_steps * w_u * W_up / norm_u) * ku
            w_d = float(dn_weights[c])
            if w_d > 0.0:
                kd = lane_masks_dn[c] * boltz
                norm_d = float(np.sum(kd * dA))
                if norm_d > 1e-15:
                    energy_field += (annual_steps * w_d * W_dn / norm_d) * kd

        if multilayer_delta_m is not None and multilayer_k_sub is not None:
            sig = max(0.08 * multilayer_delta_m, 1e-4)
            blend = 0.5 * (1.0 + np.tanh((w - multilayer_delta_m) / sig))
            k_loc = (k_eff_base + (multilayer_k_sub - k_eff_base) * blend) * age_fac
        else:
            k_loc = k_eff_base * age_fac

        w_star = w + dt * (proj * k_loc * energy_field + r_env)
        w_half = _thomas_solve_batch_x(ax_l, bx_d, cx_u, w_star)
        w = _thomas_solve_batch_y(ay_l, by_d, cy_u, w_half)

    w = np.maximum(w, 0.0)
    vol = float(np.sum(w * dA))
    w_max = float(np.max(w))
    kappa = compute_nosing_curvature(Y, w, geom)

    return WearSimulationResult(
        X=X,
        Y=Y,
        w=w,
        volume_m3=vol,
        max_depth_m=w_max,
        nosing_kappa_inv_m=kappa,
        runtime_s=time.perf_counter() - t_start,
    )


# ---------------------------------------------------------------------------
# Module 1: RANSAC + Huber Tilt Plane Reconstruction
# ---------------------------------------------------------------------------

def reconstruct_net_wear_ransac_huber(
    X: np.ndarray,
    Y: np.ndarray,
    z_raw: np.ndarray,
    geom: StairGeometry,
    delta_x: float | None = None,
    delta_y: float = 0.03,
    lambda_perp: float = 10.0,
    n_riser: np.ndarray | None = None,
    rng: np.random.Generator | None = None,
) -> dict:
    """Recover rigid-body tilted baseline plane z_0(x,y) from unworn margins via RANSAC + Huber."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    if delta_x is None:
        delta_x = min(WALL_MIN_CLEARANCE_M, 0.07 * geom.W_m)

    margin_mask = (X <= delta_x) | (X >= geom.W_m - delta_x) | (Y <= delta_y)
    xm = X[margin_mask]
    ym = Y[margin_mask]
    zm = z_raw[margin_mask]
    n_pts = xm.size
    if n_pts < 6:
        raise ValueError("Insufficient margin points for plane reconstruction")

    # Initial coarse OLS + MAD scale estimate
    A_all = np.column_stack([np.ones(n_pts), xm, ym])
    beta_init, *_ = np.linalg.lstsq(A_all, zm, rcond=None)
    res_init = np.abs(zm - A_all @ beta_init)
    sigma_init = 1.4826 * float(np.median(res_init))
    thresh = float(np.clip(3.2 * max(sigma_init, 1.5e-4), 6.0e-4, 2.5e-3))

    # RANSAC (360 iterations)
    n_iter = 360
    best_inliers = None
    best_count = -1
    best_score = float("inf")
    best_beta = beta_init

    for _ in range(n_iter):
        idx = rng.choice(n_pts, size=3, replace=False)
        x0, x1, x2 = xm[idx[0]], xm[idx[1]], xm[idx[2]]
        y0, y1, y2 = ym[idx[0]], ym[idx[1]], ym[idx[2]]
        det = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)
        if abs(det) < 1e-6:
            continue
        mat3 = np.array([[1.0, x0, y0], [1.0, x1, y1], [1.0, x2, y2]], dtype=np.float64)
        beta = np.linalg.solve(mat3, zm[idx])
        res = np.abs(zm - (beta[0] + beta[1] * xm + beta[2] * ym))
        inliers = res <= thresh
        cnt = int(np.sum(inliers))
        if cnt > best_count or (cnt == best_count and cnt > 3 and float(np.median(res[inliers])) < best_score):
            best_count = cnt
            best_inliers = inliers
            best_score = float(np.median(res[inliers])) if cnt > 0 else float("inf")
            best_beta = beta

    if best_inliers is None or best_count < 6:
        best_inliers = res_init <= max(thresh, float(np.percentile(res_init, 75)))
        best_beta = beta_init

    # Re-estimate adaptive threshold from best RANSAC fit and refit inliers
    res_best = np.abs(zm - A_all @ best_beta)
    sigma_est = 1.4826 * float(np.median(res_best[best_inliers]))
    thresh_refined = float(np.clip(3.2 * max(sigma_est, 1.0e-4), 5.0e-4, 2.5e-3))
    inlier_pts = res_best <= thresh_refined
    if int(np.sum(inlier_pts)) >= 6:
        best_inliers = inlier_pts

    xi = xm[best_inliers]
    yi = ym[best_inliers]
    zi = zm[best_inliers]
    beta_ls, *_ = np.linalg.lstsq(np.column_stack([np.ones(xi.size), xi, yi]), zi, rcond=None)
    delta_huber = max(1.345 * sigma_est, 2.5e-4)

    n_riser_unit: np.ndarray | None = None
    if n_riser is not None:
        nr = np.asarray(n_riser, dtype=np.float64)
        norm_nr = float(np.linalg.norm(nr))
        if norm_nr > 1e-12:
            n_riser_unit = nr / norm_nr

    def _objective(params: np.ndarray) -> float:
        a0, ax, ay = params
        r = zi - (a0 + ax * xi + ay * yi)
        abs_r = np.abs(r)
        quad = abs_r <= delta_huber
        huber = np.where(quad, 0.5 * r * r, delta_huber * (abs_r - 0.5 * delta_huber))
        loss = float(np.mean(huber)) / (delta_huber * delta_huber)
        if n_riser_unit is not None and lambda_perp > 0.0:
            nt = np.array([-ax, -ay, 1.0], dtype=np.float64)
            nt /= math.sqrt(ax * ax + ay * ay + 1.0)
            dot = float(np.dot(nt, n_riser_unit))
            loss += lambda_perp * dot * dot
        return loss

    opt = minimize(_objective, beta_ls, method="L-BFGS-B")
    a0, ax, ay = [float(v) for v in opt.x]

    z_plane = a0 + ax * X + ay * Y
    w_obs = np.maximum(0.0, z_plane - z_raw)
    tilt_deg = float(np.degrees(np.arctan(math.hypot(ax, ay))))
    mad_m = float(np.median(np.abs(zi - (a0 + ax * xi + ay * yi))))

    wx = _trapezoid_weights_1d(X[0, :])
    wy = _trapezoid_weights_1d(Y[:, 0])
    dA = np.outer(wy, wx)
    volume_m3 = float(np.sum(w_obs * dA))

    full_inlier_mask = np.zeros_like(z_raw, dtype=bool)
    margin_indices = np.argwhere(margin_mask)
    for k, is_in in enumerate(best_inliers):
        if is_in:
            r_idx, c_idx = margin_indices[k]
            full_inlier_mask[r_idx, c_idx] = True

    return {
        "w_obs": w_obs,
        "z_plane": z_plane,
        "a0": a0,
        "ax": ax,
        "ay": ay,
        "tilt_deg": tilt_deg,
        "mad_m": mad_m,
        "volume_m3": volume_m3,
        "inlier_mask": full_inlier_mask,
    }


# ---------------------------------------------------------------------------
# Module 4.1: 6D Sufficient Statistics
# ---------------------------------------------------------------------------

def extract_sufficient_stats(
    X: np.ndarray,
    Y: np.ndarray,
    w_obs: np.ndarray,
    geom: StairGeometry,
) -> tuple[np.ndarray, dict]:
    """Extract 6D sufficient stats [V_m3, y_bar_m, kappa_nosing_inv_m, sigma_x_m, kurt_x, I_counter]."""
    w_pos = np.maximum(w_obs, 0.0)
    x = X[0, :]
    y = Y[:, 0]
    wx = _trapezoid_weights_1d(x)
    wy = _trapezoid_weights_1d(y)
    dA = np.outer(wy, wx)

    mass = w_pos * dA
    V_m3 = float(np.sum(mass))
    if V_m3 <= 1e-14:
        vec = np.array([0.0, 0.5 * geom.D_m, 0.0, 0.1 * geom.W_m, 0.0, 0.0], dtype=np.float64)
        return vec, {
            "V_m3": 0.0,
            "y_bar_m": 0.5 * geom.D_m,
            "kappa_nosing_inv_m": 0.0,
            "sigma_x_m": 0.1 * geom.W_m,
            "kurt_x": 0.0,
            "I_counter": 0.0,
            "y_bar_L_m": 0.5 * geom.D_m,
            "y_bar_R_m": 0.5 * geom.D_m,
            "max_depth_m": 0.0,
        }

    y_bar_m = float(np.sum(Y * mass) / V_m3)
    x_bar_m = float(np.sum(X * mass) / V_m3)
    dx2 = (X - x_bar_m) ** 2
    var_x = max(float(np.sum(dx2 * mass) / V_m3), 1e-12)
    sigma_x_m = math.sqrt(var_x)
    m4_x = float(np.sum((dx2 * dx2) * mass) / V_m3)
    kurt_x = m4_x / (var_x * var_x) - 3.0

    kappa_nosing = compute_nosing_curvature(Y, w_pos, geom)

    x_mid = 0.5 * geom.W_m
    left = X < x_mid
    right = X > x_mid
    V_L = float(np.sum(mass[left]))
    V_R = float(np.sum(mass[right]))
    y_bar_L = float(np.sum(Y[left] * mass[left]) / V_L) if V_L > 1e-14 else y_bar_m
    y_bar_R = float(np.sum(Y[right] * mass[right]) / V_R) if V_R > 1e-14 else y_bar_m
    I_counter = float((y_bar_R - y_bar_L) / geom.D_m)

    vec = np.array([V_m3, y_bar_m, kappa_nosing, sigma_x_m, kurt_x, I_counter], dtype=np.float64)
    info = {
        "V_m3": V_m3,
        "y_bar_m": y_bar_m,
        "kappa_nosing_inv_m": kappa_nosing,
        "sigma_x_m": sigma_x_m,
        "kurt_x": kurt_x,
        "I_counter": I_counter,
        "y_bar_L_m": y_bar_L,
        "y_bar_R_m": y_bar_R,
        "max_depth_m": float(np.max(w_pos)),
    }
    return vec, info


# ---------------------------------------------------------------------------
# Module 4.2: Fast Calibrated Surrogate (< 0.2 ms, < 0.3% error)
# ---------------------------------------------------------------------------

@functools.lru_cache(maxsize=64)
def _cached_surrogate_basis(
    W_m: float,
    D_m: float,
    geometry_type: str,
    handrail_side: str,
    m: int,
    mu_x_frac: tuple[float, ...] | None,
    sigma_x_frac: tuple[float, ...] | None,
    mu_up_frac: float,
    sig_up_frac: float,
    amp_up: float,
    ell_up: float,
    W_up: float,
    mu_dn_frac: float,
    sig_dn_frac: float,
    eta_rim: float,
    ell_dn: float,
    amp_dn: float,
    W_dn: float,
) -> dict:
    x = np.linspace(0.0, W_m, GRID_NX, dtype=np.float64)
    y = np.linspace(0.0, D_m, GRID_NY, dtype=np.float64)
    wx = _trapezoid_weights_1d(x)
    wy = _trapezoid_weights_1d(y)

    geom_dummy = StairGeometry(W_m=W_m, D_m=D_m, geometry_type=geometry_type, handrail_side=handrail_side)
    tr_dummy = TrafficParams(N_total=1.0, m=m, mu_x_frac=mu_x_frac, sigma_x_frac=sigma_x_frac)
    fx = _build_lateral_lane_profiles(x, geom_dummy, tr_dummy)

    gait_dummy = {
        "up": {
            "mu_y_frac_D": mu_up_frac,
            "sigma_y_frac_D": sig_up_frac,
            "nosing_stress_amp": amp_up,
            "ell_rim_m": ell_up,
            "work_per_step_Nm": W_up,
        },
        "down": {
            "mu_y_frac_D": mu_dn_frac,
            "sigma_y_frac_D": sig_dn_frac,
            "eta_rim": eta_rim,
            "ell_rim_m": ell_dn,
            "nosing_stress_amp": amp_dn,
            "work_per_step_Nm": W_dn,
        },
    }
    g_up, g_dn, _, _ = _build_longitudinal_work_kernels(y, geom_dummy, gait_dummy)

    delta_wall = min(WALL_MIN_CLEARANCE_M, 0.07 * W_m)
    active = (x >= delta_wall) & (x <= W_m - delta_wall)
    wx_act = _trapezoid_weights_1d(x[active])
    len_act = float(np.sum(wx_act))
    fx_act_avg = np.sum(fx[:, active] * wx_act[None, :], axis=1) / len_act  # (m,)

    x_mid = 0.5 * W_m
    left = x < x_mid
    right = x > x_mid
    fx_mass_L = np.sum(fx[:, left] * wx[None, left], axis=1)
    fx_mass_R = np.sum(fx[:, right] * wx[None, right], axis=1)

    # Precompute weighted linear least-squares operator for quadratic fit on y >= 0.80 * D
    mask_k = y >= 0.80 * D_m - 1e-12
    y_seg = y[mask_k]
    w_sqrt = np.sqrt(_trapezoid_weights_1d(y_seg))
    yc = y_seg - y_seg.mean()
    X_poly = np.column_stack([yc * yc, yc, np.ones_like(yc)])
    Xw = X_poly * w_sqrt[:, None]
    P_kap = np.linalg.pinv(Xw) * w_sqrt[None, :]  # (3, n_seg), row 0 -> c2, row 1 -> c1

    return {
        "x": x,
        "y": y,
        "wx": wx,
        "wy": wy,
        "fx": fx,
        "g_up": g_up,
        "g_dn": g_dn,
        "g_up_max": float(np.max(g_up)),
        "g_dn_max": float(np.max(g_dn)),
        "W_up": W_up,
        "W_dn": W_dn,
        "fx_act_avg": fx_act_avg,
        "fx_mass_L": fx_mass_L,
        "fx_mass_R": fx_mass_R,
        "mask_k": mask_k,
        "P_kap": P_kap,
        "y_g_up": float(np.sum(y * g_up * wy)),
        "y_g_dn": float(np.sum(y * g_dn * wy)),
    }


def _surrogate_linear_core(
    T_stair_yr: float,
    lambda_daily: float,
    k_eff: float,
    alpha_up: float,
    m: int,
    pi: Sequence[float],
    zeta: float,
    geom: StairGeometry,
    gait: dict,
    env_rate_m_per_yr: float,
) -> tuple[np.ndarray, float, float]:
    """Compute exact analytical/1D-projected linear 6D stats plus dimensionless wear depth ratio."""
    W, D = float(geom.W_m), float(geom.D_m)
    up, dn = gait["up"], gait["down"]
    basis = _cached_surrogate_basis(
        W_m=W,
        D_m=D,
        geometry_type=geom.geometry_type,
        handrail_side=geom.handrail_side,
        m=int(m),
        mu_x_frac=None,
        sigma_x_frac=None,
        mu_up_frac=float(up["mu_y_frac_D"]),
        sig_up_frac=float(up["sigma_y_frac_D"]),
        amp_up=float(up["nosing_stress_amp"]),
        ell_up=float(up["ell_rim_m"]),
        W_up=float(up["work_per_step_Nm"]),
        mu_dn_frac=float(dn["mu_y_frac_D"]),
        sig_dn_frac=float(dn["sigma_y_frac_D"]),
        eta_rim=float(dn["eta_rim"]),
        ell_dn=float(dn["ell_rim_m"]),
        amp_dn=float(dn["nosing_stress_amp"]),
        W_dn=float(dn["work_per_step_Nm"]),
    )

    x, y = basis["x"], basis["y"]
    wx, wy = basis["wx"], basis["wy"]
    fx = basis["fx"]
    g_up, g_dn = basis["g_up"], basis["g_dn"]
    W_up, W_dn = basis["W_up"], basis["W_dn"]

    Lambda = build_lane_direction_tensor(alpha_up, m, pi, zeta)
    lam_up = Lambda[:, 0]
    lam_dn = Lambda[:, 1]
    a_up = float(lam_up.sum())
    a_dn = float(lam_dn.sum())

    N_total = 365.0 * max(float(T_stair_yr), 1e-6) * max(float(lambda_daily), 0.0)
    mech_scale = N_total * float(k_eff)
    w_env = max(float(env_rate_m_per_yr), 0.0) * max(float(T_stair_yr), 0.0)

    fx_up = lam_up @ fx
    fx_dn = lam_dn @ fx
    w_x_marg = mech_scale * (W_up * fx_up + W_dn * fx_dn) + D * w_env

    V_lin = float(np.sum(w_x_marg * wx))
    if V_lin <= 1e-14:
        return np.array([0.0, 0.5 * D, 0.0, 0.1 * W, 0.0, 0.0], dtype=np.float64), 0.0, 0.0

    V_up_part = mech_scale * W_up * a_up
    V_dn_part = mech_scale * W_dn * a_dn
    V_env_part = W * D * w_env
    y_bar_lin = (V_up_part * basis["y_g_up"] + V_dn_part * basis["y_g_dn"] + V_env_part * 0.5 * D) / V_lin

    x_bar = float(np.sum(x * w_x_marg * wx) / V_lin)
    dx2 = (x - x_bar) ** 2
    var_x = max(float(np.sum(dx2 * w_x_marg * wx) / V_lin), 1e-12)
    sigma_x_lin = math.sqrt(var_x)
    kurt_x_lin = float(np.sum(dx2 * dx2 * w_x_marg * wx) / V_lin) / (var_x * var_x) - 3.0

    avg_fx_up = float(lam_up @ basis["fx_act_avg"])
    avg_fx_dn = float(lam_dn @ basis["fx_act_avg"])
    mask_k = basis["mask_k"]
    w_act_seg = mech_scale * (W_up * avg_fx_up * g_up[mask_k] + W_dn * avg_fx_dn * g_dn[mask_k]) + w_env
    poly_c = basis["P_kap"] @ w_act_seg
    kappa_lin = abs(2.0 * float(poly_c[0])) / ((1.0 + float(poly_c[1]) ** 2) ** 1.5)

    m_up_L = float(lam_up @ basis["fx_mass_L"])
    m_dn_L = float(lam_dn @ basis["fx_mass_L"])
    m_up_R = float(lam_up @ basis["fx_mass_R"])
    m_dn_R = float(lam_dn @ basis["fx_mass_R"])
    V_L_up = mech_scale * W_up * m_up_L
    V_L_dn = mech_scale * W_dn * m_dn_L
    V_R_up = mech_scale * W_up * m_up_R
    V_R_dn = mech_scale * W_dn * m_dn_R
    V_half_env = 0.5 * V_env_part
    V_L = V_L_up + V_L_dn + V_half_env
    V_R = V_R_up + V_R_dn + V_half_env
    y_L = (V_L_up * basis["y_g_up"] + V_L_dn * basis["y_g_dn"] + V_half_env * 0.5 * D) / V_L if V_L > 1e-14 else y_bar_lin
    y_R = (V_R_up * basis["y_g_up"] + V_R_dn * basis["y_g_dn"] + V_half_env * 0.5 * D) / V_R if V_R > 1e-14 else y_bar_lin
    I_counter_lin = (y_R - y_L) / D

    w_peak_lin = mech_scale * (W_up * basis["g_up_max"] * float(np.max(fx_up)) + W_dn * basis["g_dn_max"] * float(np.max(fx_dn))) + w_env
    u_depth = w_peak_lin / W_CRIT_M
    env_frac = V_env_part / V_lin

    lin_vec = np.array([V_lin, y_bar_lin, kappa_lin, sigma_x_lin, kurt_x_lin, I_counter_lin], dtype=np.float64)
    return lin_vec, u_depth, env_frac


# Built-in default Padé-rational polynomial coefficients for dimensionless nonlinear PDE corrections
# Feature basis: [z, z^2, z^3, z*env_frac, z*alpha_up, z^2*alpha_up, z*(m>1), z*zeta] where z = u/(1+0.4u)
_DEFAULT_SURROGATE_COEFFS = {
    "V_ratio": np.array([0.00075367, 0.00489731, 0.00586921, -0.01430075, 0.02195586, -0.02801492, -0.0039474, 0.00310275], dtype=np.float64),
    "y_ratio": np.array([-0.00222348, 0.00127042, -0.00339765, 0.00304034, -0.00108002, 0.00343002, 0.00052031, 0.00116111], dtype=np.float64),
    "kappa_ratio": np.array([-0.19818389, -0.26476207, 0.10203503, 0.06996269, 0.32597428, -0.15530058, -0.02528432, 0.06772236], dtype=np.float64),
    "sigma_x_ratio": np.array([0.0190491, -0.00669324, 0.01764628, -0.05852949, 0.05863151, -0.06003841, -0.01539876, 0.00565332], dtype=np.float64),
    "kurt_x_delta": np.array([-0.7192751, 0.23800546, -0.24010595, 1.73517013, -1.2217068, 1.1089591, 0.51686111, -0.24122215], dtype=np.float64),
    "I_counter_ratio": np.array([0.20575954, -0.0706894, -0.00317777, -0.39689023, 0.16297412, -0.10402288, -0.12540517, 0.05683764], dtype=np.float64),
}


def _surrogate_features(u_depth: float, env_frac: float, alpha_up: float, m: int, zeta: float) -> np.ndarray:
    u = float(np.clip(u_depth, 0.0, 10.0))
    z = u / (1.0 + 0.4 * u)
    return np.array(
        [z, z * z, z * z * z, z * env_frac, z * alpha_up, z * z * alpha_up, z * (1.0 if m > 1 else 0.0), z * zeta],
        dtype=np.float64,
    )


def calibrate_surrogate(geom: StairGeometry, mat: dict, gait: dict) -> dict:
    """Calibrate fast Padé-polynomial PDE response-surface corrections for a specific (geom, mat, gait)."""
    design = [
        (80.0, 60.0, 0.50, 1, (1.0,), 0.0),
        (200.0, 120.0, 0.30, 1, (1.0,), 0.0),
        (250.0, 140.0, 0.70, 1, (1.0,), 0.0),
        (400.0, 180.0, 0.50, 1, (1.0,), 0.0),
        (550.0, 220.0, 0.35, 1, (1.0,), 0.0),
        (650.0, 260.0, 0.65, 1, (1.0,), 0.0),
        (750.0, 320.0, 0.45, 1, (1.0,), 0.0),
        (700.0, 380.0, 0.30, 1, (1.0,), 0.0),
        (300.0, 220.0, 0.50, 2, (0.5, 0.5), 0.0),
        (550.0, 350.0, 0.50, 2, (0.5, 0.5), 0.85),
        (700.0, 460.0, 0.40, 2, (0.5, 0.5), 0.50),
        (450.0, 250.0, 0.60, 2, (0.5, 0.5), 0.20),
        (150.0, 90.0, 0.50, 1, (1.0,), 0.0),
        (600.0, 120.0, 0.50, 1, (1.0,), 0.0),
    ]
    r_env = _resolve_env_rate(mat, geom, None)

    Phi_list = []
    targets: dict[str, list[float]] = {k: [] for k in _DEFAULT_SURROGATE_COEFFS}
    for T_yr, lam, a_up, m, pi_t, zt in design:
        N_tot = 365.0 * T_yr * lam
        tr = TrafficParams(N_total=N_tot, alpha_up=a_up, m=m, pi=pi_t, zeta=zt, q_inst=lam * 0.5)
        res = solve_stair_wear_pde(geom, mat, gait, tr, T_stair_yr=T_yr, n_time_steps=80)
        s_pde, _ = extract_sufficient_stats(res.X, res.Y, res.w, geom)
        k_eff = compute_effective_wear_rate(mat, lam, q_inst=tr.q_inst)
        s_lin, u_d, env_f = _surrogate_linear_core(T_yr, lam, k_eff, a_up, m, pi_t, zt, geom, gait, r_env)

        Phi_list.append(_surrogate_features(u_d, env_f, a_up, m, zt))
        targets["V_ratio"].append(s_pde[0] / max(s_lin[0], 1e-12) - 1.0)
        targets["y_ratio"].append(s_pde[1] / max(s_lin[1], 1e-12) - 1.0)
        targets["kappa_ratio"].append(s_pde[2] / max(s_lin[2], 1e-12) - 1.0)
        targets["sigma_x_ratio"].append(s_pde[3] / max(s_lin[3], 1e-12) - 1.0)
        targets["kurt_x_delta"].append(s_pde[4] - s_lin[4])
        if abs(s_lin[5]) > 1e-4:
            targets["I_counter_ratio"].append(s_pde[5] / s_lin[5] - 1.0)
        else:
            targets["I_counter_ratio"].append(0.0)

    Phi = np.vstack(Phi_list)
    reg = 1e-6 * np.eye(Phi.shape[1])
    coeffs: dict[str, np.ndarray] = {}
    for k, vals in targets.items():
        y_vec = np.asarray(vals, dtype=np.float64)
        coeffs[k] = np.linalg.solve(Phi.T @ Phi + reg, Phi.T @ y_vec)

    return {"coeffs": coeffs, "W_m": geom.W_m, "D_m": geom.D_m}


def surrogate_sufficient_stats(
    T_stair_yr: float,
    lambda_daily: float,
    k_eff: float,
    alpha_up: float,
    m: int,
    pi: Sequence[float],
    zeta: float,
    geom: StairGeometry,
    gait: dict,
    env_rate_m_per_yr: float = 0.0,
    nu_trip: float = 2.0,
    poly_calib: dict | None = None,
) -> np.ndarray:
    """Evaluate 6D sufficient stats via fast PDE-calibrated analytical+polynomial surrogate (< 0.2 ms)."""
    lin_vec, u_d, env_f = _surrogate_linear_core(
        T_stair_yr=T_stair_yr,
        lambda_daily=lambda_daily,
        k_eff=k_eff,
        alpha_up=alpha_up,
        m=m,
        pi=pi,
        zeta=zeta,
        geom=geom,
        gait=gait,
        env_rate_m_per_yr=env_rate_m_per_yr,
    )
    if lin_vec[0] <= 1e-14:
        return lin_vec

    coeffs = poly_calib["coeffs"] if (poly_calib is not None and "coeffs" in poly_calib) else _DEFAULT_SURROGATE_COEFFS
    feat = _surrogate_features(u_d, env_f, alpha_up, m, zeta)

    V_out = lin_vec[0] * (1.0 + float(np.dot(coeffs["V_ratio"], feat)))
    y_out = lin_vec[1] * (1.0 + float(np.dot(coeffs["y_ratio"], feat)))
    k_out = lin_vec[2] * (1.0 + float(np.dot(coeffs["kappa_ratio"], feat)))
    sx_out = lin_vec[3] * (1.0 + float(np.dot(coeffs["sigma_x_ratio"], feat)))
    kx_out = lin_vec[4] + float(np.dot(coeffs["kurt_x_delta"], feat))
    ic_out = lin_vec[5] * (1.0 + float(np.dot(coeffs["I_counter_ratio"], feat)))

    return np.array([V_out, y_out, k_out, sx_out, kx_out, ic_out], dtype=np.float64)


# ---------------------------------------------------------------------------
# Module 5.1: Wood Biological Tree-Age vs. Stair Service-Age Constitutive Law
# ---------------------------------------------------------------------------

def wood_ring_constitutive(
    A_tree_yr: float,
    T_stair_yr: float,
    mat: dict,
    w_mean_m: float = 0.008,
) -> dict:
    """Eq. (6.1.2): Strictly separate felled-tree biological age A_tree from stair service age T_stair."""
    A = max(float(A_tree_yr), 1.0)
    T = max(float(T_stair_yr), 0.0)

    d_0 = float(mat["wood_d_0_mm"])
    d_inf = float(mat["wood_d_inf_mm"])
    tau_g = float(mat["wood_tau_growth_yr"])
    phi_0 = float(mat["wood_phi_0"])
    d_phi = float(mat["wood_delta_phi"])
    H_EW = float(mat["wood_H_EW_Pa"])
    H_LW = float(mat["wood_H_LW_Pa"])
    gamma_deg = float(mat["aging_decay_gamma_per_yr"])

    exp_term = math.exp(-A / tau_g)
    d_ring_mm = d_inf + (d_0 - d_inf) * exp_term
    phi_LW = phi_0 + d_phi * (1.0 - exp_term)
    eta_age = math.exp(-gamma_deg * T)
    H_eff_Pa = eta_age * (phi_LW * H_LW + (1.0 - phi_LW) * H_EW)

    contrast = (H_LW - H_EW) / (H_LW + H_EW)
    delta_z_ring_m = WOOD_C_BRIDGE * (d_ring_mm * 1e-3) * contrast * math.tanh(max(w_mean_m, 0.0) / WOOD_W_SAT_M)

    # Reference hardness at typical biological age & T=0
    A_ref = float(mat.get("typical_A_tree_yr", A))
    phi_ref = phi_0 + d_phi * (1.0 - math.exp(-A_ref / tau_g))
    H_ref_Pa = phi_ref * H_LW + (1.0 - phi_ref) * H_EW
    k_eff_wood = float(mat["k_2b_m3_per_Nm"]) * (H_ref_Pa / max(H_eff_Pa, 1e3))

    return {
        "d_ring_mm": d_ring_mm,
        "phi_LW": phi_LW,
        "eta_age": eta_age,
        "H_eff_Pa": H_eff_Pa,
        "delta_z_ring_m": delta_z_ring_m,
        "k_eff_wood": k_eff_wood,
    }


# ---------------------------------------------------------------------------
# Module 5.2: 4D Orthogonal Symmetry-Breaking Observables
# ---------------------------------------------------------------------------

def compute_4d_observables(
    T_stair_yr: float,
    N_daily: float,
    geom: StairGeometry,
    mat: dict,
    nu_trip: float = 2.0,
    rng: np.random.Generator | None = None,
) -> dict:
    """Compute the 4 orthogonal symmetry-breaking channels across indoor/outdoor & wide/narrow."""
    T = max(float(T_stair_yr), 1.0)
    N_d = max(float(N_daily), 1e-3)
    lambda_daily = N_d * float(nu_trip)
    N_total = 365.0 * T * lambda_daily
    q_inst = 1.6 * N_d

    env = geom.environment.lower()
    is_wood = mat.get("category", "stone") == "wood"

    # Channel 1: Generalized edge time clock g1(T_stair)
    if env == "outdoor":
        r_edge = float(mat["env_weather_outdoor_m_per_yr"])
    elif env == "indoor":
        r_edge = float(mat["env_weather_indoor_m_per_yr"])
    else:
        r_edge = 0.45 * float(mat["env_weather_outdoor_m_per_yr"]) + 0.55 * float(mat["env_weather_indoor_m_per_yr"])

    w_edge_true = r_edge * T
    delta_E_max = 12.0
    tau_pat = 240.0
    delta_E_true = delta_E_max * (1.0 - math.exp(-T / tau_pat))
    gamma_deg = float(mat.get("aging_decay_gamma_per_yr", 0.0))
    if not is_wood and gamma_deg == 0.0:
        gamma_deg = 8.0e-5 if env != "indoor" else 2.5e-5
    H_edge_ratio_true = math.exp(-gamma_deg * T)

    # Channel 2: Interval-dependent wear rate g2(Delta t) + Volume
    k_eff = compute_effective_wear_rate(mat, lambda_daily=lambda_daily, q_inst=q_inst)
    W_avg_Nm = 2.4549525  # Mean of up (1.30473) & down (3.605175)
    V_true = N_total * k_eff * W_avg_Nm + (geom.W_m * geom.D_m) * w_edge_true

    # Channel 3: 2-body micro-polishing vs 3-body abrasive grit roughness g3(q)
    ratio = (q_inst / Q0_GRIT_DEFAULT) ** NU_GRIT_DEFAULT
    theta_grit = ratio / (1.0 + ratio)
    R_a_polish = 0.65
    R_a_abrasive = 3.85
    R_a_true = R_a_polish + (R_a_abrasive - R_a_polish) * theta_grit

    # Channel 4: Congestion-induced lateral broadening & kurtosis g4(q, W)
    sigma_solo = min(0.095, 0.12 * geom.W_m)
    if geom.W_m > 0.90:
        d_sig_max = 0.14 * (geom.W_m - 0.55)
        q_cap = 300.0 * max(1.0, geom.W_m / 0.90)
        sigma_x_true = math.sqrt(sigma_solo * sigma_solo + d_sig_max * d_sig_max * (q_inst / (q_inst + q_cap)))
        pi_2_true = 1.0 / (1.0 + math.exp(-0.012 * (q_inst - 280.0)))
        kurt_x_true = -0.10 - 1.10 * pi_2_true
    else:
        sigma_x_true = sigma_solo
        pi_2_true = 0.0
        kurt_x_true = -0.05

    if rng is not None:
        V_obs = max(1e-7, V_true * float(rng.normal(1.0, 0.015)))
        w_edge_obs = max(0.0, w_edge_true + float(rng.normal(0.0, 1.5e-4)))
        delta_E_obs = max(0.0, delta_E_true + float(rng.normal(0.0, 0.55)))
        H_edge_obs = float(np.clip(H_edge_ratio_true + rng.normal(0.0, 0.012), 0.3, 1.1))
        R_a_obs = max(0.2, R_a_true + float(rng.normal(0.0, 0.22)))
        sigma_x_obs = max(0.03, sigma_x_true + float(rng.normal(0.0, 0.004)))
        kurt_x_obs = kurt_x_true + float(rng.normal(0.0, 0.08))
        pi_2_obs = float(np.clip(pi_2_true + rng.normal(0.0, 0.04), 0.0, 1.0)) if geom.W_m > 0.90 else 0.0
    else:
        V_obs = V_true
        w_edge_obs = w_edge_true
        delta_E_obs = delta_E_true
        H_edge_obs = H_edge_ratio_true
        R_a_obs = R_a_true
        sigma_x_obs = sigma_x_true
        kurt_x_obs = kurt_x_true
        pi_2_obs = pi_2_true

    return {
        "V_obs_m3": V_obs,
        "w_edge_m": w_edge_obs,
        "delta_E_patina": delta_E_obs,
        "H_edge_ratio": H_edge_obs,
        "R_a_center_um": R_a_obs,
        "sigma_x_m": sigma_x_obs,
        "kurt_x": kurt_x_obs,
        "pi_2": pi_2_obs,
        "k_eff_m3_per_Nm": k_eff,
        "theta_grit": theta_grit,
        "N_total": N_total,
    }


__all__ = [
    "SEED",
    "GRID_NX",
    "GRID_NY",
    "StairGeometry",
    "TrafficParams",
    "WearSimulationResult",
    "load_material_library",
    "load_gait_params",
    "load_heritage_cases",
    "load_field_kit_sop",
    "compute_boundary_envelope",
    "build_lane_direction_tensor",
    "compute_effective_wear_rate",
    "compute_nosing_curvature",
    "solve_stair_wear_pde",
    "reconstruct_net_wear_ransac_huber",
    "extract_sufficient_stats",
    "calibrate_surrogate",
    "surrogate_sufficient_stats",
    "wood_ring_constitutive",
    "compute_4d_observables",
]
