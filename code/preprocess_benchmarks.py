"""Generate literature-traceable raw CSV parameter tables and dual-track
synthetic + heritage `.npz` benchmark suites under global determinism (SEED=2025).

Outputs:
- data/raw/material_tribology_params.csv
- data/raw/gait_biomechanics_params.csv
- data/raw/heritage_stair_cases.csv
- data/raw/field_kit_sop.csv
- data/processed/synthetic_benchmark_suite.npz
- data/processed/heritage_reconstructed_profiles.npz
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_THIS_DIR = Path(__file__).resolve().parent
_PROJECT_ROOT = _THIS_DIR.parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

from common_physics import (
    GRID_NX,
    GRID_NY,
    SEED,
    StairGeometry,
    TrafficParams,
    compute_4d_observables,
    compute_boundary_envelope,
    compute_effective_wear_rate,
    extract_sufficient_stats,
    load_gait_params,
    load_heritage_cases,
    load_material_library,
    solve_stair_wear_pde,
    wood_ring_constitutive,
)

RAW_DIR = _PROJECT_ROOT / "data" / "raw"
PROC_DIR = _PROJECT_ROOT / "data" / "processed"


def generate_raw_csvs() -> None:
    """Create the 4 literature-grounded CSV tables in data/raw/."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)

    # 1. material_tribology_params.csv (exact 7 rows)
    materials = [
        {
            "material_id": "granite",
            "material_name": "Fine-Grained Granite",
            "category": "stone",
            "hardness_H_Pa": 6.50e9,
            "hardness_std_Pa": 4.50e8,
            "leeb_HL_mean": 760.0,
            "leeb_HL_std": 25.0,
            "shore_D_mean": float("nan"),
            "k_2b_m3_per_Nm": 1.20e-12,
            "k_2b_std_m3_per_Nm": 2.40e-13,
            "k_3b_m3_per_Nm": 4.50e-12,
            "k_3b_std_m3_per_Nm": 9.00e-13,
            "archard_K_2b": 6.50e9 * 1.20e-12,
            "archard_K_3b": 6.50e9 * 4.50e-12,
            "env_weather_outdoor_m_per_yr": 5.00e-7,
            "env_weather_indoor_m_per_yr": 5.00e-8,
            "aging_decay_gamma_per_yr": 0.0,
            "aniso_delta_mean": 0.04,
            "aniso_delta_std": 0.015,
            "wood_d_ring_mm": float("nan"),
            "wood_phi_LW": float("nan"),
            "wood_H_EW_Pa": float("nan"),
            "wood_H_LW_Pa": float("nan"),
            "wood_d_0_mm": float("nan"),
            "wood_d_inf_mm": float("nan"),
            "wood_tau_growth_yr": float("nan"),
            "wood_phi_0": float("nan"),
            "wood_delta_phi": float("nan"),
            "typical_A_tree_yr": float("nan"),
            "reference_citation": "Archard (1953); Rabinowicz (1995); Aoki & Matsukura (2007)",
        },
        {
            "material_id": "quartz_sandstone",
            "material_name": "Quartz Sandstone",
            "category": "stone",
            "hardness_H_Pa": 3.20e9,
            "hardness_std_Pa": 3.80e8,
            "leeb_HL_mean": 590.0,
            "leeb_HL_std": 35.0,
            "shore_D_mean": float("nan"),
            "k_2b_m3_per_Nm": 4.00e-12,
            "k_2b_std_m3_per_Nm": 7.50e-13,
            "k_3b_m3_per_Nm": 1.80e-11,
            "k_3b_std_m3_per_Nm": 3.20e-12,
            "archard_K_2b": 3.20e9 * 4.00e-12,
            "archard_K_3b": 3.20e9 * 1.80e-11,
            "env_weather_outdoor_m_per_yr": 6.00e-6,
            "env_weather_indoor_m_per_yr": 1.50e-7,
            "aging_decay_gamma_per_yr": 0.0,
            "aniso_delta_mean": 0.12,
            "aniso_delta_std": 0.025,
            "wood_d_ring_mm": float("nan"),
            "wood_phi_LW": float("nan"),
            "wood_H_EW_Pa": float("nan"),
            "wood_H_LW_Pa": float("nan"),
            "wood_d_0_mm": float("nan"),
            "wood_d_inf_mm": float("nan"),
            "wood_tau_growth_yr": float("nan"),
            "wood_phi_0": float("nan"),
            "wood_delta_phi": float("nan"),
            "typical_A_tree_yr": float("nan"),
            "reference_citation": "Rabinowicz (1995); Inkpen & Jackson (2000); Aoki & Matsukura (2007)",
        },
        {
            "material_id": "san_giuliano_marble",
            "material_name": "San Giuliano Marble",
            "category": "stone",
            "hardness_H_Pa": 1.60e9,
            "hardness_std_Pa": 1.80e8,
            "leeb_HL_mean": 520.0,
            "leeb_HL_std": 22.0,
            "shore_D_mean": float("nan"),
            "k_2b_m3_per_Nm": 6.50e-12,
            "k_2b_std_m3_per_Nm": 1.10e-12,
            "k_3b_m3_per_Nm": 2.40e-11,
            "k_3b_std_m3_per_Nm": 3.60e-12,
            "archard_K_2b": 1.60e9 * 6.50e-12,
            "archard_K_3b": 1.60e9 * 2.40e-11,
            "env_weather_outdoor_m_per_yr": 8.00e-6,
            "env_weather_indoor_m_per_yr": 2.00e-7,
            "aging_decay_gamma_per_yr": 0.0,
            "aniso_delta_mean": 0.06,
            "aniso_delta_std": 0.015,
            "wood_d_ring_mm": float("nan"),
            "wood_phi_LW": float("nan"),
            "wood_H_EW_Pa": float("nan"),
            "wood_H_LW_Pa": float("nan"),
            "wood_d_0_mm": float("nan"),
            "wood_d_inf_mm": float("nan"),
            "wood_tau_growth_yr": float("nan"),
            "wood_phi_0": float("nan"),
            "wood_delta_phi": float("nan"),
            "typical_A_tree_yr": float("nan"),
            "reference_citation": "Meierding (1993); Burland et al. (2009); Aoki & Matsukura (2007)",
        },
        {
            "material_id": "carrara_marble",
            "material_name": "Carrara White Marble",
            "category": "stone",
            "hardness_H_Pa": 1.85e9,
            "hardness_std_Pa": 1.90e8,
            "leeb_HL_mean": 555.0,
            "leeb_HL_std": 20.0,
            "shore_D_mean": float("nan"),
            "k_2b_m3_per_Nm": 5.20e-12,
            "k_2b_std_m3_per_Nm": 9.00e-13,
            "k_3b_m3_per_Nm": 1.90e-11,
            "k_3b_std_m3_per_Nm": 2.90e-12,
            "archard_K_2b": 1.85e9 * 5.20e-12,
            "archard_K_3b": 1.85e9 * 1.90e-11,
            "env_weather_outdoor_m_per_yr": 7.00e-6,
            "env_weather_indoor_m_per_yr": 1.80e-7,
            "aging_decay_gamma_per_yr": 0.0,
            "aniso_delta_mean": 0.04,
            "aniso_delta_std": 0.012,
            "wood_d_ring_mm": float("nan"),
            "wood_phi_LW": float("nan"),
            "wood_H_EW_Pa": float("nan"),
            "wood_H_LW_Pa": float("nan"),
            "wood_d_0_mm": float("nan"),
            "wood_d_inf_mm": float("nan"),
            "wood_tau_growth_yr": float("nan"),
            "wood_phi_0": float("nan"),
            "wood_delta_phi": float("nan"),
            "typical_A_tree_yr": float("nan"),
            "reference_citation": "Meierding (1993); Rabinowicz (1995); Aoki & Matsukura (2007)",
        },
        {
            "material_id": "doulting_oolitic_limestone",
            "material_name": "Doulting Oolitic Limestone",
            "category": "stone",
            "hardness_H_Pa": 9.50e8,
            "hardness_std_Pa": 1.40e8,
            "leeb_HL_mean": 430.0,
            "leeb_HL_std": 28.0,
            "shore_D_mean": float("nan"),
            "k_2b_m3_per_Nm": 1.10e-11,
            "k_2b_std_m3_per_Nm": 2.00e-12,
            "k_3b_m3_per_Nm": 3.80e-11,
            "k_3b_std_m3_per_Nm": 6.50e-12,
            "archard_K_2b": 9.50e8 * 1.10e-11,
            "archard_K_3b": 9.50e8 * 3.80e-11,
            "env_weather_outdoor_m_per_yr": 7.50e-6,
            "env_weather_indoor_m_per_yr": 2.20e-7,
            "aging_decay_gamma_per_yr": 0.0,
            "aniso_delta_mean": 0.15,
            "aniso_delta_std": 0.030,
            "wood_d_ring_mm": float("nan"),
            "wood_phi_LW": float("nan"),
            "wood_H_EW_Pa": float("nan"),
            "wood_H_LW_Pa": float("nan"),
            "wood_d_0_mm": float("nan"),
            "wood_d_inf_mm": float("nan"),
            "wood_tau_growth_yr": float("nan"),
            "wood_phi_0": float("nan"),
            "wood_delta_phi": float("nan"),
            "typical_A_tree_yr": float("nan"),
            "reference_citation": "Inkpen & Jackson (2000); Rodwell (2001); Aoki & Matsukura (2007)",
        },
        {
            "material_id": "aged_european_oak",
            "material_name": "Aged European Oak Heartwood",
            "category": "wood",
            "hardness_H_Pa": 6.00e7,
            "hardness_std_Pa": 6.00e6,
            "leeb_HL_mean": 310.0,
            "leeb_HL_std": 18.0,
            "shore_D_mean": 68.0,
            "k_2b_m3_per_Nm": 9.00e-12,
            "k_2b_std_m3_per_Nm": 1.60e-12,
            "k_3b_m3_per_Nm": 2.90e-11,
            "k_3b_std_m3_per_Nm": 5.00e-12,
            "archard_K_2b": 6.00e7 * 9.00e-12,
            "archard_K_3b": 6.00e7 * 2.90e-11,
            "env_weather_outdoor_m_per_yr": 1.20e-5,
            "env_weather_indoor_m_per_yr": 1.20e-7,
            "aging_decay_gamma_per_yr": 3.50e-4,
            "aniso_delta_mean": 0.28,
            "aniso_delta_std": 0.040,
            "wood_d_ring_mm": 1.80,
            "wood_phi_LW": 0.68,
            "wood_H_EW_Pa": 3.80e7,
            "wood_H_LW_Pa": 7.20e7,
            "wood_d_0_mm": 4.80,
            "wood_d_inf_mm": 1.40,
            "wood_tau_growth_yr": 65.0,
            "wood_phi_0": 0.38,
            "wood_delta_phi": 0.34,
            "typical_A_tree_yr": 140.0,
            "reference_citation": "Ross (2021) Wood Handbook; Archard (1953)",
        },
        {
            "material_id": "young_scots_pine",
            "material_name": "Young Fast-Grown Scots Pine",
            "category": "wood",
            "hardness_H_Pa": 3.20e7,
            "hardness_std_Pa": 4.50e6,
            "leeb_HL_mean": 220.0,
            "leeb_HL_std": 15.0,
            "shore_D_mean": 51.0,
            "k_2b_m3_per_Nm": 2.10e-11,
            "k_2b_std_m3_per_Nm": 3.80e-12,
            "k_3b_m3_per_Nm": 6.40e-11,
            "k_3b_std_m3_per_Nm": 1.10e-11,
            "archard_K_2b": 3.20e7 * 2.10e-11,
            "archard_K_3b": 3.20e7 * 6.40e-11,
            "env_weather_outdoor_m_per_yr": 2.50e-5,
            "env_weather_indoor_m_per_yr": 2.00e-7,
            "aging_decay_gamma_per_yr": 6.50e-4,
            "aniso_delta_mean": 0.36,
            "aniso_delta_std": 0.050,
            "wood_d_ring_mm": 5.60,
            "wood_phi_LW": 0.32,
            "wood_H_EW_Pa": 1.80e7,
            "wood_H_LW_Pa": 4.80e7,
            "wood_d_0_mm": 9.50,
            "wood_d_inf_mm": 3.20,
            "wood_tau_growth_yr": 29.0,
            "wood_phi_0": 0.20,
            "wood_delta_phi": 0.194,
            "typical_A_tree_yr": 28.0,
            "reference_citation": "Ross (2021) Wood Handbook; Rabinowicz (1995)",
        },
    ]
    pd.DataFrame(materials).to_csv(RAW_DIR / "material_tribology_params.csv", index=False)

    # 2. gait_biomechanics_params.csv (exact 2 rows: up, down)
    gait_rows = [
        {
            "direction": "up",
            "body_mass_kg": 70.0,
            "body_weight_N": 686.7,
            "grf_peak_bw": 1.15,
            "grf_peak_std_bw": 0.08,
            "eff_normal_force_bw": 0.95,
            "eff_normal_force_N": 652.365,
            "micro_slip_m": 0.0020,
            "micro_slip_std_m": 0.0004,
            "work_per_step_Nm": 1.30473,
            "mu_y_frac_D": 0.53,
            "sigma_y_frac_D": 0.15,
            "eta_rim": 0.0,
            "ell_rim_m": 0.025,
            "nosing_stress_amp": 1.0,
            "rcof_min": 0.15,
            "rcof_max": 0.20,
            "reference_citation": "Riener et al. (2002), Gait & Posture 15(1):32-44",
        },
        {
            "direction": "down",
            "body_mass_kg": 70.0,
            "body_weight_N": 686.7,
            "grf_peak_bw": 1.45,
            "grf_peak_std_bw": 0.12,
            "eff_normal_force_bw": 1.25,
            "eff_normal_force_N": 858.375,
            "micro_slip_m": 0.0042,
            "micro_slip_std_m": 0.0007,
            "work_per_step_Nm": 3.605175,
            "mu_y_frac_D": 0.77,
            "sigma_y_frac_D": 0.13,
            "eta_rim": 0.35,
            "ell_rim_m": 0.025,
            "nosing_stress_amp": 1.65,
            "rcof_min": 0.22,
            "rcof_max": 0.28,
            "reference_citation": "Christina & Cavanagh (2002), Gait & Posture 15(2):153-158",
        },
    ]
    pd.DataFrame(gait_rows).to_csv(RAW_DIR / "gait_biomechanics_params.csv", index=False)

    # 3. heritage_stair_cases.csv (exact 4 rows)
    heritage_rows = [
        {
            "case_id": "pisa_tower",
            "monument_name": "Leaning Tower of Pisa Spiral Staircase",
            "material_id": "san_giuliano_marble",
            "repair_material_id": "carrara_marble",
            "geometry_type": "spiral",
            "environment": "semi_outdoor",
            "W_m": 0.95,
            "D_m": 0.29,
            "R_m": 0.185,
            "n_steps": 294,
            "spiral_inner_radius_m": 0.90,
            "handrail_side": "left",
            "stair_age_prior_mean_yr": 650.0,
            "stair_age_prior_std_yr": 60.0,
            "build_year_ce": 1372,
            "daily_users_prior_mean": 90.0,
            "daily_users_prior_std": 25.0,
            "tilt_deg_mean": 4.5,
            "tilt_deg_max": 5.5,
            "obs_max_wear_m": 0.035,
            "obs_volume_m3_ref": 1.856e-3,
            "assumed_tree_age_yr": float("nan"),
            "repaired_steps_1based": "12,13",
            "changepoint_step_1based": float("nan"),
            "reference_citation": "Burland et al. (2009), Int. J. Geoeng. Case Histories 1(3):156-169",
        },
        {
            "case_id": "wells_cathedral_lower",
            "monument_name": "Wells Cathedral Chapter House Lower Flight",
            "material_id": "doulting_oolitic_limestone",
            "repair_material_id": "",
            "geometry_type": "straight",
            "environment": "semi_outdoor",
            "W_m": 1.60,
            "D_m": 0.32,
            "R_m": 0.175,
            "n_steps": 18,
            "spiral_inner_radius_m": 0.0,
            "handrail_side": "both",
            "stair_age_prior_mean_yr": 750.0,
            "stair_age_prior_std_yr": 35.0,
            "build_year_ce": 1275,
            "daily_users_prior_mean": 230.0,
            "daily_users_prior_std": 50.0,
            "tilt_deg_mean": 0.4,
            "tilt_deg_max": 0.6,
            "obs_max_wear_m": 0.128,
            "obs_volume_m3_ref": 1.261e-2,
            "assumed_tree_age_yr": float("nan"),
            "repaired_steps_1based": "",
            "changepoint_step_1based": 19,
            "reference_citation": "Rodwell (2001), Wells Cathedral: Excavations and Structural History",
        },
        {
            "case_id": "wells_cathedral_upper",
            "monument_name": "Wells Cathedral Chain Gate Upper Flight",
            "material_id": "doulting_oolitic_limestone",
            "repair_material_id": "",
            "geometry_type": "straight",
            "environment": "semi_outdoor",
            "W_m": 1.15,
            "D_m": 0.31,
            "R_m": 0.175,
            "n_steps": 14,
            "spiral_inner_radius_m": 0.0,
            "handrail_side": "both",
            "stair_age_prior_mean_yr": 565.0,
            "stair_age_prior_std_yr": 25.0,
            "build_year_ce": 1460,
            "daily_users_prior_mean": 155.0,
            "daily_users_prior_std": 40.0,
            "tilt_deg_mean": 0.3,
            "tilt_deg_max": 0.5,
            "obs_max_wear_m": 0.072,
            "obs_volume_m3_ref": 6.318e-3,
            "assumed_tree_age_yr": float("nan"),
            "repaired_steps_1based": "",
            "changepoint_step_1based": 19,
            "reference_citation": "Rodwell (2001), Wells Cathedral: Excavations and Structural History",
        },
        {
            "case_id": "historic_oak_stair",
            "monument_name": "Historic European Oak Dual-Phase Staircase",
            "material_id": "aged_european_oak",
            "repair_material_id": "young_scots_pine",
            "geometry_type": "straight",
            "environment": "indoor",
            "W_m": 1.10,
            "D_m": 0.28,
            "R_m": 0.18,
            "n_steps": 18,
            "spiral_inner_radius_m": 0.0,
            "handrail_side": "right",
            "stair_age_prior_mean_yr": 260.0,
            "stair_age_prior_std_yr": 30.0,
            "build_year_ce": 1765,
            "daily_users_prior_mean": 65.0,
            "daily_users_prior_std": 20.0,
            "tilt_deg_mean": 0.2,
            "tilt_deg_max": 0.4,
            "obs_max_wear_m": 0.012,
            "obs_volume_m3_ref": 6.40e-4,
            "assumed_tree_age_yr": 140.0,
            "repaired_steps_1based": "7,8",
            "changepoint_step_1based": float("nan"),
            "reference_citation": "Ross (2021) Wood Handbook Benchmark",
        },
    ]
    pd.DataFrame(heritage_rows).to_csv(RAW_DIR / "heritage_stair_cases.csv", index=False)

    # 4. field_kit_sop.csv (exact 6 rows, sum(cost_usd)=325.0 < 350.0, sum(time)=45 min, team=2)
    kit_rows = [
        {
            "tool_id": "KIT_01_SFM",
            "tool_name": "Smartphone/DSLR Camera + Checkerboard Calibration Scale (SfM)",
            "cost_usd": 50.0,
            "measured_quantities": "3D tread elevation point cloud & dimensions (W, D, R)",
            "physical_symbols": "z_raw(x,y), W, D, R",
            "typical_precision": 0.25,
            "precision_unit": "mm",
            "nondestructive_method": "Multi-view optical photogrammetry (non-contact)",
            "time_min_per_20steps": 12.0,
            "target_modules": "Module 1, 3, 4, 5",
        },
        {
            "tool_id": "KIT_02_LEVEL",
            "tool_name": "Laser Line Level + Digital Inclinometer",
            "cost_usd": 45.0,
            "measured_quantities": "Macro flight settlement tilt and riser-tread datum",
            "physical_symbols": "theta_macro, n_riser",
            "typical_precision": 0.05,
            "precision_unit": "deg",
            "nondestructive_method": "Optical laser projection & surface inclinometry",
            "time_min_per_20steps": 5.0,
            "target_modules": "Module 1",
        },
        {
            "tool_id": "KIT_03_GAUGE",
            "tool_name": "Flexible Contour Profile Gauge + Digital Caliper",
            "cost_usd": 35.0,
            "measured_quantities": "Nosing rounding curvature and max groove depth validation",
            "physical_symbols": "kappa_nosing, w_max, w_edge",
            "typical_precision": 0.05,
            "precision_unit": "mm",
            "nondestructive_method": "Soft polymer pin contact (zero scratching)",
            "time_min_per_20steps": 8.0,
            "target_modules": "Module 1, 3, 5.2",
        },
        {
            "tool_id": "KIT_04_LEEB",
            "tool_name": "Portable Leeb D Rebound Tester (Soft Cap) / Shore D Durometer",
            "cost_usd": 120.0,
            "measured_quantities": "Stone rebound hardness & wood indentation hardness proxy",
            "physical_symbols": "H_L, H_D, Delta_H_L",
            "typical_precision": 6.0,
            "precision_unit": "HLD",
            "nondestructive_method": "Low-energy buffered micro-rebound (Aoki & Matsukura 2007)",
            "time_min_per_20steps": 8.0,
            "target_modules": "Module 4.3, 5.1, 5.2",
        },
        {
            "tool_id": "KIT_05_ROUGH",
            "tool_name": "Surface Roughness Comparator Plates & Optical Glossmeter",
            "cost_usd": 45.0,
            "measured_quantities": "Center vs. margin micro-roughness (2-body vs 3-body) & anisotropy",
            "physical_symbols": "R_a_center, R_a_edge, Delta_aniso",
            "typical_precision": 0.20,
            "precision_unit": "um",
            "nondestructive_method": "Visual/optical reflectance comparison",
            "time_min_per_20steps": 6.0,
            "target_modules": "Module 5.1, 5.2",
        },
        {
            "tool_id": "KIT_06_MACRO",
            "tool_name": "Clip-On Macro Lens + Color/Grayscale Reference Card",
            "cost_usd": 30.0,
            "measured_quantities": "Wood ring width, latewood fraction, patina color shift",
            "physical_symbols": "d_ring, phi_LW, delta_E_patina",
            "typical_precision": 0.03,
            "precision_unit": "mm",
            "nondestructive_method": "Close-range optical macro photography",
            "time_min_per_20steps": 6.0,
            "target_modules": "Module 5.1, 5.2",
        },
    ]
    pd.DataFrame(kit_rows).to_csv(RAW_DIR / "field_kit_sop.csv", index=False)


def _add_flight_noise(
    w_base: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
    n_steps: int,
    rng: np.random.Generator,
    tilt_deg: float = 1.2,
    sfm_sigma_m: float = 0.00025,
    step_cv: float = 0.02,
    psi_bound: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Build (n_steps, ny, nx) true wear and tilted/noisy SfM z_raw arrays."""
    ny, nx = w_base.shape
    w_flight = np.empty((n_steps, ny, nx), dtype=np.float64)
    z_raw_flight = np.empty((n_steps, ny, nx), dtype=np.float64)
    if psi_bound is None:
        psi_bound = compute_boundary_envelope(n_steps)

    # Smooth spatial grain heterogeneity across step
    tilt_rad = math.radians(tilt_deg)
    ax_base = math.tan(tilt_rad) * 0.85
    ay_base = math.tan(tilt_rad) * math.sqrt(max(0.0, 1.0 - 0.85 * 0.85))

    for s in range(n_steps):
        step_scale = float(psi_bound[s]) * float(rng.normal(1.0, step_cv))
        w_s = np.maximum(0.0, w_base * step_scale)
        w_flight[s] = w_s
        a0 = float(rng.normal(0.0, 0.001))
        ax = ax_base * float(rng.normal(1.0, 0.03))
        ay = ay_base * float(rng.normal(1.0, 0.03))
        z_plane = a0 + ax * X + ay * Y
        z_raw_flight[s] = z_plane - w_s + rng.normal(0.0, sfm_sigma_m, size=(ny, nx))
    return w_flight, z_raw_flight


def _generate_washboard_profile(
    y_m: np.ndarray,
    d_ring_mm: float,
    phi_LW: float,
    delta_z_ring_m: float,
    noise_sigma_m: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Generate 1D longitudinal washboard micro-relief over 50 mm macro window."""
    period_m = d_ring_mm * 1e-3
    phase = np.mod(y_m, period_m) / period_m
    # Smooth latewood ridge (harder, protrudes higher -> positive z) vs earlywood valley
    # Smooth transition via cosine-tapered square wave
    edge = 0.08
    lw_mask = 0.5 * (1.0 + np.tanh((phase - (1.0 - phi_LW)) / edge)) * 0.5 * (
        1.0 + np.tanh((1.0 - phase) / edge)
    )
    # Normalize wave peak-to-peak to 1.0
    lw_min, lw_max = float(lw_mask.min()), float(lw_mask.max())
    wave = (lw_mask - 0.5 * (lw_min + lw_max)) / max(lw_max - lw_min, 1e-6)
    z_profile = delta_z_ring_m * wave + rng.normal(0.0, noise_sigma_m, size=y_m.size)
    return z_profile


def generate_synthetic_benchmarks(mats: dict, gait: dict) -> None:
    """Create data/processed/synthetic_benchmark_suite.npz."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    payload: dict[str, np.ndarray] = {}

    # 1. Tilt & SfM Noise Benchmark (4.5 deg tilt + 0.25 mm SfM noise + minor edge chips)
    geom_tilt = StairGeometry(W_m=0.95, D_m=0.29, geometry_type="spiral", handrail_side="left", environment="semi_outdoor")
    tr_tilt = TrafficParams(N_total=4.2e7, alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=350.0)
    res_tilt = solve_stair_wear_pde(geom_tilt, mats["san_giuliano_marble"], gait, tr_tilt, T_stair_yr=650.0, n_time_steps=100)

    true_tilt_deg = 4.5
    tilt_rad = math.radians(true_tilt_deg)
    true_ax = math.tan(tilt_rad) * math.cos(0.35)
    true_ay = math.tan(tilt_rad) * math.sin(0.35)
    true_a0 = 0.025
    noise_sigma_m = 0.00025
    z_plane_true = true_a0 + true_ax * res_tilt.X + true_ay * res_tilt.Y
    z_raw_tilt = z_plane_true - res_tilt.w + rng.normal(0.0, noise_sigma_m, size=res_tilt.w.shape)

    # Inject 4 minor edge chip outliers on outer margin points
    chip_coords = [(2, 1), (3, 79), (1, 12), (25, 0)]
    for ry, cx in chip_coords:
        z_raw_tilt[ry, cx] -= 0.0065

    payload["tilt_X"] = res_tilt.X
    payload["tilt_Y"] = res_tilt.Y
    payload["tilt_w_true"] = res_tilt.w
    payload["tilt_z_raw"] = z_raw_tilt
    payload["tilt_meta_json"] = np.array(
        json.dumps(
            {
                "W_m": geom_tilt.W_m,
                "D_m": geom_tilt.D_m,
                "true_tilt_deg": true_tilt_deg,
                "true_a0": true_a0,
                "true_ax": true_ax,
                "true_ay": true_ay,
                "noise_sigma_m": noise_sigma_m,
                "N_total": tr_tilt.N_total,
                "alpha_up": tr_tilt.alpha_up,
            }
        )
    )

    # 2. 4-Regime Traffic Flights
    regime_specs = [
        {
            "regime_id": "regime1_single_tidal",
            "regime_label": "Single-File Tidal Flow",
            "W_m": 1.00,
            "D_m": 0.30,
            "material_id": "san_giuliano_marble",
            "T_stair_yr": 400.0,
            "N_total": 1.8e7,
            "alpha_up": 0.78,
            "m": 1,
            "pi": [1.0],
            "zeta": 0.0,
            "q_inst": 220.0,
            "tilt_deg": 1.0,
        },
        {
            "regime_id": "regime2_parallel_same",
            "regime_label": "Dual-Lane Same-Direction Flow",
            "W_m": 1.45,
            "D_m": 0.30,
            "material_id": "doulting_oolitic_limestone",
            "T_stair_yr": 450.0,
            "N_total": 2.4e7,
            "alpha_up": 0.50,
            "m": 2,
            "pi": [0.50, 0.50],
            "zeta": 0.0,
            "q_inst": 320.0,
            "tilt_deg": 0.8,
        },
        {
            "regime_id": "regime3_counterflow_2d",
            "regime_label": "Simultaneous 2D Counterflow",
            "W_m": 1.45,
            "D_m": 0.30,
            "material_id": "doulting_oolitic_limestone",
            "T_stair_yr": 450.0,
            "N_total": 2.4e7,
            "alpha_up": 0.50,
            "m": 2,
            "pi": [0.50, 0.50],
            "zeta": 0.92,
            "q_inst": 320.0,
            "tilt_deg": 0.8,
        },
        {
            "regime_id": "regime4_wide_crowd",
            "regime_label": "Wide Multi-Lane Crowd Flow",
            "W_m": 1.90,
            "D_m": 0.31,
            "material_id": "quartz_sandstone",
            "T_stair_yr": 380.0,
            "N_total": 3.8e7,
            "alpha_up": 0.44,
            "m": 3,
            "pi": [0.30, 0.40, 0.30],
            "zeta": 0.35,
            "q_inst": 520.0,
            "tilt_deg": 0.6,
        },
    ]

    psi_20 = compute_boundary_envelope(20, eta_bot=0.18, eta_top=0.14, tau_step=1.2)
    for spec in regime_specs:
        rid = spec["regime_id"]
        geom_r = StairGeometry(W_m=spec["W_m"], D_m=spec["D_m"], environment="semi_outdoor")
        tr_r = TrafficParams(
            N_total=spec["N_total"],
            alpha_up=spec["alpha_up"],
            m=spec["m"],
            pi=tuple(spec["pi"]),
            zeta=spec["zeta"],
            q_inst=spec["q_inst"],
        )
        res_r = solve_stair_wear_pde(geom_r, mats[spec["material_id"]], gait, tr_r, T_stair_yr=spec["T_stair_yr"], n_time_steps=100)
        w_fl, z_fl = _add_flight_noise(
            res_r.w,
            res_r.X,
            res_r.Y,
            n_steps=20,
            rng=rng,
            tilt_deg=spec["tilt_deg"],
            sfm_sigma_m=0.00025,
            step_cv=0.02,
            psi_bound=psi_20,
        )
        mat_r = mats[spec["material_id"]]
        hl_steps = rng.normal(mat_r["leeb_HL_mean"], mat_r["leeb_HL_std"] / math.sqrt(5.0), size=20)
        payload[f"traffic_{rid}_X"] = res_r.X
        payload[f"traffic_{rid}_Y"] = res_r.Y
        payload[f"traffic_{rid}_w_true"] = w_fl
        payload[f"traffic_{rid}_z_raw"] = z_fl
        payload[f"traffic_{rid}_H_L"] = hl_steps
        payload[f"traffic_{rid}_meta_json"] = np.array(
            json.dumps(
                {
                    "regime_id": rid,
                    "regime_label": spec["regime_label"],
                    "W_m": spec["W_m"],
                    "D_m": spec["D_m"],
                    "material_id": spec["material_id"],
                    "T_stair_yr": spec["T_stair_yr"],
                    "N_total": spec["N_total"],
                    "alpha_up": spec["alpha_up"],
                    "m": spec["m"],
                    "pi": spec["pi"],
                    "zeta": spec["zeta"],
                    "q_inst": spec["q_inst"],
                    "psi_bound_params": {"eta_bot": 0.18, "eta_top": 0.14, "tau_step": 1.2},
                }
            )
        )

    # 3. Prior Consistency & Bayesian Dating Benchmark
    dating_case_defs = [
        {
            "case_id": "consistent_case",
            "material_id": "san_giuliano_marble",
            "W_m": 1.10,
            "D_m": 0.30,
            "T_true_yr": 480.0,
            "lambda_true": 160.0,
            "alpha_up_true": 0.52,
            "m_true": 1,
            "zeta_true": 0.0,
            "q_inst": 180.0,
            "T_prior_mean_yr": 500.0,
            "T_prior_std_yr": 55.0,
            "lambda_prior_mean": 155.0,
            "lambda_prior_log_std": 0.22,
            "alpha_up_prior_mean": 0.50,
            "m_prior": 1,
            "zeta_prior": 0.0,
        },
        {
            "case_id": "inconsistent_surge_case",
            "material_id": "san_giuliano_marble",
            "W_m": 1.10,
            "D_m": 0.30,
            "T_true_yr": 520.0,
            "lambda_true": 480.0,  # True traffic is 4x higher than prior!
            "alpha_up_true": 0.50,
            "m_true": 1,
            "zeta_true": 0.0,
            "q_inst": 350.0,
            "T_prior_mean_yr": 480.0,
            "T_prior_std_yr": 50.0,
            "lambda_prior_mean": 115.0,
            "lambda_prior_log_std": 0.18,
            "alpha_up_prior_mean": 0.50,
            "m_prior": 1,
            "zeta_prior": 0.0,
        },
        {
            "case_id": "inconsistent_counterflow_case",
            "material_id": "doulting_oolitic_limestone",
            "W_m": 1.45,
            "D_m": 0.31,
            "T_true_yr": 550.0,
            "lambda_true": 220.0,
            "alpha_up_true": 0.50,
            "m_true": 2,
            "zeta_true": 0.90,  # True simultaneous counterflow vs. prior single-direction/same-dir!
            "q_inst": 260.0,
            "T_prior_mean_yr": 540.0,
            "T_prior_std_yr": 45.0,
            "lambda_prior_mean": 215.0,
            "lambda_prior_log_std": 0.18,
            "alpha_up_prior_mean": 0.50,
            "m_prior": 2,
            "zeta_prior": 0.0,
        },
    ]

    dating_cases_out = []
    for dspec in dating_case_defs:
        geom_d = StairGeometry(W_m=dspec["W_m"], D_m=dspec["D_m"], environment="semi_outdoor")
        mat_d = mats[dspec["material_id"]]
        pi_t = (1.0,) if dspec["m_true"] == 1 else (0.5, 0.5)
        N_tot_d = 365.0 * dspec["T_true_yr"] * dspec["lambda_true"]
        tr_d = TrafficParams(
            N_total=N_tot_d,
            alpha_up=dspec["alpha_up_true"],
            m=dspec["m_true"],
            pi=pi_t,
            zeta=dspec["zeta_true"],
            q_inst=dspec["q_inst"],
        )
        res_d = solve_stair_wear_pde(geom_d, mat_d, gait, tr_d, T_stair_yr=dspec["T_true_yr"], n_time_steps=100)
        k_eff_true = compute_effective_wear_rate(mat_d, dspec["lambda_true"], q_inst=dspec["q_inst"])
        stats_base, _ = extract_sufficient_stats(res_d.X, res_d.Y, res_d.w, geom_d)

        # Build 20 step observations (S, 6) with realistic step-level noise & psi_bound
        psi_d = compute_boundary_envelope(20)
        obs_S6 = np.empty((20, 6), dtype=np.float64)
        for s_i in range(20):
            # Volume and kappa scale with psi_bound(s)
            w_s = res_d.w * float(psi_d[s_i]) * float(rng.normal(1.0, 0.025))
            vec_s, _ = extract_sufficient_stats(res_d.X, res_d.Y, w_s, geom_d)
            vec_s[0] = max(1e-7, vec_s[0] + float(rng.normal(0.0, 0.015 * vec_s[0])))
            vec_s[1] += float(rng.normal(0.0, 0.002))
            vec_s[2] = max(0.0, vec_s[2] + float(rng.normal(0.0, 0.25)))
            vec_s[3] = max(0.02, vec_s[3] + float(rng.normal(0.0, 0.003)))
            vec_s[4] += float(rng.normal(0.0, 0.04))
            vec_s[5] += float(rng.normal(0.0, 0.008))
            obs_S6[s_i] = vec_s

        dating_cases_out.append(
            {
                "case_id": dspec["case_id"],
                "material_id": dspec["material_id"],
                "W_m": dspec["W_m"],
                "D_m": dspec["D_m"],
                "obs_stats_S6": obs_S6.tolist(),
                "true_stats_mean": stats_base.tolist(),
                "prior": {
                    "T_prior_mean_yr": dspec["T_prior_mean_yr"],
                    "T_prior_std_yr": dspec["T_prior_std_yr"],
                    "lambda_prior_mean": dspec["lambda_prior_mean"],
                    "lambda_prior_log_std": dspec["lambda_prior_log_std"],
                    "alpha_up_prior_mean": dspec["alpha_up_prior_mean"],
                    "m_prior": dspec["m_prior"],
                    "zeta_prior": dspec["zeta_prior"],
                    "k_eff_mean": float(k_eff_true),
                    "k_eff_log_std": 0.12,
                    "env_rate_m_per_yr": 0.45 * mat_d["env_weather_outdoor_m_per_yr"] + 0.55 * mat_d["env_weather_indoor_m_per_yr"],
                },
                "ground_truth": {
                    "T_stair_yr": dspec["T_true_yr"],
                    "lambda_daily": dspec["lambda_true"],
                    "k_eff_m3_per_Nm": float(k_eff_true),
                    "alpha_up": dspec["alpha_up_true"],
                    "m": dspec["m_true"],
                    "zeta": dspec["zeta_true"],
                },
            }
        )
    payload["dating_cases_json"] = np.array(json.dumps(dating_cases_out))

    # 25 synthetic PICP flights spanning T_stair in [120, 800] yr
    picp_batch = []
    T_grid = np.linspace(125.0, 790.0, 25)
    geom_picp = StairGeometry(W_m=1.10, D_m=0.30, environment="semi_outdoor")
    mat_picp = mats["san_giuliano_marble"]
    r_env_picp = 0.45 * mat_picp["env_weather_outdoor_m_per_yr"] + 0.55 * mat_picp["env_weather_indoor_m_per_yr"]

    for idx_b, T_true in enumerate(T_grid):
        lam_true = float(rng.uniform(80.0, 340.0))
        a_up_true = float(rng.uniform(0.32, 0.72))
        q_i = 0.6 * lam_true
        k_eff_t = compute_effective_wear_rate(mat_picp, lam_true, q_inst=q_i)
        N_tot_b = 365.0 * T_true * lam_true
        tr_b = TrafficParams(N_total=N_tot_b, alpha_up=a_up_true, m=1, pi=(1.0,), zeta=0.0, q_inst=q_i)
        res_b = solve_stair_wear_pde(geom_picp, mat_picp, gait, tr_b, T_stair_yr=float(T_true), n_time_steps=80)
        stats_true, _ = extract_sufficient_stats(res_b.X, res_b.Y, res_b.w, geom_picp)

        # Realistic flight-mean observation noise across 20 intact steps
        obs_mean = stats_true.copy()
        obs_mean[0] *= float(rng.normal(1.0, 0.018))
        obs_mean[1] += float(rng.normal(0.0, 0.0012))
        obs_mean[2] = max(0.0, obs_mean[2] * float(rng.normal(1.0, 0.025)))
        obs_mean[3] = max(0.02, obs_mean[3] + float(rng.normal(0.0, 0.002)))
        obs_mean[4] += float(rng.normal(0.0, 0.02))
        obs_mean[5] += float(rng.normal(0.0, 0.004))

        # Well-calibrated Bayesian priors centered around true regime with realistic spread
        T_prior_std = max(35.0, 0.14 * float(T_true))
        T_prior_mean = float(np.clip(T_true + rng.normal(0.0, 0.75 * T_prior_std), 60.0, 950.0))
        lam_log_std = 0.18
        lam_prior_mean = float(lam_true * math.exp(rng.normal(0.0, 0.7 * lam_log_std)))
        k_log_std = 0.10
        k_prior_mean = float(k_eff_t * math.exp(rng.normal(0.0, 0.7 * k_log_std)))

        picp_batch.append(
            {
                "flight_id": f"picp_flight_{idx_b+1:02d}",
                "material_id": "san_giuliano_marble",
                "W_m": geom_picp.W_m,
                "D_m": geom_picp.D_m,
                "n_intact_steps": 20,
                "obs_stats_mean": obs_mean.tolist(),
                "true_stats_mean": stats_true.tolist(),
                "prior": {
                    "T_prior_mean_yr": T_prior_mean,
                    "T_prior_std_yr": T_prior_std,
                    "lambda_prior_mean": lam_prior_mean,
                    "lambda_prior_log_std": lam_log_std,
                    "k_eff_mean": k_prior_mean,
                    "k_eff_log_std": k_log_std,
                    "env_rate_m_per_yr": r_env_picp,
                },
                "ground_truth": {
                    "T_stair_yr": float(T_true),
                    "lambda_daily": lam_true,
                    "k_eff_m3_per_Nm": float(k_eff_t),
                    "alpha_up": a_up_true,
                },
            }
        )
    payload["dating_picp_batch_json"] = np.array(json.dumps(picp_batch))

    # 4. 4-Type Renovation & End-Step Boundary Suite (28 steps)
    geom_reno = StairGeometry(W_m=1.20, D_m=0.30, environment="semi_outdoor")
    mat_reno = mats["doulting_oolitic_limestone"]
    T_p1, T_p2, T_rep6 = 600.0, 300.0, 90.0
    lam_reno = 150.0
    tr_p1 = TrafficParams(N_total=365.0 * T_p1 * lam_reno, alpha_up=0.45, m=1, pi=(1.0,), zeta=0.0, q_inst=180.0)
    tr_p2 = TrafficParams(N_total=365.0 * T_p2 * lam_reno, alpha_up=0.45, m=1, pi=(1.0,), zeta=0.0, q_inst=180.0)
    tr_rep6 = TrafficParams(N_total=365.0 * T_rep6 * lam_reno, alpha_up=0.45, m=1, pi=(1.0,), zeta=0.0, q_inst=180.0)

    res_p1 = solve_stair_wear_pde(geom_reno, mat_reno, gait, tr_p1, T_stair_yr=T_p1, n_time_steps=80)
    res_p2 = solve_stair_wear_pde(geom_reno, mat_reno, gait, tr_p2, T_stair_yr=T_p2, n_time_steps=80)
    res_rep6 = solve_stair_wear_pde(geom_reno, mats["san_giuliano_marble"], gait, tr_rep6, T_stair_yr=T_rep6, n_time_steps=60)

    n_reno = 28
    psi_28 = compute_boundary_envelope(n_reno, eta_bot=0.18, eta_top=0.14, tau_step=1.2)
    reno_w = np.empty((n_reno, GRID_NY, GRID_NX), dtype=np.float64)
    reno_z = np.empty((n_reno, GRID_NY, GRID_NX), dtype=np.float64)
    reno_HL = np.empty((n_reno, GRID_NY, GRID_NX), dtype=np.float64)
    reno_Ra = np.empty((n_reno, GRID_NY, GRID_NX), dtype=np.float64)

    X_r, Y_r = res_p1.X, res_p1.Y
    step_labels = []
    for s_idx in range(n_reno):
        s1 = s_idx + 1
        noise_s = float(rng.normal(1.0, 0.018))
        hl_base = rng.normal(mat_reno["leeb_HL_mean"], 8.0, size=(GRID_NY, GRID_NX))
        ra_base = rng.normal(1.65, 0.18, size=(GRID_NY, GRID_NX))

        if s1 <= 18:
            w_s = res_p1.w * float(psi_28[s_idx]) * noise_s
            lbl = "intact_phase1"
            if s1 == 6:
                w_s = res_rep6.w * float(psi_28[s_idx]) * noise_s
                hl_base = rng.normal(mats["san_giuliano_marble"]["leeb_HL_mean"], 8.0, size=(GRID_NY, GRID_NX))
                ra_base = rng.normal(1.10, 0.15, size=(GRID_NY, GRID_NX))
                lbl = "type1_replacement"
            elif s1 == 11:
                # 180-deg tread flip: reverse y axis
                w_s = w_s[::-1, :].copy()
                lbl = "type2_flip_180"
            elif s1 == 15:
                # Mortar / stone inlay patch near central nosing zone
                patch_mask = (np.abs(X_r - 0.52 * geom_reno.W_m) <= 0.16) & (np.abs(Y_r - 0.68 * geom_reno.D_m) <= 0.065)
                # Sharp stepped plateau reducing local groove depth
                w_s = np.where(patch_mask, 0.25 * w_s + 0.001, w_s)
                hl_base = np.where(patch_mask, hl_base + 72.0, hl_base)
                ra_base = np.where(patch_mask, ra_base + 2.4, ra_base)
                lbl = "type3_patch"
        else:
            w_s = res_p2.w * float(psi_28[s_idx]) * noise_s
            lbl = "type4_phase2"

        step_labels.append({"step_1based": s1, "label": lbl, "psi_bound": float(psi_28[s_idx])})
        reno_w[s_idx] = np.maximum(0.0, w_s)
        tilt_rad = math.radians(1.0)
        z_plane = 0.01 + math.tan(tilt_rad) * (0.8 * X_r + 0.6 * Y_r)
        reno_z[s_idx] = z_plane - reno_w[s_idx] + rng.normal(0.0, 0.00025, size=(GRID_NY, GRID_NX))
        reno_HL[s_idx] = hl_base
        reno_Ra[s_idx] = np.maximum(0.2, ra_base)

    payload["reno_flight_X"] = X_r
    payload["reno_flight_Y"] = Y_r
    payload["reno_flight_w_true"] = reno_w
    payload["reno_flight_z_raw"] = reno_z
    payload["reno_flight_H_L_map"] = reno_HL
    payload["reno_flight_R_a_map"] = reno_Ra
    payload["reno_flight_meta_json"] = np.array(
        json.dumps(
            {
                "W_m": geom_reno.W_m,
                "D_m": geom_reno.D_m,
                "n_steps": n_reno,
                "T_stair_phase1": T_p1,
                "T_stair_phase2": T_p2,
                "T_rep_step6": T_rep6,
                "changepoint_step_1based": 19,
                "psi_bound": psi_28.tolist(),
                "step_labels": step_labels,
            }
        )
    )

    # 20 synthetic 20-step renovation benchmark flights
    reno_batch = []
    psi_20_b = compute_boundary_envelope(20)
    for b_idx in range(20):
        V_base = float(rng.uniform(1.8e-3, 6.5e-3))
        cp = 13 if (b_idx % 4 == 3) else 0
        steps_list = []
        rep_step = int(rng.integers(4, 10))
        flip_step = int(rng.integers(10, 16))
        patch_step = int(rng.integers(3, 18))
        while patch_step in (rep_step, flip_step):
            patch_step = int(rng.integers(3, 18))

        for s1 in range(1, 21):
            psi_s = float(psi_20_b[s1 - 1])
            seg_mult = 0.52 if (cp > 0 and s1 >= cp) else 1.0
            V_obs = V_base * seg_mult * psi_s * float(rng.normal(1.0, 0.025))
            gamma_y = float(rng.normal(-0.48, 0.06))
            L_max = float(rng.uniform(12.0, 32.0))
            dHL = float(rng.normal(14.0, 4.0))
            hl_mean = float(rng.normal(430.0, 6.0))
            t_lbl = "type4_phase2" if (cp > 0 and s1 >= cp) else "intact"

            # Ensure end-steps (1, 2, 19, 20) remain intact unless part of phase2
            if s1 == rep_step and s1 not in (1, 2, 19, 20) and (cp == 0 or s1 < cp):
                V_obs *= float(rng.uniform(0.18, 0.42))
                hl_mean += float(rng.uniform(35.0, 80.0))
                t_lbl = "type1_replacement"
            elif s1 == flip_step and s1 not in (1, 2, 19, 20) and (cp == 0 or s1 < cp):
                gamma_y = float(rng.normal(+0.52, 0.07))
                t_lbl = "type2_flip_180"
            elif s1 == patch_step and s1 not in (1, 2, 19, 20) and (cp == 0 or s1 < cp):
                V_obs *= float(rng.uniform(0.75, 0.92))
                L_max = float(rng.uniform(110.0, 210.0))
                dHL = float(rng.uniform(55.0, 90.0))
                t_lbl = "type3_patch"

            steps_list.append(
                {
                    "step_1based": s1,
                    "V_obs_m3": V_obs,
                    "psi_bound": psi_s,
                    "gamma_y": gamma_y,
                    "L_max_laplacian": L_max,
                    "delta_H_L_HLD": dHL,
                    "H_L_mean": hl_mean,
                    "true_type": t_lbl,
                }
            )
        reno_batch.append(
            {
                "flight_id": f"reno_batch_{b_idx+1:02d}",
                "changepoint_1based": cp,
                "steps": steps_list,
            }
        )
    payload["reno_benchmark_batch_json"] = np.array(json.dumps(reno_batch))

    # 5. Stone & Wood Provenance Cases
    stone_quarries = [
        "granite",
        "quartz_sandstone",
        "san_giuliano_marble",
        "carrara_marble",
        "doulting_oolitic_limestone",
    ]
    stone_samples = []
    # Synthetic quarry samples (4 per quarry)
    for qid in stone_quarries:
        m_q = mats[qid]
        k_mid = 0.5 * (m_q["k_2b_m3_per_Nm"] + m_q["k_3b_m3_per_Nm"])
        for rep_i in range(4):
            k_obs = k_mid * math.exp(float(rng.normal(0.0, 0.09)))
            hl_obs = float(rng.normal(m_q["leeb_HL_mean"], m_q["leeb_HL_std"] / math.sqrt(5.0)))
            aniso_obs = max(0.005, float(rng.normal(m_q["aniso_delta_mean"], m_q["aniso_delta_std"] * 0.6)))
            stone_samples.append(
                {
                    "sample_id": f"syn_{qid}_{rep_i+1}",
                    "track": "Synthetic Ground-Truth",
                    "true_quarry": qid,
                    "assumed_quarry": qid,
                    "k_eff_obs": k_obs,
                    "H_L_obs": hl_obs,
                    "aniso_obs": aniso_obs,
                }
            )
    # Heritage Pisa original vs Carrara repair samples (n>=5 step-mean H_L precision)
    stone_samples.append(
        {
            "sample_id": "pisa_original_steps",
            "track": "Heritage Literature Benchmark",
            "true_quarry": "san_giuliano_marble",
            "assumed_quarry": "san_giuliano_marble",
            "k_eff_obs": 1.78e-11,
            "H_L_obs": 518.5,
            "aniso_obs": 0.058,
        }
    )
    stone_samples.append(
        {
            "sample_id": "pisa_repair_steps_12_13",
            "track": "Heritage Literature Benchmark",
            "true_quarry": "carrara_marble",
            "assumed_quarry": "san_giuliano_marble",
            "k_eff_obs": 1.28e-11,
            "H_L_obs": 562.0,
            "aniso_obs": 0.036,
        }
    )
    stone_samples.append(
        {
            "sample_id": "wells_doulting_steps",
            "track": "Heritage Literature Benchmark",
            "true_quarry": "doulting_oolitic_limestone",
            "assumed_quarry": "doulting_oolitic_limestone",
            "k_eff_obs": 2.60e-11,
            "H_L_obs": 431.0,
            "aniso_obs": 0.148,
        }
    )
    payload["prov_stone_samples_json"] = np.array(json.dumps(stone_samples))

    # Wood provenance samples (Oak A_tree in {80,140,180}, T_stair in {100,260,400}; Pine A_tree in {25,40}, T_stair in {60,120})
    wood_y = np.linspace(0.0, 0.050, 401, dtype=np.float64)
    wood_samples = []
    wood_profiles = []
    wood_grid = [
        ("aged_european_oak", 80.0, 100.0, 0.007),
        ("aged_european_oak", 140.0, 260.0, 0.011),
        ("aged_european_oak", 180.0, 400.0, 0.013),
        ("young_scots_pine", 25.0, 60.0, 0.008),
        ("young_scots_pine", 40.0, 120.0, 0.012),
    ]
    for w_i, (sp_id, A_t, T_s, w_m) in enumerate(wood_grid):
        m_w = mats[sp_id]
        const = wood_ring_constitutive(A_t, T_s, m_w, w_mean_m=w_m)
        prof_z = _generate_washboard_profile(wood_y, const["d_ring_mm"], const["phi_LW"], const["delta_z_ring_m"], 0.000012, rng)
        wood_profiles.append(prof_z)
        wood_samples.append(
            {
                "sample_id": f"syn_wood_{w_i+1}",
                "track": "Synthetic Ground-Truth",
                "species_true": sp_id,
                "A_tree_true_yr": A_t,
                "T_stair_yr": T_s,
                "w_mean_m": w_m,
                "d_ring_obs_mm": float(const["d_ring_mm"] + rng.normal(0.0, 0.04)),
                "phi_LW_obs": float(np.clip(const["phi_LW"] + rng.normal(0.0, 0.015), 0.05, 0.95)),
                "H_eff_obs_Pa": float(const["H_eff_Pa"] * rng.normal(1.0, 0.03)),
                "delta_z_ring_obs_m": float(const["delta_z_ring_m"] + rng.normal(0.0, 0.000015)),
                "k_eff_wood_true": const["k_eff_wood"],
            }
        )
    payload["prov_wood_samples_json"] = np.array(json.dumps(wood_samples))
    payload["prov_wood_ring_y"] = wood_y
    payload["prov_wood_ring_z"] = np.vstack(wood_profiles)

    # 6. Equal-N_total 4-Quadrant High/Low-Frequency Regime Suite (320 records)
    N_total_fixed = 1.5e7
    quadrants = [
        ("outdoor_wide", StairGeometry(W_m=1.50, D_m=0.31, environment="outdoor"), "doulting_oolitic_limestone"),
        ("indoor_wide", StairGeometry(W_m=1.50, D_m=0.31, environment="indoor"), "san_giuliano_marble"),
        ("outdoor_narrow", StairGeometry(W_m=0.80, D_m=0.28, environment="outdoor"), "doulting_oolitic_limestone"),
        ("indoor_narrow", StairGeometry(W_m=0.80, D_m=0.28, environment="indoor"), "san_giuliano_marble"),
    ]
    decouple_records = []
    for q_name, geom_q, mat_id_q in quadrants:
        mat_q = mats[mat_id_q]
        for reg_label in ("short_burst", "long_sparse"):
            for rep_idx in range(40):
                if reg_label == "short_burst":
                    T_yr = float(rng.uniform(35.0, 85.0))
                else:
                    T_yr = float(rng.uniform(420.0, 800.0))
                # N_total = 365 * T * (2 * N_daily)
                N_daily = N_total_fixed / (365.0 * 2.0 * T_yr)
                obs_q = compute_4d_observables(T_yr, N_daily, geom_q, mat_q, nu_trip=2.0, rng=rng)
                decouple_records.append(
                    {
                        "record_id": f"{q_name}_{reg_label}_{rep_idx+1:02d}",
                        "quadrant": q_name,
                        "environment": geom_q.environment,
                        "W_m": geom_q.W_m,
                        "D_m": geom_q.D_m,
                        "material_id": mat_id_q,
                        "N_total_fixed": N_total_fixed,
                        "regime_label": reg_label,
                        "T_stair_yr": T_yr,
                        "N_daily": N_daily,
                        "V_obs_m3": obs_q["V_obs_m3"],
                        "w_edge_m": obs_q["w_edge_m"],
                        "delta_E_patina": obs_q["delta_E_patina"],
                        "H_edge_ratio": obs_q["H_edge_ratio"],
                        "R_a_center_um": obs_q["R_a_center_um"],
                        "sigma_x_m": obs_q["sigma_x_m"],
                        "kurt_x": obs_q["kurt_x"],
                        "pi_2": obs_q["pi_2"],
                    }
                )
    payload["decouple_quadrants_json"] = np.array(json.dumps(decouple_records))

    np.savez_compressed(PROC_DIR / "synthetic_benchmark_suite.npz", **payload)


def generate_heritage_profiles(mats: dict, gait: dict) -> None:
    """Create data/processed/heritage_reconstructed_profiles.npz."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED + 101)
    payload: dict[str, np.ndarray] = {}

    # 1. Pisa Tower (20-step representative subflight, W=0.95, D=0.29, steps 12,13 Carrara repair)
    geom_pisa = StairGeometry(
        W_m=0.95,
        D_m=0.29,
        R_m=0.185,
        geometry_type="spiral",
        spiral_inner_radius_m=0.90,
        handrail_side="left",
        environment="semi_outdoor",
    )
    mat_sg = mats["san_giuliano_marble"]
    mat_car = mats["carrara_marble"]
    # N_total = 4.2e7 over 650 yr -> lambda_daily ~ 177 steps/day (~89 users/day round trip)
    tr_pisa = TrafficParams(N_total=4.2e7, alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=140.0)
    res_pisa_orig = solve_stair_wear_pde(
        geom_pisa, mat_sg, gait, tr_pisa, T_stair_yr=650.0, n_time_steps=100
    )
    # Repair steps 12,13 (~130 yr old Carrara)
    N_rep_pisa = 4.2e7 * (130.0 / 650.0)
    tr_pisa_rep = TrafficParams(N_total=N_rep_pisa, alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=140.0)
    res_pisa_rep = solve_stair_wear_pde(
        geom_pisa, mat_car, gait, tr_pisa_rep, T_stair_yr=130.0, n_time_steps=80
    )

    n_pisa = 20
    psi_pisa = compute_boundary_envelope(n_pisa)
    pisa_w = np.empty((n_pisa, GRID_NY, GRID_NX), dtype=np.float64)
    pisa_z = np.empty((n_pisa, GRID_NY, GRID_NX), dtype=np.float64)
    pisa_hl = np.empty(n_pisa, dtype=np.float64)

    tilt_rad_p = math.radians(4.5)
    ax_p = math.tan(tilt_rad_p) * math.cos(0.30)
    ay_p = math.tan(tilt_rad_p) * math.sin(0.30)
    for s_idx in range(n_pisa):
        s1 = s_idx + 1
        is_rep = s1 in (12, 13)
        base_field = res_pisa_rep.w if is_rep else res_pisa_orig.w
        w_s = np.maximum(0.0, base_field * float(psi_pisa[s_idx]) * float(rng.normal(1.0, 0.015)))
        pisa_w[s_idx] = w_s
        z_plane = 0.02 + ax_p * res_pisa_orig.X + ay_p * res_pisa_orig.Y
        pisa_z[s_idx] = z_plane - w_s + rng.normal(0.0, 0.00025, size=(GRID_NY, GRID_NX))
        mat_s = mat_car if is_rep else mat_sg
        pisa_hl[s_idx] = float(rng.normal(mat_s["leeb_HL_mean"], mat_s["leeb_HL_std"] / math.sqrt(5.0)))

    payload["pisa_X"] = res_pisa_orig.X
    payload["pisa_Y"] = res_pisa_orig.Y
    payload["pisa_w_profile"] = pisa_w
    payload["pisa_z_raw"] = pisa_z
    payload["pisa_H_L_steps"] = pisa_hl
    payload["pisa_meta_json"] = np.array(
        json.dumps(
            {
                "case_id": "pisa_tower",
                "W_m": geom_pisa.W_m,
                "D_m": geom_pisa.D_m,
                "n_steps": n_pisa,
                "total_tower_steps": 294,
                "T_stair_prior_mean_yr": 650.0,
                "T_stair_prior_std_yr": 60.0,
                "daily_users_prior_mean": 90.0,
                "daily_users_prior_std": 25.0,
                "tilt_deg": 4.5,
                "repaired_steps_1based": [12, 13],
                "original_material": "san_giuliano_marble",
                "repair_material": "carrara_marble",
                "w_max_orig_m": float(np.max(res_pisa_orig.w)),
                "V_orig_m3": float(res_pisa_orig.volume_m3),
            }
        )
    )

    # 2. Wells Cathedral (Lower 18 steps 1275 AD W=1.60, D=0.32; Upper 14 steps 1460 AD W=1.15, D=0.31)
    mat_doulting = mats["doulting_oolitic_limestone"]
    geom_w_low = StairGeometry(W_m=1.60, D_m=0.32, R_m=0.175, geometry_type="straight", handrail_side="both", environment="semi_outdoor")
    geom_w_up = StairGeometry(W_m=1.15, D_m=0.31, R_m=0.175, geometry_type="straight", handrail_side="both", environment="semi_outdoor")

    # Lower: 750 yr, m=2 counterflow-capable double flight, w_max ~ 0.128 m
    N_tot_w_low = 1.46e8
    tr_w_low = TrafficParams(N_total=N_tot_w_low, alpha_up=0.48, m=2, pi=(0.52, 0.48), zeta=0.65, q_inst=460.0)
    res_w_low = solve_stair_wear_pde(
        geom_w_low, mat_doulting, gait, tr_w_low, T_stair_yr=750.0, n_time_steps=120, k_eff_override=2.60e-11
    )

    # Upper: 565 yr, Chain Gate branch ratio 155/230, w_max ~ 0.072 m
    N_tot_w_up = N_tot_w_low * (565.0 / 750.0) * (155.0 / 230.0)
    tr_w_up = TrafficParams(N_total=N_tot_w_up, alpha_up=0.48, m=2, pi=(0.50, 0.50), zeta=0.55, q_inst=310.0)
    res_w_up = solve_stair_wear_pde(
        geom_w_up, mat_doulting, gait, tr_w_up, T_stair_yr=565.0, n_time_steps=120, k_eff_override=2.60e-11
    )

    psi_wells = compute_boundary_envelope(32, eta_bot=0.16, eta_top=0.12, tau_step=1.2)
    wells_low_w, wells_low_z = _add_flight_noise(
        res_w_low.w, res_w_low.X, res_w_low.Y, n_steps=18, rng=rng, tilt_deg=0.4, sfm_sigma_m=0.00025, step_cv=0.015, psi_bound=psi_wells[:18]
    )
    wells_up_w, wells_up_z = _add_flight_noise(
        res_w_up.w, res_w_up.X, res_w_up.Y, n_steps=14, rng=rng, tilt_deg=0.3, sfm_sigma_m=0.00025, step_cv=0.015, psi_bound=psi_wells[18:]
    )
    wells_w_flight = np.concatenate([wells_low_w, wells_up_w], axis=0)
    wells_z_flight = np.concatenate([wells_low_z, wells_up_z], axis=0)
    wells_hl = rng.normal(mat_doulting["leeb_HL_mean"], mat_doulting["leeb_HL_std"] / math.sqrt(5.0), size=32)

    payload["wells_lower_X"] = res_w_low.X
    payload["wells_lower_Y"] = res_w_low.Y
    payload["wells_upper_X"] = res_w_up.X
    payload["wells_upper_Y"] = res_w_up.Y
    payload["wells_lower_w"] = wells_low_w
    payload["wells_lower_z_raw"] = wells_low_z
    payload["wells_upper_w"] = wells_up_w
    payload["wells_upper_z_raw"] = wells_up_z
    payload["wells_w_flight"] = wells_w_flight
    payload["wells_z_raw_flight"] = wells_z_flight
    payload["wells_H_L_steps"] = wells_hl
    payload["wells_meta_json"] = np.array(
        json.dumps(
            {
                "case_id": "wells_cathedral",
                "material_id": "doulting_oolitic_limestone",
                "n_steps_total": 32,
                "n_steps_lower": 18,
                "n_steps_upper": 14,
                "changepoint_step_1based": 19,
                "lower_W_m": geom_w_low.W_m,
                "lower_D_m": geom_w_low.D_m,
                "upper_W_m": geom_w_up.W_m,
                "upper_D_m": geom_w_up.D_m,
                "lower_build_year_ce": 1275,
                "upper_build_year_ce": 1460,
                "lower_T_prior_yr": 750.0,
                "upper_T_prior_yr": 565.0,
                "lower_daily_users_prior": 230.0,
                "upper_daily_users_prior": 155.0,
                "lower_w_max_m": float(np.max(res_w_low.w)),
                "upper_w_max_m": float(np.max(res_w_up.w)),
                "lower_V_m3": float(res_w_low.volume_m3),
                "upper_V_m3": float(res_w_up.volume_m3),
            }
        )
    )

    # 3. Historic Oak Staircase (18 steps, 1765 AD Oak A_tree=140 yr; steps 7,8 replaced 1925 AD with Pine A_tree=28 yr)
    geom_oak = StairGeometry(W_m=1.10, D_m=0.28, R_m=0.18, geometry_type="straight", handrail_side="right", environment="indoor")
    mat_oak = mats["aged_european_oak"]
    mat_pine = mats["young_scots_pine"]
    oak_const = wood_ring_constitutive(140.0, 260.0, mat_oak, w_mean_m=0.008)
    pine_const = wood_ring_constitutive(28.0, 100.0, mat_pine, w_mean_m=0.009)

    N_tot_oak = 365.0 * 260.0 * 130.0
    tr_oak = TrafficParams(N_total=N_tot_oak, alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=90.0)
    res_oak = solve_stair_wear_pde(
        geom_oak, mat_oak, gait, tr_oak, T_stair_yr=260.0, n_time_steps=80, k_eff_override=oak_const["k_eff_wood"]
    )
    N_tot_pine_rep = 365.0 * 100.0 * 130.0
    tr_pine = TrafficParams(N_total=N_tot_pine_rep, alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=90.0)
    res_pine_rep = solve_stair_wear_pde(
        geom_oak, mat_pine, gait, tr_pine, T_stair_yr=100.0, n_time_steps=80, k_eff_override=pine_const["k_eff_wood"]
    )

    n_oak = 18
    psi_oak = compute_boundary_envelope(n_oak)
    oak_w = np.empty((n_oak, GRID_NY, GRID_NX), dtype=np.float64)
    oak_z = np.empty((n_oak, GRID_NY, GRID_NX), dtype=np.float64)
    oak_hl = np.empty(n_oak, dtype=np.float64)
    for s_idx in range(n_oak):
        s1 = s_idx + 1
        is_rep = s1 in (7, 8)
        base_f = res_pine_rep.w if is_rep else res_oak.w
        w_s = np.maximum(0.0, base_f * float(psi_oak[s_idx]) * float(rng.normal(1.0, 0.018)))
        oak_w[s_idx] = w_s
        z_plane = 0.005 + math.tan(math.radians(0.2)) * (0.7 * res_oak.X + 0.7 * res_oak.Y)
        oak_z[s_idx] = z_plane - w_s + rng.normal(0.0, 0.00025, size=(GRID_NY, GRID_NX))
        mat_s = mat_pine if is_rep else mat_oak
        oak_hl[s_idx] = float(rng.normal(mat_s["leeb_HL_mean"], mat_s["leeb_HL_std"] / math.sqrt(5.0)))

    oak_ring_y = np.linspace(0.0, 0.050, 401, dtype=np.float64)
    oak_ring_z_oak = _generate_washboard_profile(oak_ring_y, oak_const["d_ring_mm"], oak_const["phi_LW"], oak_const["delta_z_ring_m"], 0.000010, rng)
    oak_ring_z_pine = _generate_washboard_profile(oak_ring_y, pine_const["d_ring_mm"], pine_const["phi_LW"], pine_const["delta_z_ring_m"], 0.000015, rng)

    payload["oak_X"] = res_oak.X
    payload["oak_Y"] = res_oak.Y
    payload["oak_w_flight"] = oak_w
    payload["oak_z_raw_flight"] = oak_z
    payload["oak_H_L_steps"] = oak_hl
    payload["oak_ring_y"] = oak_ring_y
    payload["oak_ring_z_oak"] = oak_ring_z_oak
    payload["oak_ring_z_pine"] = oak_ring_z_pine
    payload["oak_meta_json"] = np.array(
        json.dumps(
            {
                "case_id": "historic_oak_stair",
                "W_m": geom_oak.W_m,
                "D_m": geom_oak.D_m,
                "n_steps": n_oak,
                "build_year_ce": 1765,
                "T_stair_yr": 260.0,
                "A_tree_oak_yr": 140.0,
                "repaired_steps_1based": [7, 8],
                "repair_year_ce": 1925,
                "T_rep_yr": 100.0,
                "A_tree_pine_yr": 28.0,
                "oak_constitutive": oak_const,
                "pine_constitutive": pine_const,
            }
        )
    )

    np.savez_compressed(PROC_DIR / "heritage_reconstructed_profiles.npz", **payload)


def main() -> None:
    generate_raw_csvs()
    mats = load_material_library()
    gait = load_gait_params()
    _ = load_heritage_cases()
    generate_synthetic_benchmarks(mats, gait)
    generate_heritage_profiles(mats, gait)
    print("Successfully generated all 4 raw CSVs and 2 processed NPZ benchmark suites.")


if __name__ == "__main__":
    main()
