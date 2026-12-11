"""Subproblem 3: Material Provenance (Stone Quarry & Wood Ring/Tree Age),
Full-Scenario 4D Symmetry-Breaking Decoupling, and Archaeologist Playbook.

Exposes clean importable solver functions for Wave 2 sensitivity/ablation:
- classify_stone_quarry
- invert_wood_tree_age
- evaluate_4d_decoupling
- build_archaeologist_playbook
- run_p3_pipeline
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

from common_physics import (
    SEED,
    StairGeometry,
    compute_4d_observables,
    load_field_kit_sop,
    load_heritage_cases,
    load_material_library,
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

STONE_QUARRIES: tuple[str, ...] = (
    "granite",
    "quartz_sandstone",
    "san_giuliano_marble",
    "carrara_marble",
    "doulting_oolitic_limestone",
)

WOOD_SPECIES: tuple[str, ...] = (
    "aged_european_oak",
    "young_scots_pine",
)

QUARRY_LABELS: dict[str, str] = {
    "granite": "Granite",
    "quartz_sandstone": "Quartz Sandstone",
    "san_giuliano_marble": "San Giuliano Marble",
    "carrara_marble": "Carrara Marble",
    "doulting_oolitic_limestone": "Doulting Limestone",
}

SPECIES_LABELS: dict[str, str] = {
    "aged_european_oak": "Aged European Oak",
    "young_scots_pine": "Young Scots Pine",
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _roc_curve_auc(y_true: np.ndarray, y_score: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute exact ROC curve (FPR, TPR) and trapezoidal AUC without external dependencies."""
    y_t = np.asarray(y_true, dtype=np.int64)
    y_s = np.asarray(y_score, dtype=np.float64)
    n_pos = int(np.sum(y_t == 1))
    n_neg = int(np.sum(y_t == 0))
    if n_pos == 0 or n_neg == 0:
        return np.array([0.0, 1.0]), np.array([0.0, 1.0]), 0.5

    order = np.argsort(-y_s, kind="mergesort")
    y_sorted = y_t[order]
    s_sorted = y_s[order]

    distinct = np.r_[np.where(np.diff(s_sorted) != 0)[0], y_sorted.size - 1]
    tps = np.cumsum(y_sorted)[distinct]
    fps = (distinct + 1) - tps

    tpr = np.r_[0.0, tps / float(n_pos)]
    fpr = np.r_[0.0, fps / float(n_neg)]
    auc = float(np.trapezoid(tpr, fpr)) if hasattr(np, "trapezoid") else float(np.trapz(tpr, fpr))
    return fpr, tpr, auc


def _washboard_wave(
    y_m: np.ndarray,
    d_ring_mm: float,
    phi_LW: float,
    delta_z_ring_m: float,
    phase_shift: float = 0.0,
) -> np.ndarray:
    """Analytical orthotropic earlywood/latewood washboard micro-relief profile."""
    period_m = max(float(d_ring_mm), 0.1) * 1e-3
    phase = np.mod(y_m + phase_shift * period_m, period_m) / period_m
    edge = 0.08
    lw_mask = 0.5 * (1.0 + np.tanh((phase - (1.0 - phi_LW)) / edge)) * 0.5 * (
        1.0 + np.tanh((1.0 - phase) / edge)
    )
    lw_min, lw_max = float(lw_mask.min()), float(lw_mask.max())
    wave = (lw_mask - 0.5 * (lw_min + lw_max)) / max(lw_max - lw_min, 1e-6)
    return float(delta_z_ring_m) * wave


# ---------------------------------------------------------------------------
# Module 5.1 (a): Stone Quarry Multivariate Gaussian Bayes Factor Attribution
# ---------------------------------------------------------------------------

def _build_quarry_model(mat: dict, rho_archard: float = -0.25) -> tuple[np.ndarray, np.ndarray]:
    """Build quarry multivariate Gaussian prior+measurement model over (ln k_eff, H_L, Delta_aniso)."""
    k_mid = 0.5 * (float(mat["k_2b_m3_per_Nm"]) + float(mat["k_3b_m3_per_Nm"]))
    mu = np.array(
        [
            math.log(k_mid),
            float(mat["leeb_HL_mean"]),
            float(mat["aniso_delta_mean"]),
        ],
        dtype=np.float64,
    )
    k_std_mid = 0.5 * (float(mat["k_2b_std_m3_per_Nm"]) + float(mat["k_3b_std_m3_per_Nm"]))
    sig_lnk = math.hypot(k_std_mid / k_mid, 0.09)
    # n >= 5 multi-rebound step-mean Leeb precision (Aoki & Matsukura 2007)
    sig_hl = float(mat["leeb_HL_std"]) / math.sqrt(5.0)
    sig_an = float(mat["aniso_delta_std"]) * 0.65

    cov = np.diag([sig_lnk ** 2, sig_hl ** 2, sig_an ** 2])
    cov[0, 1] = cov[1, 0] = rho_archard * sig_lnk * sig_hl
    return mu, cov


def classify_stone_quarry(
    stone_samples: list[dict],
    mats: dict[str, dict],
    quarries: tuple[str, ...] = STONE_QUARRIES,
    k_eff_scale: float = 1.0,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Evaluate multivariate Gaussian marginal likelihoods and Bayes factors across quarries."""
    quarry_params = {q: _build_quarry_model(mats[q]) for q in quarries}
    quarry_invcov = {}
    quarry_logdet = {}
    for q, (_, cov) in quarry_params.items():
        quarry_invcov[q] = np.linalg.inv(cov)
        sign, logdet = np.linalg.slogdet(cov)
        if sign <= 0:
            raise ValueError(f"Non-PD covariance for quarry {q}")
        quarry_logdet[q] = float(logdet)

    rows = []
    details = []
    d_dim = 3.0
    const_term = d_dim * math.log(2.0 * math.pi)

    for s in stone_samples:
        x_obs = np.array(
            [
                math.log(max(float(s["k_eff_obs"]) * k_eff_scale, 1e-18)),
                float(s["H_L_obs"]),
                float(s["aniso_obs"]),
            ],
            dtype=np.float64,
        )
        log_liks: dict[str, float] = {}
        mahal_d2: dict[str, float] = {}
        for q in quarries:
            mu_q, _ = quarry_params[q]
            diff = x_obs - mu_q
            d2 = float(diff @ quarry_invcov[q] @ diff)
            mahal_d2[q] = d2
            log_liks[q] = -0.5 * (d2 + quarry_logdet[q] + const_term)

        best_q = max(quarries, key=lambda q: log_liks[q])
        assumed_q = str(s["assumed_quarry"])
        true_q = str(s["true_quarry"])

        sorted_q = sorted(quarries, key=lambda q: -log_liks[q])
        runner_up = sorted_q[1] if sorted_q[0] == true_q else sorted_q[0]

        ln_bf_best_vs_assumed = float(log_liks[best_q] - log_liks[assumed_q])
        ln_bf_true_vs_runnerup = float(log_liks[true_q] - log_liks[runner_up])
        p_mahal_assumed = float(1.0 - chi2.cdf(mahal_d2[assumed_q], df=3))

        if best_q == assumed_q and p_mahal_assumed >= 0.05 and ln_bf_true_vs_runnerup > 2.3:
            verdict = "Consistent (Strong Provenance Match)"
        elif best_q != assumed_q and ln_bf_best_vs_assumed > 2.3:
            verdict = f"Mismatch -> Foreign Repair ({QUARRY_LABELS.get(best_q, best_q)})"
        elif best_q == true_q:
            verdict = "Matched (Moderate Evidence)"
        else:
            verdict = "Inconclusive / Misclassified"

        rows.append(
            {
                "track": str(s["track"]),
                "sample_id": str(s["sample_id"]),
                "true_quarry": true_q,
                "assumed_quarry": assumed_q,
                "best_match_quarry": best_q,
                "ln_BF_best_vs_assumed": round(ln_bf_best_vs_assumed, 4),
                "ln_BF_true_vs_runnerup": round(ln_bf_true_vs_runnerup, 4),
                "p_mahalanobis_assumed": round(p_mahal_assumed, 6),
                "verdict": verdict,
            }
        )
        details.append(
            {
                "sample_id": str(s["sample_id"]),
                "track": str(s["track"]),
                "true_quarry": true_q,
                "assumed_quarry": assumed_q,
                "best_match_quarry": best_q,
                "k_eff_obs": float(s["k_eff_obs"]) * k_eff_scale,
                "H_L_obs": float(s["H_L_obs"]),
                "aniso_obs": float(s["aniso_obs"]),
                "log_liks": log_liks,
                "ln_BF_best_vs_assumed": ln_bf_best_vs_assumed,
                "ln_BF_true_vs_runnerup": ln_bf_true_vs_runnerup,
            }
        )

    df = pd.DataFrame(rows)
    pisa_rep = df[df["sample_id"] == "pisa_repair_steps_12_13"]
    pisa_rep_bf = float(pisa_rep["ln_BF_best_vs_assumed"].iloc[0]) if not pisa_rep.empty else 0.0
    summary = {
        "n_samples": len(df),
        "accuracy_pct": float(100.0 * np.mean(df["best_match_quarry"] == df["true_quarry"])),
        "min_ln_bf_true_vs_runnerup": float(df["ln_BF_true_vs_runnerup"].min()),
        "pisa_carrara_repair_ln_bf": pisa_rep_bf,
        "quarry_params": quarry_params,
        "details": details,
    }
    return df, summary


# ---------------------------------------------------------------------------
# Module 5.1 (b): Orthotropic Wood Ring Washboard & Tree-Age A_tree Inversion
# ---------------------------------------------------------------------------

def invert_wood_tree_age(
    wood_samples: list[dict],
    ring_y: np.ndarray,
    ring_z: np.ndarray,
    mats: dict[str, dict],
    heritage_npz: dict | None = None,
    gamma_age_scale: float = 1.0,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Joint Bayesian inversion of wood species, felled-tree biological age A_tree,
    and washboard micro-relief amplitude delta_z_ring, strictly decoupled from T_stair.
    """
    A_grid = np.linspace(5.0, 220.0, 431, dtype=np.float64)
    rows = []
    profile_fits: list[dict[str, Any]] = []

    def _solve_single(
        track: str,
        sample_id: str,
        species_true: str,
        A_true: float,
        T_stair_yr: float,
        w_mean_m: float,
        y_prof: np.ndarray,
        z_prof: np.ndarray,
        d_ring_obs_mm: float | None = None,
        phi_LW_obs: float | None = None,
        H_eff_obs_Pa: float | None = None,
        H_L_obs: float | None = None,
        delta_z_obs_m: float | None = None,
    ) -> None:
        sp_results: dict[str, dict[str, Any]] = {}
        for sp in WOOD_SPECIES:
            mat_sp = dict(mats[sp])
            mat_sp["aging_decay_gamma_per_yr"] = float(mat_sp["aging_decay_gamma_per_yr"]) * gamma_age_scale
            c_ref = wood_ring_constitutive(float(mat_sp["typical_A_tree_yr"]), 0.0, mat_sp, w_mean_m=w_mean_m)
            H_ref_Pa = float(c_ref["H_eff_Pa"])

            def _neg_logpost(A_t: float) -> float:
                c = wood_ring_constitutive(A_t, T_stair_yr, mat_sp, w_mean_m=w_mean_m)
                z_pred = _washboard_wave(y_prof, c["d_ring_mm"], c["phi_LW"], c["delta_z_ring_m"])
                # Effective profile likelihood across ~25 independent ring cycles
                ll = -0.5 * float(np.sum(((z_prof - z_pred) / 1.4e-5) ** 2)) / 25.0
                if d_ring_obs_mm is not None:
                    ll += -0.5 * ((d_ring_obs_mm - c["d_ring_mm"]) / 0.05) ** 2
                if phi_LW_obs is not None:
                    ll += -0.5 * ((phi_LW_obs - c["phi_LW"]) / 0.02) ** 2
                if H_eff_obs_Pa is not None:
                    ll += -0.5 * ((H_eff_obs_Pa - c["H_eff_Pa"]) / (0.04 * c["H_eff_Pa"])) ** 2
                if H_L_obs is not None:
                    hl_pred = float(mat_sp["leeb_HL_mean"]) * (c["H_eff_Pa"] / max(H_ref_Pa, 1e3))
                    ll += -0.5 * ((H_L_obs - hl_pred) / 12.0) ** 2
                if delta_z_obs_m is not None:
                    ll += -0.5 * ((delta_z_obs_m - c["delta_z_ring_m"]) / 2.0e-5) ** 2
                return -ll

            vals = np.array([_neg_logpost(float(a)) for a in A_grid], dtype=np.float64)
            idx_min = int(np.argmin(vals))
            a0 = float(A_grid[idx_min])
            opt = minimize_scalar(
                _neg_logpost,
                bounds=(max(5.0, a0 - 3.0), min(240.0, a0 + 3.0)),
                method="bounded",
            )
            A_hat = float(opt.x)
            log_marg = float(np.logaddexp.reduce(-vals) - math.log(A_grid.size))

            c_hat = wood_ring_constitutive(A_hat, T_stair_yr, mat_sp, w_mean_m=w_mean_m)
            z_pred = _washboard_wave(y_prof, c_hat["d_ring_mm"], c_hat["phi_LW"], c_hat["delta_z_ring_m"])
            ss_res = float(np.sum((z_prof - z_pred) ** 2))
            ss_tot = float(np.sum((z_prof - np.mean(z_prof)) ** 2))
            r2 = 1.0 - ss_res / max(ss_tot, 1e-18)

            sp_results[sp] = {
                "log_marg": log_marg,
                "A_hat": A_hat,
                "const": c_hat,
                "z_pred": z_pred,
                "R2": r2,
            }

        sp_pred = max(WOOD_SPECIES, key=lambda sp: sp_results[sp]["log_marg"])
        sp_other = [sp for sp in WOOD_SPECIES if sp != sp_pred][0]
        ln_bf = float(sp_results[sp_pred]["log_marg"] - sp_results[sp_other]["log_marg"])

        best = sp_results[sp_pred]
        c_best = best["const"]
        A_est = float(best["A_hat"])
        dz_obs_mm = (
            float(delta_z_obs_m) * 1e3
            if delta_z_obs_m is not None
            else float(np.percentile(z_prof, 96) - np.percentile(z_prof, 4))
        )
        dz_pred_mm = float(c_best["delta_z_ring_m"]) * 1e3

        rows.append(
            {
                "track": track,
                "sample_id": sample_id,
                "species_true": species_true,
                "species_pred": sp_pred,
                "ln_BF_species": round(ln_bf, 4),
                "A_tree_true_yr": round(A_true, 2),
                "A_tree_est_yr": round(A_est, 2),
                "A_tree_abs_err_yr": round(abs(A_est - A_true), 2),
                "T_stair_yr": round(T_stair_yr, 2),
                "d_ring_mm": round(float(c_best["d_ring_mm"]), 4),
                "phi_LW": round(float(c_best["phi_LW"]), 4),
                "delta_z_ring_mm": round(dz_obs_mm, 4),
                "delta_z_ring_pred_mm": round(dz_pred_mm, 4),
                "washboard_R2": round(float(best["R2"]), 4),
            }
        )
        profile_fits.append(
            {
                "track": track,
                "sample_id": sample_id,
                "species_true": species_true,
                "species_pred": sp_pred,
                "A_tree_true_yr": A_true,
                "A_tree_est_yr": A_est,
                "T_stair_yr": T_stair_yr,
                "y_mm": y_prof * 1e3,
                "z_obs_mm": z_prof * 1e3,
                "z_pred_mm": best["z_pred"] * 1e3,
                "R2": float(best["R2"]),
                "d_ring_mm": float(c_best["d_ring_mm"]),
                "delta_z_pred_mm": dz_pred_mm,
            }
        )

    # 1. Synthetic Ground-Truth wood samples
    for i, ws in enumerate(wood_samples):
        _solve_single(
            track=str(ws["track"]),
            sample_id=str(ws["sample_id"]),
            species_true=str(ws["species_true"]),
            A_true=float(ws["A_tree_true_yr"]),
            T_stair_yr=float(ws["T_stair_yr"]),
            w_mean_m=float(ws["w_mean_m"]),
            y_prof=ring_y,
            z_prof=ring_z[i],
            d_ring_obs_mm=float(ws["d_ring_obs_mm"]),
            phi_LW_obs=float(ws["phi_LW_obs"]),
            H_eff_obs_Pa=float(ws["H_eff_obs_Pa"]),
            delta_z_obs_m=float(ws["delta_z_ring_obs_m"]),
        )

    # 2. Heritage Literature Benchmark: Historic Oak Staircase (original oak + repaired pine steps 7,8)
    if heritage_npz is not None:
        oak_meta = json.loads(str(heritage_npz["oak_meta_json"]))
        oak_y = np.asarray(heritage_npz["oak_ring_y"], dtype=np.float64)
        oak_z_oak = np.asarray(heritage_npz["oak_ring_z_oak"], dtype=np.float64)
        oak_z_pine = np.asarray(heritage_npz["oak_ring_z_pine"], dtype=np.float64)
        oak_w = np.asarray(heritage_npz["oak_w_flight"], dtype=np.float64)
        oak_hl = np.asarray(heritage_npz["oak_H_L_steps"], dtype=np.float64)

        rep_steps = set(int(s) for s in oak_meta["repaired_steps_1based"])
        orig_idx = [idx for idx in range(oak_w.shape[0]) if (idx + 1) not in rep_steps]
        rep_idx = [idx for idx in range(oak_w.shape[0]) if (idx + 1) in rep_steps]

        # Active central groove depth (where washboard macro profile is sampled)
        w_orig_field = np.mean(oak_w[orig_idx], axis=0)
        w_orig_central = float(np.mean(w_orig_field[w_orig_field >= 0.45 * np.max(w_orig_field)]))
        w_rep_field = np.mean(oak_w[rep_idx], axis=0)
        w_rep_central = float(np.mean(w_rep_field[w_rep_field >= 0.45 * np.max(w_rep_field)]))

        _solve_single(
            track="Heritage Literature Benchmark",
            sample_id="historic_oak_original_steps",
            species_true="aged_european_oak",
            A_true=float(oak_meta["A_tree_oak_yr"]),
            T_stair_yr=float(oak_meta["T_stair_yr"]),
            w_mean_m=w_orig_central,
            y_prof=oak_y,
            z_prof=oak_z_oak,
            H_L_obs=float(np.mean(oak_hl[orig_idx])),
            delta_z_obs_m=float(oak_meta["oak_constitutive"]["delta_z_ring_m"]),
        )
        _solve_single(
            track="Heritage Literature Benchmark",
            sample_id="historic_oak_repair_steps_7_8_pine",
            species_true="young_scots_pine",
            A_true=float(oak_meta["A_tree_pine_yr"]),
            T_stair_yr=float(oak_meta["T_rep_yr"]),
            w_mean_m=w_rep_central,
            y_prof=oak_y,
            z_prof=oak_z_pine,
            H_L_obs=float(np.mean(oak_hl[rep_idx])),
            delta_z_obs_m=float(oak_meta["pine_constitutive"]["delta_z_ring_m"]),
        )

    df = pd.DataFrame(rows)
    oak_her = df[df["sample_id"] == "historic_oak_original_steps"]
    pine_her = df[df["sample_id"] == "historic_oak_repair_steps_7_8_pine"]
    summary = {
        "n_samples": len(df),
        "species_accuracy_pct": float(100.0 * np.mean(df["species_pred"] == df["species_true"])),
        "min_ln_bf_species": float(df["ln_BF_species"].min()),
        "mean_washboard_R2": float(df["washboard_R2"].mean()),
        "max_A_tree_abs_err_yr": float(df["A_tree_abs_err_yr"].max()),
        "wood_oak_A_tree_est_yr": float(oak_her["A_tree_est_yr"].iloc[0]) if not oak_her.empty else float(df[df["species_true"] == "aged_european_oak"]["A_tree_est_yr"].mean()),
        "wood_pine_A_tree_est_yr": float(pine_her["A_tree_est_yr"].iloc[0]) if not pine_her.empty else float(df[df["species_true"] == "young_scots_pine"]["A_tree_est_yr"].mean()),
        "profile_fits": profile_fits,
    }
    return df, summary


# ---------------------------------------------------------------------------
# Module 5.2: Full-Scenario 4D Symmetry-Breaking Decoupling (320 Records)
# ---------------------------------------------------------------------------

def evaluate_4d_decoupling(
    records: list[dict],
    mats: dict[str, dict],
    use_volume: bool = True,
    use_edge: bool = True,
    use_roughness: bool = True,
    use_lateral: bool = True,
    k_eff_rel_uncert: float = 0.12,
    ra_noise_sigma_um: float = 0.22,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Evaluate Bayesian 4D symmetry-breaking decoupling across all 4 architectural quadrants
    at equal N_total = 1.5e7 using full 2D Bayesian integration over (T_stair, N_daily).
    """
    T_grid = np.linspace(20.0, 900.0, 89, dtype=np.float64)
    Nd_grid = np.geomspace(10.0, 1500.0, 70, dtype=np.float64)
    TT, NN = np.meshgrid(T_grid, Nd_grid, indexing="ij")
    burst_mask = TT <= 180.0
    sparse_mask = TT >= 220.0
    log_prior_2d = -np.log(TT)

    # Also build equal-N_total manifold grid for single-channel Edge-only / Roughness-only baselines
    T_man = np.linspace(20.0, 900.0, 177, dtype=np.float64)
    burst_man = T_man <= 180.0
    sparse_man = T_man >= 220.0
    log_prior_man = -np.log(T_man)

    cache_2d: dict[tuple, dict[str, np.ndarray]] = {}
    cache_man: dict[tuple, dict[str, np.ndarray]] = {}

    obs_keys = (
        "V_obs_m3",
        "w_edge_m",
        "delta_E_patina",
        "H_edge_ratio",
        "R_a_center_um",
        "sigma_x_m",
        "kurt_x",
        "pi_2",
    )

    for rec in records:
        key = (rec["quadrant"], float(rec["W_m"]), float(rec["D_m"]), str(rec["material_id"]))
        if key not in cache_2d:
            geom = StairGeometry(W_m=float(rec["W_m"]), D_m=float(rec["D_m"]), environment=str(rec["environment"]))
            mat = mats[str(rec["material_id"])]
            fields = {k: np.empty_like(TT) for k in obs_keys}
            for i in range(TT.shape[0]):
                for j in range(TT.shape[1]):
                    o = compute_4d_observables(float(TT[i, j]), float(NN[i, j]), geom, mat, nu_trip=2.0, rng=None)
                    for k in obs_keys:
                        fields[k][i, j] = float(o[k])
            cache_2d[key] = fields

            N_tot_ref = float(rec["N_total_fixed"])
            m_fields = {k: np.empty_like(T_man) for k in obs_keys}
            for i, T_v in enumerate(T_man):
                N_d_v = N_tot_ref / (365.0 * 2.0 * float(T_v))
                o = compute_4d_observables(float(T_v), N_d_v, geom, mat, nu_trip=2.0, rng=None)
                for k in obs_keys:
                    m_fields[k][i] = float(o[k])
            cache_man[key] = m_fields

    quadrant_order = ["outdoor_wide", "indoor_wide", "outdoor_narrow", "indoor_narrow"]
    by_quad: dict[str, list[dict]] = {q: [] for q in quadrant_order}
    for rec in records:
        by_quad.setdefault(str(rec["quadrant"]), []).append(rec)

    def _lpo_2d(ll_2d: np.ndarray) -> float:
        lp = ll_2d + log_prior_2d
        lb = float(np.logaddexp.reduce(lp[burst_mask]) - math.log(int(np.sum(burst_mask))))
        ls = float(np.logaddexp.reduce(lp[sparse_mask]) - math.log(int(np.sum(sparse_mask))))
        return lb - ls

    def _lpo_1d(ll_1d: np.ndarray) -> float:
        lp = ll_1d + log_prior_man
        lb = float(np.logaddexp.reduce(lp[burst_man]) - math.log(int(np.sum(burst_man))))
        ls = float(np.logaddexp.reduce(lp[sparse_man]) - math.log(int(np.sum(sparse_man))))
        return lb - ls

    rows = []
    roc_data: dict[str, dict[str, Any]] = {}

    for q in quadrant_order:
        q_recs = by_quad.get(q, [])
        if not q_recs:
            continue
        y_true = np.array([1 if r["regime_label"] == "short_burst" else 0 for r in q_recs], dtype=np.int64)

        scores_active = []
        scores_edge_cl = []
        scores_rough_only = []
        scores_lat_only = []
        ci_contractions = []

        for rec in q_recs:
            key = (rec["quadrant"], float(rec["W_m"]), float(rec["D_m"]), str(rec["material_id"]))
            f = cache_2d[key]
            fm = cache_man[key]

            ll_v = -0.5 * ((float(rec["V_obs_m3"]) - f["V_obs_m3"]) / (k_eff_rel_uncert * f["V_obs_m3"])) ** 2
            ll_we = -0.5 * ((float(rec["w_edge_m"]) - f["w_edge_m"]) / 1.5e-4) ** 2
            ll_pat = -0.5 * (
                ((float(rec["delta_E_patina"]) - f["delta_E_patina"]) / 0.55) ** 2
                + ((float(rec["H_edge_ratio"]) - f["H_edge_ratio"]) / 0.012) ** 2
            )
            ll_ro = -0.5 * ((float(rec["R_a_center_um"]) - f["R_a_center_um"]) / ra_noise_sigma_um) ** 2
            if float(rec["W_m"]) > 0.90:
                ll_la = -0.5 * (
                    ((float(rec["sigma_x_m"]) - f["sigma_x_m"]) / 0.004) ** 2
                    + ((float(rec["kurt_x"]) - f["kurt_x"]) / 0.08) ** 2
                    + ((float(rec["pi_2"]) - f["pi_2"]) / 0.04) ** 2
                )
            else:
                ll_la = np.zeros_like(TT)

            ll_active = np.zeros_like(TT)
            if use_volume:
                ll_active = ll_active + ll_v
            if use_edge:
                ll_active = ll_active + ll_we + ll_pat
            if use_roughness:
                ll_active = ll_active + ll_ro
            if use_lateral:
                ll_active = ll_active + ll_la

            scores_active.append(_lpo_2d(ll_active))

            # Single-channel ablations along the equal-N_total hyperbolic manifold
            ll_we_1d = -0.5 * ((float(rec["w_edge_m"]) - fm["w_edge_m"]) / 1.5e-4) ** 2
            ll_ro_1d = -0.5 * ((float(rec["R_a_center_um"]) - fm["R_a_center_um"]) / ra_noise_sigma_um) ** 2
            if float(rec["W_m"]) > 0.90:
                ll_la_1d = -0.5 * (
                    ((float(rec["sigma_x_m"]) - fm["sigma_x_m"]) / 0.004) ** 2
                    + ((float(rec["kurt_x"]) - fm["kurt_x"]) / 0.08) ** 2
                    + ((float(rec["pi_2"]) - fm["pi_2"]) / 0.04) ** 2
                )
            else:
                ll_la_1d = np.zeros_like(T_man)

            scores_edge_cl.append(_lpo_1d(ll_we_1d))
            scores_rough_only.append(_lpo_1d(ll_ro_1d))
            scores_lat_only.append(_lpo_1d(ll_la_1d))

            # 95% CI contraction of T_stair: Volume-only vs Full-active 4D
            lp_v = ll_v + log_prior_2d
            w_v = np.exp(lp_v - np.max(lp_v))
            p_T_v = np.sum(w_v, axis=1)
            p_T_v /= np.sum(p_T_v)
            cdf_v = np.cumsum(p_T_v)
            ci_v = float(np.interp(0.975, cdf_v, T_grid) - np.interp(0.025, cdf_v, T_grid))

            lp_f = ll_active + log_prior_2d
            w_f = np.exp(lp_f - np.max(lp_f))
            p_T_f = np.sum(w_f, axis=1)
            p_T_f /= np.sum(p_T_f)
            cdf_f = np.cumsum(p_T_f)
            ci_f = float(np.interp(0.975, cdf_f, T_grid) - np.interp(0.025, cdf_f, T_grid))
            ci_contractions.append(100.0 * (1.0 - ci_f / max(ci_v, 1e-6)))

        s_act_arr = np.asarray(scores_active, dtype=np.float64)
        s_ed_arr = np.asarray(scores_edge_cl, dtype=np.float64)
        s_ro_arr = np.asarray(scores_rough_only, dtype=np.float64)
        s_la_arr = np.asarray(scores_lat_only, dtype=np.float64)

        fpr_4d, tpr_4d, auc_4d = _roc_curve_auc(y_true, s_act_arr)
        fpr_ed, tpr_ed, auc_ed = _roc_curve_auc(y_true, s_ed_arr)
        fpr_ro, tpr_ro, auc_ro = _roc_curve_auc(y_true, s_ro_arr)
        fpr_la, tpr_la, auc_la = _roc_curve_auc(y_true, s_la_arr)

        acc_4d = float(100.0 * np.mean((s_act_arr > 0.0).astype(np.int64) == y_true))
        mean_lpo_b = float(np.mean(s_act_arr[y_true == 1]))
        mean_lpo_s = float(np.mean(s_act_arr[y_true == 0]))
        mean_ci_contr = float(np.mean(ci_contractions))

        rows.append(
            {
                "quadrant": q,
                "n_samples": len(q_recs),
                "N_total_fixed": float(q_recs[0]["N_total_fixed"]),
                "auc_full_4d": round(auc_4d, 4),
                "auc_edge_only": round(auc_ed, 4),
                "auc_roughness_only": round(auc_ro, 4),
                "acc_full_4d_pct": round(acc_4d, 2),
                "mean_lpo_burst": round(mean_lpo_b, 2),
                "mean_lpo_sparse": round(mean_lpo_s, 2),
                "T_ci_contraction_pct": round(mean_ci_contr, 2),
            }
        )
        roc_data[q] = {
            "fpr_4d": fpr_4d,
            "tpr_4d": tpr_4d,
            "auc_4d": auc_4d,
            "fpr_edge": fpr_ed,
            "tpr_edge": tpr_ed,
            "auc_edge": auc_ed,
            "fpr_rough": fpr_ro,
            "tpr_rough": tpr_ro,
            "auc_rough": auc_ro,
            "fpr_lat": fpr_la,
            "tpr_lat": tpr_la,
            "auc_lat": auc_la,
            "ci_contraction_pct": mean_ci_contr,
        }

    df = pd.DataFrame(rows)
    auc_map = {r["quadrant"]: float(r["auc_full_4d"]) for _, r in df.iterrows()}
    summary = {
        "auc_by_quadrant": auc_map,
        "roc_data": roc_data,
        "mean_acc_pct": float(df["acc_full_4d_pct"].mean()),
        "mean_ci_contraction_pct": float(df["T_ci_contraction_pct"].mean()),
    }
    return df, summary


# ---------------------------------------------------------------------------
# Module 5.3: Condition-Graded Archaeologist Playbook Matrix
# ---------------------------------------------------------------------------

def build_archaeologist_playbook(kit_df: pd.DataFrame | None = None) -> pd.DataFrame:
    """Construct the condition-graded reliability & field deployment matrix ($325 kit)."""
    if kit_df is None:
        kit_df = load_field_kit_sop()
    tool_map = {str(r["tool_id"]): f"{r['tool_id']} (${int(r['cost_usd'])})" for _, r in kit_df.iterrows()}

    def _fmt_tools(tids: list[str]) -> str:
        return "; ".join(tool_map.get(t, t) for t in tids)

    all_tools = _fmt_tools(["KIT_01_SFM", "KIT_02_LEVEL", "KIT_03_GAUGE", "KIT_04_LEEB", "KIT_05_ROUGH", "KIT_06_MACRO"])
    core_stone = _fmt_tools(["KIT_01_SFM", "KIT_02_LEVEL", "KIT_03_GAUGE", "KIT_04_LEEB", "KIT_05_ROUGH"])
    core_wood = _fmt_tools(["KIT_01_SFM", "KIT_02_LEVEL", "KIT_03_GAUGE", "KIT_04_LEEB", "KIT_06_MACRO"])
    minimal_geom = _fmt_tools(["KIT_01_SFM", "KIT_02_LEVEL", "KIT_03_GAUGE"])

    scenarios = [
        # Tier A scenarios (deep / moderate wear, rich observable rank)
        (
            "Tier A: Optimal Multi-Lane Outdoor",
            "outdoor",
            "wide (>1.1 m)",
            "deep (>=15 mm)",
            "strong (archive + material)",
            "alpha_up, m, pi, I_counter, N_total, quarry_BF, renovation_type, T_stair, N_daily",
            "Tier A",
            all_tools,
            8.0,
        ),
        (
            "Tier A: Semi-Outdoor Monumental (Wells / Pisa)",
            "semi_outdoor",
            "wide (>1.1 m)",
            "deep (>=15 mm)",
            "moderate (material + rough epoch)",
            "alpha_up, m, I_counter, N_total, quarry_BF, phased_changepoint, T_stair, N_daily",
            "Tier A",
            core_stone,
            11.0,
        ),
        (
            "Tier A: Semi-Outdoor Narrow Spiral (Pisa-type)",
            "semi_outdoor",
            "narrow (<=0.95 m)",
            "deep (>=15 mm)",
            "moderate (material + rough epoch)",
            "alpha_up, m=1, N_total, quarry_BF, step_replacement, T_stair, N_daily",
            "Tier A",
            core_stone,
            12.0,
        ),
        (
            "Tier A: Historic Wood Dual-Phase (Oak/Pine)",
            "indoor",
            "wide (>1.1 m)",
            "moderate (3-15 mm)",
            "moderate (species + build era)",
            "alpha_up, m, N_total, species_BF, A_tree, washboard_dz, step_replacement, T_stair",
            "Tier A",
            core_wood,
            12.0,
        ),
        (
            "Tier A: Outdoor Wide Moderate Wear",
            "outdoor",
            "wide (>1.1 m)",
            "moderate (3-15 mm)",
            "weak (material only)",
            "alpha_up, m, I_counter, N_total, quarry_BF, w_edge_clock, T_stair, N_daily",
            "Tier A",
            core_stone,
            14.0,
        ),
        (
            "Tier A: Indoor Wide Moderate Wear",
            "indoor",
            "wide (>1.1 m)",
            "moderate (3-15 mm)",
            "strong (archive + material)",
            "alpha_up, m, I_counter, N_total, quarry_BF, R_a_regime, patina_delta_E, T_stair",
            "Tier A",
            all_tools,
            14.5,
        ),
        # Tier B scenarios (interval-constrained, partial channel degradation)
        (
            "Tier B: Indoor Narrow Spiral Moderate Wear",
            "indoor",
            "narrow (<=0.95 m)",
            "moderate (3-15 mm)",
            "moderate (material + rough epoch)",
            "alpha_up, m=1, N_total, quarry_BF, R_a_regime, delta_E_T_stair_interval",
            "Tier B",
            all_tools,
            22.0,
        ),
        (
            "Tier B: Indoor Narrow Weak Prior",
            "indoor",
            "narrow (<=0.95 m)",
            "moderate (3-15 mm)",
            "weak (uncalibrated)",
            "alpha_up, m=1, N_total (H_L-calibrated), R_a_burst_vs_sparse (interval T_stair)",
            "Tier B",
            all_tools,
            28.0,
        ),
        (
            "Tier B: Outdoor Narrow Moderate Wear",
            "outdoor",
            "narrow (<=0.95 m)",
            "moderate (3-15 mm)",
            "weak (uncalibrated)",
            "alpha_up, m=1, N_total, w_edge_clock, R_a_regime, T_stair_interval",
            "Tier B",
            core_stone,
            20.0,
        ),
        (
            "Tier B: Indoor Wide Weak Prior",
            "indoor",
            "wide (>1.1 m)",
            "moderate (3-15 mm)",
            "weak (uncalibrated)",
            "alpha_up, m, I_counter, R_a_regime, sigma_x_congestion, N_total_interval",
            "Tier B",
            all_tools,
            24.0,
        ),
        (
            "Tier B: Historic Wood Weak T_stair Prior",
            "indoor",
            "narrow (<=0.95 m)",
            "moderate (3-15 mm)",
            "weak (uncalibrated)",
            "species_BF, A_tree (decoupled from T_stair), alpha_up, N_total, H_aging_interval",
            "Tier B",
            core_wood,
            25.0,
        ),
        (
            "Tier B: Outdoor Shallow Wear Strong Prior",
            "outdoor",
            "wide (>1.1 m)",
            "shallow (<3 mm)",
            "strong (archive + material)",
            "N_total, quarry_BF, R_a_regime, w_edge_clock (alpha_up coarse)",
            "Tier B",
            core_stone,
            26.0,
        ),
        # Tier C scenarios (micro-wear < 3 mm indoor / hard granite -> low RI warning)
        (
            "Tier C: Indoor Shallow Soft Stone Weak Prior",
            "indoor",
            "wide (>1.1 m)",
            "shallow (<3 mm)",
            "weak (uncalibrated)",
            "coarse N_total_order, R_a_regime, H_L_material (wide T_stair CI, RI < 0.45)",
            "Tier C",
            all_tools,
            45.0,
        ),
        (
            "Tier C: Indoor Narrow Micro-Worn Granite",
            "indoor",
            "narrow (<=0.95 m)",
            "shallow (<3 mm)",
            "weak (uncalibrated)",
            "quarry_BF (H_L=760 HLD), lower-bound N_total only (archive anchor required for T_stair)",
            "Tier C",
            minimal_geom + "; " + tool_map["KIT_04_LEEB"],
            65.0,
        ),
        (
            "Tier C: Outdoor Micro-Worn Granite",
            "outdoor",
            "narrow (<=0.95 m)",
            "shallow (<3 mm)",
            "moderate (material only)",
            "quarry_BF, coarse R_a_regime (w_edge < 0.2 mm below SfM noise floor)",
            "Tier C",
            core_stone,
            52.0,
        ),
        (
            "Tier C: Heavily Patinated Shallow Wood",
            "indoor",
            "narrow (<=0.95 m)",
            "shallow (<3 mm)",
            "weak (uncalibrated)",
            "species_BF, A_tree from macro ring spacing d_ring (T_stair & alpha_up low RI)",
            "Tier C",
            core_wood,
            48.0,
        ),
    ]

    cols = [
        "scenario_tier",
        "environment",
        "width_class",
        "wear_depth_class",
        "prior_strength",
        "identifiable_metrics",
        "reliability_tier",
        "recommended_tools",
        "max_expected_rel_err_pct",
    ]
    return pd.DataFrame(scenarios, columns=cols)


# ---------------------------------------------------------------------------
# Publication-Grade Figures (fig6 & fig7)
# ---------------------------------------------------------------------------

def _plot_fig6(
    stone_df: pd.DataFrame,
    stone_summary: dict[str, Any],
    wood_df: pd.DataFrame,
    wood_summary: dict[str, Any],
    out_stem: Path,
) -> None:
    """Generate Fig 6: Stone quarry ellipses & Bayes factors + Wood washboard & decoupled A_tree."""
    apply_paper_style(base_size=9.5, grid=True)
    fig = plt.figure(figsize=(7.6, 5.7))
    gs = gridspec.GridSpec(
        2,
        2,
        figure=fig,
        left=0.09,
        right=0.97,
        top=0.95,
        bottom=0.09,
        hspace=0.40,
        wspace=0.35,
    )

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    q_colors = {
        "granite": NPG_COLORS[3],
        "quartz_sandstone": NPG_COLORS[4],
        "san_giuliano_marble": NPG_COLORS[2],
        "carrara_marble": NPG_COLORS[0],
        "doulting_oolitic_limestone": NPG_COLORS[1],
    }
    q_markers = {
        "granite": "o",
        "quartz_sandstone": "s",
        "san_giuliano_marble": "^",
        "carrara_marble": "D",
        "doulting_oolitic_limestone": "v",
    }
    q_short = {
        "granite": "Granite",
        "quartz_sandstone": "Sandstone",
        "san_giuliano_marble": "San Giuliano",
        "carrara_marble": "Carrara",
        "doulting_oolitic_limestone": "Doulting",
    }

    # --- Panel (a): 2D Quarry Provenance Ellipses (log10 k_eff vs H_L) ---
    quarry_params = stone_summary["quarry_params"]
    inv_ln10 = 1.0 / math.log(10.0)
    for q in STONE_QUARRIES:
        mu_q, cov_q = quarry_params[q]
        mean_x = mu_q[0] * inv_ln10
        mean_y = mu_q[1]
        cov_2d = np.array(
            [
                [cov_q[0, 0] * (inv_ln10 ** 2), cov_q[0, 1] * inv_ln10],
                [cov_q[0, 1] * inv_ln10, cov_q[1, 1]],
            ]
        )
        vals, vecs = np.linalg.eigh(cov_2d)
        order = vals.argsort()[::-1]
        vals, vecs = vals[order], vecs[:, order]
        theta = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))
        w, h = 2.0 * 2.448 * np.sqrt(np.maximum(vals, 1e-12))
        ell = Ellipse(
            xy=(mean_x, mean_y),
            width=w,
            height=h,
            angle=theta,
            facecolor=q_colors[q],
            edgecolor=q_colors[q],
            alpha=0.16,
            linewidth=1.1,
        )
        ax_a.add_patch(ell)
        ell_edge = Ellipse(
            xy=(mean_x, mean_y),
            width=w,
            height=h,
            angle=theta,
            facecolor="none",
            edgecolor=q_colors[q],
            linestyle="--",
            linewidth=1.1,
        )
        ax_a.add_patch(ell_edge)

    details = stone_summary["details"]
    plotted_syn = set()
    for d in details:
        if "Synthetic" in d["track"]:
            q = d["true_quarry"]
            lbl = f"{q_short[q]} (Syn.)" if q not in plotted_syn else None
            plotted_syn.add(q)
            ax_a.scatter(
                math.log10(d["k_eff_obs"]),
                d["H_L_obs"],
                color=q_colors[q],
                marker=q_markers[q],
                s=22,
                alpha=0.82,
                edgecolors="white",
                linewidths=0.5,
                label=lbl,
                zorder=4,
            )

    pisa_orig = next(d for d in details if d["sample_id"] == "pisa_original_steps")
    pisa_rep = next(d for d in details if d["sample_id"] == "pisa_repair_steps_12_13")
    wells_h = next(d for d in details if d["sample_id"] == "wells_doulting_steps")

    for h_d, col in [
        (pisa_orig, "#1A1A1A"),
        (pisa_rep, NPG_COLORS[0]),
        (wells_h, NPG_COLORS[1]),
    ]:
        ax_a.scatter(
            math.log10(h_d["k_eff_obs"]),
            h_d["H_L_obs"],
            color=col,
            marker="*",
            s=95,
            edgecolors="#1A1A1A",
            linewidths=0.6,
            zorder=6,
        )

    ax_a.annotate(
        "Pisa Orig.",
        xy=(math.log10(pisa_orig["k_eff_obs"]), pisa_orig["H_L_obs"]),
        xytext=(math.log10(pisa_orig["k_eff_obs"]) + 0.08, pisa_orig["H_L_obs"] - 42),
        fontsize=7.2,
        color="#1A1A1A",
        arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"),
    )
    ax_a.annotate(
        "Pisa Repair\n(Carrara)",
        xy=(math.log10(pisa_rep["k_eff_obs"]), pisa_rep["H_L_obs"]),
        xytext=(math.log10(pisa_rep["k_eff_obs"]) - 0.38, pisa_rep["H_L_obs"] + 46),
        fontsize=7.2,
        fontweight="semibold",
        color=NPG_COLORS[0],
        arrowprops=dict(arrowstyle="->", lw=0.8, color=NPG_COLORS[0]),
    )
    ax_a.annotate(
        "Wells",
        xy=(math.log10(wells_h["k_eff_obs"]), wells_h["H_L_obs"]),
        xytext=(math.log10(wells_h["k_eff_obs"]) - 0.34, wells_h["H_L_obs"] - 32),
        fontsize=7.2,
        color="#1A1A1A",
        arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"),
    )

    polish_axes(
        ax_a,
        xlabel=r"Wear Rate $\log_{10} k_{\mathrm{eff}}$ ($\mathrm{m^3/(N\cdot m)}$)",
        ylabel=r"Leeb Hardness $H_L$ (HLD)",
    )
    ax_a.set_xlim(-11.85, -10.35)
    ax_a.set_ylim(375, 815)
    ax_a.legend(loc="lower left", fontsize=6.5, frameon=True, framealpha=0.92, ncol=1, handletextpad=0.3)

    # --- Panel (b): Quarry Attribution ln BF Bars ---
    bar_items = []
    for q in STONE_QUARRIES:
        sub = stone_df[(stone_df["track"] == "Synthetic Ground-Truth") & (stone_df["true_quarry"] == q)]
        bar_items.append((f"{q_short[q]} (Syn.)", float(sub["ln_BF_true_vs_runnerup"].mean()), q_colors[q], False))
    bar_items.append(("Pisa Orig. (Her.)", float(stone_df[stone_df["sample_id"] == "pisa_original_steps"]["ln_BF_true_vs_runnerup"].iloc[0]), NPG_COLORS[2], True))
    bar_items.append(("Pisa Repair (Her.)", float(stone_df[stone_df["sample_id"] == "pisa_repair_steps_12_13"]["ln_BF_best_vs_assumed"].iloc[0]), NPG_COLORS[0], True))
    bar_items.append(("Wells (Her.)", float(stone_df[stone_df["sample_id"] == "wells_doulting_steps"]["ln_BF_true_vs_runnerup"].iloc[0]), NPG_COLORS[1], True))

    y_pos = np.arange(len(bar_items))
    vals_bf = [it[1] for it in bar_items]
    cols_bf = [it[2] for it in bar_items]
    hatches_bf = ["//" if it[3] else "" for it in bar_items]
    bars = ax_b.barh(y_pos, vals_bf, color=cols_bf, edgecolor="#222222", linewidth=0.7, height=0.66, alpha=0.88)
    for b, ht in zip(bars, hatches_bf):
        if ht:
            b.set_hatch(ht)

    ax_b.axvline(2.3, color="#B2182B", linestyle="--", linewidth=1.2, zorder=5)
    ax_b.annotate(
        r"$\ln BF=2.3$" + "\n(Strong)",
        xy=(2.3, 2.5),
        xytext=(15.5, 2.5),
        fontsize=6.9,
        fontweight="semibold",
        color="#B2182B",
        va="center",
        ha="left",
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#B2182B"),
        zorder=6,
    )

    for yp, val in zip(y_pos, vals_bf):
        ax_b.text(val + 1.6, yp, f"{val:.1f}", va="center", ha="left", fontsize=7.1, color="#1A1A1A")

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([it[0] for it in bar_items], fontsize=7.2)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, max(vals_bf) * 1.18)
    polish_axes(ax_b, xlabel=r"Log Bayes Factor $\ln BF$ (vs. Runner-Up)", grid_axis="x")

    # --- Panel (c): Wood Orthotropic Washboard Profiles (Oak 140 yr vs Pine 28 yr) ---
    oak_fit = next(p for p in wood_summary["profile_fits"] if p["sample_id"] == "historic_oak_original_steps")
    pine_fit = next(p for p in wood_summary["profile_fits"] if p["sample_id"] == "historic_oak_repair_steps_7_8_pine")

    mask_zoom = oak_fit["y_mm"] <= 24.0
    y_z = oak_fit["y_mm"][mask_zoom]
    offset_oak = 0.42
    offset_pine = -0.15

    ax_c.plot(y_z, oak_fit["z_obs_mm"][mask_zoom] + offset_oak, "o", markersize=2.0, color=NPG_COLORS[3], alpha=0.45)
    ax_c.plot(
        y_z,
        oak_fit["z_pred_mm"][mask_zoom] + offset_oak,
        "-",
        linewidth=1.5,
        color=NPG_COLORS[3],
        label=f"Oak (Her., $A_{{\\mathrm{{tree}}}}=140$ yr, $R^2={oak_fit['R2']:.2f}$)",
    )

    ax_c.plot(y_z, pine_fit["z_obs_mm"][mask_zoom] + offset_pine, "s", markersize=2.0, color=NPG_COLORS[0], alpha=0.45)
    ax_c.plot(
        y_z,
        pine_fit["z_pred_mm"][mask_zoom] + offset_pine,
        "--",
        linewidth=1.5,
        color=NPG_COLORS[0],
        label=f"Pine Repair (Her., $A_{{\\mathrm{{tree}}}}=28$ yr, $R^2={pine_fit['R2']:.2f}$)",
    )

    ax_c.text(
        1.0,
        offset_oak - 0.16,
        rf"$d_{{\mathrm{{ring}}}}={oak_fit['d_ring_mm']:.2f}\mathrm{{\,mm}},\ \Delta z={oak_fit['delta_z_pred_mm']:.2f}\mathrm{{\,mm}}$",
        fontsize=7.0,
        color=NPG_COLORS[3],
        bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.8),
    )
    ax_c.text(
        1.0,
        offset_pine - 0.41,
        rf"$d_{{\mathrm{{ring}}}}={pine_fit['d_ring_mm']:.2f}\mathrm{{\,mm}},\ \Delta z={pine_fit['delta_z_pred_mm']:.2f}\mathrm{{\,mm}}$",
        fontsize=7.0,
        color=NPG_COLORS[0],
    )

    polish_axes(ax_c, xlabel="Longitudinal Distance $y$ (mm)", ylabel="Washboard Relief $z$ (mm, offset)")
    ax_c.set_xlim(0, 24.0)
    ax_c.set_ylim(-0.65, 0.90)
    ax_c.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.94)

    # --- Panel (d): Decoupled Felled-Tree Age A_tree Recovery vs T_stair ---
    a_line = np.linspace(15, 200, 100)
    ax_d.plot(a_line, a_line, ":", color="#444444", linewidth=1.1, label="1:1 Exact Recovery")
    ax_d.fill_between(a_line, 0.92 * a_line, 1.08 * a_line, color="#DDDDDD", alpha=0.45, label=r"$\pm 8\%$ Band")

    label_offsets = {
        "syn_wood_1": (8, -10),
        "syn_wood_2": (8, 8),
        "syn_wood_3": (-26, 12),
        "syn_wood_4": (10, -10),
        "syn_wood_5": (-2, 14),
        "historic_oak_original_steps": (10, -14),
        "historic_oak_repair_steps_7_8_pine": (16, 2),
    }

    for _, row in wood_df.iterrows():
        sid = str(row["sample_id"])
        is_her = "Heritage" in str(row["track"])
        is_oak = row["species_true"] == "aged_european_oak"
        col = NPG_COLORS[3] if is_oak else NPG_COLORS[0]
        mk = "*" if is_her else ("o" if is_oak else "s")
        sz = 105 if is_her else 44
        ax_d.scatter(
            row["A_tree_true_yr"],
            row["A_tree_est_yr"],
            color=col,
            marker=mk,
            s=sz,
            edgecolors="#1A1A1A",
            linewidths=0.6,
            zorder=5,
        )
        dx, dy = label_offsets.get(sid, (6, 6))
        tag = f"T={int(row['T_stair_yr'])}y" + ("*" if is_her else "")
        ax_d.annotate(
            tag,
            xy=(row["A_tree_true_yr"], row["A_tree_est_yr"]),
            xytext=(row["A_tree_true_yr"] + dx, row["A_tree_est_yr"] + dy),
            fontsize=6.6,
            color=col,
            arrowprops=dict(arrowstyle="-", lw=0.55, color=col, alpha=0.7),
        )

    ax_d.scatter([], [], color=NPG_COLORS[3], marker="o", s=38, edgecolors="#1A1A1A", linewidths=0.5, label="Oak (Syn.)")
    ax_d.scatter([], [], color=NPG_COLORS[0], marker="s", s=38, edgecolors="#1A1A1A", linewidths=0.5, label="Pine (Syn.)")
    ax_d.scatter([], [], color="#333333", marker="*", s=85, edgecolors="#1A1A1A", linewidths=0.5, label="Heritage (*)")

    polish_axes(
        ax_d,
        xlabel=r"True Biological Tree Age $A_{\mathrm{tree}}^*$ (yr)",
        ylabel=r"Inferred Tree Age $\hat{A}_{\mathrm{tree}}$ (yr)",
    )
    ax_d.set_xlim(10, 205)
    ax_d.set_ylim(10, 205)
    ax_d.legend(loc="upper left", fontsize=6.5, frameon=True, framealpha=0.92, ncol=1, handletextpad=0.3)

    add_panel_labels([ax_a, ax_b, ax_c, ax_d], loc=(-0.15, 1.07), fontsize=10.5)
    save_paper_figure(fig, out_stem, formats=("pdf",), tight=False)
    plt.close(fig)


def _plot_fig7(
    dec_df: pd.DataFrame,
    dec_summary: dict[str, Any],
    mats: dict[str, dict],
    out_stem: Path,
) -> None:
    """Generate Fig 7: 4D symmetry-breaking on hyperbolic manifold + 4-quadrant ROC & AUC."""
    apply_paper_style(base_size=9.5, grid=True)
    fig = plt.figure(figsize=(7.6, 4.8))
    gs = gridspec.GridSpec(
        2,
        2,
        figure=fig,
        left=0.09,
        right=0.97,
        top=0.95,
        bottom=0.10,
        width_ratios=[1.15, 1.0],
        hspace=0.40,
        wspace=0.30,
    )

    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])

    # --- Panel (a): Hyperbolic Degeneracy Manifold N_daily * T_stair = const & 4D Breaking ---
    N_tot_fixed = 1.5e7
    T_line = np.geomspace(25.0, 900.0, 240)
    Nd_line = N_tot_fixed / (365.0 * 2.0 * T_line)

    ax_a.loglog(T_line, Nd_line, "-", color="#222222", linewidth=2.0, label=r"Degeneracy Manifold ($N_{\mathrm{total}}=1.5\times 10^7$)", zorder=3)
    ax_a.fill_between(T_line, 0.85 * Nd_line, 1.15 * Nd_line, color="#999999", alpha=0.22, label=r"Volume-Only $\pm 15\%$ Uncertainty Band")

    T_b, Nd_b = 60.0, N_tot_fixed / (730.0 * 60.0)
    T_s, Nd_s = 600.0, N_tot_fixed / (730.0 * 600.0)

    ax_a.axvspan(48.0, 75.0, color=NPG_COLORS[1], alpha=0.14, label=r"$g_1$: Edge / Patina Clock ($T_{\mathrm{stair}}$)")
    ax_a.axvspan(510.0, 700.0, color=NPG_COLORS[1], alpha=0.14)

    ax_a.axhspan(260.0, 450.0, color=NPG_COLORS[0], alpha=0.14, label=r"$g_3$: Roughness $R_a$ ($N_{\mathrm{daily}}$, all scenes)")
    ax_a.axhspan(24.0, 48.0, color=NPG_COLORS[0], alpha=0.14)

    ax_a.axhline(175.0, color=NPG_COLORS[2], linestyle="-.", linewidth=1.2, label=r"$g_4$: Congestion Threshold ($W > 0.90$ m)")

    for (Tc, Ndc, lbl_t, col, tx, ty) in [
        (T_b, Nd_b, "Short-Burst\n(60 yr, 342/d)", NPG_COLORS[0], 92.0, 215.0),
        (T_s, Nd_s, "Long-Sparse\n(600 yr, 34/d)", NPG_COLORS[3], 155.0, 26.0),
    ]:
        theta_arr = np.linspace(0, 2 * math.pi, 100)
        ex = Tc * np.exp(0.18 * np.cos(theta_arr))
        ey = Ndc * np.exp(0.18 * np.sin(theta_arr))
        ax_a.plot(ex, ey, "-", color=col, linewidth=1.4, zorder=5)
        ax_a.scatter([Tc], [Ndc], color=col, s=58, marker="D", edgecolors="#1A1A1A", linewidths=0.7, zorder=6)
        ax_a.annotate(
            lbl_t,
            xy=(Tc, Ndc),
            xytext=(tx, ty),
            fontsize=7.2,
            fontweight="semibold",
            color=col,
            bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.82),
            arrowprops=dict(arrowstyle="->", lw=0.85, color=col),
            zorder=7,
        )

    ax_a.text(
        29.0,
        15.0,
        "CI Contraction:\n"
        + f"Outdoor: {dec_df[dec_df['quadrant']=='outdoor_wide']['T_ci_contraction_pct'].iloc[0]:.0f}%\n"
        + f"Indoor: {dec_df[dec_df['quadrant']=='indoor_narrow']['T_ci_contraction_pct'].iloc[0]:.0f}%",
        fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#BBBBBB", alpha=0.92),
    )

    polish_axes(
        ax_a,
        xlabel=r"Stair Service Age $T_{\mathrm{stair}}$ (yr)",
        ylabel=r"Typical Daily Users $N_{\mathrm{daily}}$ (people/day)",
    )
    ax_a.set_xlim(25.0, 950.0)
    ax_a.set_ylim(12.0, 1150.0)
    ax_a.legend(loc="upper right", fontsize=6.4, frameon=True, framealpha=0.94)

    # --- Panel (b): ROC Curves Highlighting Indoor & Narrow Stair Rescue ---
    roc_data = dec_summary["roc_data"]
    roc_specs = [
        ("Full 4D (All 4 Quadrants)", roc_data["indoor_narrow"]["fpr_4d"], roc_data["indoor_narrow"]["tpr_4d"], roc_data["indoor_narrow"]["auc_4d"], NPG_COLORS[0], "-", 2.0),
        ("Roughness-Only $g_3$ (Indoor Narrow)", roc_data["indoor_narrow"]["fpr_rough"], roc_data["indoor_narrow"]["tpr_rough"], roc_data["indoor_narrow"]["auc_rough"], NPG_COLORS[2], "--", 1.5),
        ("Classical Edge-Only (Indoor Narrow)", roc_data["indoor_narrow"]["fpr_edge"], roc_data["indoor_narrow"]["tpr_edge"], roc_data["indoor_narrow"]["auc_edge"], NPG_COLORS[3], "-.", 1.4),
        ("Classical Edge-Only (Indoor Wide)", roc_data["indoor_wide"]["fpr_edge"], roc_data["indoor_wide"]["tpr_edge"], roc_data["indoor_wide"]["auc_edge"], NPG_COLORS[1], ":", 1.5),
        ("Lateral-Only $g_4$ (Narrow Stairs)", roc_data["indoor_narrow"]["fpr_lat"], roc_data["indoor_narrow"]["tpr_lat"], roc_data["indoor_narrow"]["auc_lat"], "#7F7F7F", (0, (3, 2, 1, 2)), 1.3),
    ]
    for lbl, fpr, tpr, auc_v, col, ls, lw in roc_specs:
        ax_b.plot(fpr, tpr, linestyle=ls, color=col, linewidth=lw, label=f"{lbl} ({auc_v:.2f})")

    ax_b.plot([0, 1], [0, 1], "--", color="#CCCCCC", linewidth=0.8)
    polish_axes(ax_b, xlabel="False Positive Rate", ylabel="True Positive Rate")
    ax_b.set_xlim(-0.02, 1.02)
    ax_b.set_ylim(-0.02, 1.04)
    ax_b.legend(loc="lower right", fontsize=6.2, frameon=True, framealpha=0.92)

    # --- Panel (c): 4-Quadrant AUC Comparison Bars ---
    quad_labels = ["Outdoor\nWide", "Indoor\nWide", "Outdoor\nNarrow", "Indoor\nNarrow"]
    quad_keys = ["outdoor_wide", "indoor_wide", "outdoor_narrow", "indoor_narrow"]
    x_q = np.arange(len(quad_keys))
    w_bar = 0.19

    auc_full = [roc_data[q]["auc_4d"] for q in quad_keys]
    auc_ro = [roc_data[q]["auc_rough"] for q in quad_keys]
    auc_ed = [roc_data[q]["auc_edge"] for q in quad_keys]
    auc_la = [roc_data[q]["auc_lat"] for q in quad_keys]

    ax_c.bar(x_q - 1.5 * w_bar, auc_full, w_bar, color=NPG_COLORS[0], edgecolor="#222222", linewidth=0.6, label="Full 4D")
    ax_c.bar(x_q - 0.5 * w_bar, auc_ro, w_bar, color=NPG_COLORS[2], edgecolor="#222222", linewidth=0.6, hatch="..", label="Roughness $g_3$")
    ax_c.bar(x_q + 0.5 * w_bar, auc_ed, w_bar, color=NPG_COLORS[3], edgecolor="#222222", linewidth=0.6, hatch="//", label="Classical Edge")
    ax_c.bar(x_q + 1.5 * w_bar, auc_la, w_bar, color="#9E9E9E", edgecolor="#222222", linewidth=0.6, hatch="xx", label="Lateral $g_4$")

    ax_c.axhline(0.98, color=NPG_COLORS[0], linestyle="--", linewidth=0.9, alpha=0.8)
    ax_c.axhline(0.85, color=NPG_COLORS[3], linestyle=":", linewidth=1.0, alpha=0.85)
    ax_c.text(3.45, 0.99, "0.98", fontsize=6.5, color=NPG_COLORS[0], ha="right", va="bottom")
    ax_c.text(3.45, 0.86, "0.85", fontsize=6.5, color=NPG_COLORS[3], ha="right", va="bottom")

    ax_c.set_xticks(x_q)
    ax_c.set_xticklabels(quad_labels, fontsize=7.4)
    ax_c.set_ylim(0.40, 1.24)
    polish_axes(ax_c, ylabel="Regime ROC-AUC", grid_axis="y")
    ax_c.legend(loc="upper center", fontsize=6.2, frameon=True, framealpha=0.94, ncol=2, columnspacing=0.9)

    add_panel_labels([ax_a, ax_b, ax_c], loc=(-0.14, 1.06), fontsize=10.5)
    save_paper_figure(fig, out_stem, formats=("pdf",), tight=False)
    plt.close(fig)


# ---------------------------------------------------------------------------
# End-to-End Subproblem 3 Pipeline
# ---------------------------------------------------------------------------

def run_p3_pipeline(generate_figures: bool = True) -> dict[str, Any]:
    """Run all Subproblem 3 solvers, export CSVs, and optionally render Fig 6 & Fig 7."""
    _RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    _FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    mats = load_material_library()
    kit_df = load_field_kit_sop()

    synth_npz = np.load(_DATA_PROC / "synthetic_benchmark_suite.npz", allow_pickle=False)
    herit_npz = np.load(_DATA_PROC / "heritage_reconstructed_profiles.npz", allow_pickle=False)

    # 1. Stone Quarry Bayes Factor Provenance
    stone_samples = json.loads(str(synth_npz["prov_stone_samples_json"]))
    stone_df, stone_summary = classify_stone_quarry(stone_samples, mats)
    stone_df.to_csv(_RESULTS_DIR / "p3_stone_quarry_bayes_factors.csv", index=False)

    # 2. Wood Ring Washboard Micro-Relief & Tree Age A_tree
    wood_samples = json.loads(str(synth_npz["prov_wood_samples_json"]))
    ring_y = np.asarray(synth_npz["prov_wood_ring_y"], dtype=np.float64)
    ring_z = np.asarray(synth_npz["prov_wood_ring_z"], dtype=np.float64)
    wood_df, wood_summary = invert_wood_tree_age(wood_samples, ring_y, ring_z, mats, heritage_npz=herit_npz)
    wood_df.to_csv(_RESULTS_DIR / "p3_wood_ring_tree_age.csv", index=False)

    # 3. 4D Symmetry-Breaking Decoupling across 4 Quadrants (320 records)
    dec_records = json.loads(str(synth_npz["decouple_quadrants_json"]))
    dec_df, dec_summary = evaluate_4d_decoupling(dec_records, mats)
    dec_df.to_csv(_RESULTS_DIR / "p3_4d_regime_decoupling.csv", index=False)

    # 4. Condition-Graded Archaeologist Playbook Matrix
    playbook_df = build_archaeologist_playbook(kit_df)
    playbook_df.to_csv(_RESULTS_DIR / "p3_archaeologist_playbook_matrix.csv", index=False)

    if generate_figures:
        _plot_fig6(
            stone_df=stone_df,
            stone_summary=stone_summary,
            wood_df=wood_df,
            wood_summary=wood_summary,
            out_stem=_FIGURES_DIR / "fig6_material_provenance_wood_rings",
        )
        _plot_fig7(
            dec_df=dec_df,
            dec_summary=dec_summary,
            mats=mats,
            out_stem=_FIGURES_DIR / "fig7_4d_symmetry_breaking_decoupling",
        )

    auc_map = dec_summary["auc_by_quadrant"]
    return {
        "stone_true_quarry_min_ln_bf": stone_summary["min_ln_bf_true_vs_runnerup"],
        "stone_accuracy_pct": stone_summary["accuracy_pct"],
        "pisa_carrara_repair_ln_bf": stone_summary["pisa_carrara_repair_ln_bf"],
        "wood_species_ln_bf": wood_summary["min_ln_bf_species"],
        "wood_oak_A_tree_est_yr": wood_summary["wood_oak_A_tree_est_yr"],
        "wood_pine_A_tree_est_yr": wood_summary["wood_pine_A_tree_est_yr"],
        "wood_washboard_R2": wood_summary["mean_washboard_R2"],
        "decoupling_auc_outdoor_wide": auc_map["outdoor_wide"],
        "decoupling_auc_indoor_wide": auc_map["indoor_wide"],
        "decoupling_auc_outdoor_narrow": auc_map["outdoor_narrow"],
        "decoupling_auc_indoor_narrow": auc_map["indoor_narrow"],
        "decoupling_ci_contraction_mean_pct": dec_summary["mean_ci_contraction_pct"],
        "playbook_scenarios": len(playbook_df),
    }


if __name__ == "__main__":
    summary = run_p3_pipeline(generate_figures=True)
    print("Subproblem 3 Pipeline Complete:")
    print(json.dumps(summary, indent=2))
