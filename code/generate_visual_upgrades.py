"""O-Award Visual Storytelling Upgrade & Targeted Figure Polish for MCM_Second.

Generates two new visual-storytelling hero figures:
  1. figures/fig0_heritage_wear_hero.pdf (editorial stairs + 3D gait schematic)
  2. figures/fig_3d_stair_depressions.pdf (PDE contours + 3D stacked stone steps)

And applies targeted surgical visual polishes (zero numerical drift) to:
  - figures/fig1_surface_reconstruction_tilt.pdf
  - figures/fig2_nonlinear_pde_morphology.pdf
  - figures/fig3_2d_traffic_regimes_inversion.pdf
  - figures/fig5_renovation_changepoint_diagnosis.pdf
  - figures/fig6_material_provenance_wood_rings.pdf
  - figures/fig8_sensitivity_ablation_dashboard.pdf

Strictly reads existing data/raw/*.csv, data/processed/*.npz, and results/*.csv
so all computed metrics in results/all_results_summary.json remain 100% invariant.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import matplotlib.gridspec as gridspec
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource, LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle, Ellipse
from matplotlib.transforms import Affine2D
import numpy as np
import pandas as pd

_CODE_DIR = Path(__file__).resolve().parent
if str(_CODE_DIR) not in sys.path:
    sys.path.insert(0, str(_CODE_DIR))

import common_physics as cp
import plot_style as ps
import problem1_forward_inverse as p1
import problem2_dating_renovation as p2
import problem3_provenance_regime as p3
import sensitivity_analysis as sa

PROJECT_ROOT = _CODE_DIR.parent
DATA_PROC = PROJECT_ROOT / "data" / "processed"
RESULTS_DIR = PROJECT_ROOT / "results"
FIGURES_DIR = PROJECT_ROOT / "figures"
HERO_PNG = FIGURES_DIR / "raw_assets" / "hero_worn_stairs.png"


# ---------------------------------------------------------------------------
# Helper: Clean Isometric Shoe Footprint Patch
# ---------------------------------------------------------------------------

def _draw_shoe_footprint(
    ax: plt.Axes,
    cx: float,
    cy: float,
    angle_deg: float,
    scale: float,
    color: str,
    alpha: float = 0.85,
) -> None:
    """Draw a clean vector sole+heel silhouette rotated on an isometric tread."""
    # Forefoot + heel in local coords
    fore = Ellipse((0.0, 0.28 * scale), width=0.38 * scale, height=0.62 * scale,
                   facecolor=color, edgecolor="#1A1A1A", lw=0.7, alpha=alpha, zorder=6)
    heel = Ellipse((0.0, -0.34 * scale), width=0.30 * scale, height=0.36 * scale,
                   facecolor=color, edgecolor="#1A1A1A", lw=0.7, alpha=alpha, zorder=6)
    tf = Affine2D().rotate_deg(angle_deg).translate(cx, cy) + ax.transData
    fore.set_transform(tf)
    heel.set_transform(tf)
    ax.add_patch(fore)
    ax.add_patch(heel)


# ---------------------------------------------------------------------------
# 1. NEW Figure 0: Heritage Wear Hero + 3D Gait Coordinate Schematic
# ---------------------------------------------------------------------------

def build_fig0_hero() -> Path:
    ps.apply_paper_style(base_size=9.2, grid=False)
    fig = plt.figure(figsize=(7.3, 3.35))
    gs = gridspec.GridSpec(1, 2, figure=fig, width_ratios=[1.08, 1.0],
                           left=0.02, right=0.98, top=0.90, bottom=0.06, wspace=0.08)

    # --- Panel (a): Editorial Medieval Staircase with Vector Callouts ---
    ax_a = fig.add_subplot(gs[0, 0])
    if HERO_PNG.exists():
        img = mpimg.imread(str(HERO_PNG))
        ax_a.imshow(img, aspect="auto")
        h_img, w_img = img.shape[0], img.shape[1]
    else:
        # Fallback synthetic stone rendering
        h_img, w_img = 400, 640
        ax_a.set_facecolor("#EFECE6")

    ax_a.set_xlim(0, w_img)
    ax_a.set_ylim(h_img, 0)
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    for sp in ax_a.spines.values():
        sp.set_edgecolor("#4A4A4A")
        sp.set_linewidth(0.8)

    # Vector callouts over key archaeological regions
    # Unworn Margin next to left wall
    ax_a.annotate(
        r"Unworn Margin ($\Omega_{\mathrm{margin}}$)",
        xy=(0.14 * w_img, 0.78 * h_img),
        xytext=(0.03 * w_img, 0.14 * h_img),
        fontsize=6.8, fontweight="semibold", color="#1B365D",
        bbox=dict(boxstyle="round,pad=0.22", fc="#E8F1F8", ec="#4A7EB3", lw=0.75, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#1B365D", lw=1.0, connectionstyle="arc3,rad=0.12"),
        zorder=8,
    )
    # Concave Wear Trough along center
    ax_a.annotate(
        r"Concave Wear Trough $w(x,y)$",
        xy=(0.51 * w_img, 0.56 * h_img),
        xytext=(0.45 * w_img, 0.11 * h_img),
        fontsize=6.8, fontweight="semibold", color="#8B1E13",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FBEAEA", ec="#C24B4B", lw=0.75, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#8B1E13", lw=1.0),
        zorder=8,
    )
    # Rounded front nosing
    ax_a.annotate(
        r"Rounded Nosing ($y=D$)",
        xy=(0.58 * w_img, 0.75 * h_img),
        xytext=(0.64 * w_img, 0.30 * h_img),
        fontsize=6.8, fontweight="semibold", color="#1B4D3E",
        bbox=dict(boxstyle="round,pad=0.22", fc="#E9F5EE", ec="#3B8E6C", lw=0.75, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#1B4D3E", lw=1.0, connectionstyle="arc3,rad=-0.12"),
        zorder=8,
    )
    # Subtle bottom heritage summary ribbon
    ax_a.text(
        0.50, 0.03,
        "Heritage Benchmarks: Leaning Tower of Pisa · Wells Cathedral · Historic Oak",
        transform=ax_a.transAxes, ha="center", va="bottom", fontsize=6.4, fontweight="semibold",
        color="#FFFFFF",
        bbox=dict(boxstyle="round,pad=0.24", fc="#1B365D", ec="none", alpha=0.88),
        zorder=9,
    )
    ax_a.set_title("(a) Archaeological Staircase Wear Phenomenon", fontsize=9.3, fontweight="bold", pad=6)

    # --- Panel (b): Clean 3D Isometric Step Coordinate & Gait Schematic ---
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_xlim(-0.15, 1.38)
    ax_b.set_ylim(-0.12, 0.96)
    ax_b.set_aspect("equal")
    ax_b.axis("off")

    # Isometric projection helper: u in [0,1] (lateral x), v in [0,1] (depth y), z_off
    def iso(u: float, v: float, z: float = 0.0) -> tuple[float, float]:
        px = 0.05 + 0.86 * u + 0.28 * v
        py = 0.14 + 0.03 * u + 0.56 * v + 0.30 * z
        return px, py

    # Draw dashed reference horizontal plane (showing tilt angle theta_tilt)
    p_h0 = iso(0.0, 0.0, 0.0)
    p_h1 = iso(1.0, 0.0, -0.09)
    p_h2 = iso(1.0, 1.0, -0.09)
    p_h3 = iso(0.0, 1.0, 0.0)

    # Stone step block vertices (slight architectural tilt simulated cleanly)
    # Bottom riser base z=-0.42, top tread z=0
    top_pts = [iso(0, 0, 0), iso(1, 0, 0), iso(1, 1, 0), iso(0, 1, 0)]
    front_pts = [iso(0, 0, -0.40), iso(1, 0, -0.40), iso(1, 0, 0), iso(0, 0, 0)]
    side_pts = [iso(1, 0, -0.40), iso(1, 1, -0.40), iso(1, 1, 0), iso(1, 0, 0)]

    # Front riser (here y=0 is front nosing for viewer clarity, y=1 is back riser root!)
    # Wait: let's match standard front-view convention cleanly:
    # Let v=0 be Front Nosing (y=D) facing viewer, v=1 be Back Riser Root (y=0)!
    # Let's draw a crisp dipped curve along the front nosing v=0!
    u_arr = np.linspace(0, 1, 60)
    dip_front = 0.14 * np.exp(-0.5 * ((u_arr - 0.50) / 0.19) ** 2)
    front_top = [iso(u, 0.0, -d) for u, d in zip(u_arr, dip_front)]
    front_poly = [iso(0, 0, -0.40), iso(1, 0, -0.40)] + list(reversed(front_top))
    ax_b.add_patch(Polygon(front_poly, closed=True, facecolor="#CFC8BC", edgecolor="#3A3A3A", lw=0.95, zorder=2))

    # Right side face
    ax_b.add_patch(Polygon(side_pts, closed=True, facecolor="#B8B0A2", edgecolor="#3A3A3A", lw=0.95, zorder=2))

    # Top tread surface (with curved front edge)
    top_poly = front_top + [iso(1, 1, 0), iso(0, 1, 0)]
    ax_b.add_patch(Polygon(top_poly, closed=True, facecolor="#EBE6DC", edgecolor="#3A3A3A", lw=0.95, zorder=3))

    # Unworn margin strips along left (u in [0, 0.11]) and right (u in [0.89, 1.0]) + riser root (v in [0.90, 1.0])
    left_strip = [iso(0, 0, 0), iso(0.11, 0, 0), iso(0.11, 1, 0), iso(0, 1, 0)]
    right_strip = [iso(0.89, 0, 0), iso(1.0, 0, 0), iso(1.0, 1, 0), iso(0.89, 1, 0)]
    back_strip = [iso(0, 0.88, 0), iso(1.0, 0.88, 0), iso(1.0, 1.0, 0), iso(0, 1.0, 0)]
    for stp in (left_strip, right_strip, back_strip):
        ax_b.add_patch(Polygon(stp, closed=True, facecolor="#4DBBD5", alpha=0.22, edgecolor="#3C5488", lw=0.55, ls="--", zorder=3.5))

    # Back riser wall rising at v=1
    back_wall = [iso(0, 1, 0), iso(1, 1, 0), iso(1, 1, 0.36), iso(0, 1, 0.36)]
    ax_b.add_patch(Polygon(back_wall, closed=True, facecolor="#DDD7CC", edgecolor="#3A3A3A", lw=0.85, zorder=1.8))

    # Concentric wear bowl contours on top surface
    t_ang = np.linspace(0, 2 * np.pi, 80)
    for r_u, r_v, col_c, alp in [(0.26, 0.33, "#F39B7F", 0.38), (0.18, 0.23, "#E64B35", 0.48), (0.10, 0.13, "#B22222", 0.58)]:
        cx_c, cy_c = 0.50, 0.34
        pts_c = [iso(cx_c + r_u * np.cos(a), cy_c + r_v * np.sin(a), -0.02) for a in t_ang]
        ax_b.add_patch(Polygon(pts_c, closed=True, facecolor=col_c, alpha=alp, edgecolor="#8B1E13", lw=0.45, zorder=4))

    # Dashed original sharp front nosing reference line (v=0, z=0)
    p_n0, p_n1 = iso(0, 0, 0), iso(1, 0, 0)
    ax_b.plot([p_n0[0], p_n1[0]], [p_n0[1], p_n1[1]], color="#1B365D", lw=0.95, ls="--", zorder=4.5)

    # Footprints: Ascent (mid-tread v=0.50, u=0.63) vs Descent (near nosing v=0.22, u=0.38)
    pa_x, pa_y = iso(0.64, 0.52, 0.01)
    pd_x, pd_y = iso(0.36, 0.20, -0.04)
    _draw_shoe_footprint(ax_b, pa_x, pa_y, angle_deg=-24, scale=0.14, color="#00A087", alpha=0.90)
    _draw_shoe_footprint(ax_b, pd_x, pd_y, angle_deg=155, scale=0.14, color="#E64B35", alpha=0.90)

    # Gait force arrows + concise callouts
    ax_b.annotate(
        "Ascent (Mid-tread)\n1.15 BW · 1.30 J",
        xy=(pa_x + 0.03, pa_y + 0.04),
        xytext=(0.86, 0.80),
        fontsize=6.6, fontweight="semibold", color="#006D5B",
        bbox=dict(boxstyle="round,pad=0.20", fc="#E9F5EE", ec="#00A087", lw=0.75),
        arrowprops=dict(arrowstyle="->", color="#00A087", lw=1.1),
        zorder=9,
    )
    ax_b.annotate(
        "Descent (Nosing)\n1.45 BW · 3.61 J (2.76x)",
        xy=(pd_x - 0.02, pd_y - 0.03),
        xytext=(-0.13, 0.72),
        fontsize=6.6, fontweight="semibold", color="#B22222",
        bbox=dict(boxstyle="round,pad=0.20", fc="#FBEAEA", ec="#E64B35", lw=0.75),
        arrowprops=dict(arrowstyle="->", color="#E64B35", lw=1.1),
        zorder=9,
    )

    # Unworn margin label
    pm_x, pm_y = iso(0.05, 0.50, 0.0)
    ax_b.annotate(
        r"$\Omega_{\mathrm{margin}}$ ($w_{\mathrm{edge}}$)",
        xy=(pm_x, pm_y),
        xytext=(-0.13, 0.36),
        fontsize=6.5, fontweight="semibold", color="#3C5488",
        bbox=dict(boxstyle="round,pad=0.18", fc="#E8F1F8", ec="#4A7EB3", lw=0.65),
        arrowprops=dict(arrowstyle="->", color="#3C5488", lw=0.85),
        zorder=9,
    )

    # Dimension annotations: Width W, Depth D, Riser R, Tilt theta
    p_w0, p_w1 = iso(0.0, 0.0, -0.45), iso(1.0, 0.0, -0.45)
    ax_b.annotate("", xy=p_w1, xytext=p_w0, arrowprops=dict(arrowstyle="<->", color="#333333", lw=0.85))
    ax_b.text(0.5 * (p_w0[0] + p_w1[0]), p_w0[1] - 0.055, "Width $W$ (Lateral $x$)",
              ha="center", va="top", fontsize=6.8, color="#1A1A1A")

    p_d0, p_d1 = iso(1.06, 0.0, 0.0), iso(1.06, 1.0, 0.0)
    ax_b.annotate("", xy=p_d1, xytext=p_d0, arrowprops=dict(arrowstyle="<->", color="#333333", lw=0.85))
    ax_b.text(1.13, 0.36, "Depth $D$\n(Long. $y$)", ha="left", va="center", fontsize=6.7, color="#1A1A1A")

    # Coordinate triad at bottom-left
    ox, oy = -0.06, 0.03
    ax_b.annotate("", xy=(ox + 0.14, oy + 0.005), xytext=(ox, oy), arrowprops=dict(arrowstyle="->", color="#1B365D", lw=1.0))
    ax_b.annotate("", xy=(ox + 0.06, oy + 0.12), xytext=(ox, oy), arrowprops=dict(arrowstyle="->", color="#1B365D", lw=1.0))
    ax_b.annotate("", xy=(ox, oy + 0.15), xytext=(ox, oy), arrowprops=dict(arrowstyle="->", color="#1B365D", lw=1.0))
    ax_b.text(ox + 0.15, oy, "$x$", fontsize=7.0, fontweight="bold", color="#1B365D")
    ax_b.text(ox + 0.07, oy + 0.12, "$y$", fontsize=7.0, fontweight="bold", color="#1B365D")
    ax_b.text(ox - 0.03, oy + 0.15, "$z$", fontsize=7.0, fontweight="bold", color="#1B365D")

    ax_b.set_title("(b) Step Coordinate Frame & Gait Asymmetry", fontsize=9.3, fontweight="bold", pad=6)

    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig0_heritage_wear_hero", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# 2. NEW Figure: 3D Stacked Staircase Depressions & PDE Contours
# ---------------------------------------------------------------------------

def _render_stacked_3steps(
    ax: Any,
    X: np.ndarray,
    Y: np.ndarray,
    w_m: np.ndarray,
    regime: str,
) -> None:
    """Render 3 realistic stacked stone steps directly from exact PDE wear field w_m."""
    ny, nx = w_m.shape
    W = float(X[0, -1])
    D = float(Y[-1, 0])
    R_step = 0.18  # riser height in m

    # Normalize wear visual relief cleanly (exaggerate vertical scale mildly for crisp 3D legibility)
    w_max = max(float(w_m.max()), 1e-6)
    w_vis = (w_m / w_max) * 0.072  # 7.2 cm visual scoop relief on 18 cm riser height

    # Stone warm-limestone custom colormap (cream flat margin -> weathered dark taupe deep groove)
    stone_cmap = LinearSegmentedColormap.from_list(
        "limestone_wear",
        ["#E6E0D4", "#CFC6B6", "#AFA392", "#877B6C", "#665B4F"],
    )
    ls = LightSource(azdeg=310, altdeg=46)

    # Vertical riser resolution
    nz_r = 6
    x_1d = X[0, :]
    w_front = w_vis[-1, :]  # wear at front nosing y = D

    for k_step in range(3):
        # k_step = 0 (bottom), 1 (middle), 2 (top)
        y_off = k_step * (D * 0.96)
        z_base = k_step * R_step

        # Top tread surface: Z = z_base + R_step - w_vis
        Z_top = (z_base + R_step) - w_vis
        Y_top = Y + y_off

        # Color top surface by normalized wear depth + LightSource shading
        norm_wear = np.clip(w_vis / 0.072, 0.0, 1.0)
        rgb_top = ls.shade(norm_wear, cmap=stone_cmap, blend_mode="soft", vert_exag=2.5)
        ax.plot_surface(
            X, Y_top, Z_top,
            facecolors=rgb_top,
            rstride=1, cstride=2,
            linewidth=0, antialiased=True, shade=False, zorder=2 + k_step,
        )

        # Front riser surface at y = D + y_off: from z_base to z_base + R_step - w_front
        Xr = np.tile(x_1d, (nz_r, 1))
        Yr = np.full_like(Xr, D + y_off)
        t_v = np.linspace(0.0, 1.0, nz_r)[:, None]
        Zr = z_base + t_v * (R_step - w_front[None, :])
        riser_col = np.full((nz_r, nx, 4), [0.76, 0.72, 0.65, 1.0])
        # Slight vertical shadow gradient under nosing
        for r_i in range(nz_r):
            shade_f = 0.88 + 0.10 * (r_i / max(nz_r - 1, 1))
            riser_col[r_i, :, :3] *= shade_f
        ax.plot_surface(
            Xr, Yr, Zr,
            facecolors=riser_col,
            rstride=1, cstride=2,
            linewidth=0, antialiased=True, shade=False, zorder=2 + k_step,
        )

        # Crisp front nosing rim curve
        ax.plot(x_1d, np.full_like(x_1d, D + y_off), (z_base + R_step) - w_front,
                color="#4A4238", lw=0.85, zorder=10 + k_step)

        # Side cut face at x = W for clean solid block appearance
        Ys = np.tile(Y[:, -1], (nz_r, 1)) + y_off
        Xs = np.full_like(Ys, W)
        Zs = z_base + t_v * (R_step - w_vis[:, -1][None, :])
        side_col = np.full((nz_r, ny, 4), [0.68, 0.64, 0.58, 1.0])
        ax.plot_surface(Xs, Ys, Zs, facecolors=side_col, linewidth=0, shade=False)

    # Bold directional footfall arrows hovering above the 3 stacked steps
    arrow_specs: list[tuple[float, float, int, str, str]] = []
    if regime == "single":
        # Centered arrows pointing down onto steps
        for k in (0, 1, 2):
            arrow_specs.append((0.50 * W, 0.60 * D + k * D * 0.96, k, "#B22222", "down"))
    elif regime == "parallel":
        # Twin symmetric columns
        for k in (0, 1, 2):
            arrow_specs.append((0.32 * W, 0.62 * D + k * D * 0.96, k, "#3C5488", "down"))
            arrow_specs.append((0.68 * W, 0.62 * D + k * D * 0.96, k, "#3C5488", "down"))
    else:
        # Bidirectional counterflow: left lane Descent (near nosing, crimson), right lane Ascent (mid-tread, teal)
        for k in (0, 1, 2):
            arrow_specs.append((0.32 * W, 0.77 * D + k * D * 0.96, k, "#E64B35", "down"))
            arrow_specs.append((0.68 * W, 0.50 * D + k * D * 0.96, k, "#00A087", "up"))

    for ax_x, ay_y, k_s, col_a, dir_a in arrow_specs:
        z_surf = (k_s + 1) * R_step - 0.01
        if dir_a == "down":
            ax.quiver(ax_x, ay_y, z_surf + 0.25, 0.0, 0.0, -0.20,
                      color=col_a, lw=2.3, arrow_length_ratio=0.44, zorder=25)
        else:
            ax.quiver(ax_x, ay_y, z_surf + 0.05, 0.0, 0.0, 0.20,
                      color=col_a, lw=2.3, arrow_length_ratio=0.44, zorder=25)

    ax.view_init(elev=27, azim=-112)
    ax.set_xlim(0.0, W)
    ax.set_ylim(0.0, 3.0 * D)
    ax.set_zlim(0.0, 3.0 * R_step + 0.26)
    ax.set_box_aspect((W, 2.8 * D, 2.4 * R_step))
    ax.set_axis_off()


def build_fig_3d_depressions() -> Path:
    ps.apply_paper_style(base_size=9.0, grid=False)
    syn = np.load(DATA_PROC / "synthetic_benchmark_suite.npz", allow_pickle=False)

    fig = plt.figure(figsize=(7.4, 4.9))
    gs = gridspec.GridSpec(2, 3, figure=fig, height_ratios=[0.95, 1.15],
                           left=0.06, right=0.98, top=0.93, bottom=0.03, hspace=0.22, wspace=0.22)

    cases = [
        ("traffic_regime1_single_tidal", "(a) Single-File U-Trough ($m=1$)", "(d) 3D Single-File Sculpture", "single", r"$\mathcal{I}_{\mathrm{cnt}}=0.00$"),
        ("traffic_regime2_parallel_same", "(b) Dual Parallel W-Trough ($m=2$)", "(e) 3D Dual-Parallel Sculpture", "parallel", r"$\mathcal{I}_{\mathrm{cnt}}=0.00$"),
        ("traffic_regime3_counterflow_2d", r"(c) 2D Counterflow ($m=2, \zeta>0$)", "(f) 3D Counterflow Sculpture", "counter", r"$\mathcal{I}_{\mathrm{cnt}}=-0.21$"),
    ]

    for col_i, (prefix, ttl_top, ttl_bot, reg_tag, badge_txt) in enumerate(cases):
        X = syn[f"{prefix}_X"]
        Y = syn[f"{prefix}_Y"]
        w_m = np.mean(syn[f"{prefix}_w_true"], axis=0)
        W_cm = float(X[0, -1]) * 1e2
        D_cm = float(Y[-1, 0]) * 1e2

        # Top contour map
        ax_top = fig.add_subplot(gs[0, col_i])
        im = ax_top.contourf(X * 1e2, Y * 1e2, w_m * 1e3, levels=20, cmap="YlOrRd")
        cb = fig.colorbar(im, ax=ax_top, pad=0.02, shrink=0.92)
        cb.ax.tick_params(labelsize=6.8)
        if col_i == 2:
            cb.set_label("Wear (mm)", fontsize=7.6)

        if reg_tag == "single":
            ax_top.annotate("", xy=(0.50 * W_cm, 0.85 * D_cm), xytext=(0.50 * W_cm, 0.35 * D_cm),
                            arrowprops=dict(arrowstyle="<->", color="#1B365D", lw=1.3))
        elif reg_tag == "parallel":
            ax_top.axvline(0.50 * W_cm, color="#555555", lw=0.8, ls="--")
            ax_top.annotate("", xy=(0.32 * W_cm, 0.86 * D_cm), xytext=(0.32 * W_cm, 0.38 * D_cm),
                            arrowprops=dict(arrowstyle="<->", color="#3C5488", lw=1.2))
            ax_top.annotate("", xy=(0.68 * W_cm, 0.86 * D_cm), xytext=(0.68 * W_cm, 0.38 * D_cm),
                            arrowprops=dict(arrowstyle="<->", color="#3C5488", lw=1.2))
        else:
            ax_top.axvline(0.50 * W_cm, color="#555555", lw=0.8, ls="--")
            ax_top.annotate("", xy=(0.32 * W_cm, 0.90 * D_cm), xytext=(0.32 * W_cm, 0.56 * D_cm),
                            arrowprops=dict(arrowstyle="->", color="#E64B35", lw=1.5))
            ax_top.text(0.32 * W_cm, 0.44 * D_cm, "Down", color="#B22222", ha="center", va="center",
                        fontsize=6.5, fontweight="bold", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82))
            ax_top.annotate("", xy=(0.68 * W_cm, 0.42 * D_cm), xytext=(0.68 * W_cm, 0.74 * D_cm),
                            arrowprops=dict(arrowstyle="->", color="#00A087", lw=1.5))
            ax_top.text(0.68 * W_cm, 0.83 * D_cm, "Up", color="#006D5B", ha="center", va="center",
                        fontsize=6.5, fontweight="bold", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82))

        ax_top.text(0.96, 0.07, badge_txt, transform=ax_top.transAxes, ha="right", va="bottom",
                    fontsize=6.6, fontweight="bold", color="#1A1A1A",
                    bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#444444", lw=0.6, alpha=0.90))
        ps.polish_axes(ax_top, xlabel="Lateral $x$ (cm)", ylabel="Long. $y$ (cm)" if col_i == 0 else None,
                       title=ttl_top, grid_axis="none")
        ax_top.title.set_fontsize(8.4)

        # Bottom 3D stacked step sculpture
        ax_bot = fig.add_subplot(gs[1, col_i], projection="3d")
        _render_stacked_3steps(ax_bot, X, Y, w_m, reg_tag)
        ax_bot.set_title(ttl_bot, fontsize=8.4, fontweight="semibold", pad=2)
        if reg_tag == "counter":
            ax_bot.text2D(0.06, 0.04, "Red ↓: Descent (Nosing)   Teal ↑: Ascent (Mid)",
                          transform=ax_bot.transAxes, fontsize=6.2, fontweight="semibold", color="#1A1A1A",
                          bbox=dict(boxstyle="round,pad=0.16", fc="#FDF0E6", ec="#D47A3A", lw=0.55))

    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig_3d_stair_depressions", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# 3. Surgical Polish of Existing Data Figures (fig1, fig2, fig3, fig5, fig6, fig8)
# ---------------------------------------------------------------------------

def polish_fig1() -> Path:
    df_tilt = pd.read_csv(RESULTS_DIR / "p1_tilt_reconstruction_metrics.csv")
    syn_data = dict(np.load(DATA_PROC / "synthetic_benchmark_suite.npz", allow_pickle=False))
    her_data = dict(np.load(DATA_PROC / "heritage_reconstructed_profiles.npz", allow_pickle=False))
    _, tilt_art = p1.run_tilt_reconstruction(syn_data, her_data)

    colors = ps.apply_paper_style(base_size=9.5, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 4.95), constrained_layout=True)

    X, Y = tilt_art["pisa_X"], tilt_art["pisa_Y"]
    z_raw = tilt_art["pisa_z_raw0"]
    rec = tilt_art["pisa_step0_rec"]
    w_true = tilt_art["pisa_w_true0"]
    geom = tilt_art["pisa_geom"]
    margin = p1._compute_margin_mask(X, Y, geom)
    w_edge_true = float(np.median(w_true[margin]))
    w_mech_true = np.maximum(0.0, w_true - w_edge_true)

    ax = axes[0, 0]
    im_a = ax.contourf(X * 1e2, Y * 1e2, z_raw * 1e3, levels=22, cmap="cividis")
    delta_x = min(cp.WALL_MIN_CLEARANCE_M, 0.07 * geom.W_m) * 1e2
    W_cm, D_cm = geom.W_m * 1e2, geom.D_m * 1e2
    ax.add_patch(Rectangle((0, 0), delta_x, D_cm, fill=False, ec="#E64B35", lw=1.2, ls="--"))
    ax.add_patch(Rectangle((W_cm - delta_x, 0), delta_x, D_cm, fill=False, ec="#E64B35", lw=1.2, ls="--"))
    ax.add_patch(Rectangle((0, 0), W_cm, 3.0, fill=False, ec="#E64B35", lw=1.2, ls="--"))
    ax.text(W_cm * 0.5, 1.4, r"$\Omega_{\mathrm{margin}}$ (unworn)", color="#E64B35", ha="center", va="center",
            fontsize=7.3, fontweight="bold", bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.88))
    cb_a = fig.colorbar(im_a, ax=ax, pad=0.02, shrink=0.92)
    cb_a.set_label(r"Raw Elevation $z_{\mathrm{raw}}$ (mm)", fontsize=8.3)
    cb_a.ax.tick_params(labelsize=7.8)
    ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Longitudinal $y$ (cm)", title=r"Pisa Raw SfM Surface ($4.5^\circ$ Tilt)", grid_axis="none")

    ax = axes[0, 1]
    w_obs_mm = rec["w_obs"] * 1e3
    im_b = ax.contourf(X * 1e2, Y * 1e2, w_obs_mm, levels=22, cmap="YlOrRd")
    cb_b = fig.colorbar(im_b, ax=ax, pad=0.02, shrink=0.92)
    cb_b.set_label(r"Net Wear $w_{\mathrm{obs}}$ (mm)", fontsize=8.3)
    cb_b.ax.tick_params(labelsize=7.8)
    ax.annotate(
        f"Tilt est: {rec['tilt_deg']:.2f}$^\\circ$\n$w_{{\\max}}$ = {w_obs_mm.max():.1f} mm",
        xy=(W_cm * 0.44, D_cm * 0.66), xytext=(W_cm * 0.54, D_cm * 0.22),
        fontsize=7.6, color="#1A1A1A",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#333333", lw=0.7, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=0.85),
    )
    ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Longitudinal $y$ (cm)", title="RANSAC+Huber Net Wear Field", grid_axis="none")

    # (c) Add soft warm stone fill emphasizing the net concave depression vs false baseline
    ax = axes[1, 0]
    j_cut = int(np.argmin(np.abs(Y[:, 0] - 0.65 * geom.D_m)))
    x_cm = X[0, :] * 1e2
    z_level = float(np.percentile(z_raw[margin], 98.0))
    w_level_mm = np.maximum(0.0, z_level - z_raw[j_cut, :]) * 1e3
    w_true_cut = w_mech_true[j_cut, :] * 1e3
    w_est_cut = rec["w_obs"][j_cut, :] * 1e3
    ax.fill_between(x_cm, 0.0, w_true_cut, color="#D8CFC2", alpha=0.55)
    ax.fill_between(x_cm, w_est_cut, w_level_mm, color=colors[0], alpha=0.08)
    ax.plot(x_cm, w_true_cut, color=colors[3], lw=2.0, ls="-", label="True Net Wear")
    ax.plot(x_cm, w_est_cut, color=colors[2], lw=1.6, ls="--", label="RANSAC+Huber Est.")
    ax.plot(x_cm, w_level_mm, color=colors[0], lw=1.5, ls="-.", label="Naive Level Baseline")
    ax.set_ylim(-3.0, 96.0)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2)
    ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Wear Depth at $y=0.65D$ (mm)", title="Cross-Sectional Profile Distortion")

    # (d) Raised ylim so 902% label is completely clear of legend!
    ax = axes[1, 1]
    sel_ids = ["tilt_4p5deg_sigma025mm", "tilt_4p5deg_sigma050mm", "regime3_counterflow_2d", "pisa_tower", "wells_cathedral_lower"]
    labels = ["Syn. 4.5$^\\circ$\n(0.25 mm)", "Syn. 4.5$^\\circ$\n(0.50 mm)", "Syn. Counter\n(0.8$^\\circ$)", "Heritage:\nPisa", "Heritage:\nWells Low"]
    sub = df_tilt.set_index("case_id").loc[sel_ids]
    x_idx = np.arange(len(sel_ids))
    w_bar = 0.36
    ax.bar(x_idx - w_bar / 2, sub["ransac_rel_err_pct"], width=w_bar, color=colors[2], edgecolor="#1A1A1A", lw=0.6, label="RANSAC+Huber")
    ax.bar(x_idx + w_bar / 2, sub["level_rel_err_pct"], width=w_bar, color=colors[0], edgecolor="#1A1A1A", lw=0.6, hatch="///", label="Naive Level Datum")
    ax.set_yscale("log")
    ax.set_ylim(0.04, 16000.0)
    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels, fontsize=7.3)
    for i, (rv, lv) in enumerate(zip(sub["ransac_rel_err_pct"], sub["level_rel_err_pct"])):
        ax.text(i - w_bar / 2, rv * 1.30, f"{rv:.1f}%", ha="center", va="bottom", fontsize=6.7, color="#1A1A1A")
        ax.text(i + w_bar / 2, lv * 1.22, f"{lv:.0f}%", ha="center", va="bottom", fontsize=6.7, color="#B22222", fontweight="semibold")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=7.0)
    ps.polish_axes(ax, ylabel="Volume Relative Error (%)", title="Tilt Removal Accuracy (Log Scale)", grid_axis="y")

    ps.add_panel_labels(axes, loc=(-0.16, 1.10), fontsize=10.5)
    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig1_surface_reconstruction_tilt", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def polish_fig2() -> Path:
    df_conv = pd.read_csv(RESULTS_DIR / "p1_pde_convergence.csv")
    mats = cp.load_material_library()
    gait = cp.load_gait_params()
    _, conv_art = p1.run_pde_convergence(mats, gait)

    colors = ps.apply_paper_style(base_size=9.5, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 4.95), constrained_layout=True)

    geom = conv_art["geom"]
    mat = conv_art["mat"]
    res_nl = conv_art["res_nl_81"]
    res_lin = conv_art["res_lin_81"]
    y = res_nl.Y[:, 0]
    y_frac = y / geom.D_m

    # (a) Asymmetric gait kernels
    ax = axes[0, 0]
    g_up, g_dn, W_up, W_dn = cp._build_longitudinal_work_kernels(y, geom, gait)
    f_up, f_dn = (W_up * g_up) / 1e3, (W_dn * g_dn) / 1e3
    f_mix = 0.5 * f_up + 0.5 * f_dn
    ax.plot(y_frac, f_up, color=colors[1], lw=1.9, ls="--", label=r"Ascent ($W_{\mathrm{up}}=1.30$ J)")
    ax.plot(y_frac, f_dn, color=colors[0], lw=2.0, ls="-", label=r"Descent ($W_{\mathrm{down}}=3.61$ J)")
    ax.plot(y_frac, f_mix, color=colors[3], lw=1.6, ls="-.", label=r"Symmetric 50/50 Mix")
    ax.axvline(0.53, color=colors[1], lw=0.8, ls=":", alpha=0.8)
    ax.axvline(0.77, color=colors[0], lw=0.8, ls=":", alpha=0.8)
    ax.set_ylim(-0.002, 0.042)
    ax.annotate("2.76$\\times$ work\n& nosing scuff", xy=(0.76, f_dn.max() * 0.62), xytext=(0.04, 0.017),
                fontsize=7.1, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#CCCCCC", alpha=0.92),
                arrowprops=dict(arrowstyle="->", color="#333333", lw=0.85))
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=6.9)
    ps.polish_axes(ax, xlabel="Normalized Tread Depth $y/D$", ylabel="Frictional Work Density (kJ/m)", title="Asymmetric Ascent vs. Descent Kernels")

    # (b) Physical carved stone step cross-section (downward surface height z = -w!)
    ax = axes[0, 1]
    i_peak = int(np.argmax(np.max(res_nl.w, axis=0)))
    z_nl = -res_nl.w[:, i_peak] * 1e3
    z_lin = -res_lin.w[:, i_peak] * 1e3
    # Solid stone step body below the nonlinear worn profile
    ax.fill_between(y_frac, -68.0, z_nl, color="#D8D2C5", alpha=0.72, zorder=1)
    # Original sharp unworn stone block outline (top z=0, vertical riser at y/D=1)
    ax.plot([0.0, 1.0, 1.0], [0.0, 0.0, -68.0], color="#444444", lw=1.2, ls=":", label="Original Unworn Step (90$^\\circ$ Nosing)")
    ax.fill_between(y_frac, z_lin, z_nl, color=colors[0], alpha=0.14, zorder=2)
    ax.plot(y_frac, z_nl, color=colors[2], lw=2.1, ls="-", label="Nonlinear PDE (Flattened + Rounded)", zorder=4)
    ax.plot(y_frac, z_lin, color=colors[0], lw=1.7, ls="--", label=r"Linear Ablation ($\beta_w=0, \nu_{\mathrm{edge}}=0$)", zorder=3)
    ax.axhline(-25.0, color="#666666", lw=0.85, ls="-.", alpha=0.8)
    ax.text(0.03, -23.0, r"$w_{\mathrm{crit}}=25$ mm threshold", fontsize=6.5, color="#444444")
    ax.annotate("Flattened bowl &\nrounded nosing", xy=(0.86, z_nl[int(0.86 * len(y))]), xytext=(0.04, -56.0),
                fontsize=7.0, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#333333", alpha=0.94),
                arrowprops=dict(arrowstyle="->", color="#333333", lw=0.85), zorder=5)
    ax.set_xlim(0.0, 1.04)
    ax.set_ylim(-68.0, 14.0)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=True, framealpha=0.94, fontsize=6.4)
    # Put legend cleanly at top above z=0? Actually z in [0, 14] is empty above stone! Wait: let's check space:
    ax.set_ylim(-68.0, 26.0)
    ax.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.5)
    ps.polish_axes(ax, xlabel="Normalized Tread Depth $y/D$", ylabel="Step Surface Elevation $z=-w$ (mm)", title="Carved Step Cross-Section & Nosing Rounding")

    # (c) Temporal evolution
    ax = axes[1, 0]
    times = np.array([50.0, 150.0, 300.0, 450.0, 650.0])
    wmax_nl, wmax_lin, kap_nl = [], [], []
    for t_yr in times:
        tr_t = cp.TrafficParams(N_total=4.2e7 * (t_yr / 650.0), alpha_up=0.50, m=1, pi=(1.0,), zeta=0.0, q_inst=350.0)
        rn = cp.solve_stair_wear_pde(geom, mat, gait, tr_t, T_stair_yr=t_yr, n_time_steps=50, nx=41, ny=21, enable_nonlinear=True)
        rl = cp.solve_stair_wear_pde(geom, mat, gait, tr_t, T_stair_yr=t_yr, n_time_steps=50, nx=41, ny=21, enable_nonlinear=False)
        wmax_nl.append(rn.max_depth_m * 1e3)
        wmax_lin.append(rl.max_depth_m * 1e3)
        kap_nl.append(rn.nosing_kappa_inv_m)
    ax.plot(times, wmax_nl, color=colors[2], lw=1.9, marker="o", ms=4.5, label=r"$w_{\max}$ Nonlinear PDE")
    ax.plot(times, wmax_lin, color=colors[0], lw=1.7, ls="--", marker="s", ms=4.0, label=r"$w_{\max}$ Linear Ablation")
    ax.set_ylim(0.0, 74.0)
    ax2 = ax.twinx()
    ax2.plot(times, kap_nl, color=colors[3], lw=1.6, ls="-.", marker="^", ms=4.0, label=r"$\kappa_{\mathrm{nosing}}$ Nonlinear")
    ax2.set_ylim(0.0, 4.7)
    ax2.spines["top"].set_visible(False)
    ax2.set_ylabel(r"Nosing Curvature $\kappa_{\mathrm{nosing}}$ ($\mathrm{m}^{-1}$)", fontsize=8.4, color=colors[3])
    ax2.tick_params(axis="y", colors=colors[3], labelsize=7.8)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, framealpha=0.94, fontsize=6.7)
    ps.polish_axes(ax, xlabel="Service Time $t$ (years)", ylabel=r"Max Groove Depth $w_{\max}$ (mm)", title="Shallow-Linear Limit to Deep Divergence")

    # (d) Grid convergence
    ax = axes[1, 1]
    grid_styles = {
        (41, 21): (colors[0], "o", "--", r"41$\times$21 Grid"),
        (81, 41): (colors[2], "s", "-", r"81$\times$41 Grid (Baseline)"),
        (161, 81): (colors[3], "^", "-.", r"161$\times$81 Grid"),
    }
    for (nx_g, ny_g), (col, mk, ls, lbl) in grid_styles.items():
        sub = df_conv[(df_conv["nx"] == nx_g) & (df_conv["ny"] == ny_g)].sort_values("n_time_steps")
        vals = np.maximum(sub["rel_diff_vs_finest_pct"].to_numpy(), 1e-3)
        ax.plot(sub["n_time_steps"], vals, color=col, marker=mk, ls=ls, lw=1.8, ms=5, label=lbl)
    ax.axhline(0.5, color="#B22222", lw=1.1, ls=":", label=r"Gate $G_{1,\mathrm{GRID}}$ (0.5%)")
    ax.set_xticks([50, 100, 200])
    ax.set_ylim(-0.04, 0.85)
    dev_81 = float(df_conv[(df_conv["nx"] == 81) & (df_conv["ny"] == 41) & (df_conv["n_time_steps"] == 100)]["rel_diff_vs_finest_pct"].iloc[0])
    ax.annotate(f"(81$\\times$41, $N_t$=100):\n{dev_81:.3f}% < 0.5%", xy=(100, dev_81), xytext=(110, 0.28),
                fontsize=7.2, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#333333", alpha=0.92),
                arrowprops=dict(arrowstyle="->", color="#333333", lw=0.85))
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=6.8)
    ps.polish_axes(ax, xlabel="Time Steps $N_t$", ylabel="L2 Field Dev. vs. Finest (%)", title="Spatial & Temporal Grid Convergence")

    ps.add_panel_labels(axes, loc=(-0.16, 1.10), fontsize=10.5)
    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig2_nonlinear_pde_morphology", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def polish_fig3() -> Path:
    df_inv = pd.read_csv(RESULTS_DIR / "p1_traffic_inversion_results.csv")
    df_abl = pd.read_csv(RESULTS_DIR / "p1_ablation_2d_vs_1d.csv")
    syn_data = dict(np.load(DATA_PROC / "synthetic_benchmark_suite.npz", allow_pickle=False))

    colors = ps.apply_paper_style(base_size=9.2, grid=True)
    fig, axes = plt.subplots(2, 3, figsize=(7.4, 4.75), constrained_layout=True)

    regime_keys = [
        ("regime1_single_tidal", "(a) Regime I: Single-File Tidal"),
        ("regime2_parallel_same", "(b) Regime II: Dual Same-Dir"),
        ("regime3_counterflow_2d", "(c) Regime III: 2D Counterflow"),
        ("regime4_wide_crowd", "(d) Regime IV: Wide Multi-Lane"),
    ]
    panel_positions = [(0, 0), (0, 1), (0, 2), (1, 0)]

    for (rid, ttl), (r_i, c_i) in zip(regime_keys, panel_positions):
        ax = axes[r_i, c_i]
        prefix = f"traffic_{rid}"
        X, Y = syn_data[f"{prefix}_X"], syn_data[f"{prefix}_Y"]
        w_bar = np.mean(syn_data[f"{prefix}_w_true"], axis=0)
        meta = json.loads(str(syn_data[f"{prefix}_meta_json"]))
        geom = cp.StairGeometry(W_m=float(meta["W_m"]), D_m=float(meta["D_m"]))
        W_cm, D_cm = geom.W_m * 1e2, geom.D_m * 1e2

        im = ax.contourf(X * 1e2, Y * 1e2, w_bar * 1e3, levels=18, cmap="YlOrRd")
        cb = fig.colorbar(im, ax=ax, pad=0.02, shrink=0.90)
        cb.ax.tick_params(labelsize=7.0)
        if c_i == 2 or (r_i == 1 and c_i == 0):
            cb.set_label("Wear (mm)", fontsize=7.6)

        # Crisp directional arrows & lane dividers for instant 5-second readability
        if rid == "regime1_single_tidal":
            ax.annotate("", xy=(0.50 * W_cm, 0.88 * D_cm), xytext=(0.50 * W_cm, 0.34 * D_cm),
                        arrowprops=dict(arrowstyle="<->", color="#1B365D", lw=1.25))
        elif rid == "regime2_parallel_same":
            ax.axvline(0.50 * W_cm, color="#555555", lw=0.8, ls="--")
            for xf in (0.32, 0.68):
                ax.annotate("", xy=(xf * W_cm, 0.88 * D_cm), xytext=(xf * W_cm, 0.42 * D_cm),
                            arrowprops=dict(arrowstyle="<->", color="#3C5488", lw=1.15))
        elif rid == "regime3_counterflow_2d":
            ax.axvline(0.50 * W_cm, color="#555555", lw=0.8, ls="--")
            _, info_r3 = cp.extract_sufficient_stats(X, Y, w_bar, geom)
            ax.plot(0.32 * W_cm, info_r3["y_bar_L_m"] * 1e2, marker="v", color="#3C5488", ms=6.0, mec="white", mew=0.7)
            ax.plot(0.68 * W_cm, info_r3["y_bar_R_m"] * 1e2, marker="^", color="#00A087", ms=6.0, mec="white", mew=0.7)
            ax.annotate("", xy=(0.32 * W_cm, 0.92 * D_cm), xytext=(0.32 * W_cm, 0.56 * D_cm),
                        arrowprops=dict(arrowstyle="->", color="#1B365D", lw=1.3))
            ax.annotate("", xy=(0.68 * W_cm, 0.38 * D_cm), xytext=(0.68 * W_cm, 0.72 * D_cm),
                        arrowprops=dict(arrowstyle="->", color="#00796B", lw=1.3))
            ax.text(0.50 * W_cm, 0.16 * D_cm, f"$\\mathcal{{I}}_{{\\mathrm{{cnt}}}}$={info_r3['I_counter']:.2f}",
                    ha="center", va="center", fontsize=6.8, fontweight="bold", color="#1A1A1A",
                    bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#333333", alpha=0.92))
        elif rid == "regime4_wide_crowd":
            for xf in (0.33, 0.67):
                ax.axvline(xf * W_cm, color="#555555", lw=0.7, ls=":")
            for xf in (0.24, 0.50, 0.76):
                ax.annotate("", xy=(xf * W_cm, 0.88 * D_cm), xytext=(xf * W_cm, 0.44 * D_cm),
                            arrowprops=dict(arrowstyle="<->", color="#3C5488", lw=1.0))

        ps.polish_axes(ax, xlabel="Lateral $x$ (cm)", ylabel="Long. $y$ (cm)", title=ttl, grid_axis="none")

    # (e) 2D vs 1D separation
    ax = axes[1, 1]
    sub_eq = df_abl.copy()
    is_cf = sub_eq["true_regime"] == "regime3_counterflow_2d"
    is_par = sub_eq["true_regime"] == "regime2_parallel_same"
    is_oth = ~(is_cf | is_par)
    ax.scatter(np.abs(sub_eq.loc[is_par, "I_counter_obs"]), sub_eq.loc[is_par, "delta_kappa_LR_inv_m"],
               c=colors[1], marker="o", s=46, edgecolors="#1A1A1A", lw=0.7, label="Parallel / Tidal ($\\zeta=0$)")
    ax.scatter(np.abs(sub_eq.loc[is_cf, "I_counter_obs"]), sub_eq.loc[is_cf, "delta_kappa_LR_inv_m"],
               c=colors[0], marker="^", s=56, edgecolors="#1A1A1A", lw=0.7, label="2D Counterflow ($\\zeta>0$)")
    ax.scatter(np.abs(sub_eq.loc[is_oth, "I_counter_obs"]), sub_eq.loc[is_oth, "delta_kappa_LR_inv_m"],
               c=colors[3], marker="s", s=42, edgecolors="#1A1A1A", lw=0.7, label="Single / Crowd")
    ax.axvline(0.065, color="#B22222", lw=1.0, ls="--", label="2D Threshold")
    ax.set_ylim(-0.15, 3.05)
    ax.text(0.088, 0.20, "1D Acc: 0%\n2D Acc: 100%\n($L_1$ marg $\\approx 0.01$)", fontsize=6.7,
            bbox=dict(boxstyle="round,pad=0.22", fc="#FDF0E6", ec="#D47A3A", lw=0.7))
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=6.3)
    ps.polish_axes(ax, xlabel="$|\\mathcal{I}_{\\mathrm{counter}}|$ (2D Asymmetry)",
                   ylabel="$\\Delta\\kappa_{\\mathrm{L-R}}$ ($\\mathrm{m}^{-1}$)", title="(e) 2D vs. 1D Separation")

    # (f) Inversion accuracy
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
    ax.text(1.15, 3.85, f"MAPE($N$): {mape:.2f}%\nMAE($\\alpha_{{up}}$): {mae_a:.3f}\n4-Class Acc: {acc_4:.0f}%",
            fontsize=6.6, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#333333", lw=0.7, alpha=0.92))
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=6.0, ncol=1)
    ps.polish_axes(ax, xlabel="True $N_{\\mathrm{total}}$ ($10^7$ steps)",
                   ylabel="Inferred $\\hat{N}_{\\mathrm{total}}$ ($10^7$ steps)", title="(f) Cross-Step Inversion")

    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig3_2d_traffic_regimes_inversion", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def polish_fig5() -> Path:
    df_reno = pd.read_csv(RESULTS_DIR / "p2_renovation_diagnosis.csv")
    syn = dict(np.load(DATA_PROC / "synthetic_benchmark_suite.npz", allow_pickle=False))
    feats_rf = p2._extract_step_features_from_fields(
        syn["reno_flight_X"], syn["reno_flight_Y"], syn["reno_flight_w_true"],
        H_L_maps=syn["reno_flight_H_L_map"],
    )
    f1_with = float(df_reno["f1_with_psi_bound"].iloc[0])
    fpr_with = float(df_reno["fpr_endstep_with_psi"].iloc[0])
    fpr_without = float(df_reno["fpr_endstep_without_psi"].iloc[0])

    ps.apply_paper_style(base_size=9.0, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.5), gridspec_kw={"wspace": 0.46, "hspace": 0.42})
    ax_a, ax_b, ax_c, ax_d = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # (a) Wells Cathedral 1275/1460
    df_w = df_reno[df_reno["case_id"] == "wells_cathedral"].copy().sort_values("step_idx")
    s_w = df_w["step_idx"].values
    v_obs_w = df_w["V_obs_cm3"].values / 1000.0
    v_norm_w = df_w["V_norm_cm3"].values / 1000.0
    ax_a.plot(s_w, v_obs_w, color="#888888", ls="--", marker="o", ms=2.6, lw=1.0, label=r"Raw $V_{\mathrm{obs}}$")
    ax_a.plot(s_w, v_norm_w, color=ps.NPG_COLORS[3], ls="-", marker="s", ms=3.0, lw=1.4, label=r"Normalized $\tilde{V}_s = V_{\mathrm{obs}}/\psi_{\mathrm{bound}}$")
    med1, med2 = float(np.median(v_norm_w[:18])), float(np.median(v_norm_w[18:]))
    ax_a.hlines(med1, 1, 18, colors=ps.NPG_COLORS[0], linestyles="-", lw=1.8, label="Phase 1 (1275 AD, ~750 yr)")
    ax_a.hlines(med2, 19, 32, colors=ps.NPG_COLORS[2], linestyles="-", lw=1.8, label="Phase 2 (1460 AD, ~565 yr)")
    ax_a.axvline(19, color=ps.NPG_COLORS[0], ls=":", lw=1.5)
    ax_a.annotate("PELT Changepoint\nStep 19 (155/230 split)", xy=(19, 0.5 * (med1 + med2)), xytext=(20.2, 9.6),
                  fontsize=7.2, color="#1A1A1A", arrowprops=dict(arrowstyle="->", color=ps.NPG_COLORS[0], lw=1.0),
                  bbox=dict(boxstyle="round,pad=0.22", fc=ps.MORANDI_FILL[3], ec=ps.MORANDI_EDGE[3], lw=0.6))
    ax_a.set_ylim(3.5, 14.5)
    ax_a.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=6.6)
    ps.polish_axes(ax_a, xlabel="Step Index $s$ (Wells Cathedral, Heritage)", ylabel=r"Wear Volume ($10^3\;\mathrm{cm}^3$)")

    # (b) Ablation WITH vs WITHOUT psi_bound
    df_rf = df_reno[df_reno["case_id"] == "reno_flight_28"].copy().sort_values("step_idx")
    s_rf = df_rf["step_idx"].values
    V_obs_rf = df_rf["V_obs_cm3"].values
    seg1_med_raw = float(np.median(V_obs_rf[:18]))
    seg1_mad_raw = max(1.4826 * float(np.median(np.abs(V_obs_rf[:18] - seg1_med_raw))), 0.025 * seg1_med_raw)
    zv_no_psi = (V_obs_rf[:18] - seg1_med_raw) / seg1_mad_raw
    zv_with_psi = df_rf["Z_V"].values[:18]
    end_mask = np.isin(s_rf[:18], [1, 2, 3, 4, 5, 17, 18])
    x_show = np.arange(np.sum(end_mask))
    w_bar = 0.35
    ax_b.bar(x_show - w_bar / 2, zv_no_psi[end_mask], width=w_bar, color=ps.NPG_COLORS[0], edgecolor="#222", lw=0.6, label=rf"Without $\psi_{{\mathrm{{bound}}}}$ (FPR={fpr_without:.1f}%)")
    ax_b.bar(x_show + w_bar / 2, zv_with_psi[end_mask], width=w_bar, color=ps.NPG_COLORS[2], edgecolor="#222", lw=0.6, hatch="//", label=rf"With $\psi_{{\mathrm{{bound}}}}$ (FPR={fpr_with:.1f}%)")
    ax_b.axhline(2.6, color="#333333", ls="--", lw=1.0, label="Anomaly Threshold $|Z|=2.6$")
    ax_b.axhline(-2.6, color="#333333", ls="--", lw=1.0)
    ax_b.set_xticks(x_show)
    ax_b.set_xticklabels([f"s={int(s)}" for s in s_rf[:18][end_mask]], fontsize=7.4)
    ax_b.set_ylim(-3.4, 10.5)
    ax_b.text(0.97, 0.94, f"20-Flight Batch\nF1 = {f1_with:.3f}", transform=ax_b.transAxes, ha="right", va="top",
              fontsize=7.2, bbox=dict(boxstyle="round,pad=0.22", fc=ps.MORANDI_FILL[1], ec=ps.MORANDI_EDGE[1], lw=0.6))
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.4)
    ps.polish_axes(ax_b, xlabel="Selected Intact Steps (Synthetic Phase 1)", ylabel=r"Volume Residual $Z_V$")

    # (c) Untangled legend completely clear of Type I spike
    ax_c_r = ax_c.twinx()
    z_plot = np.clip(df_rf["Z_V"].values, -27.5, 18.0)
    ax_c.plot(s_rf, z_plot, color=ps.NPG_COLORS[3], marker="o", ms=2.5, lw=1.2, label=r"$Z_V$ (Type I)")
    ax_c.plot(s_rf, df_rf["delta_gamma_y"].values * 8.0, color=ps.NPG_COLORS[2], ls="--", marker="^", ms=2.7, lw=1.1, label=r"$8\Delta\gamma_y$ (Type II)")
    ax_c_r.plot(s_rf, df_rf["delta_H_L_HLD"].values, color=ps.NPG_COLORS[0], ls="-.", marker="D", ms=2.5, lw=1.1, label=r"$\Delta H_L$ (Type III)")
    ax_c_r.axhline(45.0, color=ps.NPG_COLORS[0], ls=":", lw=0.9)
    ax_c.axvline(19, color="#555555", ls=":", lw=1.1)
    ax_c.text(19.6, 8.5, "Phase 2\n(Type IV)", fontsize=6.8, color="#333333")
    ax_c.annotate("Type I\n(s=6)", xy=(6, z_plot[5]), xytext=(7.8, -24.5), fontsize=6.8,
                  arrowprops=dict(arrowstyle="->", lw=0.8, color=ps.NPG_COLORS[3]))
    ax_c.annotate("Type II\n(s=11)", xy=(11, df_rf["delta_gamma_y"].iloc[10] * 8.0), xytext=(6.2, 11.2), fontsize=6.8,
                  arrowprops=dict(arrowstyle="->", lw=0.8, color=ps.NPG_COLORS[2]))
    ax_c_r.annotate("Type III\n(s=15)", xy=(15, df_rf["delta_H_L_HLD"].iloc[14]), xytext=(14.0, 108.0), fontsize=6.8,
                    arrowprops=dict(arrowstyle="->", lw=0.8, color=ps.NPG_COLORS[0]))

    ax_c.set_ylim(-38.0, 23.0)
    ax_c_r.set_ylim(-10.0, 130.0)
    ax_c_r.spines["top"].set_visible(False)
    ax_c_r.set_ylabel(r"Hardness Jump $\Delta H_L$ (HLD)", fontsize=8.2, color=ps.NPG_COLORS[0])
    ax_c_r.tick_params(axis="y", labelsize=7.8, colors=ps.NPG_COLORS[0])
    h1, l1 = ax_c.get_legend_handles_labels()
    h2, l2 = ax_c_r.get_legend_handles_labels()
    ax_c.legend(h1 + h2, l1 + l2, loc="lower right", ncol=1, frameon=True, framealpha=0.95, fontsize=6.1)
    ps.polish_axes(ax_c, xlabel="Step Index $s$ (Synthetic 28-Step Flight)", ylabel=r"$Z_V$ / Scaled $\Delta\gamma_y$")

    # (d) Crisp arrow pointers on spatial residual fingerprints
    r_flip = (feats_rf["phi_smooth"][10] - feats_rf["phi_med"]) * 100.0
    r_patch = (feats_rf["phi_smooth"][14] - feats_rf["phi_med"]) * 100.0
    nx = syn["reno_flight_X"].shape[1]
    half_nx = nx // 2
    c_start = max(0, half_nx - half_nx // 2)
    c_end = min(nx, c_start + half_nx)
    combo = np.hstack([r_flip[:, c_start:c_end], r_patch[:, c_start:c_end]])
    vmax = float(np.percentile(np.abs(combo), 99))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    D_max = float(syn["reno_flight_Y"][-1, 0])
    im = ax_d.imshow(combo, origin="lower", aspect="auto", cmap="RdBu_r", norm=norm, extent=[0.0, 2.0, 0.0, D_max])
    ax_d.axvline(1.0, color="#1A1A1A", ls="-", lw=1.4)
    ax_d.annotate("Step 11: Flip\n(Wear at root)", xy=(0.50, 0.08), xytext=(0.50, 0.25),
                  ha="center", va="top", fontsize=6.4,
                  bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#333333", alpha=0.92, lw=0.55),
                  arrowprops=dict(arrowstyle="->", color="#8B1E13", lw=0.85))
    ax_d.annotate("Step 15: Patch\n(Sharp boundary)", xy=(1.50, 0.14), xytext=(1.50, 0.265),
                  ha="center", va="top", fontsize=6.4,
                  bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#333333", alpha=0.92, lw=0.55),
                  arrowprops=dict(arrowstyle="->", color="#1B365D", lw=0.85))
    ax_d.set_xticks([0.5, 1.5])
    ax_d.set_xticklabels(["Step 11 (Flip)", "Step 15 (Patch)"], fontsize=7.5)
    cbar = fig.colorbar(im, ax=ax_d, fraction=0.046, pad=0.03)
    cbar.ax.tick_params(labelsize=7.0)
    cbar.set_label(r"Residual $10^2 r_s$ ($\mathrm{m}^{-2}$)", fontsize=7.4)
    ps.polish_axes(ax_d, xlabel="Central Sub-Domain Comparison", ylabel="Tread Depth $y$ (m)", grid_axis="none")

    ps.add_panel_labels([ax_a, ax_b, ax_c, ax_d], loc=(-0.15, 1.07), fontsize=10.5)
    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig5_renovation_changepoint_diagnosis", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def polish_fig6() -> Path:
    mats = cp.load_material_library()
    synth_npz = np.load(DATA_PROC / "synthetic_benchmark_suite.npz", allow_pickle=False)
    herit_npz = np.load(DATA_PROC / "heritage_reconstructed_profiles.npz", allow_pickle=False)
    stone_samples = json.loads(str(synth_npz["prov_stone_samples_json"]))
    stone_df, stone_summary = p3.classify_stone_quarry(stone_samples, mats)
    wood_samples = json.loads(str(synth_npz["prov_wood_samples_json"]))
    ring_y = np.asarray(synth_npz["prov_wood_ring_y"], dtype=np.float64)
    ring_z = np.asarray(synth_npz["prov_wood_ring_z"], dtype=np.float64)
    wood_df, wood_summary = p3.invert_wood_tree_age(wood_samples, ring_y, ring_z, mats, heritage_npz=herit_npz)

    ps.apply_paper_style(base_size=9.2, grid=True)
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.2), gridspec_kw={"wspace": 0.34, "hspace": 0.34})
    ax_a, ax_b, ax_c, ax_d = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # (a) Stone Quarry ellipses
    q_colors = {
        "granite": ps.NPG_COLORS[3], "quartz_sandstone": ps.NPG_COLORS[4],
        "san_giuliano_marble": ps.NPG_COLORS[2], "carrara_marble": ps.NPG_COLORS[0],
        "doulting_oolitic_limestone": ps.NPG_COLORS[1],
    }
    q_markers = {"granite": "o", "quartz_sandstone": "s", "san_giuliano_marble": "^", "carrara_marble": "D", "doulting_oolitic_limestone": "v"}
    q_short = {"granite": "Granite", "quartz_sandstone": "Sandstone", "san_giuliano_marble": "San Giuliano", "carrara_marble": "Carrara", "doulting_oolitic_limestone": "Doulting"}

    quarry_params = stone_summary["quarry_params"]
    inv_ln10 = 1.0 / math.log(10.0)
    for q in p3.STONE_QUARRIES:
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
        w_el, h_el = 2.0 * 2.448 * np.sqrt(np.maximum(vals, 1e-12))
        ax_a.add_patch(Ellipse(xy=(mean_x, mean_y), width=w_el, height=h_el, angle=theta,
                               facecolor=q_colors[q], alpha=0.16, edgecolor=q_colors[q], ls="--", lw=1.2))

    details = stone_summary["details"]
    plotted_syn = set()
    for d in details:
        if "Synthetic" in d["track"]:
            q = d["true_quarry"]
            lbl = f"{q_short[q]} (Syn.)" if q not in plotted_syn else None
            plotted_syn.add(q)
            ax_a.scatter(math.log10(d["k_eff_obs"]), d["H_L_obs"], color=q_colors[q], marker=q_markers[q],
                         s=22, alpha=0.85, edgecolors="#1A1A1A", lw=0.45, label=lbl, zorder=4)

    po = next(d for d in details if d["sample_id"] == "pisa_original_steps")
    pr = next(d for d in details if d["sample_id"] == "pisa_repair_steps_12_13")
    wh = next(d for d in details if d["sample_id"] == "wells_doulting_steps")
    for h_d, col in [(po, "#1A1A1A"), (pr, ps.NPG_COLORS[0]), (wh, ps.NPG_COLORS[1])]:
        ax_a.scatter(math.log10(h_d["k_eff_obs"]), h_d["H_L_obs"], color=col, marker="*", s=95, edgecolors="#1A1A1A", lw=0.6, zorder=6)
    ax_a.annotate("Pisa Orig.", xy=(math.log10(po["k_eff_obs"]), po["H_L_obs"]), xytext=(math.log10(po["k_eff_obs"]) + 0.08, po["H_L_obs"] - 42),
                  fontsize=7.1, arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"))
    ax_a.annotate("Pisa Repair\n(Carrara)", xy=(math.log10(pr["k_eff_obs"]), pr["H_L_obs"]), xytext=(math.log10(pr["k_eff_obs"]) - 0.38, pr["H_L_obs"] + 46),
                  fontsize=7.1, fontweight="semibold", color=ps.NPG_COLORS[0], arrowprops=dict(arrowstyle="->", lw=0.8, color=ps.NPG_COLORS[0]))
    ax_a.annotate("Wells", xy=(math.log10(wh["k_eff_obs"]), wh["H_L_obs"]), xytext=(math.log10(wh["k_eff_obs"]) - 0.34, wh["H_L_obs"] - 32),
                  fontsize=7.1, arrowprops=dict(arrowstyle="->", lw=0.7, color="#333333"))
    ps.polish_axes(ax_a, xlabel=r"Wear Rate $\log_{10} k_{\mathrm{eff}}$ ($\mathrm{m^3/(N\cdot m)}$)", ylabel=r"Leeb Hardness $H_L$ (HLD)")
    ax_a.set_xlim(-11.85, -10.35)
    ax_a.set_ylim(375, 815)
    ax_a.legend(loc="lower left", fontsize=6.4, frameon=True, framealpha=0.92, handletextpad=0.3)

    # (b) Quarry ln BF bars
    bar_items = []
    for q in p3.STONE_QUARRIES:
        sub = stone_df[(stone_df["track"] == "Synthetic Ground-Truth") & (stone_df["true_quarry"] == q)]
        bar_items.append((f"{q_short[q]} (Syn.)", float(sub["ln_BF_true_vs_runnerup"].mean()), q_colors[q], False))
    bar_items.append(("Pisa Orig. (Her.)", float(stone_df[stone_df["sample_id"] == "pisa_original_steps"]["ln_BF_true_vs_runnerup"].iloc[0]), ps.NPG_COLORS[2], True))
    bar_items.append(("Pisa Repair (Her.)", float(stone_df[stone_df["sample_id"] == "pisa_repair_steps_12_13"]["ln_BF_best_vs_assumed"].iloc[0]), ps.NPG_COLORS[0], True))
    bar_items.append(("Wells (Her.)", float(stone_df[stone_df["sample_id"] == "wells_doulting_steps"]["ln_BF_true_vs_runnerup"].iloc[0]), ps.NPG_COLORS[1], True))
    y_pos = np.arange(len(bar_items))
    bars = ax_b.barh(y_pos, [it[1] for it in bar_items], color=[it[2] for it in bar_items], edgecolor="#222222", lw=0.7, height=0.66, alpha=0.88)
    for b, it in zip(bars, bar_items):
        if it[3]:
            b.set_hatch("//")
    ax_b.axvline(2.3, color="#B2182B", ls="--", lw=1.2, zorder=5)
    ax_b.annotate(r"$\ln BF=2.3$" + "\n(Strong)", xy=(2.3, 2.5), xytext=(15.5, 2.5), fontsize=6.9, fontweight="semibold", color="#B2182B",
                  va="center", ha="left", arrowprops=dict(arrowstyle="->", lw=0.8, color="#B2182B"), zorder=6)
    for yp, it in zip(y_pos, bar_items):
        ax_b.text(it[1] + 1.6, yp, f"{it[1]:.1f}", va="center", ha="left", fontsize=7.0, color="#1A1A1A")
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([it[0] for it in bar_items], fontsize=7.1)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, max(it[1] for it in bar_items) * 1.18)
    ps.polish_axes(ax_b, xlabel=r"Log Bayes Factor $\ln BF$ (vs. Runner-Up)", grid_axis="x")

    # (c) Wood washboard with subtle vertical anatomical Earlywood/Latewood shading bands
    oak_fit = next(p for p in wood_summary["profile_fits"] if p["sample_id"] == "historic_oak_original_steps")
    pine_fit = next(p for p in wood_summary["profile_fits"] if p["sample_id"] == "historic_oak_repair_steps_7_8_pine")
    mask_zoom = oak_fit["y_mm"] <= 24.0
    y_z = oak_fit["y_mm"][mask_zoom]
    offset_oak, offset_pine = 0.42, -0.15

    # Vertical anatomical ring bands for Pine (lower half) and Oak (upper half)
    d_pine = float(pine_fit["d_ring_mm"])
    phi_pine = 0.32
    y_cur = 0.0
    while y_cur < 24.0:
        ew_w = d_pine * (1.0 - phi_pine)
        lw_w = d_pine * phi_pine
        ax_c.axvspan(y_cur, min(y_cur + ew_w, 24.0), ymin=0.04, ymax=0.52, color="#F3E5AB", alpha=0.35, zorder=0)
        if y_cur + ew_w < 24.0:
            ax_c.axvspan(y_cur + ew_w, min(y_cur + d_pine, 24.0), ymin=0.04, ymax=0.52, color="#D4A373", alpha=0.28, zorder=0)
        y_cur += d_pine
    d_oak = float(oak_fit["d_ring_mm"])
    phi_oak = 0.68
    y_cur = 0.0
    while y_cur < 24.0:
        ew_w = d_oak * (1.0 - phi_oak)
        ax_c.axvspan(y_cur, min(y_cur + ew_w, 24.0), ymin=0.60, ymax=0.80, color="#F3E5AB", alpha=0.32, zorder=0)
        if y_cur + ew_w < 24.0:
            ax_c.axvspan(y_cur + ew_w, min(y_cur + d_oak, 24.0), ymin=0.60, ymax=0.80, color="#BC8A5F", alpha=0.22, zorder=0)
        y_cur += d_oak

    ax_c.plot(y_z, oak_fit["z_obs_mm"][mask_zoom] + offset_oak, "o", ms=2.0, color=ps.NPG_COLORS[3], alpha=0.45)
    ax_c.plot(y_z, oak_fit["z_pred_mm"][mask_zoom] + offset_oak, "-", lw=1.5, color=ps.NPG_COLORS[3],
              label=f"Oak (Her., $A_{{\\mathrm{{tree}}}}=140$ yr, $R^2={oak_fit['R2']:.2f}$)")
    ax_c.plot(y_z, pine_fit["z_obs_mm"][mask_zoom] + offset_pine, "s", ms=2.0, color=ps.NPG_COLORS[0], alpha=0.45)
    ax_c.plot(y_z, pine_fit["z_pred_mm"][mask_zoom] + offset_pine, "--", lw=1.5, color=ps.NPG_COLORS[0],
              label=f"Pine Repair (Her., $A_{{\\mathrm{{tree}}}}=28$ yr, $R^2={pine_fit['R2']:.2f}$)")
    ax_c.text(0.8, offset_oak - 0.17, rf"$d_{{\mathrm{{ring}}}}={oak_fit['d_ring_mm']:.2f}$ mm, $\Delta z={oak_fit['delta_z_pred_mm']:.2f}$ mm",
              fontsize=6.8, color=ps.NPG_COLORS[3], bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85))
    ax_c.text(0.8, offset_pine - 0.42, rf"$d_{{\mathrm{{ring}}}}={pine_fit['d_ring_mm']:.2f}$ mm, $\Delta z={pine_fit['delta_z_pred_mm']:.2f}$ mm (Shaded EW/LW)",
              fontsize=6.7, color=ps.NPG_COLORS[0], bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.82))
    ps.polish_axes(ax_c, xlabel="Longitudinal Distance $y$ (mm)", ylabel="Washboard Relief $z$ (mm, offset)")
    ax_c.set_xlim(0, 24.0)
    ax_c.set_ylim(-0.65, 0.90)
    ax_c.legend(loc="upper right", fontsize=6.5, frameon=True, framealpha=0.95)

    # (d) Tree age recovery
    a_line = np.linspace(15, 200, 100)
    ax_d.plot(a_line, a_line, ":", color="#444444", lw=1.1, label="1:1 Exact Recovery")
    ax_d.fill_between(a_line, 0.92 * a_line, 1.08 * a_line, color="#DDDDDD", alpha=0.45, label=r"$\pm 8\%$ Band")
    label_offsets = {"syn_wood_1": (8, -10), "syn_wood_2": (8, 8), "syn_wood_3": (-26, 12), "syn_wood_4": (10, -10), "syn_wood_5": (-2, 14),
                     "historic_oak_original_steps": (10, -14), "historic_oak_repair_steps_7_8_pine": (16, 2)}
    for _, row in wood_df.iterrows():
        sid = str(row["sample_id"])
        is_her = "Heritage" in str(row["track"])
        is_oak = row["species_true"] == "aged_european_oak"
        col = ps.NPG_COLORS[3] if is_oak else ps.NPG_COLORS[0]
        mk = "*" if is_her else ("o" if is_oak else "s")
        ax_d.scatter(row["A_tree_true_yr"], row["A_tree_est_yr"], color=col, marker=mk, s=105 if is_her else 44,
                     edgecolors="#1A1A1A", lw=0.6, zorder=5)
        dx, dy = label_offsets.get(sid, (6, 6))
        tag = f"T={int(row['T_stair_yr'])}y" + ("*" if is_her else "")
        ax_d.annotate(tag, xy=(row["A_tree_true_yr"], row["A_tree_est_yr"]),
                      xytext=(row["A_tree_true_yr"] + dx, row["A_tree_est_yr"] + dy),
                      fontsize=6.5, color=col, arrowprops=dict(arrowstyle="-", lw=0.55, color=col, alpha=0.7))
    ax_d.scatter([], [], color=ps.NPG_COLORS[3], marker="o", s=38, edgecolors="#1A1A1A", lw=0.5, label="Oak (Syn.)")
    ax_d.scatter([], [], color=ps.NPG_COLORS[0], marker="s", s=38, edgecolors="#1A1A1A", lw=0.5, label="Pine (Syn.)")
    ax_d.scatter([], [], color="#333333", marker="*", s=85, edgecolors="#1A1A1A", lw=0.5, label="Heritage (*)")
    ps.polish_axes(ax_d, xlabel=r"True Biological Tree Age $A_{\mathrm{tree}}^*$ (yr)", ylabel=r"Inferred Tree Age $\hat{A}_{\mathrm{tree}}$ (yr)")
    ax_d.set_xlim(10, 205)
    ax_d.set_ylim(10, 205)
    ax_d.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.94, handletextpad=0.3)

    ps.add_panel_labels([ax_a, ax_b, ax_c, ax_d], loc=(-0.15, 1.07), fontsize=10.5)
    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig6_material_provenance_wood_rings", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def polish_fig8() -> Path:
    df_tornado = pd.read_csv(RESULTS_DIR / "sensitivity_tornado.csv")
    df_grid = pd.read_csv(RESULTS_DIR / "sensitivity_noise_tilt_grid.csv")
    df_quad = pd.read_csv(RESULTS_DIR / "sensitivity_4quadrant_decoupling.csv")
    df_mech = pd.read_csv(RESULTS_DIR / "sensitivity_mechanism_ablation.csv")
    # Also fix panel (b) ylim cleanly inside sensitivity_analysis logic!
    ps.apply_paper_style(base_size=9.2, grid=True)
    fig = plt.figure(figsize=(7.6, 5.45))
    gs = gridspec.GridSpec(2, 2, figure=fig, left=0.09, right=0.97, top=0.94, bottom=0.09, hspace=0.40, wspace=0.34)
    ax_a, ax_b, ax_c, ax_d = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    # (a) Tornado
    params_order = ["k_eff", "BW", "r_env", "beta_w"]
    param_labels = {"k_eff": r"Wear Rate $k_{\mathrm{eff}}$", "BW": r"Body Weight $BW$", "r_env": r"Weathering $r_{\mathrm{env}}$", "beta_w": r"Drift Feedback $\beta_w$"}
    sub30 = df_tornado[df_tornado["perturbation_pct"].isin([-30, 30])].copy()
    y_base = np.arange(len(params_order))
    h_bar = 0.24
    for m_key, m_lbl, col, dy in [("N_total", r"$N_{\mathrm{total}}$", ps.NPG_COLORS[0], -h_bar),
                                  ("T_map_yr", r"$T_{\mathrm{MAP}}$", ps.NPG_COLORS[3], 0.0),
                                  ("alpha_up", r"$\alpha_{\mathrm{up}}$", ps.NPG_COLORS[2], +h_bar)]:
        neg_vals, pos_vals = [], []
        for p_k in params_order:
            s_pm = sub30[(sub30["parameter"] == p_k) & (sub30["target_metric"] == m_key)]
            v_m30 = float(s_pm[s_pm["perturbation_pct"] == -30]["elasticity_pct"].iloc[0])
            v_p30 = float(s_pm[s_pm["perturbation_pct"] == 30]["elasticity_pct"].iloc[0])
            neg_vals.append(min(v_m30, v_p30))
            pos_vals.append(max(v_m30, v_p30))
        ax_a.barh(y_base + dy, neg_vals, height=h_bar * 0.92, color=col, alpha=0.88, edgecolor="#222222", lw=0.5, label=m_lbl)
        ax_a.barh(y_base + dy, pos_vals, height=h_bar * 0.92, color=col, alpha=0.42, edgecolor="#222222", lw=0.5, hatch="//")
    ax_a.axvline(0.0, color="#1A1A1A", lw=1.0)
    ax_a.annotate(r"Exact $0.0\%$ invariance" + "\n" + r"of $\alpha_{\mathrm{up}}$ to $k_{\mathrm{eff}}, BW$",
                  xy=(0.2, 0.24), xytext=(12.0, 0.95), fontsize=6.7, fontweight="semibold", color=ps.NPG_COLORS[2],
                  bbox=dict(boxstyle="round,pad=0.20", fc="#E9F5EE", ec=ps.NPG_COLORS[2], lw=0.6),
                  arrowprops=dict(arrowstyle="->", lw=0.8, color=ps.NPG_COLORS[2]))
    ax_a.set_yticks(y_base)
    ax_a.set_yticklabels([param_labels[p] for p in params_order], fontsize=7.5)
    ax_a.invert_yaxis()
    ax_a.set_xlim(-38.0, 52.0)
    ax_a.legend(loc="lower right", fontsize=6.5, frameon=True, framealpha=0.95, title=r"$\pm 30\%$ Swing", title_fontsize=6.5)
    ps.polish_axes(ax_a, xlabel="Output Response at $\\pm 30\\%$ Perturbation (%)", grid_axis="x")

    # (b) Raised ylim to 0.130 so legend clears 0.5 mm dotted line & theta=6.0 deg curve
    tilts = sorted(df_grid["tilt_deg"].unique())
    tilt_styles = {0.0: (ps.NPG_COLORS[2], "o", "-"), 2.0: (ps.NPG_COLORS[1], "s", "--"), 4.5: (ps.NPG_COLORS[3], "^", "-."), 6.0: (ps.NPG_COLORS[0], "D", ":")}
    for td in tilts:
        sub_t = df_grid[df_grid["tilt_deg"] == td].sort_values("sigma_z_mm")
        col, mk, ls = tilt_styles[td]
        ax_b.plot(sub_t["sigma_z_mm"], sub_t["tilt_err_deg"], color=col, marker=mk, ls=ls, lw=1.6, ms=4.3, label=rf"$\theta={td:.1f}^\circ$")
    ax_b.axhline(0.08, color="#B22222", lw=1.1, ls="--", label=r"Gate $G_{1,\mathrm{TILT}}$ (0.08$^\circ$)")
    ax_b.axvline(0.50, color="#444444", lw=1.0, ls=":", label=r"SfM Bound ($\sigma_z=0.5$ mm)")
    max_05 = float(df_grid[df_grid["sigma_z_mm"] == 0.5]["tilt_err_deg"].max())
    acc_05 = float(df_grid[df_grid["sigma_z_mm"] == 0.5]["regime_acc_pct"].min())
    ax_b.annotate(f"At 0.5 mm:\nmax err={max_05:.3f}$^\\circ$\nRegime Acc={acc_05:.0f}%",
                  xy=(0.50, max_05), xytext=(0.76, 0.048), fontsize=6.7,
                  bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#333333", lw=0.6, alpha=0.95),
                  arrowprops=dict(arrowstyle="->", lw=0.8, color="#333333"))
    ax_b.set_xlim(0.0, 1.58)
    ax_b.set_ylim(-0.002, 0.132)
    ax_b.legend(loc="upper center", fontsize=6.0, frameon=True, framealpha=1.0, ncol=3, columnspacing=0.6, handlelength=1.6)
    ps.polish_axes(ax_b, xlabel=r"SfM Elevation Noise $\sigma_z$ (mm)", ylabel=r"Tilt Recovery Error ($^\circ$)")

    # (c) 4-Quadrant decoupling
    df_p3_dec = pd.read_csv(RESULTS_DIR / "p3_4d_regime_decoupling.csv").set_index("quadrant")
    quads = ["outdoor_wide", "indoor_wide", "outdoor_narrow", "indoor_narrow"]
    q_labels = ["Outdoor\nWide", "Indoor\nWide", "Outdoor\nNarrow", "Indoor\nNarrow"]
    x_q = np.arange(len(quads))
    w_q = 0.19
    ax_c.bar(x_q - 1.5 * w_q, [float(df_quad.set_index("quadrant").loc[q, "auc_4d"]) for q in quads], w_q, color=ps.NPG_COLORS[0], edgecolor="#222222", lw=0.55, label="Full 4D")
    ax_c.bar(x_q - 0.5 * w_q, [float(df_quad.set_index("quadrant").loc[q, "auc_no_roughness"]) for q in quads], w_q, color=ps.NPG_COLORS[2], edgecolor="#222222", lw=0.55, hatch="..", label=r"No Roughness $g_3$")
    ax_c.bar(x_q + 0.5 * w_q, [float(df_quad.set_index("quadrant").loc[q, "auc_no_edge"]) for q in quads], w_q, color=ps.NPG_COLORS[3], edgecolor="#222222", lw=0.55, hatch="//", label=r"No Edge $g_1$")
    ax_c.bar(x_q + 1.5 * w_q, [float(df_p3_dec.loc[q, "auc_edge_only"]) for q in quads], w_q, color="#8D99AE", edgecolor="#222222", lw=0.55, hatch="xx", label="Classical Edge-Only")
    ax_c.axhline(0.98, color=ps.NPG_COLORS[0], ls="--", lw=0.9, alpha=0.8)
    ax_c.axhline(0.85, color=ps.NPG_COLORS[3], ls=":", lw=1.0, alpha=0.85)
    ax_c.text(3.45, 0.988, "0.98", fontsize=6.4, color=ps.NPG_COLORS[0], ha="right", va="bottom")
    ax_c.text(3.45, 0.858, "0.85", fontsize=6.4, color=ps.NPG_COLORS[3], ha="right", va="bottom")
    ax_c.set_xticks(x_q)
    ax_c.set_xticklabels(q_labels, fontsize=7.2)
    ax_c.set_ylim(0.45, 1.24)
    ax_c.legend(loc="upper center", fontsize=6.0, frameon=True, framealpha=0.95, ncol=2, columnspacing=0.8)
    ps.polish_axes(ax_c, ylabel="Burst vs. Sparse ROC-AUC", grid_axis="y")

    # (d) Core mechanism ablation
    var_order = ["full_model", "no_ransac_tilt", "1d_marginal_no_zeta", "linear_pde_no_drift", "single_step_no_joint"]
    var_labels = {"full_model": "Full\nModel", "no_ransac_tilt": "No\nRANSAC", "1d_marginal_no_zeta": "1D Marg.\n($\\zeta=0$)", "linear_pde_no_drift": "Linear\nPDE", "single_step_no_joint": "Single\nStep"}
    sub_m = df_mech.set_index("ablation_variant").loc[var_order]
    x_m, w_m = np.arange(len(var_order)), 0.24
    cf_vals = sub_m["counterflow_acc_pct"].to_numpy()
    reno_vals = sub_m["renovation_f1"].to_numpy() * 100.0
    dec_vals = sub_m["decoupling_auc"].to_numpy() * 100.0
    ax_d.bar(x_m - w_m, cf_vals, w_m, color=ps.NPG_COLORS[0], edgecolor="#222222", lw=0.55, label="Counterflow Acc (%)")
    ax_d.bar(x_m, reno_vals, w_m, color=ps.NPG_COLORS[2], edgecolor="#222222", lw=0.55, hatch="//", label=r"Renovation F1 ($\times 100$)")
    ax_d.bar(x_m + w_m, dec_vals, w_m, color=ps.NPG_COLORS[3], edgecolor="#222222", lw=0.55, hatch="..", label=r"4D AUC ($\times 100$)")
    for idx_v, v_k in enumerate(var_order):
        mape_v = float(sub_m.loc[v_k, "N_total_mape_pct"])
        tag = f"MAPE\n{mape_v:.0f}%" if mape_v >= 20.0 else f"MAPE\n{mape_v:.1f}%"
        y_top = max(cf_vals[idx_v], reno_vals[idx_v], dec_vals[idx_v])
        ax_d.text(idx_v, min(y_top + 2.5, 106.0), tag, ha="center", va="bottom", fontsize=6.0, color="#1A1A1A")
    ax_d.set_xticks(x_m)
    ax_d.set_xticklabels([var_labels[v] for v in var_order], fontsize=7.0)
    ax_d.set_ylim(0.0, 146.0)
    ax_d.legend(loc="upper center", fontsize=5.8, frameon=True, framealpha=1.0, ncol=2, columnspacing=0.8)
    ps.polish_axes(ax_d, ylabel="Performance Score (%)", grid_axis="y")

    ps.add_panel_labels([ax_a, ax_b, ax_c, ax_d], loc=(-0.15, 1.07), fontsize=10.5)
    out = ps.save_paper_figure(fig, FIGURES_DIR / "fig8_sensitivity_ablation_dashboard", formats=("pdf",), tight=False)[0]
    plt.close(fig)
    return out


def main() -> None:
    print("1/8 Building fig0_heritage_wear_hero.pdf ...")
    print("   ->", build_fig0_hero())
    print("2/8 Building fig_3d_stair_depressions.pdf ...")
    print("   ->", build_fig_3d_depressions())
    print("3/8 Polishing fig1_surface_reconstruction_tilt.pdf ...")
    print("   ->", polish_fig1())
    print("4/8 Polishing fig2_nonlinear_pde_morphology.pdf ...")
    print("   ->", polish_fig2())
    print("5/8 Polishing fig3_2d_traffic_regimes_inversion.pdf ...")
    print("   ->", polish_fig3())
    print("6/8 Polishing fig5_renovation_changepoint_diagnosis.pdf ...")
    print("   ->", polish_fig5())
    print("7/8 Polishing fig6_material_provenance_wood_rings.pdf ...")
    print("   ->", polish_fig6())
    print("8/8 Polishing fig8_sensitivity_ablation_dashboard.pdf ...")
    print("   ->", polish_fig8())
    print("All Phase 2 visual upgrades complete!")


if __name__ == "__main__":
    main()
