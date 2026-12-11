"""Tool B (Python Vector Matplotlib) candidate for fig_pde_bayes_arch."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "serif",
    "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
})

PAL = {
    "blue": ("#E8F1F8", "#4A7EB3"),
    "green": ("#E9F5EE", "#3B8E6C"),
    "orange": ("#FDF0E6", "#D47A3A"),
    "red": ("#FBEAEA", "#C24B4B"),
    "purple": ("#F1ECF7", "#7A5EA8"),
    "zone": ("#F7F8FA", "#8D99AE"),
}
INK = "#222222"
ARROW = "#3B4252"


def draw_zone(ax, x, y, w, h, label):
    fc, ec = PAL["zone"]
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=0.14",
        facecolor=fc, edgecolor=ec, linewidth=1.0, linestyle="--", zorder=1
    )
    ax.add_patch(box)
    ax.text(x + 0.15, y + h - 0.11, label, ha="left", va="top",
            fontsize=8.3, fontweight="bold", color=INK, zorder=2)


def draw_box(ax, x, y, w, h, title, body, style="blue", dashed=False, fs=7.3):
    fc, ec = PAL[style] if style in PAL else ("#FFFFFF", "#8D99AE")
    ls = "--" if dashed else "-"
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=0.10",
        facecolor=fc, edgecolor=ec, linewidth=1.1, linestyle=ls, zorder=3
    )
    ax.add_patch(box)
    ax.text(x + w / 2, y + h - 0.12, title, ha="center", va="top",
            fontsize=fs + 0.5, fontweight="bold", color=INK, zorder=4)
    ax.text(x + w / 2, y + (h - 0.24) * 0.46, body, ha="center", va="center",
            fontsize=fs - 0.2, color=INK, linespacing=1.25, zorder=4)


def draw_poly_arrow(ax, pts, color=ARROW, dashed=False, lw=1.15):
    ls = "--" if dashed else "-"
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    if len(pts) > 2:
        ax.plot(xs[:-1], ys[:-1], color=color, linewidth=lw, linestyle=ls,
                solid_capstyle="round", zorder=2)
    arr = FancyArrowPatch(
        pts[-2], pts[-1], arrowstyle="-|>,head_length=4.8,head_width=2.8",
        color=color, linewidth=lw, linestyle=ls, zorder=2
    )
    ax.add_patch(arr)


def main():
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    ax.set_xlim(0, 14.2)
    ax.set_ylim(0, 8.4)
    ax.axis("off")

    # 4 Quadrant Zones
    draw_zone(ax, 0.15, 4.45, 6.75, 3.80, "A. Nonlinear Free-Boundary Forward PDE Operator")
    draw_zone(ax, 7.30, 4.45, 6.75, 3.80, "B. 6D Sufficient Statistics & Calibrated Surrogate")
    draw_zone(ax, 0.15, 0.15, 6.75, 3.85, "C. Cross-Step Bayesian Inverse & Renovation Filter")
    draw_zone(ax, 7.30, 0.15, 6.75, 3.85, "D. 4D Symmetry-Breaking Decoupling ($N_{\\mathrm{daily}}\\cdot T_{\\mathrm{stair}} = \\mathrm{const}$)")

    # Block A
    draw_box(ax, 0.35, 6.80, 6.35, 1.00,
             "Governing Free-Boundary PDE (81x41 ADI Semi-Implicit)",
             "$\\partial_t w_s = \\sqrt{1+|\\nabla w_s|^2}\\,k_{\\mathrm{eff}}\\sum_{c,d} 365\\lambda\\Lambda_{c,d}K_{c,d}(x,y|w_s) + \\nu_{\\mathrm{edge}}(\\kappa_s)\\nabla^2 w_s + r_{\\mathrm{env}}$",
             style="green", fs=7.2)
    draw_box(ax, 0.35, 5.55, 3.05, 1.05,
             "Nosing Fillet & Gait",
             "Up: 1.15 BW, 1.31 Nm (0.53D)\nDown: 1.45 BW, 3.61 Nm (0.77D)\n$\\Phi_{\\mathrm{nosing}}(y) + \\nu_{\\mathrm{edge}}(\\kappa)\\nabla^2 w$",
             style="blue", fs=7.0)
    draw_box(ax, 3.65, 5.55, 3.05, 1.05,
             "Boltzmann Deep-Groove Drift",
             "$\\exp(-\\beta_w(w/w_{\\mathrm{crit}})^2 - \\beta_g|\\nabla w|^2)$\n$w_{\\mathrm{crit}}=0.025$ m, $\\beta_w=0.65, \\beta_g=1.2$\nFlat-bottom groove widening",
             style="blue", fs=7.0)
    draw_box(ax, 0.35, 4.62, 6.35, 0.75,
             "2D Joint Lane-Gait Tensor $\\Lambda_{c,d}$",
             "Single (m=1) | Same-Dir (I_cnt=0) | Counterflow ($\\zeta>0$) | Crowd (m=3)",
             style="orange", fs=6.8)

    # Block B
    draw_box(ax, 7.50, 6.80, 6.35, 1.00,
             "6D Orthogonal Sufficient Statistics $S(w_s)\\in\\mathbb{R}^6$",
             "$S(w_s) = (V_s,\\; \\bar{y}_{w,s},\\; \\kappa_{\\mathrm{nosing},s},\\; \\sigma_{x,s},\\; \\mathrm{Kurt}_{x,s},\\; I_{\\mathrm{counter},s})^T$",
             style="blue", fs=7.3)
    draw_box(ax, 7.50, 5.65, 6.35, 0.92,
             "Calibrated Semi-Analytical Surrogate",
             "Exact volume integral + Chebyshev surface for nonlinear widening/nosing\nRuntime < 0.2 ms / eval  |  Calibration error < 0.3% vs. full ADI PDE",
             style="green", fs=7.2)
    draw_box(ax, 7.50, 4.62, 6.35, 0.82,
             "4.1 Prior Predictive Consistency Gate",
             "M = 2000 MC draws -> Mahalanobis $D^2_{\\mathrm{prior}}$ & $p_{\\mathrm{PPC}}$\n$p_{\\mathrm{PPC}}\\geq 0.05$: Consistent | $p_{\\mathrm{PPC}}<0.05$: Z-score diagnoses Surge / Counterflow",
             style="orange", fs=7.1)

    # Block C
    draw_box(ax, 0.50, 2.58, 6.20, 0.98,
             "Two-Stage DE + 4-Chain Adaptive MCMC Dating",
             "1. Differential Evolution MAP + numerical Hessian $(-H_{\\mathrm{MAP}})^{-1}$\n2. 4 chains (15k steps, 5k burn-in): $\\hat{R}<1.05$, ESS > 1000, RI in [0,1]",
             style="purple", fs=7.2)
    draw_box(ax, 0.50, 1.44, 6.20, 0.92,
             "End-Step Gait Transition Envelope $\\psi_{\\mathrm{bound}}(s)$",
             "$\\psi_{\\mathrm{bound}}(s) = 1 + \\eta_{\\mathrm{bot}}e^{-(s-1)/\\tau} + \\eta_{\\mathrm{top}}e^{-(S-s)/\\tau}$\nNormalized $V_{\\mathrm{norm},s} = V_{\\mathrm{obs},s}/\\psi_{\\mathrm{bound}}(s)$ cuts end-step FPR < 5%",
             style="red", fs=7.1)
    draw_box(ax, 0.50, 0.32, 6.20, 0.92,
             "PELT Changepoint & 4-Type Renovation Classifier",
             "I: Replace ($Z_V<-2.5$) | II: 180° Flip ($\\gamma_y$ sign) | III: Patch ($L_{\\max}, \\Delta H_L>45$)\nIV: Phased Expansion (Wells Cathedral changepoint at step 19)",
             style="red", fs=7.0)

    # Block D
    draw_box(ax, 7.50, 2.95, 6.35, 0.62,
             "Degenerate Hyperbola $M_{\\mathrm{deg}}: N_{\\mathrm{daily}}\\cdot T_{\\mathrm{stair}} = N_{\\mathrm{total}}/(365\\nu)$",
             "Burst (50 yr x 2000/day) vs. Sparse (500 yr x 200/day) yield identical $N_{\\mathrm{total}}$",
             style="white", dashed=True, fs=7.0)
    draw_box(ax, 7.50, 1.98, 3.05, 0.82,
             "$g_1$: Edge Time Clock",
             "Outdoor: $w_{\\mathrm{edge}} = r_{\\mathrm{weath}} T^{\\alpha}$\nIndoor: $\\Delta E_{\\mathrm{patina}}(T) / H_{\\mathrm{edge}}$",
             style="blue", fs=7.0)
    draw_box(ax, 10.80, 1.98, 3.05, 0.82,
             "$g_2$: Interval Softening",
             "$\\Delta t = 1/\\lambda_{\\mathrm{daily}}$ modulates $k_{\\mathrm{eff}}$\n$1 + \\eta_{\\mathrm{soft}}(1 - e^{-1/(\\lambda\\tau_c)})$",
             style="green", fs=7.0)
    draw_box(ax, 7.50, 1.02, 3.05, 0.82,
             "$g_3$: 2-Body / 3-Body $R_a$",
             "Polish (0.4-1.0 um) vs. Grit (2.2-5.5)\nActive even in Indoor Narrow!",
             style="orange", fs=7.0)
    draw_box(ax, 10.80, 1.02, 3.05, 0.82,
             "$g_4$: Lateral Dispersion",
             "Crowd widens $\\sigma_x^2(q,W)$,\nraises $\\pi_2$, flattens $\\mathrm{Kurt}_x$",
             style="purple", fs=7.0)
    draw_box(ax, 7.50, 0.28, 6.35, 0.58,
             "Joint 4D Likelihood -> $(T_{\\mathrm{stair}}, N_{\\mathrm{daily}})$ & LPO (AUC > 0.85 to > 0.98)",
             "", style="green", fs=7.1)

    # Arrows
    draw_poly_arrow(ax, [(6.70, 7.30), (7.50, 7.30)])
    draw_poly_arrow(ax, [(10.67, 6.80), (10.67, 6.57)])
    draw_poly_arrow(ax, [(10.67, 5.65), (10.67, 5.44)])
    draw_poly_arrow(ax, [(10.67, 4.62), (10.67, 4.22), (4.60, 4.22), (4.60, 3.56)])
    draw_poly_arrow(ax, [(3.60, 1.44), (3.60, 1.24)])
    draw_poly_arrow(ax, [(0.50, 0.78), (0.28, 0.78), (0.28, 3.07), (0.50, 3.07)],
                    color=PAL["red"][1], dashed=True)
    ax.text(0.24, 1.95, "$S_{\\mathrm{intact}}$", ha="right", va="center",
            fontsize=6.8, color=PAL["red"][1])
    draw_poly_arrow(ax, [(6.70, 3.26), (7.50, 3.26)])
    draw_poly_arrow(ax, [(9.02, 1.02), (9.02, 0.86)])
    draw_poly_arrow(ax, [(12.32, 1.02), (12.32, 0.86)])

    out_pdf = Path(__file__).with_name("fig_pde_bayes_arch_py.pdf")
    fig.savefig(out_pdf, format="pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"Saved {out_pdf}")


if __name__ == "__main__":
    main()
