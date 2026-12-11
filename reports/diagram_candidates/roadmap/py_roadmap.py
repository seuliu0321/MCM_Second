"""Tool B (Python Vector Matplotlib) candidate for fig_roadmap."""
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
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


def draw_box(ax, x, y, w, h, title, body, style="blue", dashed=False, fontsize=7.6):
    fc, ec = PAL[style]
    ls = "--" if dashed else "-"
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=0.12",
        facecolor=fc, edgecolor=ec, linewidth=1.2, linestyle=ls, zorder=3
    )
    ax.add_patch(box)
    cy = y + h * 0.5
    if title and body:
        ax.text(x + w / 2, y + h - 0.16, title, ha="center", va="top",
                fontsize=fontsize + 0.6, fontweight="bold", color=INK, zorder=4)
        ax.text(x + w / 2, y + (h - 0.24) * 0.48, body, ha="center", va="center",
                fontsize=fontsize - 0.3, color=INK, linespacing=1.28, zorder=4)
    else:
        ax.text(x + w / 2, cy, title or body, ha="center", va="center",
                fontsize=fontsize, color=INK, linespacing=1.25, zorder=4)


def draw_zone(ax, x, y, w, h, label):
    fc, ec = PAL["zone"]
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=0.16",
        facecolor=fc, edgecolor=ec, linewidth=1.0, linestyle="--", zorder=1
    )
    ax.add_patch(box)
    ax.text(x + 0.14, y + h - 0.12, label, ha="left", va="top",
            fontsize=8.3, fontweight="bold", color=INK, zorder=2)


def draw_poly_arrow(ax, pts, color=ARROW, dashed=False, lw=1.15):
    ls = "--" if dashed else "-"
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    if len(pts) > 2:
        ax.plot(xs[:-1], ys[:-1], color=color, linewidth=lw, linestyle=ls,
                solid_capstyle="round", zorder=2)
    arr = FancyArrowPatch(
        pts[-2], pts[-1], arrowstyle="-|>,head_length=5,head_width=3",
        color=color, linewidth=lw, linestyle=ls, zorder=2
    )
    ax.add_patch(arr)


def main():
    fig, ax = plt.subplots(figsize=(8.8, 4.1))
    ax.set_xlim(0, 14.0)
    ax.set_ylim(0, 6.5)
    ax.axis("off")

    # Stage Zones
    draw_zone(ax, 0.15, 3.65, 3.20, 2.70, "Stage I: Nondestructive Input")
    draw_zone(ax, 3.65, 3.65, 6.70, 2.70, "Stage II: Reconstruction & Nonlinear PDE Core")
    draw_zone(ax, 0.15, 0.15, 10.20, 3.10, "Stage III: Coupled Subproblem Inference Modules")
    draw_zone(ax, 10.75, 0.15, 3.10, 6.20, "Stage IV: Delivery & QA")

    # Stage I boxes
    draw_box(ax, 0.30, 5.00, 2.90, 0.95,
             "Low-Cost Field Kit (<$350)",
             "6 tools, 2 persons, 45 min/20 steps\nSfM, Laser, Contour, Leeb/Shore, Ra, Macro",
             style="blue")
    draw_box(ax, 0.30, 3.82, 2.90, 0.98,
             "Dual-Track Benchmarks",
             "Synthetic Truth (81x41 SI grid)\nPisa, Wells Cathedral, Historic Oak",
             style="blue")

    # Stage II boxes
    draw_box(ax, 3.85, 4.05, 3.00, 1.85,
             "Module 1: Baseline Stripping",
             "Unworn margin $\\Omega_{\\mathrm{margin},s}$ extraction\nRANSAC + Huber + riser orthogonality\nNet wear $w_{\\mathrm{obs},s}(x,y)$ & volume $V_s$",
             style="green")
    draw_box(ax, 7.15, 4.05, 3.00, 1.85,
             "Module 2: Nonlinear Wear PDE",
             "Normal projection $\\sqrt{1+|\\nabla w_s|^2}$\nNosing fillet diffusion $\\nu_{\\mathrm{edge}}\\nabla^2 w_s$\nBoltzmann deep-groove drift feedback\n2D Lane-Gait Tensor $\\Lambda_{c,d}$",
             style="green")

    # Stage III boxes
    draw_box(ax, 0.30, 1.00, 3.10, 1.80,
             "SP1 / Module 3: Traffic",
             "Cross-step flux conservation ($S_{\\mathrm{intact}}$)\nClosed-form init + L-BFGS-B\nInfer $N_{\\mathrm{total}}, \\alpha_{\\mathrm{up}}, m, \\pi, \\zeta$\n4-Regime ID ($I_{\\mathrm{counter}}$ vs. 1D)",
             style="orange")
    draw_box(ax, 3.70, 1.00, 3.15, 1.80,
             "SP2 / Module 4: Dating & Reno",
             "4.1 6D Prior Check ($D^2_{\\mathrm{prior}}, p_{\\mathrm{PPC}}$)\n4.2 Surrogate (<0.2 ms) + DE-MCMC\n4.3 Subtract $\\psi_{\\mathrm{bound}}(s)$ + PELT\n4-Type Renovation Diagnosis ($S_{\\mathrm{rep}}$)",
             style="red")
    draw_box(ax, 7.15, 1.00, 3.00, 1.80,
             "SP3 / Module 5: Provenance & 4D",
             "5.1 Quarry $\\ln BF$ & Wood $A_{\\mathrm{tree}}\\neq T_{\\mathrm{stair}}$\nWashboard ring relief $\\Delta z_{\\mathrm{ring}}$\n5.2 4D Channels ($g_1$--$g_4$)\nBreak $N_{\\mathrm{daily}}\\cdot T_{\\mathrm{stair}}$ hyperbola",
             style="purple")

    # Refinement bar
    fb = FancyBboxPatch(
        (1.00, 0.28), 8.50, 0.45,
        boxstyle="round,pad=0.0,rounding_size=0.08",
        facecolor="#FFFFFF", edgecolor=PAL["red"][1], linewidth=1.0, linestyle="--", zorder=3
    )
    ax.add_patch(fb)
    ax.text(5.25, 0.505,
            "Intact-Step Refinement Loop: Update $S_{\\mathrm{intact}} = \\{1,\\dots,S\\} \\setminus S_{\\mathrm{rep}}$",
            ha="center", va="center", fontsize=6.8, style="italic", color=INK, zorder=4)

    # Stage IV boxes
    draw_box(ax, 10.95, 4.35, 2.70, 1.45,
             "5.3 Archaeologist Playbook",
             "Tier A (<15%), B (15-30%), C\nIndoor/Outdoor x Wide/Narrow",
             style="blue")
    draw_box(ax, 10.95, 2.35, 2.70, 1.45,
             "Dual-Track Validation",
             "Synthetic Truth vs. Pisa/Wells/Oak\n6 Sensitivity & Ablation Tests",
             style="green")
    draw_box(ax, 10.95, 0.45, 2.70, 1.40,
             "Reproducibility & Gates",
             "SEED=2025, SI Units, Vector PDFs\nGates G0-G3, G_VIS, G_REPRO",
             style="orange")

    # Orthogonal Arrows
    draw_poly_arrow(ax, [(3.20, 5.47), (3.50, 5.47), (3.50, 5.15), (3.85, 5.15)])
    draw_poly_arrow(ax, [(3.20, 4.31), (3.50, 4.31), (3.50, 4.75), (3.85, 4.75)])
    draw_poly_arrow(ax, [(6.85, 4.97), (7.15, 4.97)])

    # Bus down from Mod2 to SP1, SP2, SP3
    draw_poly_arrow(ax, [(8.65, 4.05), (8.65, 3.45), (1.85, 3.45), (1.85, 2.80)])
    draw_poly_arrow(ax, [(8.65, 3.45), (5.27, 3.45), (5.27, 2.80)])
    draw_poly_arrow(ax, [(8.65, 3.45), (8.65, 2.80)])

    # Feedback
    draw_poly_arrow(ax, [(5.27, 1.00), (5.27, 0.75)], color=PAL["red"][1], dashed=True)
    draw_poly_arrow(ax, [(1.00, 0.505), (0.65, 0.505), (0.65, 1.00)], color=PAL["red"][1], dashed=True)
    draw_poly_arrow(ax, [(9.50, 0.505), (9.80, 0.505), (9.80, 1.00)], color=PAL["red"][1], dashed=True)

    # Stage III -> Stage IV
    draw_poly_arrow(ax, [(10.15, 1.90), (10.55, 1.90), (10.55, 5.07), (10.95, 5.07)])
    draw_poly_arrow(ax, [(12.30, 4.35), (12.30, 3.80)])
    draw_poly_arrow(ax, [(12.30, 2.35), (12.30, 1.85)])

    out_pdf = Path(__file__).with_name("fig_roadmap_py.pdf")
    fig.savefig(out_pdf, format="pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"Saved {out_pdf}")


if __name__ == "__main__":
    main()
