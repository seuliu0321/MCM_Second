"""Tool B (Python Vector Matplotlib) candidate for fig_field_sop_playbook."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Polygon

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
    ax.text(x + 0.14, y + h - 0.11, label, ha="left", va="top",
            fontsize=8.2, fontweight="bold", color=INK, zorder=2)


def draw_box(ax, x, y, w, h, title, body, style="blue", align="center", fs=7.3):
    fc, ec = PAL[style]
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=0.10",
        facecolor=fc, edgecolor=ec, linewidth=1.1, zorder=3
    )
    ax.add_patch(box)
    tx = x + w / 2 if align == "center" else x + 0.14
    ax.text(tx, y + h - 0.13, title, ha=align, va="top",
            fontsize=fs + 0.5, fontweight="bold", color=INK, zorder=4)
    ax.text(tx, y + (h - 0.24) * 0.47, body, ha=align, va="center",
            fontsize=fs - 0.3, color=INK, linespacing=1.25, zorder=4)


def draw_diamond(ax, cx, cy, w, h, label):
    fc, ec = PAL["orange"]
    pts = np.array([[cx, cy + h/2], [cx + w/2, cy], [cx, cy - h/2], [cx - w/2, cy]])
    poly = Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=1.15, zorder=3)
    ax.add_patch(poly)
    ax.text(cx, cy, label, ha="center", va="center", fontsize=7.0,
            fontweight="bold", color=INK, linespacing=1.15, zorder=4)


def draw_poly_arrow(ax, pts, color=ARROW, lw=1.15):
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    if len(pts) > 2:
        ax.plot(xs[:-1], ys[:-1], color=color, linewidth=lw, solid_capstyle="round", zorder=2)
    arr = FancyArrowPatch(
        pts[-2], pts[-1], arrowstyle="-|>,head_length=4.8,head_width=2.8",
        color=color, linewidth=lw, zorder=2
    )
    ax.add_patch(arr)


def main():
    fig, ax = plt.subplots(figsize=(8.8, 4.6))
    ax.set_xlim(0, 14.5)
    ax.set_ylim(0, 7.6)
    ax.axis("off")

    # Phase 1: 6 Field Tools
    draw_zone(ax, 0.15, 5.80, 14.20, 1.65,
              r"Phase 1: Low-Cost Nondestructive Field SOP (2 Persons | ~45 min / 20 Steps | Total USD 325 < USD 350)")
    tools = [
        ("1. SfM Camera", "USD 50 | ±0.25 mm\n3D cloud $z_{\\mathrm{raw}}(x,y)$"),
        ("2. Laser Level", "USD 45 | ±0.05°\nTilt $\\theta$, normal $n_{\\mathrm{riser}}$"),
        ("3. Contour Gauge", "USD 35 | ±0.05 mm\nNosing $\\kappa$, $w_{\\max}$"),
        ("4. Leeb / Shore D", "USD 120 | ±6 HLD\nHardness $H_L, H_{\\mathrm{edge}}$"),
        ("5. Roughness", "USD 45 | ±0.2 $\\mu$m\n$R_{a,\\mathrm{ctr}}, R_{a,\\mathrm{edge}}, \\Delta_{\\mathrm{aniso}}$"),
        ("6. Macro + Card", "USD 30 | ±0.03 mm\n$d_{\\mathrm{ring}}, \\phi_{\\mathrm{LW}}, \\Delta E$"),
    ]
    tw = 2.18
    gap = 0.16
    for i, (t, b) in enumerate(tools):
        draw_box(ax, 0.30 + i * (tw + gap), 5.95, tw, 1.05, t, b, style="blue", fs=7.0)

    # Phase 2: Reconstruction Pipeline
    draw_zone(ax, 0.15, 3.85, 14.20, 1.65,
              "Phase 2: Unworn-Margin Tilt Stripping & Physical Feature Extraction")
    steps = [
        ("2.1 Unworn-Margin Mask", "$\\Omega_{\\mathrm{margin}}: x\\in[0,\\delta_x]\\cup[W-\\delta_x,W]$\nor $y\\in[0,\\delta_y]$ (wall/riser safe zone)"),
        ("2.2 RANSAC + Huber Fit", "300+ iters + riser orthogonality\n$\\lambda_\\perp(n_{\\mathrm{tread}}\\cdot n_{\\mathrm{riser}})^2 \\to z_{0,s}$"),
        ("2.3 Net Wear & 6D Stats", "$w_{\\mathrm{obs}} = \\max(0, z_0 - z_{\\mathrm{raw}})$\nExtract $S(w_s)\\in\\mathbb{R}^6$"),
        ("2.4 Boundary & Mat Vector", "Strip $\\psi_{\\mathrm{bound}}(s)$ end-step effect\nBuild $y_{\\mathrm{mat}} = (H_L, R_a, w_{\\mathrm{edge}}, d_{\\mathrm{ring}})$"),
    ]
    sw = 3.18
    sgap = 0.38
    for i, (t, b) in enumerate(steps):
        draw_box(ax, 0.32 + i * (sw + sgap), 4.02, sw, 1.05, t, b, style="green", fs=7.1)
        if i < 3:
            draw_poly_arrow(ax, [(0.32 + i * (sw + sgap) + sw, 4.54),
                                 (0.32 + (i + 1) * (sw + sgap), 4.54)])

    # Phase 3: Decision Tree & Tier Matrix
    draw_zone(ax, 0.15, 0.15, 14.20, 3.40,
              "Phase 3: Archaeologist Diagnostic Decision Tree & Tier A/B/C Reliability Matrix")

    draw_diamond(ax, 1.25, 2.65, 1.75, 0.90, "Depth\n$w_{\\max}\\geq 3$ mm?")
    draw_diamond(ax, 3.55, 2.65, 1.75, 0.90, "Width\n$W\\geq 0.90$ m?")
    draw_diamond(ax, 5.90, 2.65, 1.85, 0.90, "Exposure +\nStrong Prior?")

    # 4-Quadrant summary box
    draw_box(ax, 0.32, 0.30, 6.75, 1.48,
             "4-Quadrant Active Observability Channels (Fixed $N_{\\mathrm{total}}$ Decoupling)",
             "• Outdoor Wide: $g_1(w_{\\mathrm{edge}}) + g_2(\\Delta t) + g_3(R_a) + g_4(\\sigma_x, \\pi_2)$   [Tier A, AUC > 0.98]\n"
             "• Indoor Wide: $g_1(\\Delta E/H_{\\mathrm{edge}}) + g_2(\\Delta t) + g_3(R_a) + g_4(\\sigma_x)$   [Tier A/B]\n"
             "• Outdoor Narrow: $g_1(w_{\\mathrm{edge}}) + g_2(\\Delta t) + g_3(R_a)$   [Tier B]\n"
             "• Indoor Narrow: $g_1(\\Delta E/H_{\\mathrm{edge}}) + g_3(R_{a,\\mathrm{ctr}}$ polish vs. grit)   [Tier B/C, AUC > 0.85]",
             style="purple", align="left", fs=6.9)

    # Tiers on right
    draw_box(ax, 8.65, 2.25, 5.50, 0.92,
             "Tier A: High-Confidence Quantitative (Rel. Err. < 15%)",
             "Scope: $w_{\\max}\\geq 3$ mm, clear geometry ($W\\geq 0.90$ m or clean tidal)\nOutputs: $\\alpha_{\\mathrm{up}}$, 4-regime ID, 4-type renovations, stone/wood $\\ln BF > 2.3$",
             style="green", align="left", fs=7.0)
    draw_box(ax, 8.65, 1.25, 5.50, 0.88,
             "Tier B: Moderate-Confidence Interval (15-30%)",
             "Scope: Indoor/narrow ($W<0.90$ m) or moderate edge/prior calibration\nOutputs: $N_{\\mathrm{total}}$ ($H_L$-calibrated), $A_{\\mathrm{tree}}$, $T_{\\mathrm{stair}}$ CI (RI 0.45-0.75)",
             style="orange", align="left", fs=7.0)
    draw_box(ax, 8.65, 0.28, 5.50, 0.85,
             "Tier C: Strong-Prior Dependent (RI < 0.45 Caution)",
             "Scope: Indoor narrow granite, shallow wear ($w_{\\max}<1$ mm), weak prior\nAction: Wide Bayesian CI; flag low RI; require archival/quarry anchor",
             style="red", align="left", fs=7.0)

    # Arrows between phases & decision tree
    draw_poly_arrow(ax, [(7.25, 5.80), (7.25, 5.50)])
    draw_poly_arrow(ax, [(1.90, 3.85), (1.90, 3.65), (1.25, 3.65), (1.25, 3.10)])

    draw_poly_arrow(ax, [(2.13, 2.65), (2.67, 2.65)], color=PAL["green"][1])
    ax.text(2.40, 2.74, "Yes", ha="center", va="bottom", fontsize=6.8, color=PAL["green"][1])

    draw_poly_arrow(ax, [(4.43, 2.65), (4.97, 2.65)], color=PAL["green"][1])
    ax.text(4.70, 2.74, "Yes", ha="center", va="bottom", fontsize=6.8, color=PAL["green"][1])

    draw_poly_arrow(ax, [(6.83, 2.65), (8.65, 2.65)], color=PAL["green"][1])
    ax.text(7.74, 2.74, "Strong", ha="center", va="bottom", fontsize=6.8, color=PAL["green"][1])

    draw_poly_arrow(ax, [(3.55, 2.20), (3.55, 1.98), (7.65, 1.98), (7.65, 1.69), (8.65, 1.69)],
                    color=PAL["orange"][1])
    ax.text(5.70, 2.04, "Indoor / Narrow", ha="center", va="bottom", fontsize=6.7, color=PAL["orange"][1])

    draw_poly_arrow(ax, [(1.25, 2.20), (1.25, 1.88), (7.30, 1.88), (7.30, 0.70), (8.65, 0.70)],
                    color=PAL["red"][1])
    ax.text(7.98, 0.77, "$w_{\\max}<1$ mm", ha="center", va="bottom", fontsize=6.7, color=PAL["red"][1])

    out_pdf = Path(__file__).with_name("fig_field_sop_playbook_py.pdf")
    fig.savefig(out_pdf, format="pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"Saved {out_pdf}")


if __name__ == "__main__":
    main()
