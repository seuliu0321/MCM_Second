"""Publication-grade Matplotlib styling wrapper for MCM_Second.

Wraps the shared `mcm_style.py` design system and enforces pure English
publication formatting, TrueType PDF font embedding (fonttype=42), NPG + Morandi
palettes, and vector PDF-only output to `figures/`.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

_MCM_STYLE_PATH = Path(r"C:\Users\13669\.gemini\config\skills\draw_mcm\scripts\mcm_style.py")


def _load_mcm_style_module():
    if _MCM_STYLE_PATH.exists():
        spec = importlib.util.spec_from_file_location("mcm_style", str(_MCM_STYLE_PATH))
        if spec is not None and spec.loader is not None:
            mod = importlib.util.module_from_spec(spec)
            sys.modules["mcm_style"] = mod
            spec.loader.exec_module(mod)
            return mod
    return None


_MCM = _load_mcm_style_module()

if _MCM is not None:
    PALETTES: dict[str, list[str]] = _MCM.PALETTES
    LINESTYLES: list[str] = list(_MCM.LINESTYLES)
    MARKERS: list[str] = list(_MCM.MARKERS)
    FIGSIZE_PRESETS: dict[str, tuple[float, float]] = dict(_MCM.FIGSIZE_PRESETS)
    get_figsize = _MCM.get_figsize
    polish_axes = _MCM.polish_axes
    add_panel_labels = _MCM.add_panel_labels
    _apply_mcm_style = _MCM.apply_mcm_style
    _save_mcm_figure = _MCM.save_mcm_figure
else:
    from cycler import cycler

    PALETTES = {
        "npg": [
            "#E64B35",
            "#4DBBD5",
            "#00A087",
            "#3C5488",
            "#F39B7F",
            "#8491B4",
            "#91D1C2",
            "#7E6148",
        ],
        "morandi_fill": [
            "#E8F1F8",
            "#E9F5EE",
            "#FDF0E6",
            "#FBEAEA",
            "#F1ECF7",
            "#F7F8FA",
        ],
        "morandi_edge": [
            "#4A7EB3",
            "#3B8E6C",
            "#D47A3A",
            "#C24B4B",
            "#7A5EA8",
            "#8D99AE",
        ],
    }
    LINESTYLES = ["-", "--", "-.", ":"]
    MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
    FIGSIZE_PRESETS = {
        "single": (5.2, 3.4),
        "wide": (6.5, 3.2),
        "two_panel": (6.5, 2.85),
        "three_panel": (6.5, 2.35),
        "grid_2x2": (6.5, 5.0),
        "grid_4x3": (6.5, 7.2),
        "half": (3.15, 2.4),
        "nature_single": (3.5, 2.6),
        "nature_double": (7.2, 4.2),
    }

    def get_figsize(layout: str = "single", aspect: float | None = None) -> tuple[float, float]:
        w, h = FIGSIZE_PRESETS[layout]
        if aspect is not None:
            h = round(w * aspect, 2)
        return (w, h)

    def _apply_mcm_style(
        font_family: str = "serif",
        palette: str = "npg",
        base_size: float = 10.0,
        grid: bool = True,
    ) -> list[str]:
        colors = list(PALETTES[palette])
        mpl.rcParams.update(
            {
                "font.family": font_family,
                "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
                "mathtext.fontset": "stix",
                "font.size": base_size,
                "axes.titlesize": base_size + 1.0,
                "axes.labelsize": base_size + 0.5,
                "xtick.labelsize": base_size - 1.0,
                "ytick.labelsize": base_size - 1.0,
                "legend.fontsize": base_size - 1.0,
                "axes.spines.top": False,
                "axes.spines.right": False,
                "axes.linewidth": 0.9,
                "axes.edgecolor": "#333333",
                "axes.labelcolor": "#1A1A1A",
                "axes.axisbelow": True,
                "axes.prop_cycle": cycler(color=colors),
                "axes.grid": grid,
                "grid.color": "#CCCCCC",
                "grid.linestyle": "--",
                "grid.linewidth": 0.6,
                "grid.alpha": 0.45,
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
                "svg.fonttype": "none",
                "savefig.dpi": 300,
                "savefig.bbox": "tight",
                "savefig.pad_inches": 0.04,
                "savefig.facecolor": "white",
            }
        )
        return colors

    def polish_axes(
        ax: plt.Axes,
        xlabel: str | None = None,
        ylabel: str | None = None,
        title: str | None = None,
        grid_axis: str = "both",
        despine: bool = True,
    ) -> plt.Axes:
        if xlabel is not None:
            ax.set_xlabel(xlabel, labelpad=4)
        if ylabel is not None:
            ax.set_ylabel(ylabel, labelpad=4)
        if title is not None:
            ax.set_title(title, pad=7, fontweight="semibold")
        if despine:
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
        ax.set_axisbelow(True)
        if grid_axis in ("x", "y", "both"):
            ax.grid(True, axis=grid_axis, linestyle="--", linewidth=0.6, alpha=0.45, color="#CCCCCC")
        elif grid_axis == "none":
            ax.grid(False)
        return ax

    def add_panel_labels(
        axes: Sequence[plt.Axes] | np.ndarray,
        labels: Sequence[str] | None = None,
        loc: tuple[float, float] = (-0.13, 1.06),
        fontsize: float = 11.0,
    ) -> None:
        flat_axes = list(np.ravel(axes))
        if labels is None:
            labels = [f"({chr(ord('a') + i)})" for i in range(len(flat_axes))]
        for ax, tag in zip(flat_axes, labels):
            ax.text(
                loc[0],
                loc[1],
                tag,
                transform=ax.transAxes,
                fontsize=fontsize,
                fontweight="bold",
                va="top",
                ha="left",
                color="#1A1A1A",
            )

    def _save_mcm_figure(
        fig: plt.Figure,
        out_stem: str | Path,
        formats: Iterable[str] = ("pdf",),
        dpi: int = 300,
        tight: bool = True,
    ) -> list[Path]:
        out_stem = Path(out_stem)
        out_stem.parent.mkdir(parents=True, exist_ok=True)
        if tight:
            try:
                fig.tight_layout()
            except Exception:
                pass
        saved: list[Path] = []
        for fmt in formats:
            ext = fmt.lower().lstrip(".")
            target = out_stem.with_suffix(f".{ext}")
            kwargs = {"format": ext, "bbox_inches": "tight", "pad_inches": 0.04}
            if ext in ("png", "tif", "tiff"):
                kwargs["dpi"] = dpi
            fig.savefig(target, **kwargs)
            saved.append(target)
        return saved


NPG_COLORS: list[str] = list(PALETTES["npg"])
MORANDI_FILL: list[str] = list(PALETTES["morandi_fill"])
MORANDI_EDGE: list[str] = list(PALETTES["morandi_edge"])


def apply_paper_style(base_size: float = 10.0, grid: bool = True) -> list[str]:
    """Configure Matplotlib rcParams for serif/Times O-award MCM figures."""
    colors = _apply_mcm_style(font_family="serif", palette="npg", base_size=base_size, grid=grid)
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["ps.fonttype"] = 42
    mpl.rcParams["svg.fonttype"] = "none"
    return colors


def save_paper_figure(
    fig: plt.Figure,
    out_stem: str | Path,
    formats: Iterable[str] = ("pdf",),
    dpi: int = 300,
    tight: bool = True,
) -> list[Path]:
    """Save publication figure (defaults to vector PDF only, avoiding stray PNGs)."""
    return _save_mcm_figure(fig, out_stem=out_stem, formats=tuple(formats), dpi=dpi, tight=tight)


__all__ = [
    "PALETTES",
    "NPG_COLORS",
    "MORANDI_FILL",
    "MORANDI_EDGE",
    "LINESTYLES",
    "MARKERS",
    "FIGSIZE_PRESETS",
    "apply_paper_style",
    "get_figsize",
    "polish_axes",
    "add_panel_labels",
    "save_paper_figure",
]
