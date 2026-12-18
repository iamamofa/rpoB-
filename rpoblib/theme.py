"""One publication figure style for the whole project.

Every figure script imports from here so panels in the same manuscript share
typography, colour and output settings.  The palette is colourblind-safe
(Okabe-Ito derived) and keeps a consistent meaning across figures:

* group colours are fixed per rpoB genotype, so WT is the same green in the
  MIC figure, the docking figure and the structure renders;
* resistant/susceptible use a red/blue pair that remains distinguishable under
  deuteranopia and in greyscale, unlike the pure red/blue of the original DST
  heatmap.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

__all__ = [
    "GROUP_COLORS",
    "GROUP_ORDER",
    "RESISTANCE_COLORS",
    "SEQUENTIAL_CMAP",
    "apply_theme",
    "group_color",
    "save_figure",
]

GROUP_ORDER: tuple[str, ...] = ("WT", "I491F", "V170F")

GROUP_COLORS: dict[str, str] = {
    "WT": "#1B7F5A",      # green
    "I491F": "#1F5FA8",   # blue
    "V170F": "#D4691E",   # orange
}

RESISTANCE_COLORS: dict[str, str] = {
    "Resistant": "#C1352B",
    "Susceptible": "#2E6FAF",
    "Intermediate": "#E0A32E",
    "Not tested": "#D9D9D9",
    "Not reported": "#D9D9D9",
}

INTERACTION_COLORS: dict[str, str] = {
    "hydrogen_bonds": "#1F5FA8",
    "hydrophobic_contacts": "#1B7F5A",
}

SEQUENTIAL_CMAP = "viridis"
DIVERGING_CMAP = "RdBu_r"

INK = "#1A1A1A"
MUTED = "#5A5A5A"
GRID = "#D8D8D8"

_FONT_STACK = [
    "Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans", "Liberation Sans", "sans-serif",
]


def apply_theme(*, base_size: float = 10.0) -> None:
    """Install the project's matplotlib defaults. Safe to call repeatedly."""
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 600,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.08,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "font.family": "sans-serif",
            "font.sans-serif": _FONT_STACK,
            "font.size": base_size,
            "axes.titlesize": base_size + 2,
            "axes.titleweight": "bold",
            "axes.labelsize": base_size + 0.5,
            "axes.labelcolor": INK,
            "axes.edgecolor": INK,
            "axes.linewidth": 0.9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "grid.alpha": 0.7,
            "xtick.color": INK,
            "ytick.color": INK,
            "xtick.labelsize": base_size - 0.5,
            "ytick.labelsize": base_size - 0.5,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "legend.frameon": False,
            "legend.fontsize": base_size - 0.5,
            "mathtext.default": "regular",
            "pdf.fonttype": 42,   # editable text in Illustrator/Inkscape
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def group_color(label: str, default: str = MUTED) -> str:
    return GROUP_COLORS.get(label, default)


def save_figure(figure: Any, outdir: str | Path, stem: str, *, formats=("png", "pdf")) -> list[Path]:
    """Write a figure in several formats and return the paths written."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for extension in formats:
        path = outdir / f"{stem}.{extension}"
        figure.savefig(path)
        written.append(path)
    return written


def italic_gene(name: str = "rpoB") -> str:
    """Gene names are italicised in the manuscript; keep it consistent."""
    return f"$\\it{{{name}}}$"
