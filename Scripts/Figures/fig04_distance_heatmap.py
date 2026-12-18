#!/usr/bin/env python3
"""Figure 4: mutation-to-rifampicin distance heatmap.

    python Scripts/Structural/measure_contacts.py
    python Scripts/Figures/fig04_distance_heatmap.py --results results/structural

Reads mutation_distances.csv, so the figure can only ever show distances that
were actually measured against the verified residue positions.

What changed relative to the original panel
-------------------------------------------
The original heatmap reported V170 at 81 A and I491 at 39 A from the ligand.
Those values came from reading author residues 170 and 491 of chain D, which
is rpoC rather than rpoB, and from taking the centroid of every HETATM
(pooling rifampicin with the structural Zn and Mg ions).  Measured correctly,
both residues are in van der Waals contact with rifampicin.  Three distance
conventions are shown side by side so the figure cannot be read as a single
unexplained number: CA-to-centroid is the largest and least informative, and
nearest-heavy-atom is what determines whether a residue lines the pocket.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.theme import apply_theme, save_figure  # noqa: E402

METRICS = [
    ("nearest_heavy_atom", "Nearest heavy atom\n(residue to ligand)"),
    ("ca_to_nearest_ligand_atom", "C\u03b1 to nearest\nligand atom"),
    ("ca_to_centroid", "C\u03b1 to ligand\ncentroid"),
]

VDW_CONTACT = 4.5  # angstrom; below this a residue is in direct contact


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--results", type=Path, required=True,
                        help="Directory containing mutation_distances.csv")
    parser.add_argument("--outdir", type=Path, default=None)
    parser.add_argument("--stem", default="fig04_distance_heatmap")
    args = parser.parse_args()

    try:
        source = args.results / "mutation_distances.csv"
        if not source.is_file():
            raise FileNotFoundError(
                f"{source} not found. Run Scripts/Structural/measure_contacts.py first."
            )
        with source.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        if not rows:
            raise ValueError(f"{source} contains no measurements")

        outdir = args.outdir or (args.results.parent / "figures")

        apply_theme()
        import matplotlib.pyplot as plt
        import numpy as np

        labels = [
            f"{r['residue'].capitalize()}{r['literature_position']}"
            f"\n({r.get('chain', '?')}:{r['structure_position']})"
            for r in rows
        ]
        matrix = np.array(
            [[float(r[key]) for key, _ in METRICS] for r in rows], dtype=float
        )

        figure, axis = plt.subplots(
            figsize=(1.95 * len(METRICS) + 2.6, 1.35 * len(rows) + 2.7)
        )
        image = axis.imshow(
            matrix, cmap="viridis_r", aspect="auto",
            vmin=0, vmax=max(12.0, float(matrix.max()) * 1.05),
        )

        for row in range(matrix.shape[0]):
            for col in range(matrix.shape[1]):
                value = matrix[row, col]
                normalised = value / max(12.0, float(matrix.max()) * 1.05)
                axis.text(
                    col, row, f"{value:.2f} Å",
                    ha="center", va="center", fontsize=11, fontweight="bold",
                    color="white" if normalised < 0.55 else "#1A1A1A",
                )

        axis.set_xticks(range(len(METRICS)))
        axis.set_xticklabels([label for _, label in METRICS], fontsize=9)
        axis.set_yticks(range(len(rows)))
        axis.set_yticklabels(labels, fontsize=10, fontweight="bold")
        axis.grid(False)
        axis.set_title(
            "Distance from each mutation site to rifampicin", pad=14
        )

        colorbar = figure.colorbar(image, ax=axis, fraction=0.045, pad=0.03)
        colorbar.set_label("Distance (Å)", fontsize=9)
        colorbar.ax.axhline(VDW_CONTACT, color="#C1352B", linewidth=1.6)
        colorbar.ax.text(
            1.9, VDW_CONTACT, f" {VDW_CONTACT:g} Å\n van der Waals\n contact",
            color="#C1352B", fontsize=7.5, va="center", ha="left",
            transform=colorbar.ax.get_yaxis_transform(),
        )

        in_contact = [
            r for r in rows if float(r["nearest_heavy_atom"]) <= VDW_CONTACT
        ]
        quantifier = "Both" if len(rows) == 2 else f"All {len(rows)}"
        note = (
            f"{quantifier} sites are within {VDW_CONTACT:g} Å of rifampicin "
            "and therefore line the binding pocket."
            if len(in_contact) == len(rows)
            else f"{len(in_contact)} of {len(rows)} sites are within "
                 f"{VDW_CONTACT:g} Å of rifampicin."
        )
        figure.text(
            0.01, -0.04,
            f"{note}\nMeasured on {rows[0].get('source', 'the reference structure')}, "
            f"chain {rows[0].get('chain', '?')}. Author numbering in parentheses.",
            fontsize=7.5, color="#5A5A5A", ha="left", linespacing=1.5,
        )

        written = save_figure(figure, outdir, args.stem)
        plt.close(figure)
        for path in written:
            print(f"Wrote {path}")

    except (OSError, ValueError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    except ImportError as error:
        print(f"ERROR: matplotlib is required: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
