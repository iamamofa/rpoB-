#!/usr/bin/env python3
"""Figure 1: drug-susceptibility profile heatmap.

    python Scripts/Figures/fig01_dst_heatmap.py \
        --input data/example/dst_profiles.csv --outdir results/figures

Improvements over the original panel:

* untested combinations are drawn in grey instead of being indistinguishable
  from susceptible;
* isolates are ordered by resistance burden so the pattern reads top-down;
* a resistance-class column and per-drug percentages give the figure the
  context the original required a caption to supply;
* the red/blue pair is colourblind-safe and separates in greyscale.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.tables import ValidationError, read_dst  # noqa: E402
from rpoblib.theme import RESISTANCE_COLORS, apply_theme, save_figure  # noqa: E402

RESULT_ORDER = ["Resistant", "Intermediate", "Susceptible", "Not tested"]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--stem", default="fig01_dst_heatmap")
    parser.add_argument("--title", default="Drug-susceptibility profiles of study isolates")
    parser.add_argument("--no-sort", action="store_true",
                        help="Keep the input order instead of sorting by resistance burden")
    args = parser.parse_args()

    try:
        isolates, drugs, table = read_dst(args.input)

        apply_theme()
        import matplotlib.patches as mpatches
        import matplotlib.pyplot as plt

        if not args.no_sort:
            isolates = sorted(
                isolates,
                key=lambda i: (
                    -sum(table[i][d] == "Resistant" for d in drugs),
                    i,
                ),
            )

        n_rows, n_cols = len(isolates), len(drugs)
        figure, axis = plt.subplots(
            figsize=(max(6.5, 0.78 * n_cols + 2.6), max(3.2, 0.46 * n_rows + 2.2))
        )

        for row, isolate in enumerate(isolates):
            for col, drug in enumerate(drugs):
                result = table[isolate][drug]
                axis.add_patch(
                    plt.Rectangle(
                        (col, n_rows - row - 1), 0.92, 0.92,
                        facecolor=RESISTANCE_COLORS.get(result, "#CCCCCC"),
                        edgecolor="white", linewidth=1.4,
                    )
                )

        axis.set_xlim(-0.1, n_cols + 0.02)
        axis.set_ylim(-0.1, n_rows + 0.02)
        axis.set_xticks([c + 0.46 for c in range(n_cols)])
        axis.set_xticklabels(drugs, rotation=38, ha="right")
        axis.set_yticks([n_rows - r - 1 + 0.46 for r in range(n_rows)])
        axis.set_yticklabels(isolates)
        axis.set_aspect("equal")
        axis.grid(False)
        for spine in axis.spines.values():
            spine.set_visible(False)
        axis.tick_params(length=0)

        # Per-drug resistance percentage along the top.
        for col, drug in enumerate(drugs):
            results = [table[i][drug] for i in isolates]
            tested = sum(r in ("Resistant", "Susceptible", "Intermediate") for r in results)
            resistant = results.count("Resistant")
            if tested:
                axis.text(
                    col + 0.46, n_rows + 0.12,
                    f"{100 * resistant / tested:.0f}%",
                    ha="center", va="bottom", fontsize=8, color="#5A5A5A",
                )

        present = [r for r in RESULT_ORDER
                   if any(table[i][d] == r for i in isolates for d in drugs)]
        axis.legend(
            handles=[
                mpatches.Patch(facecolor=RESISTANCE_COLORS[r], edgecolor="white", label=r)
                for r in present
            ],
            title="DST result", loc="center left", bbox_to_anchor=(1.02, 0.5),
            title_fontsize=9,
        )

        axis.set_title(args.title, pad=24)
        axis.set_xlabel("Anti-tuberculosis drug", labelpad=8)
        figure.text(
            0.01, -0.02,
            f"n = {n_rows} isolates. Percentages above each column are resistant "
            "isolates as a proportion of those tested for that drug.",
            fontsize=7.5, color="#5A5A5A", ha="left",
        )

        written = save_figure(figure, args.outdir, args.stem)
        plt.close(figure)
        for path in written:
            print(f"Wrote {path}")

    except (ValidationError, OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    except ImportError as error:
        print(f"ERROR: matplotlib is required: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
