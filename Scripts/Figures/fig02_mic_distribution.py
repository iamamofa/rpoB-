#!/usr/bin/env python3
"""Figure 2: rifampicin MIC distribution by rpoB genotype.

    python Scripts/Phenotypic/analyze_mic.py --input <mic.csv> --outdir results/phenotype
    python Scripts/Figures/fig02_mic_distribution.py --results results/phenotype

Reads mic_summary.csv and mic_stats.json so the statistics annotated on the
figure are the ones actually computed, never numbers typed into a caption.
If the analysis is re-run on different data the figure follows automatically.

The y-axis is log2 because MIC panels are doubling dilutions; a linear axis
compresses the susceptible range into an uninterpretable band.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.stats import format_p  # noqa: E402
from rpoblib.theme import GROUP_COLORS, apply_theme, group_color, save_figure  # noqa: E402


def deterministic_jitter(count: int, width: float = 0.17) -> list[float]:
    """Symmetric, reproducible horizontal offsets - no RNG, no reseeding."""
    if count == 1:
        return [0.0]
    step = (2 * width) / (count - 1)
    raw = [(-width + i * step) for i in range(count)]
    # Interleave so dense regions spread outwards rather than piling up.
    order = sorted(range(count), key=lambda i: (abs(i - (count - 1) / 2), i))
    out = [0.0] * count
    for slot, index in enumerate(order):
        out[index] = raw[slot]
    return out


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--results", type=Path, required=True,
                        help="Directory containing mic_summary.csv and mic_stats.json")
    parser.add_argument("--outdir", type=Path, default=None,
                        help="Figure output directory (default: results/figures)")
    parser.add_argument("--stem", default="fig02_mic_distribution")
    parser.add_argument("--no-stats", action="store_true",
                        help="Draw the distribution without statistical annotation")
    args = parser.parse_args()

    try:
        stats_path = args.results / "mic_stats.json"
        if not stats_path.is_file():
            raise FileNotFoundError(
                f"{stats_path} not found. Run Scripts/Phenotypic/analyze_mic.py first."
            )
        payload = json.loads(stats_path.read_text(encoding="utf-8"))
        groups = {k: list(v) for k, v in payload["groups"].items()}
        order = [g for g in payload["group_order"] if groups.get(g)]
        critical = float(payload["critical_concentration_ug_ml"])
        outdir = args.outdir or (args.results.parent / "figures")

        apply_theme()
        import matplotlib.pyplot as plt
        import numpy as np

        figure, axis = plt.subplots(figsize=(7.4, 5.4))

        for position, group in enumerate(order, start=1):
            values = groups[group]
            color = group_color(group)
            box = axis.boxplot(
                [values], positions=[position], widths=0.52,
                showfliers=False, patch_artist=True, zorder=2,
            )
            for patch in box["boxes"]:
                patch.set_facecolor(color)
                patch.set_alpha(0.22)
                patch.set_edgecolor(color)
                patch.set_linewidth(1.4)
            for key in ("whiskers", "caps"):
                for item in box[key]:
                    item.set_color(color)
                    item.set_linewidth(1.2)
            for median in box["medians"]:
                median.set_color(color)
                median.set_linewidth(2.2)

            offsets = deterministic_jitter(len(values))
            axis.scatter(
                [position + o for o in offsets], values,
                s=34, color=color, alpha=0.9, zorder=3,
                edgecolor="white", linewidth=0.6,
            )
            median_value = float(np.median(values))
            axis.annotate(
                f"median\n{median_value:g} µg/mL",
                xy=(position + 0.31, median_value),
                xytext=(position + 0.37, median_value),
                fontsize=8, color=color, va="center", ha="left", fontweight="bold",
            )

        axis.axhline(critical, color="#C1352B", linestyle="--", linewidth=1.3, zorder=1)
        axis.text(
            len(order) + 0.56, critical,
            f"critical concentration\n{critical:g} µg/mL",
            color="#C1352B", fontsize=8, va="center", ha="left",
        )

        axis.set_yscale("log", base=2)
        # Label the axis with real MIC concentrations. The default log2
        # formatter prints 2^-2 / 2^3, which no clinical reader reads as
        # 0.25 and 8 ug/mL.
        every = [v for g in order for v in groups[g]]
        lo = 2 ** math.floor(math.log2(min(every)))
        hi = 2 ** math.ceil(math.log2(max(every)))
        ticks, value = [], lo
        while value <= hi:
            ticks.append(value)
            value *= 2
        axis.set_yticks(ticks)
        axis.set_yticklabels([f"{t:g}" for t in ticks])
        axis.minorticks_off()
        axis.set_ylim(lo / 1.6, hi * 2.6)
        axis.set_xlim(0.45, len(order) + 1.0)
        axis.set_xticks(range(1, len(order) + 1))
        axis.set_xticklabels(
            [f"{g}\n(n = {len(groups[g])})" for g in order], fontweight="bold"
        )
        for tick, group in zip(axis.get_xticklabels(), order):
            tick.set_color(GROUP_COLORS.get(group, "#1A1A1A"))
        axis.set_ylabel("Rifampicin MIC (µg/mL)")
        axis.set_xlabel("")
        axis.set_title("Rifampicin MIC distribution by $\\it{rpoB}$ genotype", pad=14)
        axis.grid(axis="x", visible=False)

        omnibus = payload.get("omnibus")
        if omnibus and not args.no_stats:
            lines = [
                "Kruskal–Wallis",
                f"H({omnibus['dof']}) = {omnibus['statistic']:.2f}, "
                f"{format_p(omnibus['pvalue'])}",
                f"ε² = {omnibus['epsilon_squared']:.2f}",
            ]
            posthoc = payload.get("posthoc") or []
            if posthoc:
                lines.append("")
                lines.append(f"Dunn ({payload.get('adjustment', 'holm')}-adjusted)")
                for result in posthoc:
                    lines.append(
                        f"{result['group_a']} vs {result['group_b']}: "
                        f"{format_p(result['pvalue_adjusted'])}"
                    )
            axis.text(
                0.015, 0.975, "\n".join(lines),
                transform=axis.transAxes, ha="left", va="top", fontsize=7.8,
                linespacing=1.45,
                bbox=dict(boxstyle="round,pad=0.5", facecolor="white",
                          edgecolor="#D8D8D8", linewidth=0.8),
            )

        figure.text(
            0.01, -0.03,
            "Points are individual isolates. Boxes show median and interquartile "
            "range; whiskers extend to 1.5×IQR.\nMIC values are doubling "
            "dilutions, so the axis is log₂-scaled.",
            fontsize=7.5, color="#5A5A5A", ha="left", linespacing=1.4,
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
