#!/usr/bin/env python3
"""Analyse rifampicin MIC distributions across rpoB genotype groups.

    python Scripts/Phenotypic/analyze_mic.py \
        --input data/example/rifampicin_mic.csv --outdir results/phenotype

Writes mic_summary.csv (per-group descriptives) and mic_stats.json (omnibus
Kruskal-Wallis plus Dunn's post-hoc comparisons).  Figure 2 is drawn from
those files by Scripts/Figures/fig02_mic_distribution.py.

Statistical choices
-------------------
MIC values come from doubling dilutions: they are ordinal, heavily tied and
bounded by the tested panel.  The omnibus test is therefore Kruskal-Wallis
with tie correction, and the post-hoc test is Dunn's, which decomposes the
same pooled ranking.  Running pairwise Mann-Whitney tests instead would
re-rank within each pair and would not follow from the omnibus result.

p-values are adjusted for multiple comparisons (Holm by default).  The
unadjusted values are reported alongside so a reader can see both.

Group sample sizes are always derived from the data.  The manuscript contains
a discrepancy for the wild-type group (Figure 9 reports n=20, Table 6 reports
n=3); nothing here hard-codes either value, so whichever file you supply is
what gets reported.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import statistics
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.config import load_config  # noqa: E402
from rpoblib.stats import dunn_test, format_p, kruskal_wallis  # noqa: E402
from rpoblib.tables import ValidationError, read_mic, write_rows  # noqa: E402


def quantile(values: list[float], q: float) -> float:
    """Linear-interpolation quantile; avoids a SciPy dependency."""
    if not values:
        return float("nan")
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    position = q * (len(ordered) - 1)
    low = int(position)
    high = min(low + 1, len(ordered) - 1)
    weight = position - low
    return ordered[low] * (1 - weight) + ordered[high] * weight


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--input", type=Path, required=True, help="Sample-level MIC CSV")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--critical-concentration", type=float, default=None,
                        help="Override the critical concentration from the config")
    parser.add_argument("--adjust", default=None,
                        choices=["holm", "bonferroni", "bh", "none"],
                        help="Multiple-comparison adjustment (default: from config)")
    args = parser.parse_args()

    try:
        config = load_config(args.config)
        critical = args.critical_concentration or config.critical_concentration
        adjust = args.adjust or str(config.get("phenotype", "posthoc_adjustment",
                                               default="holm"))
        if critical <= 0:
            raise ValidationError("Critical concentration must be positive")

        _, records = read_mic(args.input)
        args.outdir.mkdir(parents=True, exist_ok=True)

        order = [g for g in config.group_order
                 if any(r.group == g for r in records)]
        grouped = {g: [r.mic for r in records if r.group == g] for g in order}

        print(f"Read {len(records)} isolates from {args.input.name}")
        print(f"Critical concentration: {critical:g} ug/mL\n")

        summary_rows = []
        print(f"  {'group':<8}{'n':>4}{'median':>9}{'IQR':>18}{'range':>16}"
              f"{'>= CC':>10}")
        for group in order:
            values = grouped[group]
            above = [v for v in values if v >= critical]
            q1, q3 = quantile(values, 0.25), quantile(values, 0.75)
            summary_rows.append(
                {
                    "group": group,
                    "n": len(values),
                    "median_mic_ug_ml": round(statistics.median(values), 4),
                    "q1_mic_ug_ml": round(q1, 4),
                    "q3_mic_ug_ml": round(q3, 4),
                    "min_mic_ug_ml": min(values),
                    "max_mic_ug_ml": max(values),
                    "geometric_mean_ug_ml": round(
                        statistics.geometric_mean(values), 4
                    ),
                    "n_at_or_above_cc": len(above),
                    "percent_at_or_above_cc": round(100 * len(above) / len(values), 1),
                    "critical_concentration_ug_ml": critical,
                }
            )
            print(
                f"  {group:<8}{len(values):>4}"
                f"{statistics.median(values):>9.3g}"
                f"{f'{q1:.3g}-{q3:.3g}':>18}"
                f"{f'{min(values):.3g}-{max(values):.3g}':>16}"
                f"{f'{len(above)}/{len(values)}':>10}"
            )
        write_rows(args.outdir / "mic_summary.csv", summary_rows)

        stats_payload: dict = {
            "critical_concentration_ug_ml": critical,
            "group_order": order,
            "adjustment": adjust,
            "groups": {g: grouped[g] for g in order},
        }

        testable = {g: v for g, v in grouped.items() if len(v) >= 2}
        if len(testable) < 2:
            print(
                "\nFewer than two groups have at least two measurements; "
                "no hypothesis test was run. Descriptive statistics only."
            )
            stats_payload["omnibus"] = None
            stats_payload["posthoc"] = []
        else:
            if len(testable) < len(order):
                skipped = sorted(set(order) - set(testable))
                print(f"\n  note: groups excluded from testing (n<2): {skipped}")
            omnibus = kruskal_wallis(testable)
            print(f"\n{omnibus.describe()}")
            stats_payload["omnibus"] = omnibus.as_dict()

            posthoc = dunn_test(
                testable, method=adjust,
                order=[g for g in order if g in testable],
            )
            print(f"\nDunn's post-hoc test ({adjust}-adjusted):")
            for result in posthoc:
                print(
                    f"  {result.group_a:>6} vs {result.group_b:<6} "
                    f"z = {result.z:+6.2f}   raw {format_p(result.pvalue_raw)}   "
                    f"adjusted {format_p(result.pvalue_adjusted)}   "
                    f"Cliff's d = {result.cliffs_delta:+.2f}"
                )
            stats_payload["posthoc"] = [r.as_dict() for r in posthoc]

            if omnibus.pvalue >= 0.05:
                print(
                    "\n  The omnibus test is not significant; post-hoc "
                    "comparisons are reported for completeness only and "
                    "should not be interpreted as group differences."
                )

        (args.outdir / "mic_stats.json").write_text(
            json.dumps(stats_payload, indent=2) + "\n", encoding="utf-8"
        )
        print(f"\nWrote {args.outdir / 'mic_summary.csv'} and "
              f"{args.outdir / 'mic_stats.json'}")
        print("Draw the figure with: python Scripts/Figures/fig02_mic_distribution.py "
              f"--results {args.outdir}")

    except (ValidationError, OSError, ValueError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
