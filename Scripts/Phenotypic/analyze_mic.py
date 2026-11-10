#!/usr/bin/env python3
"""Summarize sample-level rifampicin MIC values and make a distribution plot."""

import argparse
import csv
from pathlib import Path
import statistics
import sys

GROUP_ORDER = ("WT", "I491F", "V170F")


def read_measurements(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {"sample_id", "group", "mic_ug_ml"}
        if not reader.fieldnames or not required <= set(reader.fieldnames):
            raise ValueError(
                "Input CSV must contain sample_id, group, and mic_ug_ml columns"
            )
        rows = []
        seen = set()
        for row_number, row in enumerate(reader, start=2):
            sample_id = (row.get("sample_id") or "").strip()
            group = (row.get("group") or "").strip()
            raw_mic = (row.get("mic_ug_ml") or "").strip()
            if not sample_id or sample_id in seen:
                raise ValueError(f"Missing or duplicate sample_id on CSV row {row_number}")
            if group not in GROUP_ORDER:
                raise ValueError(
                    f"Unsupported group {group!r} on CSV row {row_number}; "
                    f"expected {', '.join(GROUP_ORDER)}"
                )
            try:
                mic = float(raw_mic)
            except ValueError as error:
                raise ValueError(
                    f"MIC on CSV row {row_number} must be an uncensored numeric value; "
                    "resolve values such as <=0.25 before analysis"
                ) from error
            if not mic > 0:
                raise ValueError(f"MIC must be positive on CSV row {row_number}")
            seen.add(sample_id)
            rows.append((sample_id, group, mic))
    if not rows:
        raise ValueError("Input CSV contains no MIC measurements")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Sample-level MIC CSV")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory")
    parser.add_argument(
        "--critical-concentration",
        type=float,
        default=1.0,
        help="Reference line in micrograms/mL (default: 1.0)",
    )
    args = parser.parse_args()

    try:
        if args.critical_concentration <= 0:
            raise ValueError("Critical concentration must be positive")
        rows = read_measurements(args.input)
        args.outdir.mkdir(parents=True, exist_ok=True)
        groups = {
            group: [mic for _, row_group, mic in rows if row_group == group]
            for group in GROUP_ORDER
        }
        summary_path = args.outdir / "mic_summary.csv"
        with summary_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["group", "n", "median_mic_ug_ml", "min_mic_ug_ml", "max_mic_ug_ml"])
            for group in GROUP_ORDER:
                values = groups[group]
                if values:
                    writer.writerow(
                        [
                            group,
                            len(values),
                            statistics.median(values),
                            min(values),
                            max(values),
                        ]
                    )

        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        populated = [(group, groups[group]) for group in GROUP_ORDER if groups[group]]
        figure, axis = plt.subplots(figsize=(7, 5))
        axis.boxplot([values for _, values in populated], showfliers=False)
        axis.set_xticks(range(1, len(populated) + 1))
        axis.set_xticklabels([group for group, _ in populated])
        for position, (group, values) in enumerate(populated, start=1):
            jitter = [position + ((index % 7) - 3) * 0.035 for index in range(len(values))]
            axis.scatter(jitter, values, s=28, alpha=0.8, label=group)
        axis.axhline(args.critical_concentration, color="firebrick", linestyle="--")
        axis.set_yscale("log", base=2)
        axis.set_ylabel("Rifampicin MIC (µg/mL)")
        axis.set_xlabel("rpoB group")
        axis.set_title("Rifampicin MIC by mutation group")
        axis.text(
            0.99,
            args.critical_concentration,
            f"  Reference: {args.critical_concentration:g} µg/mL",
            color="firebrick",
            va="bottom",
            ha="right",
            transform=axis.get_yaxis_transform(),
        )
        figure.tight_layout()
        figure.savefig(args.outdir / "rifampicin_mic_by_group.png", dpi=300)
        plt.close(figure)
        print(f"Saved {summary_path} and {args.outdir / 'rifampicin_mic_by_group.png'}")
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    except ImportError as error:
        print(f"ERROR: matplotlib is required to create the MIC figure: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
