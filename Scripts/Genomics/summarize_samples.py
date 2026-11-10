#!/usr/bin/env python3
"""Validate and summarize sample-level WGS mutation metadata."""

import argparse
import csv
from collections import Counter
from pathlib import Path
import sys

VALID_MUTATIONS = {"I491F", "V170F"}


def load_samples(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not {"sample_id", "mutation"} <= set(reader.fieldnames):
            raise ValueError("Input CSV must contain sample_id and mutation columns")
        rows = list(reader)

    seen = set()
    for row_number, row in enumerate(rows, start=2):
        sample_id = (row.get("sample_id") or "").strip()
        mutation = (row.get("mutation") or "").strip()
        if not sample_id:
            raise ValueError(f"Missing sample_id on CSV row {row_number}")
        if sample_id in seen:
            raise ValueError(f"Duplicate sample_id {sample_id!r}")
        if mutation not in VALID_MUTATIONS:
            raise ValueError(
                f"Unsupported mutation {mutation!r} on CSV row {row_number}; "
                f"expected one of {', '.join(sorted(VALID_MUTATIONS))}"
            )
        row["sample_id"] = sample_id
        row["mutation"] = mutation
        seen.add(sample_id)
    if not rows:
        raise ValueError("Input CSV contains no sample records")
    return reader.fieldnames, rows


def write_summary(path, rows, fieldnames):
    dimensions = [
        name
        for name in ("mutation", "lineage", "sublineage", "resistance_class", "structural_model")
        if name in fieldnames and name != "mutation"
    ]
    output_fields = ["dimension", "category", "n_samples"]
    counts = Counter()
    for row in rows:
        counts[("mutation", row["mutation"])] += 1
        for dimension in dimensions:
            category = (row.get(dimension) or "").strip() or "Not reported"
            counts[(dimension, category)] += 1

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=output_fields)
        writer.writeheader()
        for (dimension, category), count in sorted(counts.items()):
            writer.writerow(
                {"dimension": dimension, "category": category, "n_samples": count}
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Sample-level metadata CSV")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory")
    parser.add_argument(
        "--check-publication-counts",
        action="store_true",
        help="Require 16 I491F and 6 V170F records as reported in the supplement",
    )
    args = parser.parse_args()

    try:
        fieldnames, rows = load_samples(args.input)
        counts = Counter(row["mutation"] for row in rows)
        if args.check_publication_counts and counts != Counter({"I491F": 16, "V170F": 6}):
            raise ValueError(
                "Publication count check failed: expected 16 I491F and 6 V170F; "
                f"observed I491F={counts['I491F']}, V170F={counts['V170F']}"
            )
        args.outdir.mkdir(parents=True, exist_ok=True)
        write_summary(args.outdir / "sample_summary.csv", rows, fieldnames)
        print(
            f"Validated {len(rows)} unique samples "
            f"(I491F={counts['I491F']}, V170F={counts['V170F']})"
        )
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
