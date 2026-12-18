#!/usr/bin/env python3
"""Validate and summarise sample-level WGS mutation metadata.

    python Scripts/Genomics/summarize_samples.py \
        --input data/example/sample_metadata.csv --outdir results/genomics

Writes sample_summary.csv (counts per dimension) and sample_crosstab.csv
(mutation against each other recorded dimension), which is what the
manuscript's descriptive tables need.

This summarises an already-called dataset.  It does not call variants from
reads; the calls must come from a variant-calling pipeline (TB-Profiler,
MTBseq or equivalent) and the caller and version belong in the methods.
"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.tables import ValidationError, read_samples, write_rows  # noqa: E402

# Dimensions summarised when the column is present.
DIMENSIONS = (
    "lineage", "sublineage", "country", "year", "year_of_collection",
    "resistance_class", "drug_resistance_profile", "structural_model",
)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--expect", default=None,
                        help="Assert counts, e.g. 'I491F=16,V170F=6'")
    args = parser.parse_args()

    try:
        fieldnames, records = read_samples(args.input)
        args.outdir.mkdir(parents=True, exist_ok=True)

        counts = Counter(r.mutation for r in records)
        print(f"Validated {len(records)} unique samples from {args.input.name}")
        for mutation, count in sorted(counts.items()):
            print(f"  {mutation:<8}{count:>4}")

        if args.expect:
            expected = Counter()
            for item in args.expect.split(","):
                key, _, value = item.partition("=")
                if not value.strip().isdigit():
                    raise ValidationError(
                        f"--expect entry {item!r} must look like MUTATION=COUNT"
                    )
                expected[key.strip()] = int(value)
            if counts != expected:
                raise ValidationError(
                    f"Count check failed. Expected {dict(expected)}, "
                    f"observed {dict(counts)}."
                )
            print(f"  count check passed: {dict(expected)}")

        present = [d for d in DIMENSIONS if d in fieldnames]

        summary_rows = [
            {"dimension": "mutation", "category": mutation, "n_samples": count,
             "percent": round(100 * count / len(records), 1)}
            for mutation, count in sorted(counts.items())
        ]
        for dimension in present:
            tally = Counter(
                (r.extra.get(dimension) or "").strip() or "Not reported"
                for r in records
            )
            for category, count in sorted(tally.items()):
                summary_rows.append(
                    {
                        "dimension": dimension,
                        "category": category,
                        "n_samples": count,
                        "percent": round(100 * count / len(records), 1),
                    }
                )
        write_rows(args.outdir / "sample_summary.csv", summary_rows)

        crosstab_rows = []
        for dimension in present:
            categories = sorted(
                {(r.extra.get(dimension) or "").strip() or "Not reported"
                 for r in records}
            )
            for category in categories:
                row = {"dimension": dimension, "category": category}
                for mutation in sorted(counts):
                    row[mutation] = sum(
                        1 for r in records
                        if r.mutation == mutation
                        and ((r.extra.get(dimension) or "").strip() or "Not reported")
                        == category
                    )
                row["total"] = sum(row[m] for m in counts)
                crosstab_rows.append(row)
        if crosstab_rows:
            write_rows(args.outdir / "sample_crosstab.csv", crosstab_rows)
            print(f"\n  cross-tabulated against: {', '.join(present)}")
        else:
            print("\n  no optional metadata columns present; crosstab skipped")

        print(f"\nWrote summaries to {args.outdir}")

    except (ValidationError, OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
