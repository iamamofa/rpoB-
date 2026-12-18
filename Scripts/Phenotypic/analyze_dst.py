#!/usr/bin/env python3
"""Summarise isolate-by-drug drug-susceptibility testing results.

    python Scripts/Phenotypic/analyze_dst.py \
        --input data/example/dst_profiles.csv --outdir results/phenotype

Writes dst_long.csv (tidy isolate/drug/result rows), dst_drug_summary.csv
(per-drug resistance proportions) and dst_resistance_class.csv (WHO-style
classification per isolate).  Figure 1 is drawn from these by
Scripts/Figures/fig01_dst_heatmap.py.

Untested drugs are kept distinct from susceptible ones.  A blank cell is
recorded as "Not tested" and excluded from the denominator of every
proportion; counting it as susceptible would understate resistance.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.tables import ValidationError, read_dst, write_rows  # noqa: E402

# Drug-column name fragments used to classify isolates. Matching is on the
# upper-cased column name so that combination columns such as
# "KAN/CAP/VIO" are recognised as second-line injectables.
RIFAMPICIN = ("RIF",)
ISONIAZID = ("INH",)
FLUOROQUINOLONE = ("FLQ", "FQ", "LFX", "MFX", "LEVO", "MOXI", "OFL", "CIP")
INJECTABLE = ("KAN", "AMK", "CAP", "VIO", "AMIKACIN", "KANAMYCIN", "CAPREOMYCIN")


def matches(column: str, fragments: tuple[str, ...]) -> bool:
    upper = column.upper()
    return any(fragment in upper for fragment in fragments)


def classify(results: dict[str, str], drugs: list[str]) -> str:
    """WHO-style resistance class from the available drug results."""
    def any_resistant(fragments: tuple[str, ...]) -> bool:
        return any(
            results.get(d) == "Resistant" for d in drugs if matches(d, fragments)
        )

    rif = any_resistant(RIFAMPICIN)
    inh = any_resistant(ISONIAZID)
    flq = any_resistant(FLUOROQUINOLONE)
    inj = any_resistant(INJECTABLE)

    if not rif:
        return "Not RR-TB"
    if rif and inh and flq and inj:
        return "XDR (pre-2021 definition)"
    if rif and inh and flq:
        return "Pre-XDR"
    if rif and inh:
        return "MDR-TB"
    return "RR-TB"


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", type=Path, required=True,
                        help="Wide CSV: first column isolate id, remaining columns drugs")
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    try:
        isolates, drugs, table = read_dst(args.input)
        args.outdir.mkdir(parents=True, exist_ok=True)
        print(f"Read {len(isolates)} isolates x {len(drugs)} drugs "
              f"from {args.input.name}\n")

        long_rows = [
            {"isolate_id": isolate, "drug": drug, "result": table[isolate][drug]}
            for isolate in isolates
            for drug in drugs
        ]
        write_rows(args.outdir / "dst_long.csv", long_rows)

        drug_rows = []
        print(f"  {'drug':<16}{'tested':>8}{'R':>5}{'S':>5}{'% R':>8}")
        for drug in drugs:
            results = [table[i][drug] for i in isolates]
            resistant = results.count("Resistant")
            susceptible = results.count("Susceptible")
            tested = resistant + susceptible + results.count("Intermediate")
            percent = (100 * resistant / tested) if tested else float("nan")
            drug_rows.append(
                {
                    "drug": drug,
                    "n_tested": tested,
                    "n_resistant": resistant,
                    "n_susceptible": susceptible,
                    "n_not_tested": results.count("Not tested"),
                    "percent_resistant": round(percent, 1) if tested else "",
                }
            )
            print(f"  {drug:<16}{tested:>8}{resistant:>5}{susceptible:>5}"
                  f"{percent:>8.1f}" if tested else
                  f"  {drug:<16}{tested:>8}{resistant:>5}{susceptible:>5}{'n/a':>8}")
        write_rows(args.outdir / "dst_drug_summary.csv", drug_rows)

        class_rows = []
        for isolate in isolates:
            resistant_drugs = [
                d for d in drugs if table[isolate][d] == "Resistant"
            ]
            class_rows.append(
                {
                    "isolate_id": isolate,
                    "resistance_class": classify(table[isolate], drugs),
                    "n_resistant": len(resistant_drugs),
                    "resistant_drugs": ";".join(resistant_drugs),
                }
            )
        write_rows(args.outdir / "dst_resistance_class.csv", class_rows)

        print("\n  Resistance classification:")
        counts: dict[str, int] = {}
        for row in class_rows:
            counts[row["resistance_class"]] = counts.get(row["resistance_class"], 0) + 1
        for label, count in sorted(counts.items(), key=lambda kv: -kv[1]):
            print(f"    {label:<28}{count:>3}")

        not_tested = sum(r["n_not_tested"] for r in drug_rows)
        if not_tested:
            print(
                f"\n  {not_tested} isolate-drug combinations were not tested and "
                "are excluded from the percentages above."
            )

        print(f"\nWrote three tables to {args.outdir}")
        print("Draw the figure with: python Scripts/Figures/fig01_dst_heatmap.py "
              f"--input {args.input} --outdir results/figures")

    except (ValidationError, OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
