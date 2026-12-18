#!/usr/bin/env python3
"""Build iTOL annotation files for the phylogeny (Figure 9).

    python Scripts/Genomics/build_tree_annotations.py \
        --input data/example/sample_metadata.csv --outdir results/genomics/itol

Emits one iTOL DATASET_COLORSTRIP file per metadata column plus a combined
legend, which is how the published tree's coloured strips are produced.  Load
the Newick tree at itol.embl.de and drag these files onto it.

The upstream phylogeny is not built here, because building it from reads needs
tools and compute that do not belong in a figure script.  The documented route
is printed by --show-pipeline, so the tree and these annotations stay
reproducible as a pair.

Colours come from the project theme where a value is already meaningful
elsewhere (rpoB mutation, resistance class) and from a colourblind-safe
qualitative ramp otherwise, so the same lineage is never two colours across
figures.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.tables import ValidationError, read_samples  # noqa: E402
from rpoblib.theme import GROUP_COLORS, RESISTANCE_COLORS  # noqa: E402

# Okabe-Ito plus extensions: distinguishable under the common colour-vision
# deficiencies and in greyscale.
QUALITATIVE = [
    "#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
    "#D55E00", "#F0E442", "#8C6BB1", "#117733", "#882255",
    "#44AA99", "#999933", "#AA4499", "#6699CC", "#661100",
]

FIXED_COLORS: dict[str, dict[str, str]] = {
    "mutation": {"I491F": GROUP_COLORS["I491F"], "V170F": GROUP_COLORS["V170F"],
                 "WT": GROUP_COLORS["WT"]},
    "resistance_class": {
        "RR-TB": "#56B4E9", "MDR-TB": "#009E73",
        "Pre-XDR": "#CC79A7", "XDR": "#D55E00",
    },
}

PIPELINE = """\
Reproducible route from reads to the annotated tree
---------------------------------------------------
1. Fetch runs           python Scripts/Genomics/fetch_ena_manifest.py \\
                            --accession PRJEB83872 --output data/ena_manifest.tsv
2. Variant calling      tb-profiler profile -1 R1.fq.gz -2 R2.fq.gz \\
                            --prefix <sample> --csv
                        (records lineage, resistance calls and rpoB mutations)
3. Alignment            tb-profiler collate   # or MTBseq / snippy-core
                        Mask repetitive and PE/PPE regions before inferring a
                        tree; leaving them in inflates branch support.
4. Tree                 iqtree2 -s core.aln -m GTR+F+ASC -bb 1000 -nt AUTO
5. Root                 on M. canettii or an explicit outgroup, not midpoint,
                        when an outgroup is available.
6. Annotate             this script, then load the Newick plus the generated
                        files at https://itol.embl.de
"""


def colour_map(values: list[str], dimension: str) -> dict[str, str]:
    fixed = FIXED_COLORS.get(dimension, {})
    mapping: dict[str, str] = {}
    spare = (c for c in QUALITATIVE if c not in fixed.values())
    for value in values:
        if value in fixed:
            mapping[value] = fixed[value]
        elif value == "Not reported":
            mapping[value] = "#D9D9D9"
        else:
            mapping[value] = next(spare, "#808080")
    return mapping


def write_colorstrip(
    path: Path, dimension: str, assignments: list[tuple[str, str]],
    colours: dict[str, str],
) -> None:
    legend_shapes = " ".join("1" for _ in colours)
    legend_colors = " ".join(colours[v] for v in colours)
    legend_labels = " ".join(v.replace(" ", "_") for v in colours)
    lines = [
        "DATASET_COLORSTRIP",
        "SEPARATOR SPACE",
        f"DATASET_LABEL {dimension}",
        "COLOR #000000",
        "COLOR_BRANCHES 0",
        "STRIP_WIDTH 28",
        "MARGIN 4",
        "SHOW_STRIP_LABELS 1",
        "STRIP_LABEL_SIZE_FACTOR 1",
        f"LEGEND_TITLE {dimension}",
        f"LEGEND_SHAPES {legend_shapes}",
        f"LEGEND_COLORS {legend_colors}",
        f"LEGEND_LABELS {legend_labels}",
        "DATA",
    ]
    lines.extend(
        f"{sample} {colours[value]} {value.replace(' ', '_')}"
        for sample, value in assignments
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", type=Path, required=False)
    parser.add_argument("--outdir", type=Path, required=False)
    parser.add_argument("--columns", default=None,
                        help="Comma-separated metadata columns (default: all present)")
    parser.add_argument("--show-pipeline", action="store_true",
                        help="Print the read-to-tree pipeline and exit")
    args = parser.parse_args()

    if args.show_pipeline:
        print(PIPELINE)
        return 0
    if not args.input or not args.outdir:
        parser.error("--input and --outdir are required unless --show-pipeline is used")

    try:
        fieldnames, records = read_samples(args.input)
        args.outdir.mkdir(parents=True, exist_ok=True)

        if args.columns:
            wanted = [c.strip() for c in args.columns.split(",") if c.strip()]
            missing = [c for c in wanted
                       if c != "mutation" and c not in fieldnames]
            if missing:
                raise ValidationError(
                    f"Requested column(s) not in {args.input.name}: {missing}"
                )
        else:
            wanted = ["mutation"] + [
                c for c in fieldnames if c not in ("sample_id", "mutation")
            ]

        print(f"Annotating {len(records)} samples across {len(wanted)} dimension(s)")
        written = []
        for dimension in wanted:
            assignments = [
                (
                    r.sample_id,
                    r.mutation if dimension == "mutation"
                    else ((r.extra.get(dimension) or "").strip() or "Not reported"),
                )
                for r in records
            ]
            values = sorted({v for _, v in assignments})
            colours = colour_map(values, dimension)
            destination = args.outdir / f"itol_{dimension}.txt"
            write_colorstrip(destination, dimension, assignments, colours)
            written.append(destination)
            print(f"  {dimension:<24}{len(values):>3} categories -> {destination.name}")

        readme = args.outdir / "README.txt"
        readme.write_text(
            PIPELINE
            + "\nGenerated files\n---------------\n"
            + "\n".join(f"  {p.name}" for p in written)
            + "\n\nUpload the Newick tree at https://itol.embl.de, then drag each\n"
              "file above onto the rendered tree to add its colour strip.\n",
            encoding="utf-8",
        )
        print(f"\nWrote {len(written)} annotation files and README.txt to {args.outdir}")
        print("Run with --show-pipeline to see how the tree itself is built.")

    except (ValidationError, OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
