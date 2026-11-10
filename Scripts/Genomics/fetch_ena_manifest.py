#!/usr/bin/env python3
"""Fetch a run manifest from ENA without downloading sequencing data."""

import argparse
import csv
from pathlib import Path
import sys
from urllib.parse import urlencode
from urllib.request import urlopen

FIELDS = (
    "run_accession",
    "sample_accession",
    "fastq_ftp",
    "fastq_md5",
    "library_layout",
)


def fetch_manifest(accession):
    query = urlencode(
        {
            "accession": accession,
            "result": "read_run",
            "fields": ",".join(FIELDS),
            "format": "tsv",
        }
    )
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?{query}"
    with urlopen(url, timeout=60) as response:
        text = response.read().decode("utf-8")
    reader = csv.DictReader(text.splitlines(), delimiter="\t")
    if not reader.fieldnames or not set(FIELDS) <= set(reader.fieldnames):
        raise ValueError(f"ENA response did not contain expected columns: {FIELDS}")
    rows = list(reader)
    if not rows:
        raise ValueError(f"ENA returned no read-run records for accession {accession}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession", default="PRJEB83872", help="ENA project accession")
    parser.add_argument("--output", type=Path, required=True, help="Output TSV manifest")
    args = parser.parse_args()

    try:
        rows = fetch_manifest(args.accession)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        print(f"Wrote {len(rows)} ENA runs to {args.output}")
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
