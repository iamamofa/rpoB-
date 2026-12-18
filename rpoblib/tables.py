"""Validated CSV readers and writers.

Every reader in this module fails loudly on ambiguous input rather than
coercing it.  The two failure modes that matter most for this study:

censored MIC values
    ``<=0.25`` and ``>8`` are not numbers.  Silently stripping the operator
    turns a censored observation into an exact one and biases medians towards
    the panel edges.  They are rejected with an explanatory message.

implicit susceptibility
    A blank DST cell is not "susceptible".  It is read as ``Not tested`` and
    excluded from resistance proportions rather than counted as a susceptible
    result.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
import re
from typing import Iterable, Sequence

__all__ = [
    "CENSORED_PATTERN",
    "MicRecord",
    "SampleRecord",
    "read_csv_rows",
    "read_dst",
    "read_mic",
    "read_samples",
    "write_rows",
]

CENSORED_PATTERN = re.compile(r"^\s*(<=|>=|<|>|≤|≥)\s*\d")

VALID_MUTATIONS = {"I491F", "V170F", "WT"}
GROUP_ORDER = ("WT", "I491F", "V170F")

DST_RESISTANT = {"R", "RESISTANT", "RES", "1"}
DST_SUSCEPTIBLE = {"S", "SUSCEPTIBLE", "SUS", "0"}
DST_INTERMEDIATE = {"I", "INTERMEDIATE"}
DST_MISSING = {"", "NA", "N/A", "ND", "NT", "NOT TESTED", "-", "."}


class ValidationError(ValueError):
    """Raised when input data cannot be used without a judgement call."""


@dataclass(frozen=True, slots=True)
class SampleRecord:
    sample_id: str
    mutation: str
    extra: dict[str, str]


@dataclass(frozen=True, slots=True)
class MicRecord:
    sample_id: str
    group: str
    mic: float
    extra: dict[str, str]


def read_csv_rows(path: str | Path, required: Iterable[str]) -> tuple[list[str], list[dict]]:
    """Read a CSV and assert the required columns exist."""
    path = Path(path)
    if not path.is_file():
        raise ValidationError(f"Input file not found: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        fieldnames = [f.strip() for f in (reader.fieldnames or [])]
        missing = [c for c in required if c not in fieldnames]
        if missing:
            raise ValidationError(
                f"{path.name} is missing required column(s): {', '.join(missing)}. "
                f"Found: {', '.join(fieldnames) or '(none)'}"
            )
        rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    if not rows:
        raise ValidationError(f"{path.name} contains a header but no data rows")
    return fieldnames, rows


def _check_unique_ids(rows: Sequence[dict], column: str, path: Path) -> None:
    seen: dict[str, int] = {}
    for number, row in enumerate(rows, start=2):
        value = row.get(column, "")
        if not value:
            raise ValidationError(f"{path.name} row {number}: {column} is empty")
        if value in seen:
            raise ValidationError(
                f"{path.name} row {number}: duplicate {column} {value!r} "
                f"(first seen on row {seen[value]})"
            )
        seen[value] = number


def read_samples(path: str | Path) -> tuple[list[str], list[SampleRecord]]:
    """Read sample-level WGS metadata."""
    path = Path(path)
    fieldnames, rows = read_csv_rows(path, ("sample_id", "mutation"))
    _check_unique_ids(rows, "sample_id", path)

    records: list[SampleRecord] = []
    for number, row in enumerate(rows, start=2):
        mutation = row["mutation"].upper()
        if mutation not in VALID_MUTATIONS:
            raise ValidationError(
                f"{path.name} row {number}: unsupported mutation {row['mutation']!r}; "
                f"expected one of {', '.join(sorted(VALID_MUTATIONS))}"
            )
        extra = {k: v for k, v in row.items() if k not in ("sample_id", "mutation")}
        records.append(SampleRecord(row["sample_id"], mutation, extra))
    return fieldnames, records


def read_mic(path: str | Path) -> tuple[list[str], list[MicRecord]]:
    """Read sample-level MIC measurements, rejecting censored values."""
    path = Path(path)
    fieldnames, rows = read_csv_rows(path, ("sample_id", "group", "mic_ug_ml"))
    _check_unique_ids(rows, "sample_id", path)

    records: list[MicRecord] = []
    for number, row in enumerate(rows, start=2):
        group = row["group"].upper().replace("WILD-TYPE", "WT").replace("WILDTYPE", "WT")
        if group not in GROUP_ORDER:
            raise ValidationError(
                f"{path.name} row {number}: unsupported group {row['group']!r}; "
                f"expected one of {', '.join(GROUP_ORDER)}"
            )
        raw = row["mic_ug_ml"]
        if CENSORED_PATTERN.match(raw):
            raise ValidationError(
                f"{path.name} row {number}: MIC {raw!r} is censored. Censored "
                "values cannot be averaged or ranked as if exact. Either record "
                "the tested dilution that bounds it and document the convention, "
                "or exclude the isolate; do not strip the operator."
            )
        try:
            mic = float(raw)
        except ValueError:
            raise ValidationError(
                f"{path.name} row {number}: MIC {raw!r} is not numeric"
            ) from None
        if not mic > 0:
            raise ValidationError(
                f"{path.name} row {number}: MIC must be greater than zero, got {mic}"
            )
        extra = {k: v for k, v in row.items() if k not in ("sample_id", "group", "mic_ug_ml")}
        records.append(MicRecord(row["sample_id"], group, mic, extra))
    return fieldnames, records


def normalise_dst(value: str) -> str:
    """Map a raw DST cell onto Resistant / Susceptible / Intermediate / Not tested."""
    token = value.strip().upper()
    if token in DST_MISSING:
        return "Not tested"
    if token in DST_RESISTANT:
        return "Resistant"
    if token in DST_SUSCEPTIBLE:
        return "Susceptible"
    if token in DST_INTERMEDIATE:
        return "Intermediate"
    raise ValidationError(
        f"Unrecognised DST result {value!r}. Use R/S/I, Resistant/Susceptible/"
        "Intermediate, or leave blank/NA for an untested drug."
    )


def read_dst(path: str | Path) -> tuple[list[str], list[str], dict[str, dict[str, str]]]:
    """Read a wide isolate-by-drug DST table.

    Returns ``(isolate_ids, drug_names, {isolate: {drug: normalised_result}})``.
    The first column is taken as the isolate identifier; every other column is
    a drug.
    """
    path = Path(path)
    fieldnames, rows = read_csv_rows(path, ())
    if len(fieldnames) < 2:
        raise ValidationError(f"{path.name} needs an isolate column and at least one drug column")

    id_column, drugs = fieldnames[0], fieldnames[1:]
    _check_unique_ids(rows, id_column, path)

    table: dict[str, dict[str, str]] = {}
    isolates: list[str] = []
    for number, row in enumerate(rows, start=2):
        isolate = row[id_column]
        isolates.append(isolate)
        entry: dict[str, str] = {}
        for drug in drugs:
            try:
                entry[drug] = normalise_dst(row.get(drug, ""))
            except ValidationError as error:
                raise ValidationError(f"{path.name} row {number}, column {drug}: {error}") from None
        table[isolate] = entry
    return isolates, drugs, table


def write_rows(path: str | Path, rows: Sequence[dict], fieldnames: Sequence[str] | None = None) -> Path:
    """Write dict rows to CSV, creating parent directories as needed."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text(",".join(fieldnames or []) + "\n", encoding="utf-8")
        return path
    names = list(fieldnames) if fieldnames else list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=names, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return path
