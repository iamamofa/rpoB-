#!/usr/bin/env python3
"""Run matched AutoDock Vina docking jobs for WT and mutant receptors."""

import argparse
import csv
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys


SCORE_LINE = re.compile(r"^\s*1\s+(-?\d+(?:\.\d+)?)\s+", re.MULTILINE)


def parse_model(value):
    if "=" not in value:
        raise argparse.ArgumentTypeError("Model must use LABEL=RECEPTOR.pdbqt syntax")
    label, filename = value.split("=", 1)
    if not label or not filename:
        raise argparse.ArgumentTypeError("Model label and receptor path must be non-empty")
    return label, Path(filename)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ligand", type=Path, required=True, help="Prepared ligand PDBQT")
    parser.add_argument("--model", action="append", type=parse_model, required=True)
    parser.add_argument("--center", type=float, nargs=3, required=True, metavar=("X", "Y", "Z"))
    parser.add_argument("--size", type=float, nargs=3, required=True, metavar=("X", "Y", "Z"))
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--exhaustiveness", type=int, required=True)
    parser.add_argument("--num-modes", type=int, required=True)
    parser.add_argument("--cpu", type=int, default=1)
    parser.add_argument("--vina", default="vina", help="Vina executable (default: vina)")
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    labels = [label for label, _ in args.model]
    if len(labels) != len(set(labels)):
        parser.error("Model labels must be unique")
    if set(labels) != {"WT", "I491F", "V170F"}:
        parser.error("Provide exactly one WT, one I491F, and one V170F receptor")
    if any(not math.isfinite(value) for value in (*args.center, *args.size)):
        parser.error("Box center and dimensions must be finite numbers")
    if any(size <= 0 for size in args.size):
        parser.error("All box dimensions must be positive")
    if args.seed < 0 or args.exhaustiveness < 1 or args.num_modes < 1 or args.cpu < 1:
        parser.error("Seed must be non-negative and search/resource settings must be positive")
    if not args.ligand.is_file():
        parser.error(f"Ligand file not found: {args.ligand}")
    for label, receptor in args.model:
        if not receptor.is_file():
            parser.error(f"Receptor file for {label} not found: {receptor}")
    executable = shutil.which(args.vina)
    if executable is None:
        parser.error(f"AutoDock Vina executable not found: {args.vina}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    results = []
    for label, receptor in args.model:
        output = args.outdir / f"{label}_out.pdbqt"
        log_path = args.outdir / f"{label}_vina.log"
        command = [
            executable,
            "--receptor", str(receptor.resolve()),
            "--ligand", str(args.ligand.resolve()),
            "--center_x", str(args.center[0]),
            "--center_y", str(args.center[1]),
            "--center_z", str(args.center[2]),
            "--size_x", str(args.size[0]),
            "--size_y", str(args.size[1]),
            "--size_z", str(args.size[2]),
            "--seed", str(args.seed),
            "--exhaustiveness", str(args.exhaustiveness),
            "--num_modes", str(args.num_modes),
            "--cpu", str(args.cpu),
            "--out", str(output.resolve()),
        ]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        log_path.write_text(completed.stdout + completed.stderr, encoding="utf-8")
        if completed.returncode:
            print(
                f"ERROR: Vina failed for {label}; see {log_path}",
                file=sys.stderr,
            )
            return completed.returncode
        match = SCORE_LINE.search(completed.stdout)
        if match is None:
            raise ValueError(f"Could not parse best-mode score for {label}; see {log_path}")
        results.append(
            {
                "model": label,
                "best_score_kcal_mol": float(match.group(1)),
                "seed": args.seed,
                "exhaustiveness": args.exhaustiveness,
                "num_modes": args.num_modes,
                "center_x": args.center[0],
                "center_y": args.center[1],
                "center_z": args.center[2],
                "size_x": args.size[0],
                "size_y": args.size[1],
                "size_z": args.size[2],
                "receptor": str(receptor),
                "ligand": str(args.ligand),
            }
        )

    wild_type_score = next(
        row["best_score_kcal_mol"] for row in results if row["model"] == "WT"
    )
    for row in results:
        row["delta_vs_wt_kcal_mol"] = round(
            row["best_score_kcal_mol"] - wild_type_score, 3
        )

    summary = args.outdir / "docking_summary.csv"
    with summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    print(f"Saved matched docking results to {summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
