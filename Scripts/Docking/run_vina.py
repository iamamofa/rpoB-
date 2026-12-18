#!/usr/bin/env python3
"""Run matched AutoDock Vina jobs for the WT and mutant receptors.

    python Scripts/Docking/run_vina.py \
        --ligand data/rifampicin.pdbqt \
        --model WT=results/structures/WT_rpoB.pdbqt \
        --model I491F=results/structures/I491F_rpoB.pdbqt \
        --model V170F=results/structures/V170F_rpoB.pdbqt \
        --outdir results/docking

The search box, seed, exhaustiveness and number of modes default to the values
in config/study.yaml, and the box is derived from the crystallographic
rifampicin pose recorded in results/structural/residue_mapping.json.  Every
receptor is therefore docked under provably identical conditions, which is the
only thing that makes the WT-to-mutant score difference interpretable.

Interpreting the output
-----------------------
Vina scores are a scoring-function estimate, not a measured binding free
energy.  Differences of a few tenths of a kcal/mol between receptors that
differ by one side chain are within the noise of the function, so the summary
reports the WT-mutant difference alongside a reminder of that limit rather
than presenting a rank order as a result.  Run --replicates with different
seeds to see the spread before drawing any conclusion from a gap.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.config import load_config  # noqa: E402

# Vina's result table: rank, affinity, rmsd l.b., rmsd u.b.
SCORE_LINE = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*$",
                        re.MULTILINE)

# Scores separated by less than this are not distinguishable by the scoring
# function and must not be reported as a ranking.
VINA_NOISE_KCAL = 0.5


def parse_model(value: str) -> tuple[str, Path]:
    if "=" not in value:
        raise argparse.ArgumentTypeError("Use LABEL=RECEPTOR.pdbqt syntax")
    label, _, filename = value.partition("=")
    if not label or not filename:
        raise argparse.ArgumentTypeError("Label and receptor path must be non-empty")
    return label, Path(filename)


def parse_scores(stdout: str) -> list[tuple[int, float]]:
    return [
        (int(m.group(1)), float(m.group(2))) for m in SCORE_LINE.finditer(stdout)
    ]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--ligand", type=Path, required=True)
    parser.add_argument("--model", action="append", type=parse_model, required=True)
    parser.add_argument("--mapping", type=Path, default=None,
                        help="residue_mapping.json, for the ligand-derived box")
    parser.add_argument("--center", type=float, nargs=3, default=None,
                        metavar=("X", "Y", "Z"))
    parser.add_argument("--size", type=float, nargs=3, default=None,
                        metavar=("X", "Y", "Z"))
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--exhaustiveness", type=int, default=None)
    parser.add_argument("--num-modes", type=int, default=None)
    parser.add_argument("--replicates", type=int, default=1,
                        help="Independent runs per receptor, seed incremented each time")
    parser.add_argument("--cpu", type=int, default=1)
    parser.add_argument("--vina", default="vina")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--dry-run", action="store_true",
                        help="Print the commands that would run and exit")
    args = parser.parse_args()

    config = load_config(args.config)

    seed = args.seed if args.seed is not None else int(config.get("docking", "seed", default=20260101))
    exhaustiveness = args.exhaustiveness or int(config.get("docking", "exhaustiveness", default=32))
    num_modes = args.num_modes or int(config.get("docking", "num_modes", default=9))

    # ---- search box --------------------------------------------------- #
    center, size, box_source = args.center, args.size, "command line"
    if center is None or size is None:
        mapping_path = args.mapping or (
            config.root / "results" / "structural" / "residue_mapping.json"
        )
        if not mapping_path.is_file():
            parser.error(
                "No --center/--size given and "
                f"{mapping_path} is absent. Either supply the box explicitly or "
                "run Scripts/Structural/map_residues.py to derive it from the "
                "crystallographic ligand."
            )
        mapping = json.loads(mapping_path.read_text(encoding="utf-8"))
        if "docking_box" not in mapping:
            parser.error(
                f"{mapping_path} has no docking_box entry; the reference "
                "structure had no ligand to derive one from."
            )
        center = center or mapping["docking_box"]["center"]
        size = size or mapping["docking_box"]["size"]
        box_source = mapping["docking_box"]["derived_from"]

    labels = [label for label, _ in args.model]
    if len(labels) != len(set(labels)):
        parser.error("Model labels must be unique")
    if any(value <= 0 for value in size):
        parser.error("All box dimensions must be positive")
    if seed < 0 or exhaustiveness < 1 or num_modes < 1 or args.cpu < 1 or args.replicates < 1:
        parser.error("Seed must be non-negative; search and resource settings positive")
    if not args.ligand.is_file():
        parser.error(f"Ligand file not found: {args.ligand}")
    for label, receptor in args.model:
        if not receptor.is_file():
            parser.error(f"Receptor file for {label} not found: {receptor}")

    executable = shutil.which(args.vina)
    if executable is None and not args.dry_run:
        parser.error(
            f"AutoDock Vina executable not found: {args.vina}. "
            "Install it (conda install -c conda-forge vina) or pass --vina."
        )

    print(f"Search box ({box_source}):")
    print(f"  center {center[0]:.3f} {center[1]:.3f} {center[2]:.3f}")
    print(f"  size   {size[0]:.3f} {size[1]:.3f} {size[2]:.3f}")
    print(f"Settings: seed {seed}, exhaustiveness {exhaustiveness}, "
          f"num_modes {num_modes}, replicates {args.replicates}\n")

    args.outdir.mkdir(parents=True, exist_ok=True)
    results: list[dict] = []

    for label, receptor in args.model:
        for replicate in range(args.replicates):
            run_seed = seed + replicate
            suffix = "" if args.replicates == 1 else f"_rep{replicate + 1}"
            output = args.outdir / f"{label}{suffix}_out.pdbqt"
            log_path = args.outdir / f"{label}{suffix}_vina.log"
            command = [
                executable or args.vina,
                "--receptor", str(receptor.resolve()),
                "--ligand", str(args.ligand.resolve()),
                "--center_x", str(center[0]),
                "--center_y", str(center[1]),
                "--center_z", str(center[2]),
                "--size_x", str(size[0]),
                "--size_y", str(size[1]),
                "--size_z", str(size[2]),
                "--seed", str(run_seed),
                "--exhaustiveness", str(exhaustiveness),
                "--num_modes", str(num_modes),
                "--cpu", str(args.cpu),
                "--out", str(output.resolve()),
            ]
            if args.dry_run:
                print("  " + " ".join(command))
                continue

            print(f"  docking {label}{suffix} (seed {run_seed}) ...", flush=True)
            completed = subprocess.run(command, capture_output=True, text=True, check=False)
            log_path.write_text(completed.stdout + completed.stderr, encoding="utf-8")
            if completed.returncode:
                print(f"ERROR: Vina failed for {label}{suffix}; see {log_path}",
                      file=sys.stderr)
                return completed.returncode

            scores = parse_scores(completed.stdout)
            if not scores:
                print(f"ERROR: could not parse any mode score for {label}{suffix}; "
                      f"see {log_path}", file=sys.stderr)
                return 2
            best = min(score for _, score in scores)
            results.append(
                {
                    "model": label,
                    "replicate": replicate + 1,
                    "best_score_kcal_mol": best,
                    "n_modes_returned": len(scores),
                    "all_scores": ";".join(f"{s:.2f}" for _, s in scores),
                    "seed": run_seed,
                    "exhaustiveness": exhaustiveness,
                    "num_modes": num_modes,
                    "center_x": center[0], "center_y": center[1], "center_z": center[2],
                    "size_x": size[0], "size_y": size[1], "size_z": size[2],
                    "receptor": str(receptor),
                    "ligand": str(args.ligand),
                    "output": str(output),
                }
            )
            print(f"    best {best:+.2f} kcal/mol over {len(scores)} modes")

    if args.dry_run:
        print("\nDry run: no docking was performed.")
        return 0

    # ---- per-model aggregation and WT comparison ----------------------- #
    by_model: dict[str, list[float]] = {}
    for row in results:
        by_model.setdefault(row["model"], []).append(row["best_score_kcal_mol"])

    reference_label = "WT" if "WT" in by_model else None
    reference_score = (
        statistics.mean(by_model[reference_label]) if reference_label else None
    )

    summary_rows = []
    print("\nPer-model summary:")
    for label, scores in by_model.items():
        mean = statistics.mean(scores)
        spread = statistics.pstdev(scores) if len(scores) > 1 else 0.0
        row = {
            "model": label,
            "n_runs": len(scores),
            "best_score_kcal_mol": min(scores),
            "mean_best_score_kcal_mol": round(mean, 3),
            "sd_kcal_mol": round(spread, 3),
        }
        if reference_score is not None:
            row["delta_vs_wt_kcal_mol"] = round(mean - reference_score, 3)
            row["within_scoring_noise"] = abs(mean - reference_score) < VINA_NOISE_KCAL
        summary_rows.append(row)
        delta = (f"  Δ vs WT {row['delta_vs_wt_kcal_mol']:+.2f}"
                 if reference_score is not None else "")
        print(f"  {label:<7} best {min(scores):+.2f}  mean {mean:+.2f} "
              f"± {spread:.2f} (n={len(scores)}){delta}")

    for row in summary_rows:
        row.update(
            {
                "seed_base": seed,
                "exhaustiveness": exhaustiveness,
                "num_modes": num_modes,
                "box_source": box_source,
                "center_x": center[0], "center_y": center[1], "center_z": center[2],
                "size_x": size[0], "size_y": size[1], "size_z": size[2],
            }
        )

    summary_path = args.outdir / "docking_summary.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]))
        writer.writeheader()
        writer.writerows(summary_rows)

    runs_path = args.outdir / "docking_runs.csv"
    with runs_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)

    if reference_score is not None:
        noisy = [r for r in summary_rows
                 if r["model"] != reference_label and r.get("within_scoring_noise")]
        if noisy:
            names = ", ".join(r["model"] for r in noisy)
            print(
                f"\n  {names}: the difference from WT is under "
                f"{VINA_NOISE_KCAL:g} kcal/mol, which is within the noise of the "
                "Vina scoring function. Report these as comparable rather than "
                "ranked, or add replicates and an explicit error estimate."
            )
    if args.replicates == 1:
        print(
            "\n  Single run per receptor: there is no spread estimate. "
            "Use --replicates 5 or more before quoting a score difference."
        )

    print(f"\nWrote {summary_path} and {runs_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
