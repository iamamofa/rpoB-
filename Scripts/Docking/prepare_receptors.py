#!/usr/bin/env python3
"""Convert the PDB models and the ligand into PDBQT files for Vina.

    python Scripts/Docking/prepare_receptors.py --models results/structures

Uses Open Babel, which is already in packages.yml.  Every receptor goes
through the same command, because a preparation difference between WT and
mutant would show up as a score difference and be mistaken for a mutation
effect.

Receptor preparation here is deliberately minimal and explicit: waters and
heteroatoms are removed, hydrogens are added at the requested pH, and Gasteiger
charges are assigned.  Anything more elaborate (loop modelling, minimisation,
alternate protonation of specific residues) must be a documented, separate
step rather than a hidden default.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.config import load_config  # noqa: E402


def run(command: list[str], description: str) -> None:
    print(f"  {description}")
    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    if completed.returncode:
        raise RuntimeError(
            f"{description} failed (exit {completed.returncode}):\n"
            f"{completed.stdout}\n{completed.stderr}"
        )


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--models", type=Path, default=None,
                        help="Directory of *_rpoB.pdb models (default: results/structures)")
    parser.add_argument("--ligand", type=Path, default=None,
                        help="Ligand file to convert (SDF/MOL2/PDB)")
    parser.add_argument("--ph", type=float, default=7.4,
                        help="pH used for hydrogen addition (default: 7.4)")
    parser.add_argument("--obabel", default="obabel")
    args = parser.parse_args()

    try:
        config = load_config(args.config)
        models_dir = args.models or (config.root / "results" / "structures")
        obabel = shutil.which(args.obabel)
        if obabel is None:
            raise RuntimeError(
                f"Open Babel not found as {args.obabel!r}. "
                "Install it: conda install -c conda-forge openbabel"
            )

        pdb_files = sorted(models_dir.glob("*_rpoB.pdb"))
        if not pdb_files:
            raise FileNotFoundError(
                f"No *_rpoB.pdb models in {models_dir}. Build them first:\n"
                "  pymol -cq Scripts/Structural/build_models.py"
            )

        print(f"Preparing {len(pdb_files)} receptors at pH {args.ph:g}")
        written = {}
        for pdb in pdb_files:
            destination = pdb.with_suffix(".pdbqt")
            run(
                [
                    obabel, str(pdb), "-O", str(destination),
                    "-xr",                      # rigid receptor
                    "--partialcharge", "gasteiger",
                    "-p", str(args.ph),
                ],
                f"{pdb.name} -> {destination.name}",
            )
            written[pdb.stem.replace("_rpoB", "")] = str(destination)

        if args.ligand:
            if not args.ligand.is_file():
                raise FileNotFoundError(f"Ligand not found: {args.ligand}")
            ligand_out = args.ligand.with_suffix(".pdbqt")
            run(
                [
                    obabel, str(args.ligand), "-O", str(ligand_out),
                    "--partialcharge", "gasteiger",
                    "-p", str(args.ph),
                ],
                f"{args.ligand.name} -> {ligand_out.name}",
            )
            written["ligand"] = str(ligand_out)

        manifest = models_dir / "pdbqt.json"
        manifest.write_text(
            json.dumps(
                {"ph": args.ph, "tool": "openbabel", "files": written}, indent=2
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"\nWrote {manifest}")
        print(
            "\nOpen Babel receptor preparation is adequate for a comparative "
            "run but is not a substitute for a curated protocol. For publication, "
            "state the tool, version, pH and whether any minimisation was applied."
        )

    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
