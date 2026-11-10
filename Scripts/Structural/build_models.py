#!/usr/bin/env python3
"""Build rpoB WT and single-substitution models inside a PyMOL session.

Run with:
    RPOB_PDB=data/5UHB.pdb pymol -cq -r Scripts/Structural/build_models.py
"""

import os
from pathlib import Path
import sys

from pymol import cmd


PDB_PATH = Path(os.environ.get("RPOB_PDB", "data/5UHB.pdb"))
CHAIN = os.environ.get("RPOB_CHAIN", "C")
OUTPUT_DIR = Path(os.environ.get("RPOB_OUTPUT_DIR", "results/structures"))
MUTATIONS = (("V170F", 170, "VAL"), ("I491F", 491, "ILE"))


def residue_name(selection):
    atoms = cmd.get_model(selection).atom
    names = {atom.resn for atom in atoms}
    if not atoms or len(names) != 1:
        raise ValueError(f"Expected one resolved residue for selection: {selection}")
    return names.pop()


def apply_mutation(wild_type_object, mutation, residue_number):
    mutant_object = mutation
    cmd.create(mutant_object, f"{wild_type_object} and chain {CHAIN}")
    selection = f"{mutant_object} and chain {CHAIN} and resi {residue_number}"
    cmd.wizard("mutagenesis")
    wizard = cmd.get_wizard()
    wizard.set_mode("PHE")
    wizard.do_select(selection)
    wizard.apply()
    cmd.set_wizard()
    cmd.save(str(OUTPUT_DIR / f"{mutation}_rpoB.pdb"), mutant_object)


def main():
    if not PDB_PATH.is_file():
        raise FileNotFoundError(
            f"Structure not found: {PDB_PATH}. Download PDB 5UHB and set RPOB_PDB."
        )
    if len(CHAIN) != 1:
        raise ValueError("RPOB_CHAIN must be a single chain identifier")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    cmd.reinitialize()
    cmd.load(str(PDB_PATH), "complex")

    # Validate the chosen chain before creating any output files.
    for mutation, residue_number, expected_residue in MUTATIONS:
        selection = f"complex and chain {CHAIN} and resi {residue_number}"
        actual = residue_name(selection)
        if actual != expected_residue:
            raise ValueError(
                f"{mutation}: expected {expected_residue} at {CHAIN}:{residue_number}, "
                f"found {actual}; verify the mutation-to-structure residue mapping"
            )

    cmd.create("WT_rpoB", f"complex and chain {CHAIN} and polymer.protein")
    cmd.save(str(OUTPUT_DIR / "WT_rpoB.pdb"), "WT_rpoB")
    for mutation, residue_number, expected_residue in MUTATIONS:
        apply_mutation("complex", mutation, residue_number)
    print(f"Saved WT, V170F, and I491F rpoB models to {OUTPUT_DIR}")


try:
    main()
except Exception as error:
    print(f"ERROR: {error}", file=sys.stderr, flush=True)
    cmd.quit(1)
