#!/usr/bin/env python3
"""Compare mutant models against wild type at three structural scales.

Produces the numbers behind the structural-alignment figure (Figure 6):
whole-protein, binding-pocket and local mutation-site CA RMSD.

    python Scripts/Structural/compute_rmsd.py --models results/structures

All three values are measured after the *same* global superposition.  Fitting
each scale separately would make the local RMSD a measure of how well that
loop can be re-fitted in isolation rather than how far it has moved, and the
three numbers would no longer be comparable to one another.

A single rotamer substitution cannot move a backbone on its own: PyMOL's
mutagenesis wizard rebuilds a side chain and leaves CA positions untouched, so
honest whole-protein RMSD for these models is ~0 A.  Non-zero backbone
deviation requires an explicit relaxation step (minimisation or MD), and this
script reports whether one appears to have been applied rather than presenting
rotamer noise as conformational change.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.config import load_config  # noqa: E402
from rpoblib.geometry import ligand_atoms, pocket_residues, rmsd_between  # noqa: E402
from rpoblib.numbering import MappingError, ResidueMapper, read_fasta  # noqa: E402
from rpoblib.structure import read_structure  # noqa: E402
from rpoblib.tables import write_rows  # noqa: E402

LOCAL_WINDOW = 5  # residues either side of the mutation site


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--models", type=Path, default=None,
                        help="Directory holding WT_rpoB.pdb and the mutant models")
    parser.add_argument("--outdir", type=Path, default=None)
    parser.add_argument("--pocket-cutoff", type=float, default=5.0)
    parser.add_argument("--local-window", type=int, default=LOCAL_WINDOW)
    args = parser.parse_args()

    try:
        config = load_config(args.config)
        models_dir = args.models or (config.root / "results" / "structures")
        outdir = args.outdir or (config.root / "results" / "structural")
        outdir.mkdir(parents=True, exist_ok=True)

        wt_path = models_dir / "WT_rpoB.pdb"
        if not wt_path.is_file():
            raise FileNotFoundError(
                f"{wt_path} not found. Build the models first:\n"
                "  pymol -cq Scripts/Structural/build_models.py -- "
                f"--outdir {models_dir}"
            )
        wild_type = read_structure(wt_path)

        # Resolve positions and the pocket from the reference structure.
        reference = read_structure(config.structure_path)
        mapper = ResidueMapper(
            reference, read_fasta(config.reference_fasta),
            chain=config.chain, literature_offset=config.literature_offset,
        )
        chain = mapper.chain
        ligand = ligand_atoms(reference, config.ligand_resname, chain=chain)
        pocket = [
            position
            for _, position, _ in pocket_residues(
                reference, ligand, chain=chain, cutoff=args.pocket_cutoff
            )
        ]
        print(f"rpoB chain {chain}; pocket defined by {len(pocket)} residues "
              f"within {args.pocket_cutoff:g} A of {config.ligand_resname}")

        rows = []
        for mutation in config.mutations:
            path = models_dir / f"{mutation.label}_rpoB.pdb"
            if not path.is_file():
                print(f"  skipping {mutation.label}: {path.name} not found")
                continue
            mutant = read_structure(path)
            site = mapper.literature_to_structure(mutation.position)
            local = list(range(site - args.local_window, site + args.local_window + 1))

            overall, n_all = rmsd_between(wild_type, mutant, chain=chain)
            pocket_rmsd, n_pocket = rmsd_between(
                wild_type, mutant, chain=chain, measure_on=pocket
            )
            local_rmsd, n_local = rmsd_between(
                wild_type, mutant, chain=chain, measure_on=local
            )

            rows.append(
                {
                    "model": mutation.label,
                    "literature_position": mutation.position,
                    "author_position": site,
                    "full_protein_ca_rmsd_a": round(overall, 3),
                    "n_residues_full": n_all,
                    "binding_pocket_ca_rmsd_a": round(pocket_rmsd, 3),
                    "n_residues_pocket": n_pocket,
                    "local_site_ca_rmsd_a": round(local_rmsd, 3),
                    "n_residues_local": n_local,
                    "local_window": args.local_window,
                    "backbone_relaxed": bool(overall > 0.05),
                }
            )
            print(
                f"\n  {mutation.label} vs WT  (fit on {n_all} shared CA atoms)"
                f"\n    full protein    {overall:6.3f} A   (n={n_all})"
                f"\n    binding pocket  {pocket_rmsd:6.3f} A   (n={n_pocket})"
                f"\n    local +/-{args.local_window}      {local_rmsd:6.3f} A   (n={n_local})"
            )

        if not rows:
            raise ValueError("No mutant models found to compare")

        write_rows(outdir / "model_rmsd.csv", rows)

        relaxed = [r for r in rows if r["backbone_relaxed"]]
        if not relaxed:
            print(
                "\nAll CA RMSD values are ~0 A. That is the correct and expected"
                "\nresult for rotamer-substituted models: only side-chain atoms"
                "\nwere changed. Reporting non-zero backbone RMSD for these"
                "\nmodels would require an energy-minimisation or MD step that"
                "\nhas not been run. Either add that step and re-run, or state"
                "\nin the manuscript that the substitutions are side-chain only."
            )
        else:
            print(
                f"\n{len(relaxed)} model(s) show backbone movement, so a "
                "relaxation step was applied. Record the protocol "
                "(force field, solvent, steps) in the methods."
            )

        (outdir / "rmsd_metadata.json").write_text(
            json.dumps(
                {
                    "chain": chain,
                    "superposition": "all shared CA atoms, Kabsch",
                    "pocket_cutoff_a": args.pocket_cutoff,
                    "pocket_residues": pocket,
                    "local_window": args.local_window,
                    "note": "All scales measured after one common global fit.",
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"\nWrote {outdir / 'model_rmsd.csv'}")

    except (MappingError, OSError, ValueError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
