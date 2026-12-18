#!/usr/bin/env python3
"""Measure mutation-to-rifampicin geometry and ligand-protein contacts.

Produces the quantitative inputs for the distance heatmap (Figure 4) and the
stabilising-interaction panel (Figure 3B):

    results/structural/mutation_distances.csv
    results/structural/pocket_residues.csv
    results/structural/contact_counts.csv

Each model may be the reference structure (contacts measured against the
crystallographic rifampicin) or a receptor plus a Vina pose file.

    python Scripts/Structural/measure_contacts.py \
        --model WT=results/structures/WT_rpoB.pdb \
        --pose  WT=results/docking/WT_out.pdbqt

With no --model the script measures the reference structure alone, which is
the correct baseline for the mutation-to-ligand distances.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.config import load_config  # noqa: E402
from rpoblib.geometry import (  # noqa: E402
    HBOND_CUTOFF,
    HYDROPHOBIC_CUTOFF,
    POCKET_CUTOFF,
    contact_summary,
    ligand_atoms,
    pocket_residues,
    residue_distances,
)
from rpoblib.numbering import MappingError, ResidueMapper, read_fasta  # noqa: E402
from rpoblib.structure import read_poses, read_structure  # noqa: E402
from rpoblib.tables import write_rows  # noqa: E402


def parse_pair(value: str) -> tuple[str, Path]:
    if "=" not in value:
        raise argparse.ArgumentTypeError("Use LABEL=PATH syntax")
    label, _, path = value.partition("=")
    if not label or not path:
        raise argparse.ArgumentTypeError("Both LABEL and PATH must be non-empty")
    return label, Path(path)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--model", action="append", type=parse_pair, default=[],
                        help="LABEL=receptor.pdb, repeatable")
    parser.add_argument("--pose", action="append", type=parse_pair, default=[],
                        help="LABEL=vina_out.pdbqt, repeatable; pairs with --model")
    parser.add_argument("--outdir", type=Path, default=None)
    parser.add_argument("--pocket-cutoff", type=float, default=POCKET_CUTOFF)
    parser.add_argument("--hbond-cutoff", type=float, default=HBOND_CUTOFF)
    parser.add_argument("--hydrophobic-cutoff", type=float, default=HYDROPHOBIC_CUTOFF)
    args = parser.parse_args()

    try:
        config = load_config(args.config)
        outdir = args.outdir or (config.root / "results" / "structural")
        outdir.mkdir(parents=True, exist_ok=True)

        reference_structure = read_structure(config.structure_path)
        reference_sequence = read_fasta(config.reference_fasta)
        mapper = ResidueMapper(
            reference_structure,
            reference_sequence,
            chain=config.chain,
            literature_offset=config.literature_offset,
        )
        chain = mapper.chain
        print(f"rpoB chain {chain}; literature position + "
              f"{config.literature_offset + (mapper.mapping.uniform_offset or 0)} "
              f"= author position")

        sites = [
            (m.label, m.position, mapper.literature_to_structure(m.position))
            for m in config.mutations
        ]

        # ---- Figure 4 input: distances in the reference structure ---------- #
        crystal_ligand = ligand_atoms(reference_structure, config.ligand_resname, chain=chain)
        distances = residue_distances(
            reference_structure, chain, sites, crystal_ligand,
            pocket_cutoff=args.pocket_cutoff,
        )
        rows = []
        print(f"\nMutation-to-{config.ligand_resname} distances "
              f"(reference {config.pdb_id}):")
        print(f"  {'site':<7}{'author':>8}{'res':>6}"
              f"{'CA-centroid':>13}{'CA-nearest':>12}{'any-nearest':>13}  pocket")
        for d in distances:
            print(
                f"  {d.label:<7}{chain + ':' + str(d.structure_position):>8}"
                f"{d.residue:>6}{d.ca_to_centroid:>13.2f}"
                f"{d.ca_to_nearest_ligand_atom:>12.2f}{d.nearest_heavy_atom:>13.2f}"
                f"  {'yes' if d.in_pocket else 'no'}"
            )
            rows.append(d.as_dict() | {"chain": chain, "source": config.pdb_id})
        write_rows(outdir / "mutation_distances.csv", rows)

        # ---- pocket composition ------------------------------------------- #
        rrdr_start, rrdr_end = config.rrdr
        lining = pocket_residues(
            reference_structure, crystal_ligand, chain=chain, cutoff=args.pocket_cutoff
        )
        pocket_rows = []
        for ch, author_pos, resname in lining:
            try:
                literature = mapper.structure_to_literature(author_pos)
            except MappingError:
                literature = None
            pocket_rows.append(
                {
                    "chain": ch,
                    "author_position": author_pos,
                    "literature_position": literature,
                    "residue": resname,
                    "in_rrdr": (
                        literature is not None and rrdr_start <= literature <= rrdr_end
                    ),
                    "is_study_mutation": any(
                        literature == m.position for m in config.mutations
                    ),
                }
            )
        write_rows(outdir / "pocket_residues.csv", pocket_rows)

        inside = [r for r in pocket_rows if r["in_rrdr"]]
        outside = [r for r in pocket_rows if not r["in_rrdr"]]
        print(
            f"\nRifampicin pocket ({args.pocket_cutoff:g} A): {len(pocket_rows)} residues"
        )
        print(f"  inside RRDR {rrdr_start}-{rrdr_end} : {len(inside)}")
        print(f"  outside RRDR                : {len(outside)}")
        studies = [r for r in pocket_rows if r["is_study_mutation"]]
        if studies:
            names = ", ".join(
                f"{r['residue']}{r['literature_position']}" for r in studies
            )
            print(
                f"  study mutations in the pocket: {names} "
                "-- both lie outside the RRDR in sequence yet line the pocket "
                "in space, which is the structural basis for RRDR-targeted "
                "assays missing them."
            )

        # ---- Figure 3B input: contact counts per model --------------------- #
        poses = dict(args.pose)
        models = list(args.model)
        contact_rows = []

        if not models:
            summary = contact_summary(
                reference_structure, crystal_ligand,
                label=f"{config.pdb_id} (crystal)", chain=chain,
                hbond_cutoff=args.hbond_cutoff,
                hydrophobic_cutoff=args.hydrophobic_cutoff,
            )
            contact_rows.append(summary.as_dict())
        else:
            for label, receptor_path in models:
                receptor = read_structure(receptor_path)
                if label in poses:
                    affinity, pose = read_poses(poses[label])[0]
                    lig = [a for a in pose.select(heavy_only=True, exclude_water=True)]
                    combined_source = f"{receptor_path.name} + {poses[label].name}"
                else:
                    lig = ligand_atoms(receptor, config.ligand_resname)
                    affinity = None
                    combined_source = receptor_path.name
                summary = contact_summary(
                    receptor, lig, label=label,
                    hbond_cutoff=args.hbond_cutoff,
                    hydrophobic_cutoff=args.hydrophobic_cutoff,
                )
                row = summary.as_dict() | {"source": combined_source}
                if affinity is not None:
                    row["best_affinity_kcal_mol"] = affinity
                contact_rows.append(row)

        write_rows(outdir / "contact_counts.csv", contact_rows)
        print(f"\nStabilising contacts "
              f"(H-bond <= {args.hbond_cutoff:g} A heavy-atom, "
              f"hydrophobic <= {args.hydrophobic_cutoff:g} A, per residue):")
        for row in contact_rows:
            print(
                f"  {row['label']:<22} H-bonds {row['hydrogen_bonds']:>3}   "
                f"hydrophobic {row['hydrophobic_contacts']:>3}   "
                f"total {row['total_interactions']:>3}   "
                f"clashes {row.get('steric_clashes', 0):>3}"
            )

        clashing = [r for r in contact_rows if r.get("steric_clashes")]
        if clashing:
            print("\nSteric overlap with the ligand (van der Waals, 0.4 A tolerance):")
            for row in clashing:
                print(
                    f"  {row['label']:<22} {row['steric_clashes']} clashing atom "
                    f"pair(s), worst overlap {row['worst_overlap_a']:.2f} A"
                )
                if row.get("clash_detail"):
                    for item in row["clash_detail"].split("; "):
                        print(f"      {item}")
            print(
                "\n  A clash means the substituted side chain cannot coexist with "
                "the ligand\n  in this pose. That is a stronger mechanistic claim "
                "than a change in contact\n  counts: the drug must shift, lose "
                "affinity, or both."
            )
        print(
            "\n  Note: hydrogen bonds are counted on a heavy-atom distance "
            "criterion without an angular term, so they are an upper bound. "
            "Use PLIP for a geometry-checked count when hydrogens are present."
        )

        meta = {
            "pdb_id": config.pdb_id,
            "chain": chain,
            "ligand": config.ligand_resname,
            "cutoffs": {
                "pocket": args.pocket_cutoff,
                "hbond": args.hbond_cutoff,
                "hydrophobic": args.hydrophobic_cutoff,
            },
            "n_pocket_residues": len(pocket_rows),
            "n_pocket_in_rrdr": len(inside),
        }
        (outdir / "contact_metadata.json").write_text(
            json.dumps(meta, indent=2) + "\n", encoding="utf-8"
        )
        print(f"\nWrote results to {outdir}")

    except (MappingError, OSError, ValueError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
