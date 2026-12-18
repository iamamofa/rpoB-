#!/usr/bin/env python3
"""Resolve literature rpoB positions onto the structure, and refuse to guess.

This is the gate every structural step must pass.  It identifies the rpoB
chain by sequence, derives the author-numbering offset, verifies the residue
identity at every mapped position, and writes `residue_mapping.json` for the
downstream scripts to consume.

Run it before build_models.py, measure_contacts.py or any render script:

    python Scripts/Structural/map_residues.py --outdir results/structural

Background
----------
Literature Mtb rpoB numbering is not the numbering in PDB 5UHB.  Author C:170
and C:491 are both GLY; the study's residues are at C:176 (VAL) and C:497
(ILE).  Chain D is rpoC, a different subunit entirely.  Measuring the
untranslated positions, or the wrong chain, yields mutation-to-rifampicin
distances of 39-81 A and the conclusion that both sites are distal from the
drug - the opposite of what the corrected geometry shows.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.config import load_config  # noqa: E402
from rpoblib.geometry import bounding_box, ligand_atoms, residue_distances  # noqa: E402
from rpoblib.numbering import MappingError, ResidueMapper, read_fasta  # noqa: E402
from rpoblib.structure import read_structure  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--structure", type=Path, default=None,
                        help="Override the structure path from the config")
    parser.add_argument("--chain", default=None,
                        help="Force an rpoB chain instead of detecting it by sequence")
    parser.add_argument("--outdir", type=Path, default=None,
                        help="Where to write residue_mapping.json (default: results/structural)")
    args = parser.parse_args()

    try:
        config = load_config(args.config)
        structure_path = args.structure or config.structure_path
        outdir = args.outdir or (config.root / "results" / "structural")

        structure = read_structure(structure_path)
        reference = read_fasta(config.reference_fasta)

        print(f"Structure : {structure_path.name}  ({len(structure)} atoms)")
        print(f"Reference : {config.require('reference', 'uniprot_accession')} "
              f"({len(reference)} residues)")

        chain = args.chain or config.chain
        mapper = ResidueMapper(
            structure,
            reference,
            chain=chain,
            literature_offset=config.literature_offset,
        )

        if chain is None:
            scores = ", ".join(
                f"{c}={s:.2f}" for c, s in sorted(mapper.chain_scores.items())
            )
            print(f"\nChain identification by sequence coverage: {scores}")
            print(f"  -> rpoB is chain {mapper.chain}")
            largest = max(structure.chain_atom_counts().items(), key=lambda kv: kv[1])[0]
            if largest != mapper.chain:
                print(
                    f"  note: chain {largest} has more atoms but is NOT rpoB. "
                    "Selecting the largest chain would pick the wrong subunit."
                )
        else:
            print(f"\nChain forced to {mapper.chain} (not detected)")

        print(f"\n{mapper.report()}")

        print("\nResolved positions (literature -> structure):")
        sites = []
        records = []
        for mutation in config.mutations:
            resolved = mapper.resolve(mutation.position, mutation.wild_type)
            print(f"  {mutation.label:<6} {resolved.describe(mapper.chain)}")
            sites.append((mutation.label, mutation.position, resolved.structure))
            records.append(
                {
                    "label": mutation.label,
                    "literature_position": resolved.literature,
                    "reference_position": resolved.reference,
                    "structure_position": resolved.structure,
                    "wild_type": resolved.one_letter,
                    "wild_type_three_letter": resolved.three_letter,
                    "mutant": mutation.mutant,
                }
            )

        rrdr_start, rrdr_end = config.rrdr
        rrdr_struct = mapper.resolve_range(rrdr_start, rrdr_end)
        print(
            f"  RRDR   {rrdr_start}-{rrdr_end} (literature) -> "
            f"{mapper.chain}:{rrdr_struct[0]}-{rrdr_struct[1]}"
        )

        payload = {
            "structure": str(structure_path),
            "pdb_id": config.pdb_id,
            "reference_accession": config.require("reference", "uniprot_accession"),
            "rpoB_chain": mapper.chain,
            "literature_offset": config.literature_offset,
            "structure_minus_reference_offset": mapper.mapping.uniform_offset,
            "uniform_offset": mapper.mapping.is_uniform,
            "n_observed_residues": mapper.mapping.n_observed,
            "n_mapped_residues": mapper.mapping.n_mapped,
            "segments": [
                {"reference_start": s, "length": n, "offset": o}
                for s, n, o in mapper.mapping.segments
            ],
            "mutations": records,
            "rrdr": {
                "literature": [rrdr_start, rrdr_end],
                "structure": list(rrdr_struct),
            },
        }

        # Geometry against the ligand, when the structure carries one.
        try:
            ligand = ligand_atoms(structure, config.ligand_resname, chain=mapper.chain)
        except ValueError:
            ligand = []
            print(
                f"\nNo {config.ligand_resname} ligand in this structure; "
                "skipping distance and docking-box output."
            )
        if ligand:
            print(
                f"\nLigand {config.ligand_resname}: {len(ligand)} heavy atoms "
                f"on chain {ligand[0].chain}"
            )
            distances = residue_distances(
                structure, mapper.chain, sites, ligand
            )
            print("\nDistance to rifampicin (nearest heavy-atom separation):")
            for d in distances:
                verdict = "in binding pocket" if d.in_pocket else "outside pocket"
                print(
                    f"  {d.label:<6} {mapper.chain}:{d.structure_position} "
                    f"[{d.residue}]  {d.nearest_heavy_atom:5.2f} A  ({verdict})"
                )
            payload["ligand"] = {
                "resname": config.ligand_resname,
                "n_heavy_atoms": len(ligand),
                "distances": [d.as_dict() for d in distances],
            }
            center, size = bounding_box(
                ligand, padding=float(config.get("docking", "box_padding", default=8.0))
            )
            payload["docking_box"] = {
                "center": list(center),
                "size": list(size),
                "derived_from": f"crystallographic {config.ligand_resname} pose",
                "padding": float(config.get("docking", "box_padding", default=8.0)),
            }
            print(f"\nDocking box derived from the ligand pose:")
            print(f"  --center {center[0]} {center[1]} {center[2]}")
            print(f"  --size   {size[0]} {size[1]} {size[2]}")

        outdir.mkdir(parents=True, exist_ok=True)
        destination = outdir / "residue_mapping.json"
        destination.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"\nWrote {destination}")

    except (MappingError, OSError, ValueError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
