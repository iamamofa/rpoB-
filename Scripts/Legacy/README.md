# Legacy scripts — do not use for analysis

These are the original draft scripts, kept for provenance only. **Every one of
them produces incorrect results**, for reasons that are now verified against
the deposited structure.

## The two defects

### 1. Wrong subunit

`02_mutation_mapping_rpoB.pml` and `04_rpoB_structural_context_analysis.py`
use `chain D`. In PDB 5UHB, chain D is **rpoC** (the β′ subunit). rpoB is
**chain C** — it is the chain that carries the rifampicin (`RFP`) ligand.

`03_rpoB_full_analysis.py` picks the chain with the most atoms. That is also
chain D, because rpoC (1268 residues) is larger than rpoB (1127). Selecting
the largest chain is not a safe heuristic for this structure.

### 2. Wrong residue numbers

All of them use `resi 170` and `resi 491` directly. 5UHB's author numbering
equals UniProt P9WGY9 numbering, which runs **six residues ahead** of the
literature Mtb rpoB convention. In chain C:

| | author 170 / 491 | correct author position |
|---|---|---|
| V170 | `GLY` | **C:176 — VAL** |
| I491 | `GLY` | **C:497 — ILE** |

So the scripts measured glycines on the wrong subunit.

## What that produced

`03_rpoB_full_analysis.py` additionally takes the centroid of
`hetatm and not resn HOH`, which pools rifampicin with the structural Zn and
Mg ions, displacing the centroid.

The published distance heatmap reports **V170 at 81 Å and I491 at 39 Å** from
rifampicin — i.e. both sites distal from the drug, which contradicts the
study's own argument. Measured correctly:

| Site | Nearest heavy atom to rifampicin |
|---|---|
| V170 (C:176) | **4.38 Å** |
| I491 (C:497) | **3.22 Å** |

Both line the binding pocket. The corrected values support the paper's thesis;
the published ones refute it.

## A third problem: `alter` does not build side chains

`01_mutant.pml` and `03_rpoB_full_analysis.py` create mutants with

```
alter /I491F_rpoB//C/491/, resn='PHE'
rebuild
```

`alter` renames a residue. It does not add the `CG`, `CD1`, `CD2`, `CE1`,
`CE2`, `CZ` atoms a phenylalanine needs, and `rebuild` only refreshes the
display. The output is a residue labelled PHE carrying valine or isoleucine
atoms — it will dock and report scores while being chemically wrong.

## Use instead

```bash
python Scripts/Structural/map_residues.py        # verifies chain and numbering
pymol -cq Scripts/Structural/build_models.py --  # mutagenesis wizard + checks
python Scripts/Structural/measure_contacts.py
pymol -cq Scripts/Figures/render_structures.py -- --panels all
```
