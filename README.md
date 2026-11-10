# *rpoB* Structural and Functional Characterization of *rpoB* (RNA Polymerase β-Subunit) Mutations I491F and V170F in *Mycobacterium tuberculosis*

---

## Overview

This project investigates the **structural and functional consequences of non-RRDR *rpoB* mutations** in *Mycobacterium tuberculosis*, specifically:

- **I491F**
- **V170F**

These mutations are increasingly reported in clinical isolates and are associated with **rifampicin resistance that may be missed by standard molecular diagnostics** (e.g., RRDR-targeted assays such as Xpert MTB/RIF).

The study integrates:

- Structural biology (RNAP modelling and mutation mapping)
- Molecular docking (rifampicin binding analysis)
- Phenotypic drug susceptibility testing (MIC analysis)
- Functional interpretation for TB diagnostics and surveillance

---

## Background

Rifampicin (RIF) is a first-line anti-tuberculosis drug targeting the **RNA polymerase β-subunit (rpoB)**, blocking transcription elongation.

Most rifampicin resistance arises from mutations in the **rifampicin resistance–determining region (RRDR)**. However:

- Non-RRDR mutations such as **I491F** and **V170F** are increasingly documented
- These mutations may:
  - Evade standard molecular diagnostics
  - Produce low-to-moderate resistance phenotypes
  - Affect RNAP structure outside classical binding hotspots

This creates a **diagnostic and surveillance gap** in TB control programs.

---

## Project Objectives

### General Objective
To characterize the structural and functional impact of rpoB mutations I491F and V170F in *M. tuberculosis*.

### Specific Objectives

1. **Structural analysis**
   - Map mutations onto RNAP β-subunit structure
   - Compare wild-type and mutant conformations

2. **Drug-binding analysis**
   - Evaluate rifampicin binding differences in WT vs mutants
   - Assess changes in binding pocket geometry and interaction networks

3. **Functional analysis**
   - Determine rifampicin MIC profiles
   - Assess growth/fitness differences between WT and mutants

4. **Diagnostic implications**
   - Explain why non-RRDR mutations may be missed by current molecular assays
   - Provide recommendations for improved TB resistance surveillance

---
The manuscript and supplementary document describe the study workflow. The scripts in this repository are a reproducible reconstruction of that workflow, not a byte-for-byte recovery of the original analysis scripts. Input datasets, the exact structure-preparation/minimization protocol, and some docking parameters were not present in the repository or specified in sufficient detail in the documents. Such settings are therefore explicit inputs, not silently guessed.

## Reproducible scripts

| Script | Purpose |
|---|---|
| [`Scripts/Genomics/fetch_ena_manifest.py`](Scripts/Genomics/fetch_ena_manifest.py) | Fetch the ENA run/FASTQ manifest for the study project without downloading large sequencing files. |
| [`Scripts/Genomics/summarize_samples.py`](Scripts/Genomics/summarize_samples.py) | Validate and summarize a sample-level CSV containing WGS-confirmed mutation and metadata fields. |
| [`Scripts/Structural/build_models.py`](Scripts/Structural/build_models.py) | In PyMOL, validate the rpoB chain/residue identities in 5UHB before making WT, V170F, and I491F models. |
| [`Scripts/Docking/run_vina.py`](Scripts/Docking/run_vina.py) | Run AutoDock Vina for WT and mutant prepared PDBQT files using an explicitly supplied common search box, seed, and scoring settings. |
| [`Scripts/Phenotypic/analyze_mic.py`](Scripts/Phenotypic/analyze_mic.py) | Produce sample-size/range/median summaries and a MIC distribution figure from sample-level measurements. Censored MIC values are rejected rather than silently coerced. |

### Expected input formats

* **Genomics metadata CSV:** required columns are `sample_id` and `mutation`; mutation values are `I491F` or `V170F`. Optional columns such as `lineage`, `sublineage`, `resistance_class`, and `structural_model` are retained in group summaries when present. This summarizes an already-called dataset; it does not call variants from reads.
* **ENA manifest:** the ENA endpoint returns all read runs associated with the project, not just the 22 mutation-positive samples. Match run/sample accessions to the publication metadata before any downstream analysis.
* **Structure:** obtain PDB 5UHB from the RCSB Protein Data Bank. Its PDB records identify chain C as rpoB (chain D is rpoC); set `RPOB_CHAIN` only when using a different structure. PyMOL must be available as `pymol`. The builder checks that the listed WT amino acids are present at the requested sites before mutating.
* **Docking:** provide prepared receptor and ligand PDBQT files, a box center and dimensions, Vina binary, random seed, exhaustiveness, and number of modes. Use identical settings for all three models. The published manuscript reports best scores (approximately -9.5, -8.9, and -8.8 kcal/mol) but does not document enough preparation/box/search details to assert exact score reproduction.
* **MIC CSV:** required columns are `sample_id`, `group` (`WT`, `I491F`, or `V170F`), and `mic_ug_ml` as a positive numeric value. Supply one row per isolate. The script reports descriptive results only; it does not claim statistical significance.

### Example commands

```bash
python Scripts/Genomics/fetch_ena_manifest.py \
  --accession PRJEB83872 --output data/ena_run_manifest.tsv

python Scripts/Genomics/summarize_samples.py \
  --input data/sample_metadata.csv --outdir results/genomics

RPOB_PDB=data/5UHB.pdb pymol -cq -r Scripts/Structural/build_models.py

python Scripts/Docking/run_vina.py \
  --ligand data/rifampicin.pdbqt \
  --model WT=results/structures/WT_rpoB.pdbqt \
  --model I491F=results/structures/I491F_rpoB.pdbqt \
  --model V170F=results/structures/V170F_rpoB.pdbqt \
  --center 10.0 20.0 30.0 --size 24 24 24 \
  --seed 2026 --exhaustiveness 16 --num-modes 9 \
  --outdir results/docking

python Scripts/Phenotypic/analyze_mic.py \
  --input data/rifampicin_mic.csv --outdir results/phenotype
```

Replace example docking coordinates/settings with the documented study values if they can be recovered. The manuscript documents a discrepancy in wild-type MIC sample size (Figure 9 reports n=20 while Table 6 reports n=3); this toolkit always derives `n` from the supplied data and does not hard-code either value. Do not commit raw sequencing data or generated large structure/docking outputs unless their licensing and repository policy permit it.

**Structure-site check before publication use:** 5UHB's PDB sequence records map rpoB to chain C, but the downloaded structure has GLY at chain C positions 170 and 491, rather than the reported V170 and I491. The conflicting existing scripts also refer to chain D, which is rpoC. `build_models.py` intentionally stops on this mismatch instead of generating mislabeled mutant models. Verify the mutation-to-structure residue mapping against the intended reference/model before using structural outputs.

The original files under `Scripts/Mutant/` are retained as historical drafts, not validated workflow entrypoints: they disagree about the 5UHB chain, and changing a residue name with PyMOL `alter` alone does not construct the missing phenylalanine side-chain atoms. Use the checked builder only after resolving the residue mapping.

---
