# Structural and functional characterisation of *rpoB* I491F and V170F in *Mycobacterium tuberculosis*

A reproducible toolkit for analysing two non-RRDR *rpoB* mutations associated
with rifampicin resistance that RRDR-targeted molecular diagnostics
(Xpert MTB/RIF and similar) can miss.

```bash
make setup     # download PDB 5UHB and UniProt P9WGY9
make all       # run the pipeline on the example data
make test      # 52 unit tests
```

---

## Read this before using any structural output

The original scripts in this repository, and the figures generated from them,
contain a residue-mapping error that inverts one of the study's conclusions.
It is now fixed, verified, and guarded by tests. The details matter if you are
revising the manuscript.

### Three numbering systems were conflated

| System | V170 is at | I491 is at |
|---|---|---|
| Literature (TB field, this study) | 170 | 491 |
| UniProt P9WGY9 (`= literature + 6`) | 176 | 497 |
| PDB 5UHB author numbering (`= UniProt`) | **C:176** | **C:497** |

Taking literature numbers straight into 5UHB lands on **glycines**:
`C:170` and `C:491` are both `GLY`.

### The wrong subunit was also used

5UHB chain **C is rpoB** — it is the chain carrying the rifampicin (`RFP`)
ligand. Chain **D is rpoC**. Two legacy scripts hard-coded chain D, and a
third selected "the chain with the most atoms", which is also chain D because
rpoC (1268 residues) is larger than rpoB (1127).

### What this changed

| Measurement | Published figure | Corrected |
|---|---|---|
| V170 → rifampicin | 81 Å (reported "Distal") | **4.38 Å** |
| I491 → rifampicin | 39 Å | **3.22 Å** |

Both residues **line the rifampicin binding pocket**. The published numbers say
the opposite — that neither site is near the drug — which contradicts the
paper's own mechanistic argument. The corrected geometry supports it.

The toolkit now refuses to proceed unless the mapping verifies:

```
$ python Scripts/Structural/map_residues.py
Chain identification by sequence coverage: A=0.00, B=0.00, C=1.00, D=0.00, F=0.00
  -> rpoB is chain C
  note: chain D has more atoms but is NOT rpoB.

chain C: 1126/1126 observed residues mapped to the reference
  => structure author numbering = literature numbering +6

  V170F  V170 (literature) -> reference 176 -> C:176 [VAL]
  I491F  I491 (literature) -> reference 497 -> C:497 [ILE]
  RRDR   426-452 (literature) -> C:432-458
```

---

## Results the corrected pipeline produces

**Both mutations sit in the pocket but outside the RRDR.** Of the 22 residues
within 5 Å of rifampicin, 12 are inside the RRDR (426–452) and 10 are outside
— including V170 and I491. That is the structural statement of the diagnostic
gap, and it is now a measured number rather than an assertion.

**I491F sterically clashes with the bound drug.** With rifampicin in its
crystallographic pose, Phe497 CE2 sits 2.76 Å from rifampicin C8 — a 0.64 Å
van der Waals overlap. WT and V170F show no clash. A clash is a stronger
mechanistic claim than a change in contact counts: the drug cannot occupy that
pose at all.

```
  WT      H-bonds 6   hydrophobic 4   clashes 0
  I491F   H-bonds 6   hydrophobic 4   clashes 1   <- PHE497.CE2–C8, 2.76 Å
  V170F   H-bonds 6   hydrophobic 4   clashes 0
```

Hydrogen-bonded polar pairs are excluded from clash detection, so the
canonical Ser450–rifampicin bond (2.63 Å O···O) is not miscounted as overlap.

---

## Two findings you should check before submitting

**1. The Figure 6 RMSD values cannot come from rotamer substitution.**
A PyMOL mutagenesis substitution changes side-chain atoms only; backbone Cα
positions are untouched. Measured on models built this way:

```
  V170F vs WT    full protein 0.000 Å   pocket 0.003 Å   local 0.005 Å
  I491F vs WT    full protein 0.001 Å   pocket 0.004 Å   local 0.006 Å
```

The manuscript reports 0.8/0.6 Å full-protein and 1.5/1.2 Å local RMSD. Those
require an energy-minimisation or MD step that is not documented anywhere in
the repository. Either add that step and re-run, or state in the methods that
the substitutions are side-chain only and remove the RMSD claims.

**2. The wild-type MIC sample size is inconsistent.**
Figure 9 reports n = 20, Table 6 reports n = 3. Nothing in this toolkit
hard-codes either; `n` is always derived from the supplied data. Resolve which
is correct before submission.

---

## Pipeline

| Stage | Script | Output |
|---|---|---|
| Inputs | [`Scripts/00_fetch_inputs.py`](Scripts/00_fetch_inputs.py) | 5UHB, P9WGY9 |
| **Numbering gate** | [`Scripts/Structural/map_residues.py`](Scripts/Structural/map_residues.py) | `residue_mapping.json`, docking box |
| Models | [`Scripts/Structural/build_models.py`](Scripts/Structural/build_models.py) | WT / I491F / V170F PDB |
| Geometry | [`Scripts/Structural/measure_contacts.py`](Scripts/Structural/measure_contacts.py) | distances, pocket, contacts, clashes |
| RMSD | [`Scripts/Structural/compute_rmsd.py`](Scripts/Structural/compute_rmsd.py) | `model_rmsd.csv` |
| Docking prep | [`Scripts/Docking/prepare_receptors.py`](Scripts/Docking/prepare_receptors.py) | PDBQT receptors |
| Docking | [`Scripts/Docking/run_vina.py`](Scripts/Docking/run_vina.py) | scores + replicate spread |
| MIC | [`Scripts/Phenotypic/analyze_mic.py`](Scripts/Phenotypic/analyze_mic.py) | Kruskal–Wallis + Dunn |
| DST | [`Scripts/Phenotypic/analyze_dst.py`](Scripts/Phenotypic/analyze_dst.py) | resistance profiles |
| Metadata | [`Scripts/Genomics/summarize_samples.py`](Scripts/Genomics/summarize_samples.py) | counts, cross-tabs |
| Sequencing | [`Scripts/Genomics/fetch_ena_manifest.py`](Scripts/Genomics/fetch_ena_manifest.py) | ENA manifest |
| Phylogeny | [`Scripts/Genomics/build_tree_annotations.py`](Scripts/Genomics/build_tree_annotations.py) | iTOL colour strips |

### Figures

| | Script |
|---|---|
| 1 — DST heatmap | [`fig01_dst_heatmap.py`](Scripts/Figures/fig01_dst_heatmap.py) |
| 2 — MIC distribution | [`fig02_mic_distribution.py`](Scripts/Figures/fig02_mic_distribution.py) |
| 3 — Docking + interactions | [`fig03_docking_summary.py`](Scripts/Figures/fig03_docking_summary.py) |
| 4 — Distance heatmap | [`fig04_distance_heatmap.py`](Scripts/Figures/fig04_distance_heatmap.py) |
| 5–8 — Structure renders | [`render_structures.py`](Scripts/Figures/render_structures.py) |
| 9 — Phylogeny | [`build_tree_annotations.py`](Scripts/Genomics/build_tree_annotations.py) → iTOL |

Statistics annotated on Figure 2 are read from `mic_stats.json`, so they are
always the numbers actually computed. Re-running the analysis on different
data updates the figure automatically; a caption can no longer drift from the
result.

---

## Library

`rpoblib/` holds the shared logic. It needs only the standard library plus
NumPy; SciPy, PyYAML and matplotlib are used when present.

| Module | Purpose |
|---|---|
| `numbering.py` | Sequence-anchored residue mapping, verified residue by residue |
| `structure.py` | mmCIF / PDB / PDBQT readers |
| `geometry.py` | Distances, pocket, contacts, van der Waals clashes, Kabsch RMSD |
| `stats.py` | Tie-corrected Kruskal–Wallis, Dunn's test, Cliff's delta |
| `tables.py` | Validating CSV readers |
| `theme.py` | One colourblind-safe figure style |
| `config.py` | `config/study.yaml` loader |

`config/study.yaml` is the single source of truth for the chain, the ligand,
the numbering offset, the RRDR bounds and the docking settings.

---

## Input formats

**MIC** — `sample_id, group, mic_ug_ml`; group is `WT`, `I491F` or `V170F`.
Censored values (`<=0.25`, `>8`) are **rejected**, not coerced: stripping the
operator turns a bounded observation into an exact one and biases the median.

**DST** — first column isolate ID, remaining columns drugs. Accepts `R`/`S`/`I`
or full words. A blank cell means **not tested**, not susceptible, and is
excluded from resistance proportions.

**Sample metadata** — `sample_id, mutation` required; `lineage`, `country`,
`year`, `resistance_class` used when present.

**Structure** — any PDB or mmCIF entry. The chain is identified by sequence,
so this is not specific to 5UHB.

---

## Install

```bash
conda env create -f packages.yml && conda activate rpob
```

Core analysis needs Python ≥ 3.10 and NumPy. PyMOL is needed for model
building and structure renders; Open Babel and AutoDock Vina for docking.

---

## Statistical approach

MIC values are doubling dilutions: ordinal, heavily tied, panel-bounded.

- **Omnibus:** Kruskal–Wallis with tie correction. Uncorrected H is badly
  anti-conservative when most values are ties, which is the normal case here.
- **Post-hoc:** Dunn's test, which decomposes the same pooled ranking.
  Pairwise Mann–Whitney tests re-rank within each pair and do not follow from
  the omnibus result.
- **Adjustment:** Holm by default; Bonferroni and Benjamini–Hochberg available.
  Raw and adjusted p-values are both reported.
- **Effect size:** ε² for the omnibus, Cliff's delta per pair.

Docking scores are a scoring-function estimate, not measured binding free
energy. Differences under 0.5 kcal/mol between receptors differing by one side
chain are within the noise; `run_vina.py` flags them and Figure 3 shades that
band. Use `--replicates 5` or more before quoting any gap.

---

## Legacy scripts

`Scripts/Legacy/` holds the original drafts for provenance. They are not
analysis entrypoints — see [`Scripts/Legacy/README.md`](Scripts/Legacy/README.md)
for what each one gets wrong.

---

## Reproducibility notes

- Example data in `data/example/` reproduces the published figure *designs*
  with synthetic values. Replace with the real data before publication.
- Docking boxes are derived from the crystallographic rifampicin pose, so they
  are a documented consequence of the structure.
- The jitter in Figure 2 is deterministic — no RNG, so the figure is
  byte-identical across runs.
- `pdf.fonttype 42` keeps figure text editable in Illustrator and Inkscape.
- Do not commit raw sequencing data or large structure/docking outputs.
