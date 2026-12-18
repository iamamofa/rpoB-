# rpoB I491F / V170F analysis pipeline.
#
#   make setup      download 5UHB and the UniProt reference
#   make map        verify residue numbering  <- everything structural needs this
#   make all        run the full pipeline on the example data
#   make figures    regenerate every figure
#   make test       run the unit tests
#   make clean      remove generated results
#
# Override the data files on the command line, e.g.
#   make phenotype MIC=data/my_mic.csv DST=data/my_dst.csv

PYTHON  ?= python3
PYMOL   ?= pymol
RESULTS ?= results
DATA    ?= data/example

MIC     ?= $(DATA)/rifampicin_mic.csv
DST     ?= $(DATA)/dst_profiles.csv
SAMPLES ?= $(DATA)/sample_metadata.csv

MAPPING := $(RESULTS)/structural/residue_mapping.json

.PHONY: all setup map models structural phenotype genomics docking figures \
        renders test clean distclean help

help:
	@sed -n '2,16p' $(firstword $(MAKEFILE_LIST)) | sed 's/^# \{0,1\}//'

all: map models structural phenotype genomics figures
	@echo
	@echo "Pipeline complete. Results in $(RESULTS)/"

setup:
	$(PYTHON) Scripts/00_fetch_inputs.py

# ---- structural --------------------------------------------------------- #

map $(MAPPING):
	$(PYTHON) Scripts/Structural/map_residues.py --outdir $(RESULTS)/structural

models: $(MAPPING)
	$(PYMOL) -cq Scripts/Structural/build_models.py -- \
	    --outdir $(RESULTS)/structures
	$(PYMOL) -cq Scripts/Structural/build_models.py -- \
	    --outdir $(RESULTS)/structures_withlig --keep-ligand

structural: models
	$(PYTHON) Scripts/Structural/measure_contacts.py \
	    --model WT=$(RESULTS)/structures_withlig/WT_rpoB.pdb \
	    --model I491F=$(RESULTS)/structures_withlig/I491F_rpoB.pdb \
	    --model V170F=$(RESULTS)/structures_withlig/V170F_rpoB.pdb \
	    --outdir $(RESULTS)/structural
	$(PYTHON) Scripts/Structural/compute_rmsd.py \
	    --models $(RESULTS)/structures --outdir $(RESULTS)/structural

# ---- phenotype and genomics --------------------------------------------- #

phenotype:
	$(PYTHON) Scripts/Phenotypic/analyze_mic.py \
	    --input $(MIC) --outdir $(RESULTS)/phenotype
	$(PYTHON) Scripts/Phenotypic/analyze_dst.py \
	    --input $(DST) --outdir $(RESULTS)/phenotype

genomics:
	$(PYTHON) Scripts/Genomics/summarize_samples.py \
	    --input $(SAMPLES) --outdir $(RESULTS)/genomics
	$(PYTHON) Scripts/Genomics/build_tree_annotations.py \
	    --input $(SAMPLES) --outdir $(RESULTS)/genomics/itol

# ---- docking ------------------------------------------------------------ #
# Needs Open Babel and AutoDock Vina, and a prepared rifampicin ligand.
# LIGAND must point at a 3D rifampicin structure (SDF/MOL2/PDB).

docking: models
	@test -n "$(LIGAND)" || \
	  { echo "Set LIGAND=path/to/rifampicin.sdf"; exit 2; }
	$(PYTHON) Scripts/Docking/prepare_receptors.py \
	    --models $(RESULTS)/structures --ligand $(LIGAND)
	$(PYTHON) Scripts/Docking/run_vina.py \
	    --ligand $(basename $(LIGAND)).pdbqt \
	    --model WT=$(RESULTS)/structures/WT_rpoB.pdbqt \
	    --model I491F=$(RESULTS)/structures/I491F_rpoB.pdbqt \
	    --model V170F=$(RESULTS)/structures/V170F_rpoB.pdbqt \
	    --replicates 5 --outdir $(RESULTS)/docking

# ---- figures ------------------------------------------------------------ #

figures:
	$(PYTHON) Scripts/Figures/fig01_dst_heatmap.py \
	    --input $(DST) --outdir $(RESULTS)/figures
	$(PYTHON) Scripts/Figures/fig02_mic_distribution.py \
	    --results $(RESULTS)/phenotype --outdir $(RESULTS)/figures
	$(PYTHON) Scripts/Figures/fig03_docking_summary.py \
	    --docking $(RESULTS)/docking --structural $(RESULTS)/structural \
	    --outdir $(RESULTS)/figures
	$(PYTHON) Scripts/Figures/fig04_distance_heatmap.py \
	    --results $(RESULTS)/structural --outdir $(RESULTS)/figures

renders: $(MAPPING)
	$(PYMOL) -cq Scripts/Figures/render_structures.py -- \
	    --panels all --outdir $(RESULTS)/figures

# ---- housekeeping ------------------------------------------------------- #

test:
	$(PYTHON) -m unittest discover -s Tests -v

clean:
	rm -rf $(RESULTS)

distclean: clean
	rm -rf data/reference __pycache__ rpoblib/__pycache__ Tests/__pycache__
