# Reproduce the analysis. Run `make` from this folder.
#
#   make            everything: preparation, then inferRecom
#   make prepare    only the data preparation (download, PLINK, QC)
#   make clean      remove the generated data and results (not the downloads)
#   JOBS=8 make     use 8 parallel workers (default 4)
#
# Each step has a stamp file, so an unchanged step is not run again.

SHELL := /bin/bash
JOBS ?= 4
export JOBS

STAMPS := data/.stamps

.PHONY: all prepare clean
all: $(STAMPS)/widths $(STAMPS)/compare $(STAMPS)/published
prepare: $(STAMPS)/qc

$(STAMPS):
	mkdir -p $@

$(STAMPS)/download: 01_data_preparation/01_download.sh config.sh | $(STAMPS)
	bash $< && touch $@

$(STAMPS)/convert: 01_data_preparation/02_convert_to_plink.sh 01_data_preparation/pedigree.tsv $(STAMPS)/download
	bash $< && touch $@

$(STAMPS)/qc: 01_data_preparation/03_quality_control.sh $(STAMPS)/convert
	bash $< && touch $@

$(STAMPS)/maps: 02_recombination_detection/01_make_maps.R | $(STAMPS)
	Rscript $< && touch $@

$(STAMPS)/split: 02_recombination_detection/02_split_by_chromosome.sh $(STAMPS)/qc
	bash $< && touch $@

$(STAMPS)/inferrecom: 02_recombination_detection/03_run_inferrecom.R $(STAMPS)/maps $(STAMPS)/split
	Rscript $< && touch $@

$(STAMPS)/widths: 02_recombination_detection/04_crossover_widths.R $(STAMPS)/inferrecom
	Rscript $< && touch $@

$(STAMPS)/compare: 02_recombination_detection/05_compare_truthset.R $(STAMPS)/inferrecom
	Rscript $< && touch $@

$(STAMPS)/published: 02_recombination_detection/06_compare_published.R reference/platinum_pedigree_published_crossovers.tsv $(STAMPS)/inferrecom
	Rscript $< && touch $@

clean:
	rm -rf data/plink data/chr data/phased data/maps $(STAMPS) results/*
