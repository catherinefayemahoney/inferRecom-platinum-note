# inferRecom on the Platinum Pedigree truthset

A reproducible demonstration of the [`inferRecom`](https://bioconductor.org/packages/inferRecom) R package (Bioconductor), which detects meiotic recombination in family pedigrees. The example is a nuclear family from the CEPH-1463 [Platinum Pedigree](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets): two parents and five children, with phased, curated variant calls on GRCh38.

The pipeline downloads the data, prepares PLINK files, and runs `xoDetect()` (crossovers), `hzRun()` (runs of homozygosity) and `xoPhase()` (phasing).

## Reproduce

```bash
make            # everything: download, PLINK, QC, maps, inferRecom
make prepare    # only the data preparation
JOBS=8 make     # more parallel workers (default 4)
```

Each step is also a script that runs from the project root, in this order:

| Step | Script | What it does |
|---|---|---|
| 1 | `01_data_preparation/01_download.sh` | Downloads the truthset VCF, its index and the high-quality regions BED (about 58 MB) |
| 2 | `01_data_preparation/02_convert_to_plink.sh` | Biallelic SNVs and indels in high-quality regions, autosomes, to PLINK with the pedigree |
| 3 | `01_data_preparation/03_quality_control.sh` | Missingness and frequency filters |
| 4 | `02_recombination_detection/01_make_maps.R` | Lifts the Bhérer et al. genetic maps from GRCh37 to GRCh38 |
| 5 | `02_recombination_detection/02_split_by_chromosome.sh` | One PLINK fileset per chromosome |
| 6 | `02_recombination_detection/03_run_inferrecom.R` | Runs the three `inferRecom` functions and writes the results |
| 7 | `02_recombination_detection/04_crossover_widths.R` | Mean, SD and median of the crossover interval widths (`crossover_widths_summary.csv`) |
| 8 | `02_recombination_detection/05_compare_truthset.R` | Compares the `xoPhase()` haplotypes with the truthset's own phase, with a negative control (`phase_truthset_*.csv`) |
| 9 | `02_recombination_detection/06_compare_published.R` | Compares the crossovers with those published by the Platinum Pedigree Consortium (Kronenberg et al. 2025, Table S3), in `reference/platinum_pedigree_published_crossovers.tsv` (`published_comparison_*.csv`) |

Settings (download URLs, QC thresholds) are in `config.sh`. The pedigree is in `01_data_preparation/pedigree.tsv`.

## Requirements

- `bcftools`, `plink2`, `curl`, GNU `make`
- R (4.6 or later) with `inferRecom` 1.0.1 or later (Bioconductor 3.24 or later), plus `rtracklayer` for the map lift-over
- For the figures: `Gviz`, `ggplot2` and `gridExtra`
- About 1.5 GB of free disk and an internet connection

To install `inferRecom` from Bioconductor:

```r
install.packages("BiocManager")
BiocManager::install(version = "3.24")
BiocManager::install("inferRecom")
```

The scripts stop if `inferRecom` is not installed or is older than 1.0.1. The version used is written to `results/03_run_inferrecom/software_versions.txt`.

### Phasing and memory

`xoPhase()` phases all 22 chromosomes by default, in 2 parallel workers (`PHASE_JOBS`). One at a time, the 22 chromosomes took about 10 minutes in all. Each worker holds a whole chromosome and needs up to about 2 GB of memory, so keep `PHASE_JOBS` low on a small machine. To phase fewer chromosomes or use one worker:

```bash
PHASE_CHROMS=21,22 PHASE_JOBS=1 make     # phase chr21 and chr22 only, one at a time
```

Delete `data/.stamps/inferrecom` first if the pipeline has already run.

The phased VCFs in `data/phased/` code genotypes against `REF` = PLINK allele 2 and `ALT` = allele 1, which with `plink2` are the reference and alternate alleles.

## Outputs

| Folder | Contents |
|---|---|
| `results/` | One folder per script, numbered in the order the pipeline runs them (below) |
| `results/01_quality_control/` | Missingness per sample and a table of what each QC step removed (`03_quality_control.sh`) |
| `results/02_make_maps/` | Genetic map lift-over summary (`01_make_maps.R`) |
| `results/03_run_inferrecom/` | Crossovers (`crossovers.csv`), runs of homozygosity (`roh.csv`), crossovers per meiosis against the map expectation (`crossovers_summary.csv`), phasing summary, run times, software versions (`03_run_inferrecom.R`) |
| `results/04_crossover_widths/` | Crossover interval widths (`04_crossover_widths.R`) |
| `results/05_phasing_vs_truthset/` | `xoPhase()` phase against the truthset's phase (`05_compare_truthset.R`) |
| `results/06_crossovers_vs_published/` | Crossovers against the published ones (`06_compare_published.R`) |
| `results/07_time_devel/` | `xoDetect()` run times, release against the development version (`07_time_devel.R`, not run by `make`) |
| `data/` | Downloaded and generated data. Not under version control; rebuilt by `make` |
| `reference/` | The published crossovers used in step 9 (see `reference/README.md`) |
| `tables/` | Tables for the note, made by `tables/make_tables.R` |
| `figures/` | Figures for the note, one script each (below) |

The tables and figures are not made by `make`. After `make`, run from the project root:

| Script | Output |
|---|---|
| `02_recombination_detection/07_time_devel.R` | Times `xoDetect()` in the release against the Bioconductor development version (vectorised informative-SNP selection), and checks both give the pipeline's crossovers (`results/07_time_devel/`). Installs the development version into `data/devel/`; about 20 minutes |
| `tables/make_tables.R` | Crossovers per child, every crossover, crossovers matched with the published ones, interval widths, runs of homozygosity (`tables/*.csv`) |
| `figures/truthset_crossovers_combined_gviz.R` | Maternal and paternal crossover intervals of each child, one figure per chromosome (`figures/truthset_crossovers_combined/`) |
| `figures/xo_width_histograms.R` | Histograms of the crossover interval widths (`figures/xo_width_histograms/`) |
| `figures/phasing_inheritance.R` | Phase-ambiguous segments and crossovers on chr1-22 (`figures/phasing_inheritance_genome.png`) |

## Notes

- `xoDetect()`, `hzRun()` and `xoPhase()` read one chromosome per call, so the analysis loops over chr1-22.
- The Platinum Pedigree data are GRCh38 and the genetic maps are GRCh37, so the maps are lifted over (step 4). About 0.08% of map positions are lost.
- PLINK `.bed` files cannot store phase, so phase is lost in the conversion. The truthset VCF itself is phased.

## Data and software

Platinum Pedigree Consortium, [Platinum-Pedigree-Datasets](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets). Published crossovers: Kronenberg Z et al. (2025), The Platinum Pedigree: a long-read benchmark for genetic variants, *Nature Methods*, Supplementary Table S3 (see `reference/README.md`). Genetic maps: Bhérer C, Campbell CL, Auton A (2017), *Nature Communications* 8:14994, [Bherer_etal_SexualDimorphismRecombination](https://github.com/cbherer/Bherer_etal_SexualDimorphismRecombination).
