# inferRecom on the Platinum Pedigree truthset

A reproducible demonstration of the [`inferRecom`](https://github.com/catherinefayemahoney/inferRecom) R package, which detects meiotic recombination in family pedigrees. The example is a nuclear family from the CEPH-1463 [Platinum Pedigree](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets): two parents and five children, with phased, curated variant calls on GRCh38.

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

Settings (download URLs, QC thresholds) are in `config.sh`. The pedigree is in `01_data_preparation/pedigree.tsv`.

## Requirements

- `bcftools`, `plink2`, Python 3, `curl`, GNU `make`
- R (4.6 or later) with `inferRecom` and its dependencies, plus `rtracklayer` for the map lift-over
- About 1.5 GB of free disk and an internet connection

`inferRecom` is loaded with `library()` if installed. Otherwise the scripts load it from the source folder in `INFERRECOM_SRC` (default `~/Documents/Bioconductor/inferRecom`).

### Phasing and memory

`xoPhase()` phases all 22 chromosomes by default, in 2 parallel workers (`PHASE_JOBS`). One at a time, the 22 chromosomes took about 10 minutes in all. Each worker holds a whole chromosome and needs up to about 2 GB of memory, so keep `PHASE_JOBS` low on a small machine. To phase fewer chromosomes or use one worker:

```bash
PHASE_CHROMS=21,22 PHASE_JOBS=1 make     # phase chr21 and chr22 only, one at a time
```

Delete `data/.stamps/inferrecom` first if the pipeline has already run.

The phased VCFs in `data/phased/` code genotypes against `REF` = PLINK allele 2 and `ALT` = allele 1, which with `plink2` are the reference and alternate alleles. This needs `inferRecom` after 0.99.3: earlier versions swapped them.

## Outputs

| Folder | Contents |
|---|---|
| `results/` | Crossovers (`crossovers.csv`), runs of homozygosity (`roh.csv`), crossovers per meiosis against the map expectation (`crossovers_summary.csv`), phasing summary, run times, software versions |
| `results/qc/` | Missingness per sample and a table of what each QC step removed |
| `data/` | Downloaded and generated data. Not under version control; rebuilt by `make` |
| `figures/`, `tables/` | For the note |

## Notes

- `xoDetect()`, `hzRun()` and `xoPhase()` read one chromosome per call, so the analysis loops over chr1-22.
- The Platinum Pedigree data are GRCh38 and the genetic maps are GRCh37, so the maps are lifted over (step 4). About 0.08% of map positions are lost.
- PLINK `.bed` files cannot store phase, so phase is lost in the conversion. The truthset VCF itself is phased.
- The consortium's repository does not document how the truthset was built.

## Data and software

Platinum Pedigree Consortium, [Platinum-Pedigree-Datasets](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets). Genetic maps: Bhérer C, Campbell CL, Auton A (2017), *Nature Communications* 8:14994, [Bherer_etal_SexualDimorphismRecombination](https://github.com/cbherer/Bherer_etal_SexualDimorphismRecombination).
