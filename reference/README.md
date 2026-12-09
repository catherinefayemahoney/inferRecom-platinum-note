# Reference data

## `platinum_pedigree_published_crossovers.tsv`

The crossovers published by the Platinum Pedigree Consortium, from **Supplementary Table S3** of Kronenberg et al., *The Platinum Pedigree: a long-read benchmark for genetic variants* (Nature Methods, 2025). The table is copied as published, with no changes.

- 539 crossovers in eight children of NA12877 (father) and NA12878 (mother), including chrX. GRCh38.
- `inherited` is the parent the crossover came from, and `sample` is the child.
- `method` is always `InhHMM`, the consortium's inheritance hidden Markov model.
- `Strand-seq breakpoint` and `Strand-seq support` give the independent Strand-seq confirmation.

`02_recombination_detection/06_compare_published.R` compares these with the `xoDetect()` crossovers. It uses only the five children in the truthset (NA12879, NA12881, NA12882, NA12885 and NA12886) and the autosomes, which leaves 339 crossovers.
