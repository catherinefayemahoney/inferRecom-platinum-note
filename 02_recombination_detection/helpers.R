## Shared code for the R scripts. Sourced, not run.

## All scripts run from the project root, where config.sh is.
requireProjectRoot <- function() {
    if (!file.exists("config.sh")) {
        stop("Run this script from the project root (the folder with config.sh).")
    }
}

## The inferRecom release the results need: the first with the joint
## analysis of all children in xoDetect()
inferRecomMinVersion <- "1.0.1"

## Load inferRecom, installed from Bioconductor (3.24 or later). Stops with
## install instructions if it is missing or older than inferRecomMinVersion.
loadInferRecom <- function() {
    installed <- "inferRecom" %in% rownames(utils::installed.packages())
    if (!installed || utils::packageVersion("inferRecom") < inferRecomMinVersion) {
        stop(
            "inferRecom ", inferRecomMinVersion, " or later is needed",
            if (installed) sprintf(" (installed: %s)", utils::packageVersion("inferRecom")),
            ". Install it from Bioconductor 3.24 or later:\n",
            "  BiocManager::install(version = \"3.24\")\n",
            "  BiocManager::install(\"inferRecom\")",
            call. = FALSE
        )
    }
    suppressPackageStartupMessages({
        library(inferRecom)
        library(BiocParallel)
        library(GenomicRanges)
        library(VariantAnnotation)
    })
}

## Summary of one chromosome's xoPhase() output, counted by SNP: phased (every
## genotype phased), partly phased and unphased, the number of SNPs where both
## parents are heterozygous in the PLINK input, and how many of those are
## unphased. parentIds are the two parents' IIDs.
summarisePhasing <- function(phased, plinkFile, parentIds) {
    gt <- VariantAnnotation::geno(phased)$GT
    nUnknown <- rowSums(matrix(grepl(".", gt, fixed = TRUE), nrow = nrow(gt)))
    plink <- snpStats::read.plink(plinkFile)
    ## Copies of allele 2 per parent; 1 = heterozygous
    copies <- methods::as(plink$genotypes[parentIds, ], "numeric")
    bothHet <- colSums(copies == 1, na.rm = TRUE) == length(parentIds)
    data.frame(
        chr = as.character(GenomicRanges::seqnames(phased)[1]),
        snps = nrow(gt),
        phased = sum(nUnknown == 0L),
        partlyPhased = sum(nUnknown > 0L & nUnknown < ncol(gt)),
        unphased = sum(nUnknown == ncol(gt)),
        fractionPhased = mean(nUnknown == 0L),
        bothParentsHet = sum(bothHet),
        unphasedBothParentsHet = sum(nUnknown == ncol(gt) & bothHet[rownames(gt)])
    )
}

## A summarisePhasing() row for a chromosome that could not be phased
emptyPhasingSummary <- function(chr) {
    data.frame(
        chr = paste0("chr", chr), snps = NA_integer_, phased = NA_integer_,
        partlyPhased = NA_integer_, unphased = NA_integer_,
        fractionPhased = NA_real_, bothParentsHet = NA_integer_,
        unphasedBothParentsHet = NA_integer_
    )
}

## The inferRecom version in use, and the Bioconductor release it came from
inferRecomVersion <- function() {
    sprintf("%s (Bioconductor %s)", utils::packageVersion("inferRecom"), BiocManager::version())
}
