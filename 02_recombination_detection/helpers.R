## Shared code for the R scripts. Sourced, not run.

## All scripts run from the project root, where config.sh is.
requireProjectRoot <- function() {
    if (!file.exists("config.sh")) {
        stop("Run this script from the project root (the folder with config.sh).")
    }
}

## TRUE if inferRecom is installed in an R library. requireNamespace() is not
## used for this, because it is also TRUE once pkgload::load_all() has loaded the
## package from source.
inferRecomInstalled <- function() {
    "inferRecom" %in% rownames(utils::installed.packages())
}

## Load inferRecom with library() if installed, otherwise from the source
## directory in INFERRECOM_SRC (default ~/Documents/Bioconductor/inferRecom).
loadInferRecom <- function() {
    suppressPackageStartupMessages({
        if (inferRecomInstalled()) {
            library(inferRecom)
        } else {
            pkgload::load_all(inferRecomSource(), quiet = TRUE)
        }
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

inferRecomSource <- function() {
    Sys.getenv("INFERRECOM_SRC", "~/Documents/Bioconductor/inferRecom")
}

## The inferRecom version in use: the installed version, or the version in the
## source directory with its git commit (and a note if there are uncommitted
## changes), so that a result can be traced to the code that made it.
inferRecomVersion <- function() {
    if (inferRecomInstalled()) {
        return(as.character(utils::packageVersion("inferRecom")))
    }
    src <- path.expand(inferRecomSource())
    desc <- read.dcf(file.path(src, "DESCRIPTION"), fields = "Version")[1, 1]
    git <- function(...) {
        tryCatch(system2("git", c("-C", shQuote(src), ...), stdout = TRUE, stderr = FALSE),
            error = function(e) character(0), warning = function(w) character(0)
        )
    }
    hash <- git("rev-parse", "--short", "HEAD")
    dirty <- length(git("status", "--porcelain")) > 0L
    if (length(hash) == 0L) {
        return(paste0(desc, " (source, not a git repository)"))
    }
    paste0(desc, " (source, commit ", hash, if (dirty) ", with uncommitted changes" else "", ")")
}
