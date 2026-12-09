## Build GRCh38 sex-specific genetic maps for chromosomes 1-22.
##
## inferRecom needs a genetic map in the build of the data. The Platinum Pedigree
## data are GRCh38, but the refined European maps of Bherer, Campbell and Auton
## (2017), which the inferRecom examples use, exist only for GRCh37. This script
## downloads them and lifts every map position to GRCh38 with the UCSC
## hg19ToHg38 chain. A position is kept only if it lifts to one place on the same
## chromosome. Positions whose genetic distance then runs backwards are dropped
## (a longest non-decreasing subsequence), so the map stays monotone.
##
## Run from the project root:  Rscript 02_recombination_detection/01_make_maps.R
##
## Output: data/maps/{female,male,sexavg}_chr<N>.txt, tab-delimited with columns
## chr, pos (bp, GRCh38), rate (cM/Mb) and cM; and results/02_make_maps/map_liftover_summary.csv

source("02_recombination_detection/helpers.R")
requireProjectRoot()
suppressPackageStartupMessages({
    library(rtracklayer)
    library(GenomicRanges)
})

mapUrl <- paste0(
    "https://github.com/cbherer/Bherer_etal_SexualDimorphismRecombination/",
    "raw/master/Refined_EUR_genetic_map_b37.tar.gz"
)
chainUrl <- paste0(
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/",
    "hg19ToHg38.over.chain.gz"
)
sexes <- c("female", "male", "sexavg")
chroms <- paste0("chr", 1:22)

dlDir <- "data/downloads"
outDir <- "data/maps"
dir.create(dlDir, recursive = TRUE, showWarnings = FALSE)
dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
dir.create("results/02_make_maps", recursive = TRUE, showWarnings = FALSE)

## Download (skipped if already present)
archive <- file.path(dlDir, basename(mapUrl))
chainGz <- file.path(dlDir, basename(chainUrl))
chainFile <- sub("\\.gz$", "", chainGz)
if (!file.exists(archive)) download.file(mapUrl, archive, mode = "wb")
if (!file.exists(chainGz)) download.file(chainUrl, chainGz, mode = "wb")
if (!file.exists(chainFile)) system2("gunzip", c("-k", shQuote(chainGz)))

mapFiles <- as.vector(outer(
    sexes, chroms, function(s, ch) {
        sprintf("Refined_EUR_genetic_map_b37/%s_%s.txt", s, ch)
    }
))
untar(archive, files = mapFiles, exdir = dlDir, tar = "internal")
chain <- import.chain(chainFile)

## Indices of a longest non-decreasing subsequence of x
longestNonDecreasing <- function(x) {
    n <- length(x)
    tails <- integer(0)
    tailIdx <- integer(0)
    prev <- integer(n)
    for (i in seq_len(n)) {
        k <- findInterval(x[i], tails, left.open = FALSE) + 1L
        if (k > length(tails)) {
            tails <- c(tails, x[i])
            tailIdx <- c(tailIdx, i)
        } else {
            tails[k] <- x[i]
            tailIdx[k] <- i
        }
        prev[i] <- if (k > 1L) tailIdx[k - 1L] else 0L
    }
    keep <- integer(length(tails))
    j <- tailIdx[length(tails)]
    for (k in rev(seq_along(keep))) {
        keep[k] <- j
        j <- prev[j]
    }
    keep
}

liftMap <- function(sex, chrom) {
    f <- file.path(dlDir, sprintf("Refined_EUR_genetic_map_b37/%s_%s.txt", sex, chrom))
    m <- read.delim(f, stringsAsFactors = FALSE)
    gr <- GRanges(m$chr, IRanges(m$pos, width = 1), cM = m$cM)
    lifted <- liftOver(gr, chain)
    out <- unlist(lifted[lengths(lifted) == 1L])
    out <- out[as.character(seqnames(out)) == chrom]
    nMapped <- length(out)

    out <- out[order(start(out))]
    out <- out[!duplicated(start(out))]
    out <- out[longestNonDecreasing(out$cM)]

    res <- data.frame(chr = chrom, pos = start(out), cM = out$cM)
    res$rate <- c(0, diff(res$cM) / diff(res$pos) * 1e6)
    res <- res[, c("chr", "pos", "rate", "cM")]
    write.table(res, file.path(outDir, sprintf("%s_%s.txt", sex, chrom)),
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    data.frame(
        sex = sex, chr = chrom, nB37 = nrow(m), nMapped = nMapped,
        nKept = nrow(res), cmB37 = max(m$cM), cmB38 = max(res$cM)
    )
}

summaryDf <- do.call(rbind, lapply(sexes, function(s) {
    do.call(rbind, lapply(chroms, function(ch) liftMap(s, ch)))
}))
write.csv(summaryDf, "results/02_make_maps/map_liftover_summary.csv", row.names = FALSE)
print(aggregate(cbind(nB37, nKept, cmB37, cmB38) ~ sex, summaryDf, sum))
