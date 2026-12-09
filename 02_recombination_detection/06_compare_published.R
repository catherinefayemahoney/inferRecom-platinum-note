## Compare the crossovers found by xoDetect() with those published by the
## Platinum Pedigree Consortium (inheritance HMM, "InhHMM", most confirmed by
## Strand-seq), in reference/platinum_pedigree_published_crossovers.tsv:
## Supplementary Table S3 of Kronenberg et al. (Nature Methods, 2025); see
## reference/README.md.
##
## The published set covers eight children of NA12877 x NA12878; only the
## five in the truthset (and so in this analysis) are compared, on the
## autosomes. "inherited" is the parent the crossover came from (NA12877
## father, NA12878 mother). Both sets are GRCh38 with width = end - start + 1.
## A crossover matches if an interval in the other set, for the same child and
## parent, overlaps it (also reported: within 100 kb and 1 Mb).
##
## Run from the project root, after 03_run_inferrecom.R:
##   Rscript 02_recombination_detection/06_compare_published.R
##
## Output (results/06_crossovers_vs_published/):
##   published_comparison_summary.csv   counts and matching, overall and by
##                                      parent; boundary agreement
##   published_comparison_by_meiosis.csv  crossovers per child and parent in
##                                      each set
##   published_comparison_matched.csv   one row per matched pair: both
##                                      intervals, their overlap, midpoint
##                                      difference and Strand-seq support
##   published_comparison_unmatched.csv crossovers in one set with no
##                                      overlapping crossover in the other

source("02_recombination_detection/helpers.R")
requireProjectRoot()
dir.create("results/06_crossovers_vs_published", recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(GenomicRanges))

ours <- read.csv("results/03_run_inferrecom/crossovers.csv")
pub <- read.delim("reference/platinum_pedigree_published_crossovers.tsv", check.names = FALSE)
fam <- read.table("data/chr/chr1.fam",
    col.names = c("fid", "iid", "pat", "mat", "sex", "phe"), colClasses = "character"
)
father <- fam$iid[fam$pat == "0" & fam$sex == "1"]
kids <- fam$iid[fam$pat != "0"]

pub$parent <- ifelse(pub$inherited == father, "father", "mother")
pubAll <- pub
pub <- pub[pub$sample %in% kids & pub$seqnames %in% paste0("chr", 1:22), ]

grOurs <- GRanges(ours$seqnames, IRanges(ours$start, ours$end))
grPub <- GRanges(pub$seqnames, IRanges(pub$start, pub$end))
keyOurs <- paste(ours$childId, ours$parent)
keyPub <- paste(pub$sample, pub$parent)

## Overlaps for the same child and parent, within maxgap bp
sameMeiosis <- function(maxgap) {
    h <- findOverlaps(grOurs, grPub, maxgap = maxgap)
    h[keyOurs[queryHits(h)] == keyPub[subjectHits(h)]]
}
hits <- sameMeiosis(-1L)
matchedOurs <- seq_len(nrow(ours)) %in% queryHits(hits)
matchedPub <- seq_len(nrow(pub)) %in% subjectHits(hits)

## Boundary agreement for matched pairs
o <- grOurs[queryHits(hits)]
p <- grPub[subjectHits(hits)]
midOurs <- (start(o) + end(o)) / 2
midPub <- (start(p) + end(p)) / 2
containsPubMid <- start(o) <= midPub & end(o) >= midPub

countRow <- function(label, value) data.frame(measure = label, value = value)
byParent <- function(parent) {
    rbind(
        countRow(sprintf("%s: ours", parent), sum(ours$parent == parent)),
        countRow(sprintf("%s: published", parent), sum(pub$parent == parent)),
        countRow(sprintf("%s: ours overlapping published", parent), sum(matchedOurs & ours$parent == parent)),
        countRow(sprintf("%s: published overlapping ours", parent), sum(matchedPub & pub$parent == parent))
    )
}
within <- function(gap) {
    h <- sameMeiosis(gap)
    c(length(unique(queryHits(h))), length(unique(subjectHits(h))))
}
w100k <- within(1e5)
w1M <- within(1e6)
summaryTable <- rbind(
    countRow("children compared", length(kids)),
    countRow("published crossovers, all children and chromosomes", nrow(pubAll)),
    countRow("published crossovers, children compared, autosomes", nrow(pub)),
    countRow("crossovers found here (xoDetect)", nrow(ours)),
    countRow("ours overlapping a published crossover (same child and parent)", sum(matchedOurs)),
    countRow("published overlapping one of ours", sum(matchedPub)),
    countRow("ours within 100 kb of a published crossover", w100k[1]),
    countRow("published within 100 kb of ours", w100k[2]),
    countRow("ours within 1 Mb of a published crossover", w1M[1]),
    countRow("published within 1 Mb of ours", w1M[2]),
    byParent("father"),
    byParent("mother"),
    countRow("matched pairs", length(hits)),
    countRow("matched pairs: our interval contains the published midpoint", sum(containsPubMid)),
    countRow("matched pairs: median |midpoint difference| (bp)", median(abs(midOurs - midPub))),
    countRow("matched pairs: median width, ours (bp)", median(width(o))),
    countRow("matched pairs: median width, published (bp)", median(width(p))),
    countRow("published crossovers with Strand-seq support, children compared, autosomes",
        sum(pub$`Strand-seq support` == "YES"))
)

byMeiosis <- expand.grid(child = kids, parent = c("father", "mother"), stringsAsFactors = FALSE)
byMeiosis$ours <- mapply(function(k, pa) sum(ours$childId == k & ours$parent == pa),
    byMeiosis$child, byMeiosis$parent)
byMeiosis$published <- mapply(function(k, pa) sum(pub$sample == k & pub$parent == pa),
    byMeiosis$child, byMeiosis$parent)
byMeiosis$difference <- byMeiosis$ours - byMeiosis$published

## One row per matched pair (ours overlapping a published crossover, same
## child and parent)
matched <- data.frame(
    chr = ours$seqnames[queryHits(hits)], child = ours$childId[queryHits(hits)],
    parent = ours$parent[queryHits(hits)],
    oursStart = start(o), oursEnd = end(o), oursWidth = width(o),
    publishedStart = start(p), publishedEnd = end(p), publishedWidth = width(p),
    overlap = width(pintersect(o, p)),
    midpointDifference = abs(midOurs - midPub), oursContainsPublishedMidpoint = containsPubMid,
    strandSeqSupport = pub$`Strand-seq support`[subjectHits(hits)]
)
matched <- matched[order(as.integer(sub("chr", "", matched$chr)), matched$oursStart, matched$child), ]

unmatched <- rbind(
    data.frame(set = "ours", chr = ours$seqnames, start = ours$start, end = ours$end,
        width = ours$width, child = ours$childId, parent = ours$parent,
        strandSeqSupport = NA)[!matchedOurs, ],
    data.frame(set = "published", chr = pub$seqnames, start = pub$start, end = pub$end,
        width = pub$width, child = pub$sample, parent = pub$parent,
        strandSeqSupport = pub$`Strand-seq support`)[!matchedPub, ]
)

write.csv(summaryTable, "results/06_crossovers_vs_published/published_comparison_summary.csv", row.names = FALSE)
write.csv(byMeiosis, "results/06_crossovers_vs_published/published_comparison_by_meiosis.csv", row.names = FALSE)
write.csv(matched, "results/06_crossovers_vs_published/published_comparison_matched.csv", row.names = FALSE)
write.csv(unmatched, "results/06_crossovers_vs_published/published_comparison_unmatched.csv", row.names = FALSE)
print(summaryTable, row.names = FALSE, right = FALSE)
cat("\n")
print(unmatched, row.names = FALSE)
