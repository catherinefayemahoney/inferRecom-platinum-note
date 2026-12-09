## Tables of the crossovers, crossover interval widths and runs of homozygosity
## (ROH), from the pipeline results in results/. Phasing tables are not made
## here yet.
##
##   crossovers_by_child.csv   maternal and paternal crossovers per child, with
##                             the mean, SD and expected number per meiosis
##   crossover_widths.csv      mean, SD and median interval width (kb), all
##                             intervals and up to 1 Mb, overall and by parent
##   roh_by_individual.csv     number and total length of ROH per person
##   roh_list.csv              every ROH, with its SNP count, SNP density and
##                             genetic length
##   crossovers_list.csv       every crossover found by xoDetect(), with all its
##                             output columns (strand, always "*", left out)
##   crossovers_vs_published.csv  each crossover with the published one it
##                             overlaps (same child and parent): both
##                             intervals, overlap, midpoint difference,
##                             Strand-seq support
##
## Run from the project root, after make:  Rscript tables/make_tables.R

if (!file.exists("config.sh")) {
    stop("Run this script from the project root (the folder with config.sh).")
}

ped <- read.delim("01_data_preparation/pedigree.tsv", colClasses = "character")
ped$role <- ifelse(ped$father == "0", ifelse(ped$sex == "1", "Father", "Mother"),
    ifelse(ped$sex == "1", "Son", "Daughter")
)
xo <- read.csv("results/03_run_inferrecom/crossovers.csv")
xoSummary <- read.csv("results/03_run_inferrecom/crossovers_summary.csv")
widths <- read.csv("results/04_crossover_widths/crossover_widths_summary.csv")
roh <- read.csv("results/03_run_inferrecom/roh.csv")
matched <- read.csv("results/06_crossovers_vs_published/published_comparison_matched.csv")

writeTable <- function(df, name) {
    write.csv(df, file.path("tables", name), row.names = FALSE, na = "")
    message("Wrote tables/", name)
}

## --- Crossovers per child --------------------------------------------------------
children <- ped[ped$father != "0", ]
counts <- table(factor(xo$childId, levels = children$iid), factor(xo$parent, levels = c("mother", "father")))
byChild <- data.frame(
    Individual = children$iid, Role = children$role,
    Maternal = as.integer(counts[, "mother"]), Paternal = as.integer(counts[, "father"])
)
byChild$Total <- byChild$Maternal + byChild$Paternal
expected <- setNames(xoSummary$expectedPerMeiosis, xoSummary$parent)
summaryRow <- function(label, f) {
    data.frame(
        Individual = label, Role = "",
        Maternal = round(f(byChild$Maternal), 1), Paternal = round(f(byChild$Paternal), 1),
        Total = round(f(byChild$Total), 1)
    )
}
expectedRow <- data.frame(
    Individual = "Expected per meiosis (map length / 100)", Role = "",
    Maternal = round(expected[["mother"]], 1), Paternal = round(expected[["father"]], 1),
    Total = round(expected[["mother"]] + expected[["father"]], 1)
)
ratioRow <- data.frame(
    Individual = "Observed / expected", Role = "",
    Maternal = round(mean(byChild$Maternal) / expected[["mother"]], 2),
    Paternal = round(mean(byChild$Paternal) / expected[["father"]], 2),
    Total = round(mean(byChild$Total) / (expected[["mother"]] + expected[["father"]]), 2)
)
writeTable(rbind(
    byChild, summaryRow("Mean per meiosis", mean), summaryRow("SD", sd),
    expectedRow, ratioRow
), "crossovers_by_child.csv")

## --- Every crossover -------------------------------------------------------------
## One row per crossover: the interval between the flanking SNPs, in bp
## (GRCh38) and cM (sex-specific map), sorted by chromosome, position and child
xoChr <- as.integer(sub("chr", "", xo$seqnames))
xoSorted <- xo[order(xoChr, xo$start, xo$childId, xo$parent), ]
xoList <- data.frame(
    Chromosome = xoSorted$seqnames, Start = xoSorted$start, End = xoSorted$end,
    `Width (bp)` = xoSorted$width,
    Parent = ifelse(xoSorted$parent == "mother", "Maternal", "Paternal"),
    Child = xoSorted$childId, Family = xoSorted$familyId,
    `Start SNP` = xoSorted$startSnp, `End SNP` = xoSorted$finishSnp,
    `Start (cM)` = round(xoSorted$startCm, 3), `End (cM)` = round(xoSorted$finishCm, 3),
    check.names = FALSE
)
writeTable(xoList, "crossovers_list.csv")

## --- Crossovers matched with the published ones --------------------------------
## One row per crossover found here, with the published crossover (Kronenberg
## et al. 2025, Table S3) that overlaps it for the same child and parent
writeTable(data.frame(
    Chromosome = matched$chr, Child = matched$child,
    Parent = ifelse(matched$parent == "mother", "Maternal", "Paternal"),
    `Ours: start` = matched$oursStart, `Ours: end` = matched$oursEnd,
    `Ours: width (kb)` = round(matched$oursWidth / 1e3, 1),
    `Published: start` = matched$publishedStart, `Published: end` = matched$publishedEnd,
    `Published: width (kb)` = round(matched$publishedWidth / 1e3, 1),
    `Overlap (kb)` = round(matched$overlap / 1e3, 1),
    `Midpoint difference (kb)` = round(matched$midpointDifference / 1e3, 1),
    `Published midpoint in ours` = ifelse(matched$oursContainsPublishedMidpoint, "Yes", "No"),
    `Strand-seq support` = ifelse(matched$strandSeqSupport == "YES", "Yes", "No"),
    check.names = FALSE
), "crossovers_vs_published.csv")

## --- Crossover interval widths -------------------------------------------------
widthTable <- data.frame(
    Intervals = ifelse(widths$set == "all", "All", "Up to 1 Mb"),
    Parent = c(both = "Both", mother = "Maternal", father = "Paternal")[widths$parent],
    N = widths$n,
    `Mean (kb)` = round(widths$mean / 1e3, 1),
    `SD (kb)` = round(widths$sd / 1e3, 1),
    `Median (kb)` = round(widths$median / 1e3, 1),
    check.names = FALSE
)
writeTable(widthTable, "crossover_widths.csv")

## --- Runs of homozygosity --------------------------------------------------------
roh$Mb <- roh$width / 1e6
perPerson <- lapply(ped$iid, function(id) {
    r <- roh[roh$sampleId == id, ]
    data.frame(
        Individual = id, Role = ped$role[ped$iid == id], ROH = nrow(r),
        `Total (Mb)` = round(sum(r$Mb), 2),
        `Longest (Mb)` = if (nrow(r) > 0L) round(max(r$Mb), 2) else NA,
        check.names = FALSE
    )
})
writeTable(do.call(rbind, perPerson), "roh_by_individual.csv")

chrNum <- as.integer(sub("chr", "", roh$seqnames))
roh <- roh[order(chrNum, roh$start, roh$sampleId), ]
rohList <- data.frame(
    Chromosome = roh$seqnames, Start = roh$start, End = roh$end,
    `Length (Mb)` = round(roh$Mb, 2), Individual = roh$sampleId,
    SNPs = roh$numSnps, `SNPs per Mb` = round(roh$numSnps / roh$Mb, 1),
    `Length (cM)` = round(roh$finishCm - roh$startCm, 2),
    check.names = FALSE
)
writeTable(rohList, "roh_list.csv")
