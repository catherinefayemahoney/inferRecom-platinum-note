## Summary of the widths of the crossover intervals found by xoDetect(): the
## distance (bp) between the two SNPs that flank each crossover. Mean, standard
## deviation and median, for all intervals and for intervals up to 1 Mb (the
## trimmed histograms in figures/ leave out the wider ones), overall and by
## parent.
##
## Run from the project root, after 03_run_inferrecom.R:
##   Rscript 02_recombination_detection/04_crossover_widths.R
##
## Output: results/04_crossover_widths/crossover_widths_summary.csv

source("02_recombination_detection/helpers.R")
requireProjectRoot()
dir.create("results/04_crossover_widths", recursive = TRUE, showWarnings = FALSE)

xo <- read.csv("results/03_run_inferrecom/crossovers.csv")
trimAt <- 1e6

summariseWidths <- function(w, set, parent) {
    data.frame(
        set = set, parent = parent, n = length(w),
        mean = mean(w), sd = sd(w), median = median(w),
        min = min(w), max = max(w)
    )
}

sets <- list(all = xo, upTo1Mb = xo[xo$width <= trimAt, ])
widthSummary <- do.call(rbind, lapply(names(sets), function(s) {
    d <- sets[[s]]
    rbind(
        summariseWidths(d$width, s, "both"),
        summariseWidths(d$width[d$parent == "mother"], s, "mother"),
        summariseWidths(d$width[d$parent == "father"], s, "father")
    )
}))

write.csv(widthSummary, "results/04_crossover_widths/crossover_widths_summary.csv", row.names = FALSE)
print(widthSummary, digits = 6, row.names = FALSE)
