## Where xoPhase() can and cannot phase, CEPH-1463 family A (Platinum Pedigree
## truthset, GRCh38), drawn with Gviz.
##
## Inheritance is read from the phased VCFs written by xoPhase(): at SNPs where
## a parent is heterozygous, a child's allele from that parent (children's
## first allele is paternal, second maternal) shows which of the parent's two
## haplotypes it inherited. Runs of the same haplotype are inheritance
## segments; a change between runs is a crossover. Segments are split where
## the parent has no heterozygous SNP for more than 1 Mb, so gaps without data
## stay blank.
##
## Phase-ambiguous segments: stretches where the haplotype the children
## inherited from the mother splits them into the same two groups as the
## haplotype they inherited from the father. There, every SNP where both
## parents are heterozygous is either homozygous in all children or
## heterozygous in all seven people, and a SNP heterozygous in all seven
## cannot be phased from the pedigree: swapping both parents' haplotypes gives
## the same genotypes. With random inheritance about 1/16 of the genome (2 of
## the 32 combinations) is phase-ambiguous. Segment boundaries are crossovers.
##
## Panel 1: one chromosome (default chr16, the most unphased SNPs). Each child's
## paternal and maternal haplotypes, the phase-ambiguous segments, and the
## unphased SNPs.
## Panel 2: chr1-22 to scale: phase-ambiguous segments, crossovers detected by
## xoDetect() (maternal above, paternal below), and gaps without SNPs.
##
## Run from the project root, after make:
##   Rscript figures/phasing_inheritance.R
##   PANEL1_CHROM=9 Rscript figures/phasing_inheritance.R   # another chromosome
## Output: figures/phasing_inheritance_chr<N>.png, figures/phasing_inheritance_genome.png

source("02_recombination_detection/helpers.R")
requireProjectRoot()
suppressPackageStartupMessages({
    library(Gviz)
    library(GenomicRanges)
})
options(ucscChromosomeNames = TRUE)

## Gviz (1.56) writes axis units as "kb", "mb" and "gb" in its internal
## .expLabel(), with no option to change them; capitalise "mb" and "gb".
local({
    expLabel <- get(".expLabel", asNamespace("Gviz"))
    assignInNamespace(".expLabel", function(...) {
        x <- expLabel(...)
        if (is.character(x)) x <- sub(" ([mg])b$", " \\U\\1b", x, perl = TRUE)
        x
    }, ns = "Gviz")
})

panel1Chrom <- as.integer(Sys.getenv("PANEL1_CHROM", "16"))
maxGap <- 1e6

hapCol <- c(h1 = "#2a78d6", h2 = "#eb6834")
ambiguousCol <- "#52514e"
unphasedCol <- "#6250d6"
xoCol <- c(mother = "#6250d6", father = "#1baf7a")
surface <- "#fcfcfb"
ink <- "#0b0b0b"
inkSecondary <- "#52514e"
grey <- "#e1e0d9"

titleStyle <- list(
    background.title = surface, col.title = inkSecondary, fontcolor.title = inkSecondary,
    cex.title = 0.6, rotation.title = 0, col.border.title = NA
)

fam <- read.table("data/chr/chr1.fam",
    col.names = c("fid", "iid", "pat", "mat", "sex", "phe"), colClasses = "character"
)
father <- fam$iid[fam$pat == "0" & fam$sex == "1"]
mother <- fam$iid[fam$pat == "0" & fam$sex == "2"]
xoAll <- read.csv("results/03_run_inferrecom/crossovers.csv")

## ---- Inheritance from the phased VCF ---------------------------------------

readPhased <- function(n) {
    vcf <- sprintf("data/phased/chr%d.vcf.bgz", n)
    samples <- system2("bcftools", c("query", "-l", vcf), stdout = TRUE)
    lines <- system2("bcftools", c("query", "-f", shQuote("%POS[\\t%GT]\\n"), vcf), stdout = TRUE)
    fields <- do.call(rbind, strsplit(lines, "\t", fixed = TRUE))
    gt <- fields[, -1L, drop = FALSE]
    colnames(gt) <- samples
    list(
        pos = as.numeric(fields[, 1L]),
        first = substr(gt, 1L, 1L), second = substr(gt, 3L, 3L),
        kids = setdiff(samples, c(father, mother))
    )
}

## Runs of the inherited haplotype (1 or 2) of one child from one parent, at
## the parent's heterozygous SNPs; split at gaps longer than maxGap
runsOf <- function(pos, hap) {
    keep <- !is.na(hap)
    pos <- pos[keep]
    hap <- hap[keep]
    newRun <- c(TRUE, hap[-1L] != hap[-length(hap)] | diff(pos) > maxGap)
    id <- cumsum(newRun)
    data.frame(
        start = tapply(pos, id, min), end = tapply(pos, id, max),
        hap = tapply(hap, id, `[`, 1L), changes = c(0L, (hap[-1L] != hap[-length(hap)])[newRun[-1L]])
    )
}

inheritance <- function(n) {
    ph <- readPhased(n)
    segs <- list()
    for (parent in c("father", "mother")) {
        id <- if (parent == "father") father else mother
        a <- ph$first[, id]
        b <- ph$second[, id]
        het <- a != b & a != "." & b != "."
        for (kid in ph$kids) {
            allele <- if (parent == "father") ph$first[het, kid] else ph$second[het, kid]
            hap <- ifelse(allele == ".", NA, ifelse(allele == a[het], 1L, 2L))
            r <- runsOf(ph$pos[het], hap)
            segs[[paste(kid, parent)]] <- cbind(child = kid, parent = parent, r)
        }
    }
    segs <- do.call(rbind, segs)
    rownames(segs) <- NULL

    ## Elementary intervals between all segment boundaries; phase-ambiguous
    ## where every child has both haplotypes known and (paternal == maternal)
    ## is the same for all children, i.e. the maternal and paternal haplotypes
    ## split the children into the same groups
    cuts <- sort(unique(c(segs$start, segs$end + 1)))
    mid <- (cuts[-1L] + cuts[-length(cuts)]) / 2
    same <- sapply(ph$kids, function(kid) {
        hapAt <- function(parent) {
            s <- segs[segs$child == kid & segs$parent == parent, ]
            i <- findInterval(mid, s$start)
            ok <- i > 0 & mid <= s$end[pmax(i, 1L)]
            ifelse(ok, s$hap[pmax(i, 1L)], NA)
        }
        hapAt("father") == hapAt("mother")
    })
    ambiguous <- rowSums(is.na(same)) == 0 & (rowSums(same) %in% c(0, ncol(same)))
    chromGr <- function(start, end) GRanges(
        factor(rep(paste0("chr", n), length(start)), levels = paste0("chr", n)),
        IRanges(start, end)
    )
    ambiguousGr <- reduce(chromGr(cuts[-length(cuts)][ambiguous], cuts[-1L][ambiguous] - 1))

    ## Gaps without SNPs longer than maxGap, including the chromosome start
    p <- c(0, ph$pos)
    g <- which(diff(p) > maxGap)
    gaps <- chromGr(p[g] + 1, p[g + 1L] - 1)

    unphased <- ph$pos[rowSums(ph$first == ".") > 0]
    bothHet <- ph$first[, father] != ph$second[, father] & ph$first[, mother] != ph$second[, mother]
    list(
        chrom = paste0("chr", n), kids = ph$kids, segs = segs, ambiguous = ambiguousGr,
        gaps = gaps, unphased = unphased, from = min(ph$pos), to = max(ph$pos),
        bothHetPos = ph$pos[bothHet | rowSums(ph$first == ".") > 0]
    )
}

message("Reading phased VCFs for chr1-22 ...")
inh <- lapply(1:22, inheritance)

## Checks: haplotype changes against xoDetect() crossovers; unphased SNPs in
## phase-ambiguous segments
check <- do.call(rbind, lapply(inh, function(x) {
    changes <- aggregate(changes ~ child + parent, x$segs, sum)
    xo <- xoAll[xoAll$seqnames == x$chrom, ]
    changes$xoDetect <- mapply(function(k, p) sum(xo$childId == k & xo$parent == p),
        changes$child, changes$parent)
    points <- function(pos) GRanges(rep(x$chrom, length(pos)), IRanges(pos, width = 1))
    up <- points(x$unphased)
    bh <- points(x$bothHetPos)
    data.frame(
        chrom = x$chrom, mismatches = sum(changes$changes != changes$xoDetect),
        ambiguousMb = sum(width(x$ambiguous)) / 1e6, spanMb = (x$to - x$from) / 1e6,
        unphased = length(up), unphasedInAmbiguous = sum(overlapsAny(up, x$ambiguous)),
        bothHet = length(bh), bothHetInAmbiguous = sum(overlapsAny(bh, x$ambiguous))
    )
}))
message(sprintf(
    paste0("Haplotype changes differing from xoDetect() counts: %d child-parent-chromosome sets\n",
        "Phase-ambiguous: %.1f of %.0f Mb (%.1f%%)\n",
        "Unphased SNPs in phase-ambiguous segments: %d of %d (%.1f%%)\n",
        "Both-parents-het SNPs in phase-ambiguous segments: %d of %d (%.1f%%)"),
    sum(check$mismatches), sum(check$ambiguousMb), sum(check$spanMb),
    100 * sum(check$ambiguousMb) / sum(check$spanMb),
    sum(check$unphasedInAmbiguous), sum(check$unphased),
    100 * sum(check$unphasedInAmbiguous) / sum(check$unphased),
    sum(check$bothHetInAmbiguous), sum(check$bothHet),
    100 * sum(check$bothHetInAmbiguous) / sum(check$bothHet)
))
print(check[check$unphased - check$unphasedInAmbiguous > 50, ], row.names = FALSE)

## ---- Shared drawing helpers -------------------------------------------------

binCounts <- function(x, binBp) {
    breaks <- seq(floor(x$from / binBp), ceiling(x$to / binBp) + 1) * binBp
    list(breaks = breaks, counts = as.numeric(table(cut(x$unphased, breaks, right = FALSE))))
}
unphasedHistogram <- function(x, binBp, name, ymax = NULL) {
    b <- binCounts(x, binBp)
    breaks <- b$breaks
    counts <- b$counts
    if (is.null(ymax)) ymax <- max(1, counts)
    gr <- GRanges(x$chrom, IRanges(breaks[-length(breaks)] + 1, breaks[-1L]), unphased = counts)
    do.call(DataTrack, c(list(
        range = gr, name = name, type = "histogram",
        fill.histogram = unphasedCol, col.histogram = unphasedCol,
        col.axis = inkSecondary, cex.axis = 0.45, ylim = c(0, ymax)
    ), titleStyle))
}

emptyGr <- function(chrom) GRanges(seqnames = factor(character(), levels = chrom), ranges = IRanges())

## Phase-ambiguous segments (dark) on a grey bar; with showGaps, gaps without
## SNPs are cut out of the bar
ambiguousTrack <- function(x, name, showGaps = FALSE) {
    gr <- c(x$ambiguous, if (showGaps) x$gaps else emptyGr(x$chrom))
    feature <- rep(c("ambiguous", "gap"), c(length(x$ambiguous), length(gr) - length(x$ambiguous)))
    do.call(AnnotationTrack, c(list(
        range = gr, feature = feature,
        chromosome = x$chrom, genome = "hg38", name = name,
        ambiguous = ambiguousCol, gap = surface, col = NA,
        col.gap = "#c3c2b7", lwd = 0.5,
        stacking = "dense", shape = "box", min.width = 1,
        background.panel = grey, frame = TRUE, col.frame = surface, lwd.frame = 2
    ), titleStyle))
}

## Crossover intervals from xoDetect() for one parent, as ticks; intervals
## longer than maxGap (they span a gap without SNPs) in a pale tint
xoTrack <- function(x, parent) {
    xo <- xoAll[xoAll$seqnames == x$chrom & xoAll$parent == parent, ]
    gr <- if (nrow(xo)) GRanges(x$chrom, IRanges(xo$start, xo$end)) else emptyGr(x$chrom)
    do.call(AnnotationTrack, c(list(
        range = gr, feature = ifelse(width(gr) > maxGap, "wide", "narrow"),
        narrow = xoCol[[parent]], wide = adjustcolor(xoCol[[parent]], alpha.f = 0.3),
        chromosome = x$chrom, genome = "hg38", name = "",
        col = NA, stacking = "dense", shape = "box", min.width = 2,
        background.panel = surface, frame = FALSE
    ), titleStyle))
}

legendItem <- function(x, y, col, label, border = NA) {
    grid::grid.rect(x, y, width = grid::unit(9, "pt"), height = grid::unit(9, "pt"),
        just = c("left", "centre"), gp = grid::gpar(fill = col, col = border, lwd = 0.5))
    grid::grid.text(label, x + grid::unit(13, "pt"), y, just = "left",
        gp = grid::gpar(fontsize = 8, col = inkSecondary))
}

## ---- Panel 1: one chromosome --------------------------------------------------

x <- inh[[panel1Chrom]]
hapTracks <- unlist(lapply(x$kids, function(kid) {
    lapply(c("father", "mother"), function(parent) {
        s <- x$segs[x$segs$child == kid & x$segs$parent == parent, ]
        gr <- GRanges(x$chrom, IRanges(s$start, s$end))
        do.call(AnnotationTrack, c(list(
            range = gr, feature = paste0("h", s$hap), chromosome = x$chrom, genome = "hg38",
            name = sprintf("%s %s", if (parent == "father") kid else "",
                if (parent == "father") "pat" else "mat"),
            h1 = hapCol[["h1"]], h2 = hapCol[["h2"]], col = NA,
            stacking = "dense", shape = "box", min.width = 1,
            background.panel = surface, frame = FALSE
        ), titleStyle))
    })
}), recursive = FALSE)
axisTrack <- do.call(GenomeAxisTrack, c(list(
    col = inkSecondary, fontcolor = inkSecondary, cex = 0.7,
    exponent = 6, labelPos = "below", littleTicks = FALSE
), titleStyle))
ck <- check[check$chrom == x$chrom, ]

file1 <- sprintf("figures/phasing_inheritance_%s.png", x$chrom)
png(file1, width = 9, height = 6.2, units = "in", res = 300, bg = surface, type = "cairo")
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 2, ncol = 1, heights = grid::unit(c(0.16, 0.84), "npc")
)))
grid::pushViewport(grid::viewport(layout.pos.row = 1))
grid::grid.text(
    sprintf("Inherited haplotypes and unphasable SNPs on %s, CEPH-1463 family A", x$chrom),
    x = grid::unit(12, "pt"), y = grid::unit(0.8, "npc"), just = "left",
    gp = grid::gpar(fontsize = 13, fontface = "bold", col = ink)
)
grid::grid.text(
    sprintf(paste0(
        "From the xoPhase() output. A colour change is a crossover. Where the maternal and paternal haplotypes ",
        "split the children into the\nsame groups, a SNP heterozygous in all seven people cannot be phased from ",
        "the pedigree. %s of the %s unphased SNPs on %s lie in these segments."),
        format(ck$unphasedInAmbiguous, big.mark = ","), format(ck$unphased, big.mark = ","), x$chrom),
    x = grid::unit(12, "pt"), y = grid::unit(0.47, "npc"), just = "left",
    gp = grid::gpar(fontsize = 8.5, col = inkSecondary, lineheight = 1.1)
)
ly <- grid::unit(0.12, "npc")
legendItem(grid::unit(12, "pt"), ly, hapCol[["h1"]], "parent's haplotype 1")
legendItem(grid::unit(130, "pt"), ly, hapCol[["h2"]], "parent's haplotype 2")
legendItem(grid::unit(248, "pt"), ly, ambiguousCol, "phase-ambiguous segment")
legendItem(grid::unit(392, "pt"), ly, unphasedCol, "unphased SNPs per 250 kb")
grid::popViewport()
grid::pushViewport(grid::viewport(layout.pos.row = 2))
plotTracks(
    c(hapTracks, list(ambiguousTrack(x, "ambiguous"), unphasedHistogram(x, 2.5e5, "SNPs"), axisTrack)),
    chromosome = x$chrom, from = x$from, to = x$to,
    extend.left = 0.005, extend.right = 0.005,
    title.width = 2.2, sizes = c(rep(c(1, 1), length(x$kids)), 1.2, 2.6, 1.3),
    innerMargin = 2, add = TRUE
)
grid::popViewport()
invisible(dev.off())
message("Wrote ", file1)

## ---- Panel 2: chr1-22 -----------------------------------------------------------

maxLen <- max(vapply(inh, function(x) x$to, numeric(1)))
nXo <- table(factor(xoAll$parent, levels = c("mother", "father")))
file2 <- "figures/phasing_inheritance_genome.png"
png(file2, width = 9, height = 9.5, units = "in", res = 300, bg = surface, type = "cairo")
grid::grid.newpage()
nRow <- length(inh)
grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = nRow + 2, ncol = 1,
    heights = grid::unit(c(0.85, rep(1, nRow), 0.45), c("in", rep("null", nRow), "in"))
)))
grid::pushViewport(grid::viewport(layout.pos.row = 1))
grid::grid.text("Phase-ambiguous segments and crossovers, CEPH-1463 family A, chr1-22",
    x = grid::unit(12, "pt"), y = grid::unit(0.8, "npc"), just = "left",
    gp = grid::gpar(fontsize = 13, fontface = "bold", col = ink))
## Legend in three columns: chromosome bar, maternal, paternal
pale <- function(parent) adjustcolor(xoCol[[parent]], alpha.f = 0.3)
ly1 <- grid::unit(0.48, "npc")
ly2 <- grid::unit(0.3, "npc")
ly3 <- grid::unit(0.12, "npc")
legendItem(grid::unit(12, "pt"), ly1, ambiguousCol, "phase-ambiguous segment")
legendItem(grid::unit(12, "pt"), ly2, grey, "SNPs present")
legendItem(grid::unit(12, "pt"), ly3, surface, "no SNPs for more than 1 Mb", border = "#c3c2b7")
legendItem(grid::unit(190, "pt"), ly1, xoCol[["mother"]], sprintf("maternal crossover, above (%d)", nXo[["mother"]]))
legendItem(grid::unit(190, "pt"), ly2, pale("mother"), "maternal crossover interval > 1 Mb")
legendItem(grid::unit(390, "pt"), ly1, xoCol[["father"]], sprintf("paternal crossover, below (%d)", nXo[["father"]]))
legendItem(grid::unit(390, "pt"), ly2, pale("father"), "paternal crossover interval > 1 Mb")
grid::popViewport()

titleW <- grid::unit(0.55, "in")
for (i in seq_along(inh)) {
    x <- inh[[i]]
    grid::pushViewport(grid::viewport(layout.pos.row = i + 1))
    grid::grid.text(x$chrom, x = titleW - grid::unit(6, "pt"), just = "right",
        gp = grid::gpar(fontsize = 7.5, col = inkSecondary))
    plotW <- grid::unit(1, "npc") - titleW - grid::unit(12, "pt")
    grid::pushViewport(grid::viewport(
        x = titleW, width = plotW * (x$to / maxLen), just = "left"
    ))
    plotTracks(
        list(xoTrack(x, "mother"), ambiguousTrack(x, "", showGaps = TRUE), xoTrack(x, "father")),
        chromosome = x$chrom, from = 1, to = x$to,
        showTitle = FALSE, showAxis = FALSE, sizes = c(0.7, 1, 0.7),
        innerMargin = 0, margin = 1, add = TRUE
    )
    grid::popViewport(2)
}
## 50 Mb scale bar
grid::pushViewport(grid::viewport(layout.pos.row = nRow + 2))
plotW <- grid::unit(1, "npc") - titleW - grid::unit(12, "pt")
barW <- plotW * (5e7 / maxLen)
grid::grid.segments(titleW, grid::unit(0.6, "npc"), titleW + barW, grid::unit(0.6, "npc"),
    gp = grid::gpar(col = inkSecondary, lwd = 1.2))
grid::grid.text("50 Mb", titleW + barW + grid::unit(5, "pt"), grid::unit(0.6, "npc"), just = "left",
    gp = grid::gpar(fontsize = 7.5, col = inkSecondary))
grid::popViewport()
invisible(dev.off())
message("Wrote ", file2)
