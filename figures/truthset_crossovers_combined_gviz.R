## Crossover intervals found by xoDetect() in the Platinum Pedigree truthset
## (CEPH-1463 family A, GRCh38), drawn with Gviz, one figure per chromosome.
## Maternal and paternal crossovers share one panel and one axis: each child
## has a maternal half-row above a paternal half-row, in two colours (the
## colours of phasing_inheritance.R), so close maternal and paternal
## crossovers of a child stay distinct. The top track is the SNP density (SNPs per Mb), which shows
## the regions with few or no SNPs, where intervals are wide.
##
## Intervals are mostly 1-100 kb on chromosomes of 50-250 Mb, so every bar is
## drawn at least 3 pixels wide (Gviz min.width); the subtitle says so. The
## script reports maternal and paternal intervals of the same child that
## would touch on screen in a single row.
##
## Run from the project root, after make:
##   Rscript figures/truthset_crossovers_combined_gviz.R            # chr1-22
##   CHROMS=1,9 Rscript figures/truthset_crossovers_combined_gviz.R # chosen chromosomes
## Output: figures/truthset_crossovers_combined/chr<N>.png

source("02_recombination_detection/helpers.R")
requireProjectRoot()
suppressPackageStartupMessages(library(Gviz))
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

chroms <- as.integer(strsplit(Sys.getenv("CHROMS", paste(1:22, collapse = ",")), ",")[[1]])
outDir <- "figures/truthset_crossovers_combined"
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

xoAll <- read.csv("results/03_run_inferrecom/crossovers.csv")
fam <- read.table("data/chr/chr1.fam",
    col.names = c("fid", "iid", "pat", "mat", "sex", "phe"), colClasses = "character"
)
kids <- fam[fam$pat != "0", ]
role <- ifelse(kids$sex == "1", "son", "daughter")
binMb <- 1

xoCol <- c(mother = "#6250d6", father = "#1baf7a")
surface <- "#fcfcfb"
ink <- "#0b0b0b"
inkSecondary <- "#52514e"
grey <- "#e1e0d9"
snpGrey <- "#a3a29c"

## Plot width in pixels (9 in at 300 dpi, less the title column), to find
## maternal and paternal bars that touch on screen
plotPx <- 0.78 * 9 * 300
minPx <- 3

titleStyle <- list(
    background.title = surface, col.title = inkSecondary, fontcolor.title = inkSecondary,
    cex.title = 0.7, rotation.title = 0, col.border.title = NA
)

legendItem <- function(x, y, col, label) {
    grid::grid.rect(x, y, width = grid::unit(9, "pt"), height = grid::unit(9, "pt"),
        just = c("left", "centre"), gp = grid::gpar(fill = col, col = NA))
    grid::grid.text(label, x + grid::unit(13, "pt"), y, just = "left",
        gp = grid::gpar(fontsize = 8, col = inkSecondary))
}

plotChrom <- function(n) {
    chrom <- paste0("chr", n)
    bim <- read.table(sprintf("data/chr/chr%d.bim", n),
        col.names = c("chr", "snp", "cm", "pos", "a1", "a2"),
        colClasses = c("character", "NULL", "NULL", "numeric", "NULL", "NULL")
    )
    from <- min(bim$pos)
    to <- max(bim$pos)

    ## SNP density in 1 Mb bins
    breaks <- seq(floor(from / 1e6), ceiling(to / 1e6), by = binMb) * 1e6
    counts <- as.numeric(table(cut(bim$pos, breaks, right = FALSE)))
    density <- GenomicRanges::GRanges(chrom,
        IRanges::IRanges(start = breaks[-length(breaks)] + 1, end = breaks[-1]),
        snpsPerMb = counts / binMb
    )
    densityTrack <- do.call(DataTrack, c(list(
        range = density, name = "SNPs", type = "histogram",
        fill.histogram = snpGrey, col.histogram = snpGrey,
        col.axis = inkSecondary, cex.axis = 0.5, ylim = c(0, max(counts) / binMb)
    ), titleStyle))
    axisTrack <- do.call(GenomeAxisTrack, c(list(
        col = inkSecondary, fontcolor = inkSecondary, cex = 0.75,
        exponent = 6, labelPos = "below", littleTicks = FALSE
    ), titleStyle))

    xo <- xoAll[xoAll$seqnames == chrom, ]
    ## Maternal first, so paternal bars are drawn on top
    xo <- xo[order(xo$parent != "mother"), ]
    noRanges <- GenomicRanges::GRanges(
        seqnames = factor(character(), levels = chrom), ranges = IRanges::IRanges()
    )

    ## Maternal and paternal bars of one child closer than minPx on screen
    bpPerPx <- (to - from) / plotPx
    touching <- sum(vapply(kids$iid, function(kid) {
        m <- xo[xo$childId == kid & xo$parent == "mother", ]
        p <- xo[xo$childId == kid & xo$parent == "father", ]
        if (!nrow(m) || !nrow(p)) return(0L)
        pad <- minPx * bpPerPx
        sum(outer(m$start - pad, p$end, `<=`) & outer(m$end + pad, p$start, `>=`))
    }, integer(1)))

    ## Each child: a maternal half-row above a paternal half-row, then a
    ## spacer; the child's ID labels the upper half and its role the lower
    halfTrack <- function(i, parent) {
        hits <- xo[xo$childId == kids$iid[i] & xo$parent == parent, ]
        ranges <- if (nrow(hits)) {
            GenomicRanges::GRanges(chrom, IRanges::IRanges(hits$start, hits$end))
        } else {
            noRanges
        }
        do.call(AnnotationTrack, c(list(
            range = ranges, chromosome = chrom, genome = "hg38",
            name = if (parent == "mother") kids$iid[i] else sprintf("(%s)", role[i]),
            fill = xoCol[[parent]], col = NA, stacking = "dense", shape = "box",
            min.width = minPx, collapse = FALSE,
            background.panel = grey, frame = FALSE
        ), titleStyle))
    }
    spacer <- function() do.call(AnnotationTrack, c(list(
        range = noRanges, chromosome = chrom, genome = "hg38", name = "",
        background.panel = surface, frame = FALSE
    ), titleStyle))
    childTracks <- unlist(lapply(seq_len(nrow(kids)), function(i) {
        c(list(halfTrack(i, "mother"), halfTrack(i, "father")), if (i < nrow(kids)) list(spacer()))
    }), recursive = FALSE)
    childSizes <- c(rep(c(0.5, 0.5, 0.08), nrow(kids) - 1L), 0.5, 0.5)

    nMat <- sum(xo$parent == "mother")
    nPat <- sum(xo$parent == "father")
    file <- file.path(outDir, sprintf("%s.png", chrom))
    png(file, width = 9, height = 4.6, units = "in", res = 300, bg = surface, type = "cairo")
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nrow = 2, ncol = 1, heights = grid::unit(c(0.22, 0.78), "npc")
    )))
    grid::pushViewport(grid::viewport(layout.pos.row = 1))
    grid::grid.text(
        sprintf("Supplementary Figure 4.%d. Crossover intervals detected by xoDetect() on %s, CEPH-1463 family A", n, chrom),
        x = grid::unit(12, "pt"), y = grid::unit(0.8, "npc"), just = "left",
        gp = grid::gpar(fontsize = 13, fontface = "bold", col = ink)
    )
    grid::grid.text(
        sprintf(
            "Platinum Pedigree truthset, GRCh38, %s SNPs (top track: SNPs per Mb). Each bar spans the two SNPs flanking a crossover (drawn at least 3 pixels wide).",
            format(nrow(bim), big.mark = ",")
        ),
        x = grid::unit(12, "pt"), y = grid::unit(0.5, "npc"), just = "left",
        gp = grid::gpar(fontsize = 8.5, col = inkSecondary)
    )
    ly <- grid::unit(0.2, "npc")
    legendItem(grid::unit(12, "pt"), ly, xoCol[["mother"]], sprintf("maternal crossover, upper half (%d)", nMat))
    legendItem(grid::unit(200, "pt"), ly, xoCol[["father"]], sprintf("paternal crossover, lower half (%d)", nPat))
    grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = 2))
    plotTracks(
        c(list(densityTrack), childTracks, list(axisTrack)),
        chromosome = chrom, from = from, to = to,
        extend.left = 0.005, extend.right = 0.005,
        title.width = 2.3, sizes = c(1.2, childSizes, 1.1),
        innerMargin = 0, add = TRUE
    )
    grid::popViewport()
    invisible(dev.off())
    message(sprintf("Wrote %s (%d maternal, %d paternal; %d maternal-paternal pairs touching on screen)",
        file, nMat, nPat, touching))
}

invisible(lapply(chroms, plotChrom))
