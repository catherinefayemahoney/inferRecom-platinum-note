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
##   CHROMS=1 FORMATS=tiff,eps Rscript figures/truthset_crossovers_combined_gviz.R
## Output: figures/truthset_crossovers_combined/chr<N>.png, and with FORMATS
## (comma-separated: png, tiff, eps, pdf) other formats for journal submission:
## EPS and PDF as vector graphics, and TIFF at 600 dpi with LZW compression,
## made by rasterising the PDF with Ghostscript (gs) so it looks the same.
## In the vector formats the minimum bar width is 3 points (about 1 mm).
##
## STYLE=journal makes the version for a Bioinformatics (OUP) application note,
## in figures/truthset_crossovers_combined/journal/: double-column width
## (178 mm), no embedded title or caption (they go in the figure legend),
## only the colour key above the tracks, white background, Liberation Sans
## (metric-compatible with Arial), text at least 7 pt at final size; TIFF at
## 1200 dpi (OUP's line-art resolution), EPS, and a 300 dpi PNG for review:
##   CHROMS=1 STYLE=journal Rscript figures/truthset_crossovers_combined_gviz.R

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
style <- Sys.getenv("STYLE", "screen")
stopifnot(style %in% c("screen", "journal"))
journal <- style == "journal"
outDir <- if (journal) "figures/truthset_crossovers_combined/journal" else "figures/truthset_crossovers_combined"
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
formats <- strsplit(Sys.getenv("FORMATS", if (journal) "tiff,eps,png" else "png"), ",")[[1]]
stopifnot(all(formats %in% c("png", "tiff", "eps", "pdf")))
figWidth <- if (journal) 178 / 25.4 else 9
figHeight <- if (journal) 3.3 else 4.6
tiffDpi <- if (journal) 1200 else 600
fontFamily <- if (journal) "Liberation Sans" else ""

## Open a device for one output format (inches, white-ish surface background)
openDevice <- function(file, format) {
    switch(format,
        png = png(file, width = figWidth, height = figHeight, units = "in", res = 300,
            bg = surface, type = "cairo"),
        eps = cairo_ps(file, width = figWidth, height = figHeight, bg = surface,
            fallback_resolution = 600),
        pdf = cairo_pdf(file, width = figWidth, height = figHeight, bg = surface)
    )
}

xoAll <- read.csv("results/03_run_inferrecom/crossovers.csv")
fam <- read.table("data/chr/chr1.fam",
    col.names = c("fid", "iid", "pat", "mat", "sex", "phe"), colClasses = "character"
)
kids <- fam[fam$pat != "0", ]
role <- ifelse(kids$sex == "1", "son", "daughter")
binMb <- 1

xoCol <- c(mother = "#6250d6", father = "#1baf7a")
surface <- if (journal) "#ffffff" else "#fcfcfb"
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
    cex.title = 0.7, rotation.title = 0, col.border.title = NA,
    fontfamily = fontFamily, fontfamily.title = fontFamily
)

legendItem <- function(x, y, col, label) {
    grid::grid.rect(x, y, width = grid::unit(9, "pt"), height = grid::unit(9, "pt"),
        just = c("left", "centre"), gp = grid::gpar(fill = col, col = NA))
    grid::grid.text(label, x + grid::unit(13, "pt"), y, just = "left",
        gp = grid::gpar(fontsize = 8, col = inkSecondary, fontfamily = fontFamily))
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
        col.axis = inkSecondary, cex.axis = if (journal) 0.6 else 0.5,
        yTicksAt = if (journal) seq(0, 3000, 1000) else NULL, ylim = c(if (journal) -0.04 * max(counts) / binMb else 0, max(counts) / binMb)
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
    for (format in formats) {
    file <- file.path(outDir, sprintf("%s.%s", chrom, format))
    ## TIFF (and the journal PNG) are rasterised from a PDF, because Gviz
    ## lays out labels badly when it draws at high resolution
    viaPdf <- format == "tiff" || (journal && format == "png")
    drawFile <- if (viaPdf) tempfile(fileext = ".pdf") else file
    openDevice(drawFile, if (viaPdf) "pdf" else format)
    grid::grid.newpage()
    headerHeight <- if (journal) grid::unit(0.25, "in") else grid::unit(0.22, "npc")
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nrow = 2, ncol = 1, heights = grid::unit.c(headerHeight, grid::unit(1, "null"))
    )))
    grid::pushViewport(grid::viewport(layout.pos.row = 1))
    if (!journal) {
    grid::grid.text(
        sprintf("Supplementary Figure 4.%d. Crossover intervals detected by xoDetect() on %s, CEPH-1463 family A", n, chrom),
        x = grid::unit(12, "pt"), y = grid::unit(0.8, "npc"), just = "left",
        gp = grid::gpar(fontsize = 13, fontface = "bold", col = ink)
    )
    grid::grid.text(
        sprintf(
            "Platinum Pedigree truthset, GRCh38, %s SNPs (top track: SNPs per Mb). Each bar spans the two SNPs flanking a crossover (drawn at least %s wide).",
            format(nrow(bim), big.mark = ","), if (format == "png") "3 pixels" else "1 mm"
        ),
        x = grid::unit(12, "pt"), y = grid::unit(0.5, "npc"), just = "left",
        gp = grid::gpar(fontsize = 8.5, col = inkSecondary)
    )
    }
    ly <- grid::unit(if (journal) 0.5 else 0.2, "npc")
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
    if (viaPdf) {
        gsDevice <- if (format == "tiff") c("-sDEVICE=tiff24nc", "-sCompression=lzw", paste0("-r", tiffDpi))
            else c("-sDEVICE=png16m", "-r300", "-dTextAlphaBits=4", "-dGraphicsAlphaBits=4")
        status <- system2("gs", c("-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", gsDevice,
            paste0("-sOutputFile=", file), drawFile))
        unlink(drawFile)
        if (status != 0) stop("Ghostscript (gs) failed to write ", file)
    }
    message(sprintf("Wrote %s (%d maternal, %d paternal; %d maternal-paternal pairs touching on screen)",
        file, nMat, nPat, touching))
    }
}

invisible(lapply(chroms, plotChrom))
