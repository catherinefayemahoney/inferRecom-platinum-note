## Histograms of the widths of the crossover intervals found by xoDetect():
## the distance (bp) between the two SNPs that flank each crossover, from
## results/03_run_inferrecom/crossovers.csv (all chromosomes, both parents, all five children).
##
## In figures/xo_width_histograms/:
##   1. xo_width_log.png            width, log10 scale
##   2. xo_width_log_trimmed.png    width, log10 scale, widths > 1,000,000 bp trimmed
##   3. xo_width_raw.png            width
##   4. xo_width_raw_trimmed.png    width, widths > 1,000,000 bp trimmed
##   and xo_width_histograms_panel.png, the four as panels a-d of one figure.
##
## Run from the project root:  Rscript figures/xo_width_histograms.R

if (!file.exists("config.sh")) {
    stop("Run this script from the project root (the folder with config.sh).")
}
suppressPackageStartupMessages(library(ggplot2))

xo <- read.csv("results/03_run_inferrecom/crossovers.csv")
trimAt <- 1e6
trimmed <- xo[xo$width <= trimAt, ]
nOut <- nrow(xo) - nrow(trimmed)

fill <- "#2a78d6" # bars
surface <- "#fcfcfb" # background, and the gap between bars
ink <- "#0b0b0b"
inkSecondary <- "#52514e"
grid <- "#e1e0d9"

## Base-pair axis labels: 500 bp, 20 kb, 1 Mb
bpLabel <- function(x) {
    num <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",")
    vapply(x, function(v) {
        if (is.na(v)) {
            NA_character_
        } else if (v == 0) {
            "0"
        } else if (v >= 1e6) {
            paste(num(v / 1e6), "Mb")
        } else if (v >= 1e3) {
            paste(num(v / 1e3), "kb")
        } else {
            paste(num(v), "bp")
        }
    }, character(1))
}

theme_hist <- theme_minimal(base_size = 11) +
    theme(
        plot.background = element_rect(fill = surface, colour = NA),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = grid, linewidth = 0.3),
        axis.text = element_text(colour = inkSecondary),
        axis.title = element_text(colour = inkSecondary),
        plot.title = element_text(colour = ink, face = "bold"),
        plot.subtitle = element_text(colour = inkSecondary),
        plot.title.position = "plot",
        plot.margin = margin(12, 16, 12, 12)
    )

## outline = FALSE where bars of height 1 would be hidden by the gap outline
histogram <- function(data, title, subtitle, xScale, outline = TRUE, ...) {
    ggplot(data, aes(x = width)) +
        geom_histogram(
            fill = fill, colour = if (outline) surface else NA,
            linewidth = 0.3, ...
        ) +
        xScale +
        scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
        labs(x = "Crossover interval width", y = "Crossovers", title = title, subtitle = subtitle) +
        theme_hist
}

subAll <- sprintf("All %d crossovers (both parents, chr1-22)", nrow(xo))
subTrim <- sprintf(
    "%d of %d crossovers; %d wider than 1 Mb trimmed", nrow(trimmed), nrow(xo), nOut
)
logScale <- scale_x_log10(
    breaks = 10^(2:8), labels = bpLabel,
    minor_breaks = NULL
)

plots <- list(
    xo_width_log = histogram(xo, "Crossover interval width, log scale", subAll,
        logScale,
        bins = 30
    ),
    xo_width_log_trimmed = histogram(trimmed, "Crossover interval width, log scale, up to 1 Mb",
        subTrim, logScale,
        bins = 30
    ),
    xo_width_raw = histogram(xo, "Crossover interval width", subAll,
        scale_x_continuous(
            labels = bpLabel, breaks = seq(0, 20e6, 5e6),
            expand = expansion(mult = c(0, 0.02))
        ),
        outline = FALSE, binwidth = 250000, boundary = 0
    ),
    xo_width_raw_trimmed = histogram(trimmed, "Crossover interval width, up to 1 Mb", subTrim,
        scale_x_continuous(
            labels = bpLabel, breaks = seq(0, trimAt, 1e5),
            expand = expansion(mult = c(0, 0.02))
        ),
        binwidth = 20000, boundary = 0
    )
)

singleDir <- "figures/xo_width_histograms"
dir.create(singleDir, showWarnings = FALSE)
for (name in names(plots)) {
    ggsave(file.path(singleDir, paste0(name, ".png")), plots[[name]],
        width = 6.5, height = 4, dpi = 300, bg = surface
    )
}
message("Wrote ", paste0(singleDir, "/", names(plots), ".png", collapse = ", "))

## --- The four as one figure, panels a-d ---------------------------------------
## Short panel titles, no subtitles; the trimming is stated once in the
## figure title. Panel widths are aligned so the plot areas line up.
panelTitles <- c(
    xo_width_log = "a  Log scale",
    xo_width_log_trimmed = "b  Log scale, up to 1 Mb",
    xo_width_raw = "c  Linear scale",
    xo_width_raw_trimmed = "d  Linear scale, up to 1 Mb"
)
panels <- lapply(names(panelTitles), function(name) {
    plots[[name]] +
        labs(title = panelTitles[[name]], subtitle = NULL) +
        theme(
            plot.title = element_text(size = 11, colour = ink, face = "bold"),
            axis.title = element_text(size = 9.5, colour = inkSecondary),
            axis.text = element_text(size = 8.5, colour = inkSecondary),
            plot.margin = margin(8, 14, 8, 8)
        )
})
grobs <- lapply(panels, ggplotGrob)
maxWidths <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$widths))
grobs <- lapply(grobs, function(g) {
    g$widths <- maxWidths
    g
})
figTitle <- grid::textGrob(
    sprintf(
        "Widths of %d crossover intervals found by xoDetect() (b, d: %d intervals wider than 1 Mb trimmed)",
        nrow(xo), nOut
    ),
    x = grid::unit(10, "pt"), y = grid::unit(0.4, "npc"), hjust = 0,
    gp = grid::gpar(fontsize = 12, fontface = "bold", col = ink)
)
panelFigure <- gridExtra::arrangeGrob(
    grobs = grobs, ncol = 2, top = figTitle, padding = grid::unit(20, "pt")
)
panelFile <- file.path(singleDir, "xo_width_histograms_panel.png")
ggsave(panelFile, panelFigure,
    width = 11, height = 7.5, dpi = 300, bg = surface
)
message("Wrote ", panelFile)
