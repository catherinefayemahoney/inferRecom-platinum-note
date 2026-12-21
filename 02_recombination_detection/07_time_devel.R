## Time xoDetect() in the inferRecom release against the development version,
## whose informative-SNP selection is vectorised, and check that both give the
## same crossovers as the pipeline (results/03_run_inferrecom/crossovers.csv).
##
## The development version is cloned from the Bioconductor git devel branch
## into data/devel/ and installed into its own library there, so the release
## installed from Bioconductor is not touched. Only xoDetect() is timed: the
## speed-up does not change hzRun() or xoPhase().
##
## Each timed run is a separate R process (one R session cannot load two
## versions of a package). Runs alternate release, devel, release, devel, ...
## so that changes in machine load affect both versions alike. Each run does
## what 03_run_inferrecom.R does for xoDetect(): chr1-22, mother and father,
## serially (one core). For a clean timing, close other programs first.
##
## Not run by make. Run from the project root, after make:
##   Rscript 02_recombination_detection/07_time_devel.R
## Settings (environment variables):
##   REPS         runs of each version (default 3)
##   DEVEL_BRANCH branch to clone (default devel)
##   DEVEL_COMMIT commit to check out (default: the branch head)
##
## Output (results/07_time_devel/):
##   timings.csv            one row per run: version, run, order, seconds
##   timings_summary.csv    per version: runs, median, min and max seconds,
##                          crossovers, whether they match the pipeline;
##                          and the speed-up (release median / devel median)
##   software_versions.txt  both versions, the devel commit, R, cores, load

source("02_recombination_detection/helpers.R")
requireProjectRoot()

args <- commandArgs(trailingOnly = TRUE)

## --- Worker: one timed xoDetect() run on chr1-22 -------------------------------
## Rscript 07_time_devel.R --worker <library or "release"> <output .rds>
if (length(args) && args[1] == "--worker") {
    lib <- args[2]
    if (lib != "release") .libPaths(c(lib, .libPaths()))
    suppressPackageStartupMessages({
        library(inferRecom)
        library(GenomicRanges)
    })
    tasks <- expand.grid(chr = 1:22, parent = c("mother", "father"), stringsAsFactors = FALSE)
    mapSex <- c(mother = "female", father = "male")
    t0 <- proc.time()[["elapsed"]]
    xoList <- lapply(seq_len(nrow(tasks)), function(i) {
        parent <- tasks$parent[i]
        xo <- xoDetect(
            plinkFile = sprintf("data/chr/chr%d", tasks$chr[i]),
            mapFile = sprintf("data/maps/%s_chr%d.txt", mapSex[[parent]], tasks$chr[i]),
            familySize = 3, parent = parent, snpFilter = 5, cmFilter = 1
        )
        if (length(xo) > 0L) xo$parent <- parent
        xo
    })
    seconds <- proc.time()[["elapsed"]] - t0
    ## Combined and written exactly as 03_run_inferrecom.R does
    crossovers <- suppressWarnings(do.call(c, unname(xoList[lengths(xoList) > 0L])))
    csv <- tempfile(fileext = ".csv")
    write.csv(as.data.frame(crossovers), csv, row.names = FALSE)
    saveRDS(list(
        seconds = seconds, n = length(crossovers),
        version = as.character(packageVersion("inferRecom")),
        md5 = unname(tools::md5sum(csv))
    ), args[3])
    quit(save = "no")
}

## --- Main ----------------------------------------------------------------------
reps <- as.integer(Sys.getenv("REPS", "3"))
branch <- Sys.getenv("DEVEL_BRANCH", "devel")
commit <- Sys.getenv("DEVEL_COMMIT", "")
outDir <- "results/07_time_devel"
dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
reference <- "results/03_run_inferrecom/crossovers.csv"
if (!file.exists(reference)) stop("Run make first: ", reference, " is missing.")

## The release, from the Bioconductor install (stops if missing or too old)
loadInferRecom()
releaseVersion <- as.character(packageVersion("inferRecom"))

## The development version: clone (or update) and install into data/devel/lib
srcDir <- "data/devel/inferRecom"
libDir <- "data/devel/lib"
dir.create(libDir, recursive = TRUE, showWarnings = FALSE)
git <- function(...) {
    out <- system2("git", c("-C", srcDir, ...), stdout = TRUE)
    if (!is.null(attr(out, "status"))) stop("git ", paste(...), " failed")
    out
}
if (!dir.exists(srcDir)) {
    status <- system2("git", c(
        "clone", "--quiet", "--branch", branch,
        "https://git.bioconductor.org/packages/inferRecom", srcDir
    ))
    if (status != 0) stop("Could not clone inferRecom from git.bioconductor.org")
} else {
    git("fetch", "--quiet", "origin", branch)
    git("checkout", "--quiet", paste0("origin/", branch))
}
if (nzchar(commit)) git("checkout", "--quiet", commit)
develCommit <- git("rev-parse", "--short", "HEAD")
develDate <- git("log", "-1", "--format=%cs")
message("Installing inferRecom ", branch, " (commit ", develCommit, ") into ", libDir)
status <- system2("R", c("CMD", "INSTALL", "--no-test-load", paste0("--library=", libDir), srcDir),
    stdout = FALSE, stderr = FALSE
)
if (status != 0) stop("R CMD INSTALL of the development version failed")
develVersion <- read.dcf(file.path(srcDir, "DESCRIPTION"), fields = "Version")[1, 1]

## Timed runs, alternating release and devel
loadAverage <- function() {
    if (file.exists("/proc/loadavg")) strsplit(readLines("/proc/loadavg"), " ")[[1]][1] else NA
}
loadStart <- loadAverage()
runs <- expand.grid(version = c("release", "devel"), run = seq_len(reps), stringsAsFactors = FALSE)
runs$order <- seq_len(nrow(runs))
script <- "02_recombination_detection/07_time_devel.R"
results <- lapply(seq_len(nrow(runs)), function(i) {
    lib <- if (runs$version[i] == "release") "release" else normalizePath(libDir)
    out <- tempfile(fileext = ".rds")
    status <- system2("Rscript", c(script, "--worker", lib, out))
    if (status != 0 || !file.exists(out)) stop("Timed run ", i, " (", runs$version[i], ") failed")
    r <- readRDS(out)
    message(sprintf("run %d  %-7s %s  %6.1f s  %d crossovers",
        i, runs$version[i], r$version, r$seconds, r$n))
    r
})
loadEnd <- loadAverage()

runs$inferRecom <- vapply(results, `[[`, "", "version")
runs$seconds <- round(vapply(results, `[[`, 0, "seconds"), 1)
runs$crossovers <- vapply(results, `[[`, 0L, "n")
runs$matchesPipeline <- vapply(results, `[[`, "", "md5") == unname(tools::md5sum(reference))
stopifnot(all(runs$inferRecom[runs$version == "release"] == releaseVersion))
stopifnot(all(runs$inferRecom[runs$version == "devel"] == develVersion))
write.csv(runs, file.path(outDir, "timings.csv"), row.names = FALSE)

summaryTable <- do.call(rbind, lapply(c("release", "devel"), function(v) {
    s <- runs$seconds[runs$version == v]
    data.frame(
        version = v, inferRecom = runs$inferRecom[runs$version == v][1],
        runs = length(s), medianSeconds = median(s), minSeconds = min(s), maxSeconds = max(s),
        crossovers = runs$crossovers[runs$version == v][1],
        allMatchPipeline = all(runs$matchesPipeline[runs$version == v])
    )
}))
summaryTable$speedUp <- round(summaryTable$medianSeconds[1] / summaryTable$medianSeconds, 1)
write.csv(summaryTable, file.path(outDir, "timings_summary.csv"), row.names = FALSE)

writeLines(c(
    R.version.string,
    sprintf("release: inferRecom %s (Bioconductor %s)", releaseVersion, BiocManager::version()),
    sprintf("devel:   inferRecom %s (git.bioconductor.org, branch %s, commit %s, %s)",
        develVersion, branch, develCommit, develDate),
    sprintf("xoDetect(): chr1-22, mother and father, serial; familySize = 3, snpFilter = 5, cmFilter = 1"),
    sprintf("runs per version: %d, alternating release and devel", reps),
    sprintf("cores: %d; load average (1 min) at start %s, at end %s",
        parallel::detectCores(), loadStart, loadEnd)
), file.path(outDir, "software_versions.txt"))

print(summaryTable, row.names = FALSE)
if (!all(runs$matchesPipeline)) {
    warning("Some runs did not reproduce results/03_run_inferrecom/crossovers.csv; see timings.csv")
}
