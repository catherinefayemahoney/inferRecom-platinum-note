## Run inferRecom on the CEPH-1463 family: crossover detection, runs of
## homozygosity and phasing.
##
## The family has two parents and five children, so xoDetect() is used with
## familySize = 3 (three or more children), which also says which child carries
## each crossover.
##   - xoDetect(): maternal crossovers with the female map and paternal
##     crossovers with the male map, on chr1-22
##   - hzRun():    runs of homozygosity in all seven people, sex-averaged map
##   - xoPhase():  phases the informative SNPs from the detected crossovers.
##                 rsOnly = FALSE, because the SNP IDs are chr:pos:ref:alt and
##                 not rs numbers.
##
## By default all 22 chromosomes are phased, in PHASE_JOBS workers. Phasing
## them one at a time took about 10 minutes in all, but each worker needs up
## to about 2 GB of memory, so keep PHASE_JOBS low on a small machine. Set
## PHASE_CHROMS to phase fewer, for example PHASE_CHROMS=21,22.
##
## Run from the project root, after the preparation steps and the map and split
## scripts:   Rscript 02_recombination_detection/03_run_inferrecom.R
## Set JOBS for the number of parallel workers for xoDetect() and hzRun()
## (default 4), PHASE_JOBS for xoPhase() (default 2).
##
## Output (results/03_run_inferrecom/): crossovers.{csv,rds}, xo_counts_by_chr.csv,
## crossovers_summary.csv, roh.{csv,rds}, phasing_summary.csv, timings.csv,
## software_versions.txt, sessionInfo.txt. Phased VCFs go to data/phased/.

source("02_recombination_detection/helpers.R")
requireProjectRoot()
loadInferRecom()

jobs <- as.integer(Sys.getenv("JOBS", "4"))
phaseJobs <- as.integer(Sys.getenv("PHASE_JOBS", "2"))
chroms <- 1:22
phaseChroms <- as.integer(strsplit(Sys.getenv("PHASE_CHROMS", paste(chroms, collapse = ",")), ",")[[1]])
snpFilter <- 5 # inferRecom defaults
cmFilter <- 1
minMb <- 1
## hzRun()'s default minSnps (5) lets a few homozygous SNPs spread over a
## centromere or another SNP-sparse region count as a run; 100 SNPs avoids that
minSnps <- 100
mapSex <- c(mother = "female", father = "male")
param <- MulticoreParam(workers = jobs, progressbar = FALSE)

dir.create("results/03_run_inferrecom", recursive = TRUE, showWarnings = FALSE)
dir.create("data/phased", recursive = TRUE, showWarnings = FALSE)

timings <- list()
timed <- function(label, expr) {
    t0 <- proc.time()[["elapsed"]]
    value <- force(expr)
    timings[[label]] <<- proc.time()[["elapsed"]] - t0
    message(sprintf("%-9s %6.1f s", label, timings[[label]]))
    value
}

## --- Crossovers: xoDetect() -------------------------------------------------

tasks <- expand.grid(
    chr = chroms, parent = c("mother", "father"), stringsAsFactors = FALSE
)

detectOne <- function(i) {
    chr <- tasks$chr[i]
    parent <- tasks$parent[i]
    xo <- xoDetect(
        plinkFile = sprintf("data/chr/chr%d", chr),
        mapFile = sprintf("data/maps/%s_chr%d.txt", mapSex[[parent]], chr),
        familySize = 3, parent = parent,
        snpFilter = snpFilter, cmFilter = cmFilter
    )
    if (length(xo) > 0L) xo$parent <- parent
    xo
}

xoList <- timed("xoDetect", bplapply(seq_len(nrow(tasks)), detectOne, BPPARAM = param))
tasks$n <- lengths(xoList)
write.csv(tasks, "results/03_run_inferrecom/xo_counts_by_chr.csv", row.names = FALSE)

## Chromosomes have no sequence levels in common, which is expected here
crossovers <- suppressWarnings(do.call(c, unname(xoList[tasks$n > 0L])))
saveRDS(crossovers, "results/03_run_inferrecom/crossovers.rds")
write.csv(as.data.frame(crossovers), "results/03_run_inferrecom/crossovers.csv", row.names = FALSE)

## Crossovers per meiosis against the number expected from the genetic map
## (map length in cM / 100)
fam <- read.table("data/chr/chr1.fam", col.names = c("fid", "iid", "pat", "mat", "sex", "phe"))
nChildren <- sum(fam$pat != "0")
mapLen <- read.csv("results/02_make_maps/map_liftover_summary.csv")
cmTotal <- c(
    mother = sum(mapLen$cmB38[mapLen$sex == "female"]),
    father = sum(mapLen$cmB38[mapLen$sex == "male"])
)
xoSummary <- do.call(rbind, lapply(c("mother", "father"), function(p) {
    n <- sum(tasks$n[tasks$parent == p])
    data.frame(
        parent = p, meioses = nChildren, crossovers = n,
        perMeiosis = n / nChildren, expectedPerMeiosis = cmTotal[[p]] / 100
    )
}))
xoSummary$ratio <- xoSummary$perMeiosis / xoSummary$expectedPerMeiosis
write.csv(xoSummary, "results/03_run_inferrecom/crossovers_summary.csv", row.names = FALSE)

## --- Runs of homozygosity: hzRun() ------------------------------------------

hzOne <- function(chr) {
    hzRun(
        plinkFile = sprintf("data/chr/chr%d", chr),
        mapFile = sprintf("data/maps/sexavg_chr%d.txt", chr),
        minMb = minMb, minSnps = minSnps
    )
}
hzList <- timed("hzRun", bplapply(chroms, hzOne, BPPARAM = param))
roh <- suppressWarnings(do.call(c, unname(hzList[lengths(hzList) > 0L])))
saveRDS(roh, "results/03_run_inferrecom/roh.rds")
write.csv(as.data.frame(roh), "results/03_run_inferrecom/roh.csv", row.names = FALSE)

## --- Phasing: xoPhase() -----------------------------------------------------

## The summary counts SNPs phased for the whole family, partly or not at all,
## and the SNPs where both parents are heterozygous (the hardest to phase) and
## how many of those stay unphased. If a chromosome fails, its row has NA
## counts and the error is reported as a warning.
phaseOne <- function(chr) {
    plinkFile <- sprintf("data/chr/chr%d", chr)
    tryCatch(
        {
            pat <- xoList[[which(tasks$chr == chr & tasks$parent == "father")]]
            mat <- xoList[[which(tasks$chr == chr & tasks$parent == "mother")]]
            phased <- xoPhase(
                plinkFile = plinkFile,
                xoDetectPaternal = pat, xoDetectMaternal = mat, rsOnly = FALSE
            )
            writeVcf(phased, sprintf("data/phased/chr%d.vcf", chr), index = TRUE)
            summarisePhasing(phased, plinkFile, fam$iid[fam$pat == "0"])
        },
        error = function(e) {
            warning(sprintf("xoPhase() failed on chr%d: %s", chr, conditionMessage(e)),
                call. = FALSE
            )
            emptyPhasingSummary(chr)
        }
    )
}
## tasks = one per chromosome, so that workers take chromosomes as they finish
phaseParam <- MulticoreParam(
    workers = phaseJobs, tasks = length(phaseChroms), progressbar = FALSE
)
phaseList <- timed("xoPhase", bplapply(phaseChroms, phaseOne, BPPARAM = phaseParam))
write.csv(do.call(rbind, phaseList), "results/03_run_inferrecom/phasing_summary.csv", row.names = FALSE)

## --- Record what was run ----------------------------------------------------

write.csv(
    data.frame(
        step = names(timings), seconds = round(unlist(timings), 1),
        workers = c(xoDetect = jobs, hzRun = jobs, xoPhase = phaseJobs)[names(timings)],
        chromosomes = c(xoDetect = 22, hzRun = 22, xoPhase = length(phaseChroms))[names(timings)],
        cores = parallel::detectCores()
    ),
    "results/03_run_inferrecom/timings.csv",
    row.names = FALSE
)
sh <- function(cmd, args) {
    tryCatch(system2(cmd, args, stdout = TRUE, stderr = TRUE)[1], error = function(e) "not found")
}
writeLines(c(
    R.version.string,
    paste("inferRecom", inferRecomVersion()),
    paste("bcftools:", sh("bcftools", "--version")),
    paste("plink2:", sh("plink2", "--version")),
    paste("python:", sh("python3", "--version")),
    sprintf(
        "parameters: familySize = 3, snpFilter = %d, cmFilter = %g, hzRun minMb = %g, minSnps = %d",
        snpFilter, cmFilter, minMb, minSnps
    ),
    paste("xoPhase chromosomes:", paste(phaseChroms, collapse = ", "))
), "results/03_run_inferrecom/software_versions.txt")
writeLines(capture.output(sessionInfo()), "results/03_run_inferrecom/sessionInfo.txt")

print(xoSummary, digits = 3)
message("Runs of homozygosity: ", length(roh))
