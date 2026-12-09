## Compare the haplotypes phased by xoPhase() (data/phased/chr<N>.vcf.bgz) with
## the phase of the truthset itself, which is fully phased ("|", no PS field).
##
## Records are matched on position, REF and ALT. Only heterozygous genotypes
## are compared (a homozygous genotype has only one phase):
##   - Children: xoPhase() writes paternal|maternal. The truthset's convention
##     is measured at sites where the father is homozygous (its first allele
##     is paternal in this truthset), and the genotypes are compared site by
##     site.
##   - Parents: which haplotype is written first is arbitrary, so agreement
##     is counted under the better of the two orientations for each
##     chromosome, and switches (a change of orientation between consecutive
##     heterozygous sites) are listed.
## Each is split by SNP group: both parents heterozygous, or not.
##
## As a negative control, 5% of the children's phased heterozygous genotypes
## on chr22 are swapped at random and the comparison is repeated; agreement
## should then fall to about 95%.
##
## Caveat: the truthset was probably phased from the pedigree too, so this
## checks xoPhase() against a reference built on the same principle, not an
## independent phasing method.
##
## Run from the project root, after 03_run_inferrecom.R:
##   Rscript 02_recombination_detection/05_compare_truthset.R
##
## Output (results/05_phasing_vs_truthset/):
##   phase_truthset_comparison.csv  summary by role and SNP group, and the
##                                  negative control
##   phase_truthset_by_chr.csv      the same counts per chromosome and person
##   phase_truthset_switches.csv    every parental switch, with its position

source("02_recombination_detection/helpers.R")
requireProjectRoot()
dir.create("results/05_phasing_vs_truthset", recursive = TRUE, showWarnings = FALSE)

cfg <- readLines("config.sh")
truthName <- sub('^TRUTHSET_VCF="?([^"]*)"?.*$', "\\1", grep("^TRUTHSET_VCF=", cfg, value = TRUE))
truthVcf <- file.path("data/raw", truthName)
fam <- read.table("data/chr/chr1.fam",
    col.names = c("fid", "iid", "pat", "mat", "sex", "phe"), colClasses = "character"
)
samples <- fam$iid
father <- fam$iid[fam$pat == "0" & fam$sex == "1"]
mother <- fam$iid[fam$pat == "0" & fam$sex == "2"]
children <- fam$iid[fam$pat != "0"]
chroms <- paste0("chr", 1:22)

## Position, REF, ALT and the GT of each person, from a VCF
readGenotypes <- function(file, chr) {
    fmt <- "%POS\\t%REF\\t%ALT[\\t%GT]\\n"
    cmd <- sprintf(
        "bcftools query -r %s -s %s -f %s %s",
        chr, paste(samples, collapse = ","), shQuote(fmt), shQuote(file)
    )
    d <- read.delim(pipe(cmd), header = FALSE, colClasses = "character")
    names(d) <- c("pos", "ref", "alt", samples)
    d$key <- paste(d$pos, d$ref, d$alt)
    d
}

## Allele k (1 or 2) of each GT as an integer, NA for "."
allele <- function(gt, k) {
    suppressWarnings(as.integer(substr(gt, 2L * k - 1L, 2L * k - 1L)))
}

## Swap the alleles of a random share of the children's phased heterozygous
## genotypes (the negative control)
scramble <- function(ours, share, seed = 1) {
    set.seed(seed)
    for (s in children) {
        het <- ours[[s]] %in% c("0|1", "1|0")
        flip <- het & stats::runif(nrow(ours)) < share
        ours[[s]][flip] <- ifelse(ours[[s]][flip] == "0|1", "1|0", "0|1")
    }
    ours
}

## Counts for one chromosome: list(detail = per person and SNP group,
## switches = one row per parental switch)
compareChrom <- function(ours, truth, chr) {
    truth <- truth[!duplicated(truth$key), ]
    m <- match(ours$key, truth$key)
    ours <- ours[!is.na(m), ]
    truth <- truth[m[!is.na(m)], ]
    pos <- as.numeric(ours$pos)

    dose <- function(d, s) allele(d[[s]], 1) + allele(d[[s]], 2)
    bothHet <- dose(truth, father) == 1 & dose(truth, mother) == 1
    groups <- list(bothParentsHet = bothHet, other = !bothHet)

    detail <- list()
    switches <- list()
    for (s in samples) {
        het <- dose(truth, s) == 1
        phased <- !is.na(allele(ours[[s]], 1)) & !is.na(allele(ours[[s]], 2))
        sameFirst <- allele(ours[[s]], 1) == allele(truth[[s]], 1)
        isChild <- s %in% children
        if (isChild) {
            fHom <- dose(truth, father) %in% c(0, 2) & het
            firstPaternal <- mean(allele(truth[[s]], 1)[fHom] == allele(truth[[father]], 1)[fHom])
            agree <- if (firstPaternal >= 0.5) sameFirst else !sameFirst
        } else {
            firstPaternal <- NA_real_
            sel <- which(het & phased)
            o <- sameFirst[sel]
            best <- mean(o) >= 0.5
            agree <- sameFirst == best
            at <- which(diff(o) != 0)
            if (length(at) > 0L) {
                switches[[length(switches) + 1L]] <- data.frame(
                    chr = chr, sample = s,
                    lastSitePos = pos[sel][at], nextSitePos = pos[sel][at + 1L],
                    gapMb = round((pos[sel][at + 1L] - pos[sel][at]) / 1e6, 3)
                )
            }
        }
        for (g in names(groups)) {
            inGroup <- groups[[g]] & het
            detail[[length(detail) + 1L]] <- data.frame(
                chr = chr, sample = s, role = if (isChild) "child" else "parent",
                group = g, hetGenotypes = sum(inGroup),
                hetPhased = sum(inGroup & phased),
                agree = sum(inGroup & phased & agree),
                consecutivePairs = if (!isChild && g == "other") max(sum(het & phased) - 1L, 0L) else NA,
                truthFirstAlleleIsPaternal = round(firstPaternal, 4)
            )
        }
    }
    list(
        detail = do.call(rbind, detail),
        switches = if (length(switches)) do.call(rbind, switches)
    )
}

byChr <- list()
switchList <- list()
control <- NULL
for (chr in chroms) {
    ours <- readGenotypes(sprintf("data/phased/%s.vcf.bgz", chr), chr)
    truth <- readGenotypes(truthVcf, chr)
    res <- compareChrom(ours, truth, chr)
    byChr[[chr]] <- res$detail
    switchList[[chr]] <- res$switches
    if (chr == "chr22") {
        control <- compareChrom(scramble(ours, 0.05), truth, chr)$detail
    }
    message(chr, " compared")
}
byChr <- do.call(rbind, byChr)
switchTable <- do.call(rbind, switchList)
if (is.null(switchTable)) {
    switchTable <- data.frame(
        chr = character(), sample = character(), lastSitePos = numeric(),
        nextSitePos = numeric(), gapMb = numeric()
    )
}

## Summary by role and SNP group, an "all" row per role, and the control
summarise <- function(d, label) {
    rows <- lapply(split(d, list(d$role, d$group), drop = TRUE), function(x) {
        data.frame(
            comparison = label, role = x$role[1], group = x$group[1],
            hetGenotypes = sum(x$hetGenotypes), hetPhased = sum(x$hetPhased),
            agree = sum(x$agree)
        )
    })
    allRows <- lapply(split(d, d$role), function(x) {
        data.frame(
            comparison = label, role = x$role[1], group = "all",
            hetGenotypes = sum(x$hetGenotypes), hetPhased = sum(x$hetPhased),
            agree = sum(x$agree)
        )
    })
    do.call(rbind, c(rows, allRows))
}
summaryTable <- rbind(
    summarise(byChr, "chr1-22"),
    summarise(control[control$role == "child", ], "negative control: chr22, 5% of child genotypes swapped")
)
summaryTable$percentPhased <- round(100 * summaryTable$hetPhased / summaryTable$hetGenotypes, 2)
summaryTable$percentAgree <- round(100 * summaryTable$agree / summaryTable$hetPhased, 4)
parentAll <- summaryTable$comparison == "chr1-22" & summaryTable$role == "parent" &
    summaryTable$group == "all"
summaryTable$parentSwitches <- ifelse(parentAll, nrow(switchTable), NA)
summaryTable$consecutivePairs <- ifelse(parentAll, sum(byChr$consecutivePairs, na.rm = TRUE), NA)

write.csv(summaryTable, "results/05_phasing_vs_truthset/phase_truthset_comparison.csv", row.names = FALSE)
write.csv(byChr, "results/05_phasing_vs_truthset/phase_truthset_by_chr.csv", row.names = FALSE)
write.csv(switchTable, "results/05_phasing_vs_truthset/phase_truthset_switches.csv", row.names = FALSE)
print(summaryTable[, c(
    "comparison", "role", "group", "hetGenotypes", "hetPhased",
    "percentPhased", "percentAgree", "parentSwitches", "consecutivePairs"
)], row.names = FALSE)
message("Parental switches: ", nrow(switchTable))
