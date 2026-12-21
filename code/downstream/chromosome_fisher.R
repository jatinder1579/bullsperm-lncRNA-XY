#!/usr/bin/env Rscript
# chromosome_fisher.R - Fisher's exact test (two-sided) with BH adjustment on the counts from
# chromosome_enrichment_test.sh (Supplementary Table S18). Run from PROJECT_DIR.

IN  <- "qc_report/chromosome_enrichment_test.tsv"
OUT_TSV <- "qc_report/chromosome_fisher_results.tsv"
OUT_MD  <- "qc_report/chromosome_fisher_results.md"

if (!file.exists(IN)) stop("Missing input: ", IN, "\nRun chromosome_enrichment_test.sh first.")

d <- read.delim(IN, stringsAsFactors = FALSE)
req <- c("ref","arm","minlen","class","DE_on","DE_off","notDE_on","notDE_off",
         "DE_total","BG_on_class","BG_total","pct_DE","pct_BG")
missing <- setdiff(req, names(d))
if (length(missing)) stop("Input is missing columns: ", paste(missing, collapse=", "),
                          "\nRe-run the patched chromosome_enrichment_test.sh.")
if (nrow(d) == 0) stop("Input has no rows.")

d$odds_ratio <- NA_real_
d$ci_low     <- NA_real_
d$ci_high    <- NA_real_
d$p_value    <- NA_real_

for (i in seq_len(nrow(d))) {
    cells <- c(d$DE_on[i], d$DE_off[i], d$notDE_on[i], d$notDE_off[i])
    if (any(is.na(cells)) || any(cells < 0)) next
    m <- matrix(cells, nrow = 2, byrow = FALSE,
                dimnames = list(c("on_class","off_class"), c("DE","notDE")))
    f <- try(fisher.test(m), silent = TRUE)
    if (inherits(f, "try-error")) next
    est <- unname(f$estimate)
    d$odds_ratio[i] <- if (is.finite(est)) est else NA_real_
    if (!is.null(f$conf.int)) {
        d$ci_low[i]  <- f$conf.int[1]
        d$ci_high[i] <- f$conf.int[2]
    }
    d$p_value[i] <- f$p.value
}

d$p_adj_BH <- NA_real_
ok <- !is.na(d$p_value)
d$p_adj_BH[ok] <- p.adjust(d$p_value[ok], method = "BH")

d$direction <- ifelse(is.na(d$odds_ratio), "NA",
               ifelse(d$odds_ratio > 1, "enriched",
               ifelse(d$odds_ratio < 1, "depleted", "none")))
d$significant_BH <- !is.na(d$p_adj_BH) & d$p_adj_BH < 0.05

write.table(d, OUT_TSV, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

fmt <- function(x, digits = 3) ifelse(is.na(x), "NA", formatC(x, format = "g", digits = digits))

lines <- c(
 "# Chromosome enrichment among DE lncRNAs - Fisher exact, BH-corrected",
 "",
 "Background: all lncRNAs tested for DE (non-NA padj) in the same results",
 "table - i.e. transcripts that had a real chance of being called DE. This is",
 "not a comparison against chromosome counts.",
 "",
 sprintf("BH correction applied across all %d tests performed.", sum(ok)),
 "",
 "| ref | arm | minlen | class | %DE | %background | odds ratio | 95% CI | p | p(BH) | direction | sig |",
 "|---|---|---|---|---|---|---|---|---|---|---|---|"
)
for (i in seq_len(nrow(d))) {
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %.2f%% | %.2f%% | %s | %s–%s | %s | %s | %s | %s |",
        d$ref[i], d$arm[i], d$minlen[i], d$class[i],
        d$pct_DE[i], d$pct_BG[i], fmt(d$odds_ratio[i]),
        fmt(d$ci_low[i], 2), fmt(d$ci_high[i], 2),
        fmt(d$p_value[i]), fmt(d$p_adj_BH[i]),
        d$direction[i], ifelse(d$significant_BH[i], "**yes**", "no")))
}

xs <- d[d$class == "X" & ok, ]
ys <- d[d$class == "Y" & ok, ]
lines <- c(lines, "", "## Summary", "",
 sprintf("- X: %d/%d combinations significant after BH; %d enriched, %d depleted.",
         sum(xs$significant_BH), nrow(xs), sum(xs$direction=="enriched"), sum(xs$direction=="depleted")),
 sprintf("- Y: %d/%d combinations significant after BH; %d enriched, %d depleted.",
         sum(ys$significant_BH), nrow(ys), sum(ys$direction=="enriched"), sum(ys$direction=="depleted")),
 "",
 "**Caveat.** Some portion of any X/Y signal may reflect known mapping and",
 "assembly complications in pseudoautosomal and X-degenerate regions rather",
 "than purely biological enrichment. In addition, X-linked transcripts are",
 "expected to differ between X- and Y-bearing sperm on a dosage/presence",
 "basis alone, independent of any regulated expression difference - an",
 "X-enrichment result should be interpreted with that mechanism stated.")

writeLines(lines, OUT_MD)
cat("Wrote:\n  ", OUT_TSV, "\n  ", OUT_MD, "\n", sep="")
cat("\nX significant after BH: ", sum(xs$significant_BH), "/", nrow(xs),
    "  |  Y significant after BH: ", sum(ys$significant_BH), "/", nrow(ys), "\n", sep="")
