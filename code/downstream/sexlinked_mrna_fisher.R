#!/usr/bin/env Rscript
# sexlinked_mrna_fisher.R - two-sided Fisher's exact test for X-, Y- and sex-linked (X or Y) transcripts among DE
# mRNAs, with BH adjustment over all rows. Run from PROJECT_DIR after sexlinked_mrna_enrichment.sh.
# in : qc_report/sexlinked_mrna_counts.tsv
# out: qc_report/sexlinked_mrna_results.tsv, qc_report/sexlinked_mrna_results.md

IN      <- "qc_report/sexlinked_mrna_counts.tsv"
OUT_TSV <- "qc_report/sexlinked_mrna_results.tsv"
OUT_MD  <- "qc_report/sexlinked_mrna_results.md"

if (!file.exists(IN)) stop("Missing input: ", IN, "\nRun sexlinked_mrna_enrichment.sh first.")
d <- read.delim(IN, stringsAsFactors = FALSE)
req <- c("ref","minlen","class","DE_on","DE_off","notDE_on","notDE_off",
         "DE_on_class","DE_total","BG_on_class","BG_total","pct_DE","pct_BG")
miss <- setdiff(req, names(d))
if (length(miss)) stop("Input missing columns: ", paste(miss, collapse=", "))
if (nrow(d) == 0) stop("Input has no rows.")

# 2x2 per row: rows = on/off the chromosome class, columns = DE/not DE
d$odds_ratio <- NA_real_; d$ci_low <- NA_real_; d$ci_high <- NA_real_; d$p_value <- NA_real_
for (i in seq_len(nrow(d))) {
    cells <- c(d$DE_on[i], d$DE_off[i], d$notDE_on[i], d$notDE_off[i])
    if (any(is.na(cells)) || any(cells < 0)) next
    m <- matrix(cells, nrow = 2,
                dimnames = list(c("on_class","off_class"), c("DE","notDE")))
    f <- try(fisher.test(m), silent = TRUE)
    if (inherits(f, "try-error")) next
    est <- unname(f$estimate)
    d$odds_ratio[i] <- if (is.finite(est)) est else NA_real_
    if (!is.null(f$conf.int)) { d$ci_low[i] <- f$conf.int[1]; d$ci_high[i] <- f$conf.int[2] }
    d$p_value[i] <- f$p.value
}
ok <- !is.na(d$p_value)
d$p_adj_BH <- NA_real_
d$p_adj_BH[ok] <- p.adjust(d$p_value[ok], method = "BH")
d$direction <- ifelse(is.na(d$odds_ratio), "NA",
               ifelse(d$odds_ratio > 1, "enriched",
               ifelse(d$odds_ratio < 1, "depleted", "none")))
d$significant_BH <- !is.na(d$p_adj_BH) & d$p_adj_BH < 0.05

write.table(d, OUT_TSV, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# markdown summary
fmt <- function(x, digits = 3) ifelse(is.na(x), "NA", formatC(x, format = "g", digits = digits))
lines <- c(
 "# Sex-linked mRNA representation among DE genes - Fisher exact, BH-corrected",
 "",
 "Question: among mRNAs tested for DE (non-NA padj), are those called",
 "significant (padj<0.05, Y_vs_X) disproportionately sex-linked?",
 "",
 "Background = all tested mRNAs in the same results table, not a genome-wide",
 "chromosome proportion.",
 "",
 sprintf("BH correction applied across all %d tests performed.", sum(ok)),
 "",
 "| ref | minlen | class | %DE | %background | odds ratio | 95% CI | p | p(BH) | direction | sig |",
 "|---|---|---|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(d)))
    lines <- c(lines, sprintf("| %s | %s | %s | %.2f%% | %.2f%% | %s | %s–%s | %s | %s | %s | %s |",
        d$ref[i], d$minlen[i], d$class[i], d$pct_DE[i], d$pct_BG[i],
        fmt(d$odds_ratio[i]), fmt(d$ci_low[i],2), fmt(d$ci_high[i],2),
        fmt(d$p_value[i]), fmt(d$p_adj_BH[i]), d$direction[i],
        ifelse(d$significant_BH[i], "**yes**", "no")))

for (cl in c("X","Y","SEX")) {
    s <- d[d$class == cl & ok, ]
    if (!nrow(s)) next
    lines <- c(lines, "",
      sprintf("- **%s**: %d/%d combinations significant after BH; %d enriched, %d depleted.",
              cl, sum(s$significant_BH), nrow(s),
              sum(s$direction=="enriched"), sum(s$direction=="depleted")))
}

lines <- c(lines, "", "## Notes", "",
 "Note that SEX is the union of X and Y, so the three classes per",
 "reference/track are not independent hypotheses.",
 "",
 "**Caveat.** Some portion of any X/Y signal may reflect mapping and assembly",
 "complications in pseudoautosomal and X-degenerate regions rather than",
 "purely biological representation.")

writeLines(lines, OUT_MD)
cat("Wrote:\n  ", OUT_TSV, "\n  ", OUT_MD, "\n", sep = "")
for (cl in c("X","Y","SEX")) {
    s <- d[d$class == cl & ok, ]
    if (nrow(s)) cat(cl, " significant after BH: ", sum(s$significant_BH), "/", nrow(s), "\n", sep="")
}
