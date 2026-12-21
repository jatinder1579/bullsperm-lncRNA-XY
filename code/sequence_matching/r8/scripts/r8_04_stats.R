#!/usr/bin/env Rscript
# r8_04_stats.R - step 4: agreement of lncRNA DE calls on sequence-matched loci (Fisher's exact test, Jaccard,
# Spearman of shrunken log2FC, direction), as for mRNAs (Supplementary Table S24B).

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
r8 <- dirname(here); res <- file.path(r8, "results")
C <- read.delim(file.path(res, "matched_loci.tsv"), stringsAsFactors = FALSE)
D <- read.delim(file.path(res, "DE_loci_status.tsv"), stringsAsFactors = FALSE)
out <- list(); lines <- c()
for (arm in c("multi", "mono")) for (ml in c(200, 100)) {
    m <- C[C$arm == arm & C$minlen == ml, ]
    de_a <- as.logical(m$DE_brahmanY); de_b <- as.logical(m$DE_ARSUCD2)
    n_both <- sum(de_a & de_b); n_union <- sum(de_a | de_b)
    ft <- fisher.test(matrix(c(sum(de_a & de_b), sum(de_a & !de_b), sum(!de_a & de_b), sum(!de_a & !de_b)), nrow = 2))
    ok <- !is.na(m$lfc_brahmanY) & !is.na(m$lfc_ARSUCD2)
    cs <- cor.test(m$lfc_brahmanY[ok], m$lfc_ARSUCD2[ok], method = "spearman", exact = FALSE)
    cp <- cor.test(m$lfc_brahmanY[ok], m$lfc_ARSUCD2[ok], method = "pearson")
    both <- de_a & de_b
    conc <- sum(sign(m$lfc_brahmanY[both]) == sign(m$lfc_ARSUCD2[both]))
    d <- D[D$arm == arm & D$minlen == ml, ]
    cnt <- function(ref, pat) sum(d$ref == ref & grepl(pat, d$status))
    row <- data.frame(arm = arm, minlen = ml, n_matched_tested_loci = nrow(m),
        n_DE_brahmanY_total = sum(d$ref == "brahmanY"), n_DE_ARSUCD2_total = sum(d$ref == "ARSUCD2"),
        n_DE_brahmanY_matched = sum(de_a), n_DE_ARSUCD2_matched = sum(de_b), n_DE_both = n_both,
        jaccard = round(ifelse(n_union > 0, n_both / n_union, NA), 4),
        fisher_OR = round(unname(ft$estimate), 2), fisher_p = signif(ft$p.value, 3),
        spearman_rho = round(unname(cs$estimate), 3), spearman_p = signif(cs$p.value, 3),
        pearson_r = round(unname(cp$estimate), 3), n_lfc_compared = sum(ok), n_direction_concordant = conc,
        brahmanY_DE_not_placed = cnt("brahmanY", "^not placed"), ARSUCD2_DE_not_placed = cnt("ARSUCD2", "^not placed"),
        brahmanY_DE_placed_unmatched = cnt("brahmanY", "^placed|one-way"),
        ARSUCD2_DE_placed_unmatched = cnt("ARSUCD2", "^placed|one-way"),
        stringsAsFactors = FALSE)
    out[[paste(arm, ml)]] <- row
    lines <- c(lines, sprintf("%s-exonic min%d: matched tested loci %d; DE brahmanY %d (matched %d), ARSUCD2 %d (matched %d); both %d; Jaccard %.3f; Fisher OR %.2f p %s; Spearman rho %.3f (p %s, n %d); Pearson r %.3f; direction %d/%d",
        arm, ml, nrow(m), row$n_DE_brahmanY_total, sum(de_a), row$n_DE_ARSUCD2_total, sum(de_b), n_both, row$jaccard,
        row$fisher_OR, format(ft$p.value, digits = 3), row$spearman_rho, format(cs$p.value, digits = 3), sum(ok),
        row$pearson_r, conc, n_both))
}
S <- do.call(rbind, out)
write.table(S, file.path(res, "R8_lncRNA_sequence_concordance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(lines, file.path(r8, "logs", "r8_04_stats.log")); cat(lines, sep = "\n")
