#!/usr/bin/env Rscript
# r92_concordance_split.R - cis-pair concordance split by partner-gene chromosome (X, Y, autosome, unplaced) and by
# pair type (genic, intergenic).

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
IN <- args[1]; OUTP <- args[2]
SEX <- list(brahmanY = c(X = "NC_040105.1", Y = "CM011803.1"),
            ARSUCD2  = c(X = "NC_037357.1", Y = "NC_082638.1"))
GTF <- function(ref) file.path(file.path(Sys.getenv("PROJECT_DIR"), "reference"), ref, "annotation_stringtie.gtf")

d <- fread(IN, sep = "\t", colClasses = list(character = c("lnc_transcript", "partner_gene")))
chr_of <- function(ref) {
    g <- fread(cmd = paste("awk -F'\\t' '$3==\"transcript\"{print $1\"\\t\"$9}'", shQuote(GTF(ref))),
               sep = "\t", header = FALSE, col.names = c("seq", "attr"), quote = "")
    g[, gene := sub('^gene_id "([^"]+)".*', "\\1", attr)]
    g <- unique(g[, .(gene, seq)])
    g[, .(seqs = paste(sort(unique(seq)), collapse = ",")), by = gene]
}
cls <- function(seqs, ref) {
    s <- SEX[[ref]]
    vapply(seqs, function(x) {
        if (is.na(x)) return("not_found")
        v <- strsplit(x, ",")[[1]]
        if (length(v) > 1) return(if (all(v %in% s)) "X+Y" else "multi")
        if (v == s["X"]) "X" else if (v == s["Y"]) "Y" else if (grepl("^(NC_|CM)", v)) "autosome" else "unplaced"
    }, character(1), USE.NAMES = FALSE)
}
out <- rbindlist(lapply(unique(d$ref), function(rf) {
    m <- chr_of(rf)
    x <- d[d$ref == rf]
    x[, partner_seqs := m$seqs[match(partner_gene, m$gene)]]
    x[, partner_chr := cls(partner_seqs, rf)]
    x
}))
out[, sex_linked := ifelse(partner_chr %in% c("X", "Y", "X+Y"), "sex_linked", "autosomal_or_other")]
fwrite(out, paste0(OUTP, "_pairs.tsv"), sep = "\t")

tab <- function(by) {
    z <- dcast(out[, .N, by = c(by, "class")], as.formula(paste(paste(by, collapse = "+"), "~ class")),
               value.var = "N", fill = 0)
    for (k in c("concordant", "discordant", "lnc-only", "untested")) if (!k %in% names(z)) z[, (k) := 0L]
    z[, total := concordant + discordant + `lnc-only` + untested]
    z[, conc_to_disc := ifelse(discordant > 0, round(concordant / discordant, 2), NA_real_)]
    z
}
s1 <- tab(c("ref", "arm", "minlen", "sex_linked"))
s2 <- tab(c("ref", "arm", "minlen", "type"))
p1 <- tab("sex_linked"); p2 <- tab("type"); p3 <- tab("partner_chr"); p4 <- tab(c("sex_linked", "type"))
fwrite(rbindlist(list(cbind(split = "sex_linked", s1), cbind(split = "type", s2)), fill = TRUE),
       paste0(OUTP, "_by_combination.tsv"), sep = "\t")
sink(paste0(OUTP, ".md"))
cat("# Cis-pair concordance split by partner chromosome and pair type (R9.2)\n\n")
cat("Input:", IN, "\n\nPooled over references, arms and thresholds (pairs, not unique genes).\n\n")
for (z in list(p1, p3, p2, p4)) { print(knitr::kable(z)); cat("\n\n") }
cat("Per combination: see ", basename(paste0(OUTP, "_by_combination.tsv")), "\n", sep = "")
sink()
cat("[OK] wrote ", OUTP, "{.md,_pairs.tsv,_by_combination.tsv}\n", sep = "")
print(p1); print(p2); print(p3)
