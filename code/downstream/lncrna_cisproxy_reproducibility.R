#!/usr/bin/env Rscript
# lncrna_cisproxy_reproducibility.R - agreement between the references for DE lncRNAs through shared cis-partner
# genes (Jaccard), with a permutation null (10,000 draws, seed 42). Supplementary Table S24A.

RES <- file.path(Sys.getenv("PROJECT_DIR"), "results")
OUT <- "qc_report"
dir.create(OUT, showWarnings = FALSE)

REFS  <- c("brahmanY", "ARSUCD2")
ARMS  <- c("multi", "mono")
MLS   <- c("200", "100")
N_PERM <- 10000
set.seed(42)

msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

classifier_path <- function(ref, arm, ml) {
    if (arm == "multi") {
        file.path(RES, "06_feelnc", ref, paste0("minlen", ml), "comparison", "lncRNA_intersection.classifier.txt")
    } else {
        file.path(RES, "mono_arm", ref, "06_feelnc", paste0("minlen", ml), "comparison", "lncRNA_intersection.classifier.txt")
    }
}

read_classifier_partners <- function(f) {
    if (!file.exists(f)) return(character(0))
    d <- tryCatch(read.delim(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = ""),
                  error = function(e) NULL)
    if (is.null(d)) return(character(0))
    expected <- c("isBest", "lncRNA_gene", "lncRNA_transcript", "partnerRNA_gene",
                  "partnerRNA_transcript", "direction", "type", "distance", "subtype", "location")
    if (!identical(names(d)[seq_along(expected)], expected)) return(character(0))
    g <- unique(d$partnerRNA_gene[d$isBest == 1])
    g[g != "" & !is.na(g)]
}

CIS_TSV <- file.path(OUT, "cis_pair_concordance.tsv")
if (!file.exists(CIS_TSV)) {
    stop("Required input missing: ", CIS_TSV,
         " -- run cis_gene_join.sh then cis_pair_concordance.sh first, ",
         "from the project root (this file is expected at a RELATIVE path).")
}
cis <- read.delim(CIS_TSV, sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "")
need_cols <- c("ref", "arm", "minlen", "partner_gene")
if (!all(need_cols %in% names(cis))) {
    stop("cis_pair_concordance.tsv missing expected column(s): ",
         paste(setdiff(need_cols, names(cis)), collapse = ", "),
         " -- header found: ", paste(names(cis), collapse = ", "))
}

if (!any(cis$partner_gene == "TSNARE1", na.rm = TRUE)) {
    stop("[ABORT] probe gene TSNARE1 not found anywhere in ", CIS_TSV,
         " -- do not trust downstream results without investigating this file directly.")
}
msg("probe passed: TSNARE1 found in cis_pair_concordance.tsv")

summary_rows <- list()
lines <- c("# lncRNA cross-reference reproducibility (PROXY, via shared cis-partner genes)", "",
    "**This is not a test of lncRNA identity.** lncRNAs are assembled de novo",
    "per reference with no shared identifier; a true locus-level reproducibility",
    "test needs a genome liftover between UOA_Brahman_1 and ARS-UCD2.0, which",
    "does not exist as a ready chain file. This instead asks a narrower question:",
    "is the same PROTEIN-CODING GENE the cis-partner of a DE lncRNA in both",
    "references. Report at the lowest confidence tier of this manuscript's",
    "evidence hierarchy -- exploratory / hypothesis-generating only.", "",
    sprintf("Permutation null: %d draws per combination, seed=42.", N_PERM), "")

for (arm in ARMS) {
  for (ml in MLS) {
    tag <- paste(arm, ml, sep = "_min")
    msg("=== arm=", arm, " minlen=", ml, " ===")

    query <- setNames(lapply(REFS, function(r) {
        unique(cis$partner_gene[cis$ref == r & cis$arm == arm & cis$minlen == as.integer(ml)])
    }), REFS)
    bg <- setNames(lapply(REFS, function(r) read_classifier_partners(classifier_path(r, arm, ml))), REFS)

    if (any(vapply(query, length, integer(1)) == 0) || any(vapply(bg, length, integer(1)) == 0)) {
        msg("  [SKIP] empty query or background for one reference")
        next
    }

    a <- query[[1]]; b <- query[[2]]
    bg_a <- bg[[1]]; bg_b <- bg[[2]]
    a <- intersect(a, bg_a); b <- intersect(b, bg_b)

    observed <- length(intersect(a, b))
    na <- length(a); nb <- length(b)
    msg("  query sizes: ", REFS[1], "=", na, " ", REFS[2], "=", nb,
        " | backgrounds: ", REFS[1], "=", length(bg_a), " ", REFS[2], "=", length(bg_b))
    msg("  observed overlap: ", observed)

    if (na < 3 || nb < 3) {
        msg("  [NOTE] query size(s) very small (<3) -- permutation result will be unstable; reporting anyway with this caveat")
    }

    perm_overlap <- integer(N_PERM)
    for (i in seq_len(N_PERM)) {
        a_rand <- sample(bg_a, na, replace = FALSE)
        b_rand <- sample(bg_b, nb, replace = FALSE)
        perm_overlap[i] <- length(intersect(a_rand, b_rand))
    }
    null_mean <- mean(perm_overlap)
    p_perm <- (sum(perm_overlap >= observed) + 1) / (N_PERM + 1)
    fold <- if (null_mean > 0) observed / null_mean else NA

    msg("  permutation null mean overlap: ", round(null_mean, 2),
        " | fold vs. null: ", round(fold, 2), " | p=", format(p_perm, digits = 3))

    summary_rows[[tag]] <- data.frame(
        arm = arm, minlen = ml,
        n_query_ref1 = na, n_query_ref2 = nb,
        n_background_ref1 = length(bg_a), n_background_ref2 = length(bg_b),
        observed_overlap = observed,
        null_mean_overlap = round(null_mean, 3),
        fold_vs_null = round(fold, 3),
        permutation_p = p_perm,
        shared_genes = paste(sort(intersect(a, b)), collapse = ","),
        stringsAsFactors = FALSE)

    lines <- c(lines, sprintf("## %s-exonic, minlen%s", arm, ml), "",
        sprintf("Query sizes: %s=%d, %s=%d genes. Backgrounds: %s=%d, %s=%d genes.",
                REFS[1], na, REFS[2], nb, REFS[1], length(bg_a), REFS[2], length(bg_b)),
        sprintf("Observed overlap: %d genes. Permutation null mean: %.2f (%d draws). Fold vs. null: %.2f. p=%s.",
                observed, null_mean, N_PERM, fold, format(p_perm, digits = 3, scientific = TRUE)),
        if (observed > 0) sprintf("Shared genes: %s", paste(sort(intersect(a, b)), collapse = ", ")) else "No genes shared.",
        "")
  }
}

if (length(summary_rows)) {
    write.table(do.call(rbind, summary_rows), file.path(OUT, "lncrna_cisproxy_reproducibility_summary.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
} else {
    lines <- c(lines, "_No combinations produced a usable comparison._")
}
writeLines(lines, file.path(OUT, "lncrna_cisproxy_reproducibility.md"))
cat("\nSummary: ", file.path(OUT, "lncrna_cisproxy_reproducibility.md"), "\n", sep = "")
