#!/usr/bin/env Rscript
# go_redundancy_reduce.R - collapses near-identical GO terms in the enrichment tables (reduced tables are written
# next to the full ones).

JACCARD_CUT <- 0.5
TOP_N       <- 10
OUT         <- "qc_report"

REFS  <- c("brahmanY", "ARSUCD2")
MLS   <- c("200", "100")

EXPECTED_TAGS <- c(
    sprintf("mRNA_%s_min%s", rep(REFS, each = length(MLS)), MLS),
    sprintf("%s_%s_min%s",
            rep(c("ALL", "AUTOSOMAL", "SEXLINKED"), each = length(REFS) * length(MLS)),
            rep(REFS, each = length(MLS)), MLS),
    sprintf("%s_%s_min%s_bgarm",
            rep(REFS, each = 2 * length(MLS)),
            rep(c("multi", "mono"), each = length(MLS)), MLS),
    sprintf("lnc_%s_%s_%s_min%s",
            rep(c("ALL", "AUTOSOMAL", "SEXLINKED"), each = length(REFS) * 2 * length(MLS)),
            rep(REFS, each = 2 * length(MLS)),
            rep(c("multi", "mono"), each = length(MLS)), MLS)
)

files <- list.files(OUT, pattern = "^enrichment_.*\\.tsv$", full.names = TRUE)
files <- files[!grepl("\\.reduced\\.tsv$", files)]

if (length(files) == 0) {
    cat("No enrichment_*.tsv files found in ", OUT, "/\n", sep = "")
    cat("Run de_mrna_enrichment.sh / autosomal_enrichment.sh / cis_enrichment.R first.\n")
    quit(status = 0)
}

cat("Found ", length(files), " enrichment table(s)\n", sep = "")

.stale <- character(0)
for (f in files) {
    r <- sub("\\.tsv$", ".reduced.tsv", f)
    if (file.exists(r) && file.mtime(r) < file.mtime(f)) .stale <- c(.stale, basename(r))
}
if (length(.stale)) {
    cat("\n[STALE] ", length(.stale), " existing reduced table(s) are OLDER than their source\n", sep = "")
    cat("[STALE] and were therefore built from superseded input. Being rebuilt now:\n")
    for (s in .stale) cat("[STALE]   ", s, "\n", sep = "")
    cat("[STALE] If any of these were cited, re-check the citation.\n\n")
}

jaccard <- function(a, b) {
    if (!length(a) || !length(b)) return(0)
    length(intersect(a, b)) / length(union(a, b))
}

lines <- c("# GO/pathway enrichment after redundancy reduction", "",
    sprintf("Terms whose contributing gene sets overlap by Jaccard >= %.2f are", JACCARD_CUT),
    "collapsed into one cluster, represented by its most significant member.",
    "",
    "This is OVERLAP-based clustering on the genes g:Profiler reported per",
    "term, not ontology-graph semantic similarity (REVIGO/rrvgo do the",
    "latter). It merges parent/child chains driven by the same genes -- the",
    "dominant redundancy in this output -- but will not merge semantically",
    "related terms driven by different genes. Report it as such.", "")

for (f in files) {
    tag <- sub("^enrichment_", "", sub("\\.tsv$", "", basename(f)))
    d <- tryCatch(read.delim(f, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                             quote = "", check.names = FALSE),
                  error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) {
        cat("[SKIP] ", basename(f), ": unreadable or empty\n", sep = ""); next
    }
    need <- c("term_name", "p_value")
    if (!all(need %in% names(d))) {
        cat("[SKIP] ", basename(f), ": missing term_name/p_value\n", sep = ""); next
    }
    d <- d[order(d$p_value), , drop = FALSE]

    if ("intersection" %in% names(d)) {
        sets <- strsplit(as.character(d$intersection), ",", fixed = TRUE)
        sets <- lapply(sets, function(x) unique(trimws(x[nzchar(trimws(x))])))
    } else {
        cat("[NOTE] ", basename(f), ": no 'intersection' column -- cannot cluster; passing through\n", sep = "")
        sets <- vector("list", nrow(d))
    }
    have_sets <- any(lengths(sets) > 0)

    keep <- rep(TRUE, nrow(d))
    rep_of <- seq_len(nrow(d))
    if (have_sets) {
        for (i in seq_len(nrow(d))) {
            if (!keep[i]) next
            if (!length(sets[[i]])) next
            j <- i + 1L
            while (j <= nrow(d)) {
                if (keep[j] && length(sets[[j]]) &&
                    jaccard(sets[[i]], sets[[j]]) >= JACCARD_CUT) {
                    keep[j] <- FALSE; rep_of[j] <- i
                }
                j <- j + 1L
            }
        }
    }

    red <- d[keep, , drop = FALSE]
    n_clusters <- nrow(red)
    red$cluster_size <- vapply(which(keep), function(i) sum(rep_of == i), integer(1))
    red$jaccard_cut <- JACCARD_CUT

    out_f <- file.path(OUT, paste0("enrichment_", tag, ".reduced.tsv"))
    write.table(red, out_f, sep = "\t", quote = FALSE, row.names = FALSE)
    cat("[OK] ", tag, ": ", nrow(d), " terms -> ", n_clusters, " clusters -> ",
        basename(out_f), "\n", sep = "")

    lines <- c(lines, sprintf("## %s", tag), "",
        sprintf("%d significant terms collapsed to %d non-redundant clusters.",
                nrow(d), n_clusters), "")
    if (!have_sets) lines <- c(lines, "_(no gene-set column; terms passed through unclustered)_", "")
    top <- head(red, TOP_N)
    cols <- intersect(c("source", "term_name", "p_value", "term_size", "intersection_size", "cluster_size"),
                      names(top))
    lines <- c(lines,
        paste0("| ", paste(cols, collapse = " | "), " |"),
        paste0("|", paste(rep("---", length(cols)), collapse = "|"), "|"))
    for (i in seq_len(nrow(top))) {
        vals <- vapply(cols, function(cc) {
            v <- top[[cc]][i]
            if (is.numeric(v)) { if (cc == "p_value") sprintf("%.2e", v) else format(v) } else as.character(v)
        }, character(1))
        lines <- c(lines, paste0("| ", paste(vals, collapse = " | "), " |"))
    }
    lines <- c(lines, "")
}

writeLines(lines, file.path(OUT, "enrichment_reduced_SUMMARY.md"))
cat("\nSummary: ", file.path(OUT, "enrichment_reduced_SUMMARY.md"), "\n", sep = "")

present_tags <- vapply(files, function(f) sub("^enrichment_", "", sub("\\.tsv$", "", basename(f))),
                        character(1))
missing_tags <- setdiff(EXPECTED_TAGS, present_tags)

if (length(missing_tags) > 0) {
    zero_lines <- c("", "---", "",
        "## Combinations with 0 significant terms (no output file)", "",
        "These were tested (per the upstream scripts' own REF x ARM x MINLEN loop)",
        "but gost() returned nothing, so no enrichment_*.tsv was written. Listed",
        "explicitly here so a 0-term result cannot be mistaken for 'not run'.", "",
        "Small-query lncRNA SEXLINKED zeros are expected to be underpowered (see",
        "lncrna_autosomal_enrichment.sh's own caveat) and are not the same kind of",
        "finding as a 0-term AUTOSOMAL/mRNA result from a well-powered query --",
        "read query size (from the run log, not reproduced here) before treating any",
        "row below as informative.", "",
        "| tag |", "|---|")
    for (t in sort(missing_tags)) zero_lines <- c(zero_lines, paste0("| ", t, " |"))
    write(zero_lines, file.path(OUT, "enrichment_reduced_SUMMARY.md"), append = TRUE)
    cat("\n[NOTE] ", length(missing_tags), " expected combination(s) had 0 significant terms",
        " (no file) -- listed in the summary, not omitted:\n", sep = "")
    for (t in sort(missing_tags)) cat("  ", t, "\n", sep = "")
} else {
    cat("\n[NOTE] Every expected combination produced at least one significant term.\n")
}

cat("\n(", length(present_tags), " file(s) processed, ", length(missing_tags),
    " expected combination(s) had zero terms, out of ", length(EXPECTED_TAGS),
    " total expected.)\n", sep = "")
