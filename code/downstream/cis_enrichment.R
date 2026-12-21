#!/usr/bin/env Rscript
# cis_enrichment.R - g:Profiler enrichment (organism btaurus) of the cis-partner genes of DE lncRNAs, against
# the partner genes of all tested lncRNAs of the same arm. Run from PROJECT_DIR after cis_gene_join.sh.

if (!requireNamespace("gprofiler2", quietly = TRUE)) {
    stop("Package 'gprofiler2' is required. Install with:\n",
         '  install.packages("gprofiler2", repos="https://cloud.r-project.org")')
}
suppressMessages(library(gprofiler2))

OUT_DIR <- "qc_report"
dir.create(OUT_DIR, showWarnings = FALSE)

RES <- file.path(Sys.getenv("PROJECT_DIR"), "results")

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", ..., "\n", sep = "")

REFS <- c("brahmanY", "ARSUCD2")
ARMS <- c("multi", "mono")
MLS  <- c("200", "100")

summary_lines <- c(
    "# Cis-gene GO/pathway enrichment - DE lncRNAs (Y_vs_X, padj<0.05)",
    "",
    "Query: unique cis partner genes of DE lncRNAs (FEELnc isBest==1, within",
    "100 kb). Background: unique partner genes across ALL classified lncRNAs",
    "in THIS ARM's classifier table only (not unioned with the other arm --",
    "see header for why). Organism: Bos taurus (g:Profiler 'btaurus').",
    "Sources: GO:BP, GO:CC, GO:MF, KEGG, REAC. FDR-corrected, threshold 0.05.",
    "",
    "~35-37% of partner gene IDs are NCBI 'LOC' (uncharacterized) placeholders",
    "and may lack GO/pathway annotation entirely -- this is expected, not an",
    "error. This tests enrichment among DE lncRNAs' nearest reference genes",
    "(a cis-proximity hypothesis), not the lncRNAs' own function.",
    ""
)

read_unique_col <- function(path, col) {
    if (!file.exists(path) || file.info(path)$size == 0) return(character(0))
    d <- tryCatch(read.delim(path, header = FALSE, sep = "\t",
                              stringsAsFactors = FALSE, quote = ""),
                  error = function(e) NULL)
    if (is.null(d) || ncol(d) < col) return(character(0))
    v <- unique(d[[col]])
    v[v != "" & !is.na(v)]
}

UNION_BG <- isTRUE(as.logical(Sys.getenv("UNION_BG", "FALSE")))
if (UNION_BG) {
    cat("[NOTE] UNION_BG=TRUE -- using the OLD multi+mono unioned background.\n")
    cat("       Results are not comparable to the arm-specific default and will\n")
    cat("       be written to *_bgunion.tsv so they are kept apart.\n")
}

read_classifier_partners <- function(f) {
    if (!file.exists(f)) return(character(0))
    d <- tryCatch(read.delim(f, header = TRUE, sep = "\t",
                              stringsAsFactors = FALSE, quote = ""),
                  error = function(e) NULL)
    if (is.null(d)) return(character(0))
    expected <- c("isBest", "lncRNA_gene", "lncRNA_transcript",
                  "partnerRNA_gene", "partnerRNA_transcript",
                  "direction", "type", "distance", "subtype", "location")
    if (!identical(names(d)[seq_along(expected)], expected)) {
        cat("[WARN] unexpected classifier header in ", f, " -- skipping\n")
        return(character(0))
    }
    g <- unique(d$partnerRNA_gene[d$isBest == 1])
    g[g != "" & !is.na(g)]
}

classifier_path <- function(ref, arm, ml) {
    if (arm == "multi") {
        file.path(RES, "06_feelnc", ref, paste0("minlen", ml),
                  "comparison", "lncRNA_intersection.classifier.txt")
    } else {
        file.path(RES, "mono_arm", ref, "06_feelnc", paste0("minlen", ml),
                  "comparison", "lncRNA_intersection.classifier.txt")
    }
}

build_background_arm <- function(ref, arm, ml) {
    read_classifier_partners(classifier_path(ref, arm, ml))
}

build_background_union <- function(ref, ml) {
    genes <- character(0)
    for (arm in c("multi", "mono")) {
        genes <- union(genes, read_classifier_partners(classifier_path(ref, arm, ml)))
    }
    genes
}

results_all <- list()

for (ref in REFS) {
    for (ml in MLS) {
        for (arm in ARMS) {
            bg <- if (UNION_BG) build_background_union(ref, ml) else build_background_arm(ref, arm, ml)
            bg_mode <- if (UNION_BG) "union" else "arm"

            cis_file <- file.path(OUT_DIR, paste0(".cis_", ref, "_", arm, "_", ml, ".tsv"))
            query <- read_unique_col(cis_file, 2)

            tag <- paste(ref, arm, paste0("min", ml), sep = "_")
            if (length(query) == 0) {
                msg("[SKIP] ", tag, ": no query genes (missing file or empty cis set)")
                summary_lines <- c(summary_lines,
                    paste0("## ", ref, " -- ", arm, "-exonic -- minlen", ml),
                    "", "_No query genes available -- skipped._", "")
                next
            }
            if (length(bg) == 0) {
                msg("[SKIP] ", tag, ": no background genes (", bg_mode, ") for this ref/arm/track")
                next
            }

            msg("[BG] ", tag, ": ", length(bg), " unique partner genes (", bg_mode, "-specific background)")
            msg("[QUERY] ", tag, ": ", length(query), " unique cis partner genes of DE lncRNAs")

            gostres <- tryCatch(
                gost(query = query, organism = "btaurus", custom_bg = bg,
                     sources = c("GO:BP", "GO:CC", "GO:MF", "KEGG", "REAC"),
                     correction_method = "fdr", user_threshold = 0.05,
                     evcodes = TRUE),
                error = function(e) {
                    cat("[ERROR] gost() failed for ", tag, ": ", conditionMessage(e), "\n")
                    NULL
                }
            )

            out_tsv <- file.path(OUT_DIR, paste0("enrichment_", tag, "_bg", bg_mode, ".tsv"))
            summary_lines <- c(summary_lines, paste0("## ", ref, " -- ", arm, "-exonic -- minlen", ml), "")
            summary_lines <- c(summary_lines,
                paste0("Background: ", bg_mode, "-specific | Query genes: ", length(query),
                       " | Background genes: ", length(bg)))

            if (is.null(gostres) || is.null(gostres$result) || nrow(gostres$result) == 0) {
                msg("[RESULT] ", tag, ": 0 significant terms (or query call failed)")
                summary_lines <- c(summary_lines, "", "_No significant terms (FDR<0.05)._", "")
                next
            }

            r <- gostres$result[order(gostres$result$p_value), ]
            lc <- vapply(r, is.list, logical(1))
            if (any(lc)) r[lc] <- lapply(r[lc], function(x) vapply(x, function(e) paste(unlist(e), collapse=","), character(1)))
            write.table(r, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
            results_all[[tag]] <- r

            msg("[RESULT] ", tag, ": ", nrow(r), " significant terms (FDR<0.05) -> ", out_tsv)

            top <- head(r[, c("source", "term_name", "p_value", "term_size", "intersection_size")], 10)
            summary_lines <- c(summary_lines, "",
                paste0(nrow(r), " significant terms. Top ", nrow(top), " by p-value:"), "",
                "| source | term | p_value | term_size | overlap |",
                "|---|---|---|---|---|")
            for (i in seq_len(nrow(top))) {
                summary_lines <- c(summary_lines, sprintf("| %s | %s | %.2e | %d | %d |",
                    top$source[i], top$term_name[i], top$p_value[i],
                    top$term_size[i], top$intersection_size[i]))
            }
            summary_lines <- c(summary_lines, "")
        }
    }
}

writeLines(summary_lines, file.path(OUT_DIR, "enrichment_SUMMARY.md"))
cat("\n============================================================\n")
cat(" Done.\n")
cat(" Per-combination tables : qc_report/enrichment_<ref>_<arm>_min<N>_bg<mode>.tsv\n")
cat(" Combined summary       : qc_report/enrichment_SUMMARY.md\n")
cat(" Combinations with >=1 significant term: ", length(results_all), " / 8\n")
cat("============================================================\n")
