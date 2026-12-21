#!/usr/bin/env Rscript
# mrna_cross_reference_reproducibility.R - agreement between the two references on DE mRNA genes: Fisher's exact
# test on the shared tested genes, Jaccard, Spearman of shrunken log2FC, direction agreement. Table S23.

RES  <- file.path(Sys.getenv("PROJECT_DIR"), "results")
REFD <- file.path(Sys.getenv("PROJECT_DIR"), "reference")
OUT  <- "qc_report"
dir.create(OUT, showWarnings = FALSE)

REFS <- c("brahmanY", "ARSUCD2")
MLS  <- c("200", "100")
if (nzchar(Sys.getenv("RES_ROOT"))) RES <- Sys.getenv("RES_ROOT")
if (nzchar(Sys.getenv("OUT_DIR")))  OUT <- Sys.getenv("OUT_DIR")
MAP_MSTRG <- Sys.getenv("MAP_MSTRG", "1") == "1"
add_mstrg <- function(t2g, ref, ml) {
    if (!MAP_MSTRG || is.null(t2g)) return(t2g)
    l <- readLines(file.path(RES, "05b_gffcompare", ref, paste0("minlen", ml), "gffcmp.annotated.gtf"))
    l <- l[grepl("\ttranscript\t", l) & grepl('transcript_id "MSTRG', l, fixed = TRUE) & grepl('cmp_ref "', l, fixed = TRUE)]
    tid <- sub('.*transcript_id "([^"]+)".*', "\\1", l); cref <- sub('.*cmp_ref "([^"]+)".*', "\\1", l)
    g <- t2g$gene[match(cref, t2g$transcript_id)]
    ok <- !is.na(g)
    rbind(t2g, data.frame(transcript_id = tid[ok], gene = g[ok], stringsAsFactors = FALSE))
}

msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")

gtf_t2g <- function(gtf_path) {
    if (!file.exists(gtf_path)) return(NULL)
    con <- file(gtf_path, "r"); on.exit(close(con))
    tid <- character(0); gene <- character(0)
    attr_name <- NULL
    repeat {
        lines <- readLines(con, n = 20000)
        if (length(lines) == 0) break
        lines <- lines[!startsWith(lines, "#")]
        if (!length(lines)) next
        if (is.null(attr_name)) {
            for (cand in c("gene_name", "gene")) {
                if (any(grepl(paste0(cand, ' "'), lines, fixed = TRUE))) { attr_name <- cand; break }
            }
            if (is.null(attr_name)) next
        }
        m_tid  <- regexpr('transcript_id "[^"]+"', lines)
        m_gene <- regexpr(paste0(attr_name, ' "[^"]+"'), lines)
        ok <- (m_tid > 0) & (m_gene > 0)
        if (any(ok)) {
            sub_lines <- lines[ok]
            tm <- regmatches(sub_lines, regexpr('transcript_id "[^"]+"', sub_lines))
            gm <- regmatches(sub_lines, regexpr(paste0(attr_name, ' "[^"]+"'), sub_lines))
        } else {
            tm <- character(0); gm <- character(0)
        }
        ok <- nzchar(tm) & nzchar(gm)
        if (any(ok)) {
            tid  <- c(tid,  sub('^transcript_id "', "", sub('"$', "", tm[ok])))
            gene <- c(gene, sub(paste0('^', attr_name, ' "'), "", sub('"$', "", gm[ok])))
        }
    }
    if (!length(tid)) return(NULL)
    d <- data.frame(transcript_id = tid, gene = gene, stringsAsFactors = FALSE)
    d[!duplicated(d$transcript_id), ]
}

read_gene_level_de <- function(de_path, t2g) {
    if (!file.exists(de_path) || is.null(t2g)) return(NULL)
    d <- tryCatch(read.delim(de_path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = ""),
                  error = function(e) NULL)
    if (is.null(d)) return(NULL)
    need <- c("transcript_id", "padj", "log2FoldChange_shrunk")
    if (!all(need %in% names(d))) return(NULL)
    m <- merge(d[, need], t2g, by = "transcript_id")
    m <- m[!is.na(m$padj), ]
    if (!nrow(m)) return(NULL)
    m <- m[order(m$padj), ]
    m[!duplicated(m$gene), c("gene", "padj", "log2FoldChange_shrunk")]
}

summary_rows <- list()
perGene_rows <- list()
lines <- c("# mRNA cross-reference reproducibility (brahmanY vs. ARSUCD2)", "",
    "Gene-level DE agreement between the two independent reference genomes,",
    "matched by gene symbol (transcript IDs are assembly-specific and not",
    "comparable). Compared only within the same length threshold.", "")

for (ml in MLS) {
    msg("=== minlen", ml, " ===")
    t2g <- setNames(lapply(REFS, function(r) add_mstrg(gtf_t2g(file.path(REFD, r, "annotation_stringtie.gtf")), r, ml)), REFS)
    if (any(vapply(t2g, is.null, logical(1)))) { msg("  [SKIP] GTF map failed for one reference"); next }

    de <- setNames(lapply(REFS, function(r)
        read_gene_level_de(file.path(RES, "07_DE", r, "mRNA", paste0("minlen", ml), "results", "Y_vs_X.tsv"), t2g[[r]])),
        REFS)
    if (any(vapply(de, is.null, logical(1)))) { msg("  [SKIP] DE table missing/unreadable for one reference"); next }

    probe_ok <- all(vapply(de, function(x) "TSNARE1" %in% x$gene, logical(1)))
    if (!probe_ok) { msg("  [ABORT] probe gene TSNARE1 not found in one reference's gene-level DE table"); next }
    msg("  probe passed: TSNARE1 resolved in both references' gene-level DE tables")

    a <- de[[1]]; b <- de[[2]]
    m <- merge(a, b, by = "gene", suffixes = paste0("_", REFS))
    n_shared_tested <- nrow(m)
    msg("  shared tested background: ", n_shared_tested, " genes")

    padj_a <- m[[paste0("padj_", REFS[1])]]; padj_b <- m[[paste0("padj_", REFS[2])]]
    lfc_a  <- m[[paste0("log2FoldChange_shrunk_", REFS[1])]]
    lfc_b  <- m[[paste0("log2FoldChange_shrunk_", REFS[2])]]

    de_a <- padj_a < 0.05; de_b <- padj_b < 0.05
    n_de_a <- sum(de_a); n_de_b <- sum(de_b); n_both <- sum(de_a & de_b)
    n_union <- sum(de_a | de_b)
    jaccard <- if (n_union > 0) n_both / n_union else NA
    n_de_all_a <- sum(a$padj < 0.05); n_de_all_b <- sum(b$padj < 0.05)
    jaccard_all <- n_both / (n_de_all_a + n_de_all_b - n_both)

    ft <- fisher.test(matrix(c(sum(de_a & de_b), sum(de_a & !de_b),
                                sum(!de_a & de_b), sum(!de_a & !de_b)), nrow = 2))

    ok_lfc <- !is.na(lfc_a) & !is.na(lfc_b)
    cor_p <- if (sum(ok_lfc) > 2) cor.test(lfc_a[ok_lfc], lfc_b[ok_lfc], method = "pearson") else NULL
    cor_s <- if (sum(ok_lfc) > 2) cor.test(lfc_a[ok_lfc], lfc_b[ok_lfc], method = "spearman") else NULL

    both_idx <- de_a & de_b
    n_concordant_dir <- sum(sign(lfc_a[both_idx]) == sign(lfc_b[both_idx]), na.rm = TRUE)

    only_a_ids <- setdiff(a$gene[a$padj < 0.05], m$gene)
    only_b_ids <- setdiff(b$gene[b$padj < 0.05], m$gene)

    msg("  DE_", REFS[1], "=", n_de_a, " DE_", REFS[2], "=", n_de_b,
        " both=", n_both, " Jaccard=", round(jaccard, 3),
        " Fisher OR=", round(ft$estimate, 2), " p=", format(ft$p.value, digits = 3))
    if (!is.null(cor_p)) msg("  LFC correlation (n=", sum(ok_lfc), "): Pearson r=",
                              round(cor_p$estimate, 3), " Spearman rho=", round(cor_s$estimate, 3))
    msg("  direction-concordant among DE-in-both: ", n_concordant_dir, "/", n_both)
    msg("  DE-only-in-", REFS[1], " (untestable in ", REFS[2], "): ", length(only_a_ids),
        " | DE-only-in-", REFS[2], " (untestable in ", REFS[1], "): ", length(only_b_ids))

    summary_rows[[ml]] <- data.frame(
        minlen = ml, n_shared_tested_background = n_shared_tested,
        n_DE_ref1 = n_de_a, n_DE_ref2 = n_de_b, n_DE_both = n_both,
        n_DE_ref1_all = n_de_all_a, n_DE_ref2_all = n_de_all_b, jaccard_all_DE = round(jaccard_all, 4),
        jaccard_shared_tested = round(jaccard, 4), fisher_OR = round(unname(ft$estimate), 3),
        fisher_p = ft$p.value,
        pearson_r = if (!is.null(cor_p)) round(unname(cor_p$estimate), 4) else NA,
        spearman_rho = if (!is.null(cor_s)) round(unname(cor_s$estimate), 4) else NA,
        n_lfc_compared = sum(ok_lfc),
        n_direction_concordant = n_concordant_dir,
        n_DE_only_ref1_untestable_ref2 = length(only_a_ids),
        n_DE_only_ref2_untestable_ref1 = length(only_b_ids),
        stringsAsFactors = FALSE)

    m$minlen <- ml
    perGene_rows[[ml]] <- m

    lines <- c(lines, sprintf("## minlen%s", ml), "",
        sprintf("Shared tested background: %d genes (non-NA padj in both references).", n_shared_tested),
        sprintf("DE in %s: %d | DE in %s: %d | DE in both: %d | Jaccard: %.3f",
                REFS[1], n_de_a, REFS[2], n_de_b, n_both, jaccard),
        sprintf("Fisher's exact test (overlap vs. shared background): OR=%.2f, p=%s",
                unname(ft$estimate), format(ft$p.value, digits = 3, scientific = TRUE)),
        if (!is.null(cor_p)) sprintf("Shrunken log2FC correlation (n=%d genes, all shared-tested): Pearson r=%.3f, Spearman rho=%.3f",
                sum(ok_lfc), unname(cor_p$estimate), unname(cor_s$estimate)) else "LFC correlation: insufficient data",
        sprintf("Direction-concordant among the %d genes DE in both: %d (%.1f%%)",
                n_both, n_concordant_dir, if (n_both > 0) 100 * n_concordant_dir / n_both else NA),
        sprintf("DE only in %s (gene not testable -- non-NA padj -- in %s): %d genes",
                REFS[1], REFS[2], length(only_a_ids)),
        sprintf("DE only in %s (gene not testable in %s): %d genes",
                REFS[2], REFS[1], length(only_b_ids)),
        "")
}

if (length(summary_rows)) {
    write.table(do.call(rbind, summary_rows), file.path(OUT, "mrna_reproducibility_summary.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
}
if (length(perGene_rows)) {
    write.table(do.call(rbind, perGene_rows), file.path(OUT, "mrna_reproducibility_per_gene.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    lines <- c(lines, "---", "",
        "Per-gene table (`mrna_reproducibility_per_gene.tsv`) has both references'",
        "padj and shrunken log2FC per shared-tested gene -- suitable for a",
        "scatter plot (log2FC_ref1 vs log2FC_ref2, colored by DE-in-both).")
}
writeLines(lines, file.path(OUT, "mrna_reproducibility.md"))
cat("\nSummary: ", file.path(OUT, "mrna_reproducibility.md"), "\n", sep = "")
