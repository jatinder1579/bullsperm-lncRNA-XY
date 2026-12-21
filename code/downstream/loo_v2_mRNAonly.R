#!/usr/bin/env Rscript
# loo_v2_mRNAonly.R - mRNA Y_vs_X DESeq2 without library SRR24754570 (the other 8 libraries, all three
# conditions, design ~condition).
# Usage: Rscript loo_v2_mRNAonly.R <REF_NAME> <MINLEN>

suppressPackageStartupMessages({
    required <- c("DESeq2", "ashr")
    missing  <- required[!sapply(required, requireNamespace, quietly = TRUE)]
    if (length(missing) > 0) {
        stop("Missing R packages: ", paste(missing, collapse = ", "),
             "\nInstall with: BiocManager::install(c('DESeq2','ashr'))")
    }
    library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
    stop("Usage: Rscript loo_srr24754570_sensitivity_v2.R <brahmanY|ARSUCD2> <100|200>")
}
REF    <- args[1]
MINLEN <- args[2]
DROP   <- "SRR24754570"
PADJ_STRICT  <- 0.05
PADJ_LENIENT <- 0.10

EXPECTED <- list("brahmanY_100" = 23090, "brahmanY_200" = 23030,
                 "ARSUCD2_100"  = 25588, "ARSUCD2_200"  = 25594)

tag <- paste0(REF, "_mRNA_minlen", MINLEN)
counts_file <- paste0("raw_counts_mRNA_", tag, ".tsv")
sheet_file  <- paste0("samplesheet_", tag, ".tsv")
orig_file   <- paste0("Y_vs_X_", tag, ".tsv")

for (f in c(counts_file, sheet_file, orig_file)) {
    if (!file.exists(f)) stop("Expected input not found: ", f,
                              " - run from the sensitivity_inputs directory.")
}

cat("============================================================\n")
cat("Leave-one-out sensitivity v2:", REF, "mRNA minlen", MINLEN, "\n")
cat("Dropping:", DROP, "- ALL other libraries retained\n")
cat("============================================================\n")

counts <- read.table(counts_file, header = TRUE, row.names = 1,
                     sep = "\t", check.names = FALSE)
sheet  <- read.table(sheet_file, header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE)
rownames(sheet) <- sheet$sample
stopifnot(all(colnames(counts) %in% rownames(sheet)))

counts <- as.matrix(round(counts)); mode(counts) <- "integer"

keep_samples <- setdiff(colnames(counts), DROP)
if (length(keep_samples) != ncol(counts) - 1) {
    stop("Expected to drop exactly one library; check that ", DROP,
         " is a column in ", counts_file)
}
sheet_sub  <- sheet[keep_samples, , drop = FALSE]
counts_sub <- counts[, keep_samples, drop = FALSE]

cat("Libraries retained (", nrow(sheet_sub), " of ", ncol(counts), "):\n", sep = "")
print(table(sheet_sub$condition))

sheet_sub$condition <- factor(sheet_sub$condition,
                              levels = c("unsorted", "X_sperm", "Y_sperm"))
sheet_sub$condition <- droplevels(sheet_sub$condition)

dds <- DESeqDataSetFromMatrix(countData = counts_sub,
                              colData   = sheet_sub,
                              design    = ~condition)

cat("Initial transcripts:", nrow(dds), "\n")
keep_lo <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep_lo, ]
n_filt <- nrow(dds)
cat("After low-count filter (>=10 counts in >=3 samples):", n_filt, "\n")

exp_n <- EXPECTED[[paste0(REF, "_", MINLEN)]]
cat("  (primary analysis retained", exp_n, "- difference:",
    n_filt - exp_n, ")\n")
if (abs(n_filt - exp_n) > 0.10 * exp_n) {
    cat("\n*** WARNING: post-filter count differs from the primary analysis by >10%.\n")
    cat("*** This is the failure mode that invalidated v1. Investigate\n")
    cat("*** before using these results.\n\n")
}

dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "Y_sperm", "X_sperm"),
               alpha = PADJ_STRICT)
res_shrunk <- lfcShrink(dds, contrast = c("condition", "Y_sperm", "X_sperm"),
                        res = res, type = "ashr", quiet = TRUE)

res_df <- as.data.frame(res)
res_df$log2FoldChange_shrunk <- res_shrunk$log2FoldChange
res_df$lfcSE_shrunk          <- res_shrunk$lfcSE
res_df$transcript_id         <- rownames(res_df)
res_df <- res_df[, c("transcript_id","baseMean","log2FoldChange","lfcSE",
                     "log2FoldChange_shrunk","lfcSE_shrunk","stat",
                     "pvalue","padj")]

n_strict <- sum(res_df$padj < PADJ_STRICT, na.rm = TRUE)
up   <- sum(res_df$padj < PADJ_STRICT & res_df$log2FoldChange > 0, na.rm = TRUE)
down <- sum(res_df$padj < PADJ_STRICT & res_df$log2FoldChange < 0, na.rm = TRUE)

cat("\n--- Leave-one-out result (v2) ---\n")
cat("Total tested:", nrow(res_df), "\n")
cat("padj <", PADJ_STRICT, ":", n_strict, "(up", up, ", down", down, ")\n")
cat("padj <", PADJ_LENIENT, ":", sum(res_df$padj < PADJ_LENIENT, na.rm = TRUE), "\n")
if (n_strict > 0) cat("Percent down in Y_sperm:",
                      sprintf("%.1f%%\n", 100 * down / n_strict))

out_file <- paste0("Y_vs_X_", tag, "_LOOv2_drop570.tsv")
write.table(res_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten:", out_file, "\n")

orig <- read.table(orig_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
orig_sig <- orig$transcript_id[!is.na(orig$padj) & orig$padj < PADJ_STRICT]
loo_sig  <- res_df$transcript_id[!is.na(res_df$padj) & res_df$padj < PADJ_STRICT]

both      <- intersect(orig_sig, loo_sig)
union_n   <- length(union(orig_sig, loo_sig))
orig_down <- sum(!is.na(orig$padj) & orig$padj < PADJ_STRICT &
                 orig$log2FoldChange < 0)

cat("\n--- Comparison to primary (all 9 libraries) ---\n")
cat("Primary padj<0.05:      ", length(orig_sig),
    sprintf(" (%.1f%% down in Y_sperm)\n", 100 * orig_down / length(orig_sig)))
cat("Leave-one-out padj<0.05:", length(loo_sig),
    sprintf(" (%.1f%% down in Y_sperm)\n", 100 * down / max(n_strict, 1)))
cat("Called DE in both:      ", length(both),
    sprintf(" (%.1f%% of primary)\n", 100 * length(both) / length(orig_sig)))
cat("Jaccard overlap:        ",
    sprintf("%.1f%%\n", 100 * length(both) / union_n))

testable <- sum(orig_sig %in% res_df$transcript_id)
cat("Primary DE transcripts present in LOO tested set:", testable, "of",
    length(orig_sig),
    sprintf(" (%.1f%%)\n", 100 * testable / length(orig_sig)))
cat("  (v1's low overlap was driven largely by this dropping well below 100%)\n")

if (length(both) > 0) {
    m_orig <- orig[match(both, orig$transcript_id), ]
    m_loo  <- res_df[match(both, res_df$transcript_id), ]
    conc <- sum(sign(m_orig$log2FoldChange) == sign(m_loo$log2FoldChange))
    cat("Direction-concordant among shared DE:", conc, "/", length(both),
        sprintf(" (%.1f%%)\n", 100 * conc / length(both)))
}
cat("============================================================\n")
