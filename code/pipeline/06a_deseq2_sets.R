#!/usr/bin/env Rscript
# 06a_deseq2_sets.R - DESeq2 for the annotated sets: SET_MODE=mRNA (assembled transcripts matching an annotated
# mRNA, gffcompare class =, c or m) or SET_MODE=knownlnc (matching an annotated lncRNA).
# Design ~condition. Contrasts: Y_vs_X, X_vs_unsorted, Y_vs_unsorted; sorted_vs_unsorted in a second model.
# Pre-filter >= 10 counts in >= 3 libraries (mRNA) or >= 5 in >= 2 (known lncRNA); LFC shrinkage with ashr.

suppressPackageStartupMessages({
    required <- c("tximport", "DESeq2", "ggplot2", "pheatmap",
                  "RColorBrewer", "ggrepel")
    missing  <- required[!sapply(required, requireNamespace, quietly = TRUE)]
    if (length(missing) > 0) {
        stop("Missing R packages: ", paste(missing, collapse = ", "),
             "\nInstall with:\n",
             "  BiocManager::install(c('tximport', 'DESeq2'))\n",
             "  install.packages(c('ggplot2', 'pheatmap', 'RColorBrewer', 'ggrepel'))")
    }
    for (pkg in required) library(pkg, character.only = TRUE)
})

.gete <- function(k, d) { v <- Sys.getenv(k); if (nzchar(v)) v else d }
MINLEN        <- .gete("MINLEN", "200")
ASM_BASE      <- .gete("ASSEMBLY_DIR", file.path(Sys.getenv("PROJECT_DIR"), "results/05_assembly/brahmanY"))
GFF_BASE      <- .gete("GFFCMP_DIR",   file.path(Sys.getenv("PROJECT_DIR"), "results/05b_gffcompare/brahmanY"))

ASSEMBLY_DIR  <- file.path(ASM_BASE, paste0("minlen", MINLEN))
GFFCMP_GTF    <- file.path(GFF_BASE, paste0("minlen", MINLEN), "gffcmp.annotated.gtf")
SAMPLESHEET   <- .gete("SAMPLE_SHEET", file.path(Sys.getenv("PROJECT_DIR"), "code/pipeline/sample_sheet.tsv"))

SET_MODE  <- .gete("SET_MODE", "legacy")
if (!SET_MODE %in% c("legacy", "mRNA", "knownlnc")) stop("SET_MODE must be legacy, mRNA or knownlnc")
REF_GTF   <- .gete("REF_GTF", "")
SET_LABEL <- if (SET_MODE == "knownlnc") "knownlncRNA" else "mRNA"
TARGET_BIOTYPE <- switch(SET_MODE, mRNA = "mRNA", knownlnc = "lnc_RNA", legacy = NA_character_)
MIN_COUNT   <- as.integer(.gete("MIN_COUNT",   if (SET_MODE == "knownlnc") "5" else "10"))
MIN_SAMPLES <- as.integer(.gete("MIN_SAMPLES", if (SET_MODE == "knownlnc") "2" else "3"))

OUT_DIR       <- file.path(.gete("DE_DIR", file.path(Sys.getenv("PROJECT_DIR"), "results/07_DE/brahmanY")),
                           SET_LABEL, paste0("minlen", MINLEN))
LOG_DIR       <- .gete("LOG_DIR", file.path(Sys.getenv("PROJECT_DIR"), "logs"))

MRNA_CODES    <- c("=", "c", "m")

PADJ_STRICT   <- 0.05
PADJ_LENIENT  <- 0.10
LFC_THRESHOLD <- 1.0
TOP_N_HEATMAP <- 50

CONTRASTS <- list(
    list(name = "Y_vs_X",        num = "Y_sperm",  den = "X_sperm"),
    list(name = "X_vs_unsorted", num = "X_sperm",  den = "unsorted"),
    list(name = "Y_vs_unsorted", num = "Y_sperm",  den = "unsorted")
)

if (!requireNamespace("ashr", quietly = TRUE)) {
    stop("Package 'ashr' is required for shrunken log2FoldChange estimates ",
         "(lfcShrink type='ashr'). Install with: install.packages('ashr')")
}

dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(LOG_DIR,
                     paste0("deseq2_", SET_LABEL, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
log_con  <- file(LOG_FILE, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "[INFO]", ..., "\n")

msg("============================================================")
msg(paste0("Stage 6a-", MINLEN, ": DESeq2 differential expression - mRNA arm"))
msg("Assembly:       ", ASSEMBLY_DIR)
msg("gffcompare GTF: ", GFFCMP_GTF)
msg("Sample sheet:   ", SAMPLESHEET)
msg("Output dir:     ", OUT_DIR)
msg("mRNA classes:   ", paste(MRNA_CODES, collapse = ", "))
msg("padj strict:    ", PADJ_STRICT, " | lenient: ", PADJ_LENIENT)
msg("============================================================")

for (sub in c("inputs", "normalized", "results", "significant", "plots")) {
    dir.create(file.path(OUT_DIR, sub), recursive = TRUE, showWarnings = FALSE)
}

msg("Loading sample sheet ...")
all_lines <- readLines(SAMPLESHEET)
all_lines <- all_lines[nzchar(trimws(all_lines))]
hdr_idx <- which(grepl("ACCESSION", all_lines, ignore.case = TRUE))[1]
if (is.na(hdr_idx)) {
    stop("Could not find header line containing 'ACCESSION' in ", SAMPLESHEET)
}
header_raw <- sub("^#\\s*", "", all_lines[hdr_idx])
header_cols <- strsplit(header_raw, "\\s+")[[1]]
data_lines <- all_lines[(hdr_idx + 1):length(all_lines)]
data_lines <- data_lines[!grepl("^\\s*#", data_lines)]
samples <- read.table(text = paste(data_lines, collapse = "\n"),
                      header = FALSE, sep = "",
                      col.names = header_cols,
                      stringsAsFactors = FALSE)
names(samples) <- tolower(names(samples))
if ("accession" %in% names(samples)) names(samples)[names(samples) == "accession"] <- "sample"
stopifnot(all(c("sample", "condition") %in% colnames(samples)))
samples$condition <- factor(samples$condition,
                            levels = c("unsorted", "X_sperm", "Y_sperm"))
rownames(samples) <- samples$sample
print(samples)

write.table(samples,
            file = file.path(OUT_DIR, "inputs", "samplesheet.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

msg("Reading class codes from gffcompare GTF ...")
ann_lines <- readLines(GFFCMP_GTF)
ann_lines <- ann_lines[grepl("\ttranscript\t", ann_lines)]
msg("  Transcript lines in annotated GTF: ", length(ann_lines))

get_attr <- function(lines, key) {
    pattern <- paste0(key, ' "([^"]+)"')
    matches <- regmatches(lines, regexec(pattern, lines))
    sapply(matches, function(m) if (length(m) >= 2) m[2] else NA_character_)
}
tx_ids       <- get_attr(ann_lines, "transcript_id")
class_codes  <- get_attr(ann_lines, "class_code")

msg("  Class code distribution:")
print(table(class_codes, useNA = "ifany"))

mrna_ids <- tx_ids[class_codes %in% MRNA_CODES & !is.na(tx_ids)]
if (SET_MODE != "legacy") {
    if (!nzchar(REF_GTF) || !file.exists(REF_GTF)) stop("SET_MODE=", SET_MODE, " needs REF_GTF (reference annotation)")
    cmp_refs  <- get_attr(ann_lines, "cmp_ref")
    ref_lines <- readLines(REF_GTF)
    ref_lines <- ref_lines[grepl("\ttranscript\t", ref_lines)]
    ref_bt    <- setNames(get_attr(ref_lines, "transcript_biotype"), get_attr(ref_lines, "transcript_id"))
    sel <- class_codes %in% MRNA_CODES & !is.na(tx_ids)
    bt  <- unname(ref_bt[cmp_refs[sel]])
    bt[is.na(bt)] <- "unmapped"
    bt_summary <- as.data.frame(table(matched_reference_biotype = bt), stringsAsFactors = FALSE)
    write.table(bt_summary, file.path(OUT_DIR, "inputs", "classcode_eqcm_by_reference_biotype.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    msg("  Classes =,c,m by matched reference biotype:")
    print(bt_summary)
    mrna_ids <- tx_ids[sel][bt == TARGET_BIOTYPE]
    msg("  SET_MODE=", SET_MODE, ": kept biotype '", TARGET_BIOTYPE, "'")
}
mrna_ids <- unique(mrna_ids)
msg("  mRNA transcripts selected (codes ",
    paste(MRNA_CODES, collapse = "+"), "): ", length(mrna_ids))

writeLines(mrna_ids, file.path(OUT_DIR, "inputs", paste0(SET_LABEL, "_transcript_ids.txt")))
if (SET_MODE != "legacy") {
    ex_lines <- readLines(GFFCMP_GTF)
    ex_lines <- ex_lines[grepl("\texon\t", ex_lines)]
    ex_tab   <- table(get_attr(ex_lines, "transcript_id"))
    n_ex     <- as.integer(ex_tab[mrna_ids]); n_ex[is.na(n_ex)] <- 0L
    write.table(data.frame(transcript_id = mrna_ids, n_exons = n_ex,
                           structure = ifelse(n_ex == 1, "monoexonic", "multiexonic")),
                file.path(OUT_DIR, "inputs", paste0(SET_LABEL, "_exon_structure.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
}

if (length(mrna_ids) == 0) {
    stop("No mRNA transcripts extracted - check class codes in ", GFFCMP_GTF)
}

msg("Loading per-sample expression with tximport (StringTie .ctab files) ...")

files <- file.path(ASSEMBLY_DIR, paste0(samples$sample, "_requant"), "t_data.ctab")
names(files) <- samples$sample
missing_files <- files[!file.exists(files)]
if (length(missing_files) > 0) {
    stop("Missing .ctab files for samples:\n",
         paste(names(missing_files), collapse = "\n"))
}

t_data_first <- read.table(files[1], header = TRUE, sep = "\t",
                           stringsAsFactors = FALSE)
tx2gene <- data.frame(TXNAME = t_data_first$t_name,
                      GENEID = t_data_first$t_name)

msg("  Importing counts via tximport (type='stringtie') ...")
# transcript counts from the StringTie t_data.ctab tables
txi <- tximport(files, type = "stringtie", tx2gene = tx2gene,
                txOut = TRUE)
msg("  Imported matrix: ", nrow(txi$counts), " transcripts x ",
    ncol(txi$counts), " samples")

write.table(round(txi$counts),
            file = file.path(OUT_DIR, "normalized", "raw_counts_all.tsv"),
            sep = "\t", quote = FALSE)

keep <- rownames(txi$counts) %in% mrna_ids
msg("  Subsetting to mRNA transcripts: ", sum(keep), " of ", length(keep),
    " kept")
txi$counts    <- txi$counts[keep, , drop = FALSE]
txi$abundance <- txi$abundance[keep, , drop = FALSE]
txi$length    <- txi$length[keep, , drop = FALSE]

write.table(round(txi$counts),
            file = file.path(OUT_DIR, "normalized", paste0("raw_counts_", SET_LABEL, ".tsv")),
            sep = "\t", quote = FALSE)

stopifnot(!is.null(colnames(txi$counts)))
if (!identical(colnames(txi$counts), rownames(samples))) {
    msg("  Reordering colData to match count-matrix column order")
    stopifnot(setequal(colnames(txi$counts), rownames(samples)))
    samples <- samples[colnames(txi$counts), , drop = FALSE]
}
stopifnot(identical(colnames(txi$counts), rownames(samples)))

bad_len <- !is.finite(txi$length) | txi$length <= 0
if (any(bad_len)) {
    drop_rows <- rowSums(bad_len) > 0
    msg("  Dropping ", sum(drop_rows), " transcripts with zero/NA length")
    txi$counts    <- txi$counts[!drop_rows, , drop = FALSE]
    txi$abundance <- txi$abundance[!drop_rows, , drop = FALSE]
    txi$length    <- txi$length[!drop_rows, , drop = FALSE]
}
stopifnot(all(txi$length > 0))

msg("Building DESeqDataSet from tximport ...")
dds <- DESeqDataSetFromTximport(txi, colData = samples,
                                 design = ~ condition)
msg("  Initial: ", nrow(dds), " transcripts")

msg("Filtering low-count transcripts (>=", MIN_COUNT, " counts in >=", MIN_SAMPLES, " samples) ...")
# pre-filter
keep_lo <- rowSums(counts(dds) >= MIN_COUNT) >= MIN_SAMPLES
dds     <- dds[keep_lo, ]
msg("  After filter: ", nrow(dds), " transcripts")

msg("Running DESeq() ...")
dds <- DESeq(dds)

norm_counts <- counts(dds, normalized = TRUE)
write.table(round(norm_counts, 3),
            file = file.path(OUT_DIR, "normalized", paste0("normalized_counts_", SET_LABEL, ".tsv")),
            sep = "\t", quote = FALSE)

vsd <- vst(dds, blind = FALSE)
write.table(round(assay(vsd), 4),
            file = file.path(OUT_DIR, "normalized", paste0("vst_counts_", SET_LABEL, ".tsv")),
            sep = "\t", quote = FALSE)

msg("Generating PCA and sample distance plots ...")

pca_data    <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
    geom_point(size = 4, alpha = 0.85) +
    geom_text_repel(size = 3, show.legend = FALSE) +
    xlab(paste0("PC1 (", percent_var[1], "%)")) +
    ylab(paste0("PC2 (", percent_var[2], "%)")) +
    ggtitle("mRNA: PCA of VST-transformed counts") +
    theme_bw() +
    theme(panel.grid.minor = element_blank())
ggsave(file.path(OUT_DIR, "plots", "PCA.pdf"), p, width = 7, height = 5)

sample_dist <- dist(t(assay(vsd)))
dist_matrix <- as.matrix(sample_dist)
rownames(dist_matrix) <- paste(vsd$condition, colnames(vsd), sep = " | ")
colnames(dist_matrix) <- NULL
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
pdf(file.path(OUT_DIR, "plots", "sample_distance_heatmap.pdf"),
    width = 8, height = 6)
pheatmap(dist_matrix, clustering_distance_rows = sample_dist,
         clustering_distance_cols = sample_dist, col = colors,
         main = "mRNA: sample-to-sample distances (VST)")
dev.off()

results_list <- list()

run_contrast <- function(cnt) {
    name <- cnt$name
    num  <- cnt$num
    den  <- cnt$den
    msg("Contrast: ", name, "  (", num, " vs ", den, ")")
    # padj by Benjamini-Hochberg with DESeq2's independent filtering
    res <- results(dds, contrast = c("condition", num, den), alpha = PADJ_STRICT)

    res_shrunk <- lfcShrink(dds, contrast = c("condition", num, den),
                            res = res, type = "ashr", quiet = TRUE)
    shrunk_lfc <- setNames(res_shrunk$log2FoldChange, rownames(res_shrunk))
    shrunk_se  <- setNames(res_shrunk$lfcSE,          rownames(res_shrunk))

    res <- res[order(res$padj), ]
    msg("  total tested:                 ", sum(!is.na(res$padj)))
    msg("  padj < ", PADJ_STRICT, ":         ",
        sum(res$padj < PADJ_STRICT, na.rm = TRUE))
    msg("    of which |log2FC| > ", LFC_THRESHOLD, ": ",
        sum(res$padj < PADJ_STRICT & abs(res$log2FoldChange) > LFC_THRESHOLD,
            na.rm = TRUE))
    msg("  padj < ", PADJ_LENIENT, ":         ",
        sum(res$padj < PADJ_LENIENT, na.rm = TRUE))

    res_df <- as.data.frame(res)
    res_df$transcript_id <- rownames(res_df)
    res_df$log2FoldChange_shrunk <- shrunk_lfc[res_df$transcript_id]
    res_df$lfcSE_shrunk          <- shrunk_se[res_df$transcript_id]
    res_df <- res_df[, c("transcript_id", "baseMean", "log2FoldChange",
                         "lfcSE", "log2FoldChange_shrunk", "lfcSE_shrunk",
                         "stat", "pvalue", "padj")]
    write.table(res_df,
                file = file.path(OUT_DIR, "results", paste0(name, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

    sig_strict <- res_df[!is.na(res_df$padj) & res_df$padj < PADJ_STRICT, ]
    write.table(sig_strict,
                file = file.path(OUT_DIR, "significant",
                                 paste0(name, "_padj", PADJ_STRICT, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    sig_lenient <- res_df[!is.na(res_df$padj) & res_df$padj < PADJ_LENIENT, ]
    write.table(sig_lenient,
                file = file.path(OUT_DIR, "significant",
                                 paste0(name, "_padj", PADJ_LENIENT, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

    pdf(file.path(OUT_DIR, "plots", paste0("MA_", name, ".pdf")),
        width = 6, height = 5)
    plotMA(res, ylim = c(-5, 5), alpha = PADJ_STRICT,
           main = paste0("mRNA MA plot: ", name))
    dev.off()

    volc <- as.data.frame(res)
    volc$sig <- "NS"
    volc$sig[!is.na(volc$padj) & volc$padj < PADJ_STRICT] <- "padj<0.05"
    volc$sig[!is.na(volc$padj) & volc$padj < PADJ_STRICT &
             abs(volc$log2FoldChange) > LFC_THRESHOLD] <- "padj<0.05 & |LFC|>1"
    volc$sig <- factor(volc$sig,
                       levels = c("NS", "padj<0.05", "padj<0.05 & |LFC|>1"))
    n_lab <- 15
    top   <- head(rownames(volc[volc$sig == "padj<0.05 & |LFC|>1" &
                                !is.na(volc$padj), ]), n_lab)
    p <- ggplot(volc, aes(log2FoldChange, -log10(pvalue), color = sig)) +
        geom_point(alpha = 0.6, size = 1.2) +
        scale_color_manual(values = c("NS" = "grey60",
                                      "padj<0.05" = "#3182BD",
                                      "padj<0.05 & |LFC|>1" = "#E6550D")) +
        geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD),
                   linetype = "dashed", color = "grey40") +
        geom_text_repel(data = volc[top, ],
                        aes(label = rownames(volc[top, ])),
                        size = 2.5, max.overlaps = 20,
                        show.legend = FALSE) +
        ggtitle(paste0("mRNA volcano: ", name)) +
        theme_bw() +
        theme(legend.position = "bottom",
              legend.title = element_blank())
    ggsave(file.path(OUT_DIR, "plots", paste0("volcano_", name, ".pdf")),
           p, width = 7, height = 6)

    return(res)
}

for (cnt in CONTRASTS) {
    results_list[[cnt$name]] <- run_contrast(cnt)
}

msg("Contrast: sorted_vs_unsorted (refit on 2-level sorting factor)")
samples2 <- samples
samples2$sorting <- factor(ifelse(samples2$condition == "unsorted",
                                  "unsorted", "sorted"),
                            levels = c("unsorted", "sorted"))
dds2 <- DESeqDataSetFromTximport(txi, colData = samples2,
                                  design = ~ sorting)
stopifnot(length(keep_lo) == nrow(dds2))
dds2 <- dds2[keep_lo, ]
dds2 <- DESeq(dds2)
res_sorted <- results(dds2, contrast = c("sorting", "sorted", "unsorted"),
                       alpha = PADJ_STRICT)

res_sorted_shrunk <- lfcShrink(dds2, contrast = c("sorting", "sorted", "unsorted"),
                               res = res_sorted, type = "ashr", quiet = TRUE)
shrunk_lfc2 <- setNames(res_sorted_shrunk$log2FoldChange, rownames(res_sorted_shrunk))
shrunk_se2  <- setNames(res_sorted_shrunk$lfcSE,          rownames(res_sorted_shrunk))

res_sorted <- res_sorted[order(res_sorted$padj), ]
res_df <- as.data.frame(res_sorted)
res_df$transcript_id <- rownames(res_df)
res_df$log2FoldChange_shrunk <- shrunk_lfc2[res_df$transcript_id]
res_df$lfcSE_shrunk          <- shrunk_se2[res_df$transcript_id]
res_df <- res_df[, c("transcript_id", "baseMean", "log2FoldChange",
                     "lfcSE", "log2FoldChange_shrunk", "lfcSE_shrunk",
                     "stat", "pvalue", "padj")]
write.table(res_df,
            file = file.path(OUT_DIR, "results", "sorted_vs_unsorted.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
sig <- res_df[!is.na(res_df$padj) & res_df$padj < PADJ_STRICT, ]
write.table(sig,
            file = file.path(OUT_DIR, "significant",
                             paste0("sorted_vs_unsorted_padj",
                                    PADJ_STRICT, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
pdf(file.path(OUT_DIR, "plots", "MA_sorted_vs_unsorted.pdf"),
    width = 6, height = 5)
plotMA(res_sorted, ylim = c(-5, 5), alpha = PADJ_STRICT,
       main = "mRNA MA plot: sorted_vs_unsorted")
dev.off()
results_list[["sorted_vs_unsorted"]] <- res_sorted
msg("  padj < ", PADJ_STRICT, ":         ",
    sum(res_sorted$padj < PADJ_STRICT, na.rm = TRUE))

msg("Top-", TOP_N_HEATMAP, " heatmap (from primary contrast Y_vs_X) ...")
primary <- results_list[["Y_vs_X"]]
top_ids <- head(rownames(primary[!is.na(primary$padj) &
                                  primary$padj < PADJ_STRICT, ]),
                TOP_N_HEATMAP)
if (length(top_ids) > 1) {
    mat <- assay(vsd)[top_ids, , drop = FALSE]
    mat <- mat - rowMeans(mat)
    annot <- as.data.frame(colData(vsd)[, "condition", drop = FALSE])
    pdf(file.path(OUT_DIR, "plots",
                  paste0("top", TOP_N_HEATMAP, "_heatmap_Y_vs_X.pdf")),
        width = 8, height = 10)
    pheatmap(mat, annotation_col = annot,
             show_rownames = TRUE, fontsize_row = 6,
             main = paste0("Top ", length(top_ids),
                           " DE mRNA transcripts (Y vs X, padj<", PADJ_STRICT,
                           ", VST-centered)"))
    dev.off()
}

save(dds, vsd, results_list, samples, txi,
     file = file.path(OUT_DIR, paste0("deseq2_", SET_LABEL, ".RData")))

msg("")
msg("============================================================")
msg(paste0("STAGE 6a-", MINLEN, " COMPLETE - SUMMARY"))
msg("  Total mRNA transcripts after filter: ", nrow(dds))
for (name in names(results_list)) {
    res <- results_list[[name]]
    n_strict  <- sum(res$padj < PADJ_STRICT, na.rm = TRUE)
    n_lenient <- sum(res$padj < PADJ_LENIENT, na.rm = TRUE)
    up   <- sum(res$padj < PADJ_STRICT & res$log2FoldChange > 0,
                na.rm = TRUE)
    down <- sum(res$padj < PADJ_STRICT & res$log2FoldChange < 0,
                na.rm = TRUE)
    msg(sprintf("  %-22s  padj<%.2f: %5d  (up %d, down %d)  padj<%.2f: %5d",
                name, PADJ_STRICT, n_strict, up, down, PADJ_LENIENT, n_lenient))
}
msg("")
msg("Outputs in: ", OUT_DIR)
msg("Log file:   ", LOG_FILE)
msg("============================================================")

sink(type = "message")
sink()
close(log_con)
