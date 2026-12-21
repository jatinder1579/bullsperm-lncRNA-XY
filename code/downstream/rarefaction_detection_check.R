#!/usr/bin/env Rscript
# rarefaction_detection_check.R - depth thinning: counts of the deeper libraries are thinned binomially to the mean
# Y_sperm depth (1,000 draws, seed 42) and the restriction call (detected in >= 2 of 3 replicates of one sorted
# fraction only) is repeated; robustness = share of draws in which the call holds. Also writes the
# unsorted/sorted ratio r for every restricted transcript.

cran_pkgs <- c("data.table")
for (p in cran_pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
        cat("Installing CRAN package:", p, "\n")
        install.packages(p, repos = "https://cloud.r-project.org")
    }
}
suppressPackageStartupMessages(library(data.table))

if (packageVersion("data.table") < "1.13.0") {
    stop("data.table >= 1.13.0 required (found ", as.character(packageVersion("data.table")),
         "); fcase() is unavailable in this version. Run: install.packages('data.table')")
}

env <- function(name, default = NULL) {
    v <- Sys.getenv(name, unset = NA)
    if (is.na(v) || v == "") {
        if (is.null(default)) stop("Required environment variable not set: ", name)
        return(default)
    }
    v
}

REF             <- env("REF")
MOLECULE        <- env("MOLECULE")
ARM             <- env("ARM", "multi")
MINLEN          <- env("MINLEN")
OUT_ROOT        <- env("OUT_ROOT", file.path(Sys.getenv("PROJECT_DIR"), "results"))
QC_ROOT         <- env("QC_ROOT",  file.path(Sys.getenv("PROJECT_DIR"), "qc_report"))
SAMPLE_SHEET    <- env("SAMPLE_SHEET", file.path(Sys.getenv("PROJECT_DIR"), "code/pipeline/sample_sheet.tsv"))
PADJ_CUT        <- as.numeric(env("PADJ_CUT", "0.05"))
COUNT_THRESHOLD <- as.numeric(env("COUNT_THRESHOLD", "1"))
MIN_REPS        <- as.integer(env("MIN_REPS", "2"))
N_ITER          <- as.integer(env("N_ITER", "1000"))
SEED            <- as.integer(env("SEED", "42"))
ISOFORM_SCOPE   <- env("ISOFORM_SCOPE", "all")
if (N_ITER < 1) stop("N_ITER must be >= 1")
if (!ISOFORM_SCOPE %in% c("all","significant")) stop("ISOFORM_SCOPE must be 'all' or 'significant'")

if (!MOLECULE %in% c("mRNA", "lncRNA")) stop("MOLECULE must be 'mRNA' or 'lncRNA'")
if (MOLECULE == "lncRNA" && !ARM %in% c("multi","mono")) stop("ARM must be 'multi' or 'mono' for lncRNA")

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "[INFO]", ..., "\n")

MOL_DIR <- MOLECULE
base_tag <- if (MOLECULE == "lncRNA") paste0(REF,"_",ARM,"_min",MINLEN,"_lncRNA") else paste0(REF,"_min",MINLEN,"_mRNA")
TAG <- paste0(base_tag, "_ct", COUNT_THRESHOLD, "_nit", N_ITER, "_seed", SEED)

if (MOLECULE == "mRNA") {
    RAW_F  <- file.path(OUT_ROOT, "07_DE", REF, "mRNA", paste0("minlen",MINLEN), "normalized", "raw_counts_all.tsv")
    NORM_F <- file.path(OUT_ROOT, "07_DE", REF, "mRNA", paste0("minlen",MINLEN), "normalized", "normalized_counts_mRNA.tsv")
    SIG_F  <- file.path(OUT_ROOT, "08_annotated", REF, paste0("minlen",MINLEN), "mRNA", "Y_vs_X.sig_padj05.annotated.tsv")
    ID_COL <- "ref_gene_symbol"
} else if (ARM == "multi") {
    RAW_F  <- file.path(OUT_ROOT, "07_DE", REF, "lncRNA", paste0("minlen",MINLEN), "normalized", "raw_counts_lncRNA.tsv")
    NORM_F <- file.path(OUT_ROOT, "07_DE", REF, "lncRNA", paste0("minlen",MINLEN), "normalized", "normalized_counts_lncRNA.tsv")
    SIG_F  <- file.path(OUT_ROOT, "08_annotated", REF, paste0("minlen",MINLEN), "lncRNA", "Y_vs_X.sig_padj05.annotated.tsv")
    ID_COL <- "transcript_id"
} else {
    RAW_F  <- file.path(OUT_ROOT, "mono_arm", REF, "07_DE", "lncRNA", paste0("minlen",MINLEN), "normalized", "raw_counts_lncRNA.tsv")
    NORM_F <- file.path(OUT_ROOT, "mono_arm", REF, "07_DE", "lncRNA", paste0("minlen",MINLEN), "normalized", "normalized_counts_lncRNA.tsv")
    SIG_F  <- file.path(OUT_ROOT, "mono_arm", REF, "08_annotated", REF, paste0("minlen",MINLEN), "lncRNA", "Y_vs_X.sig_padj05.annotated.tsv")
    ID_COL <- "transcript_id"
}
ALL_F <- sub("\\.sig_padj05\\.annotated\\.tsv$", ".annotated.tsv", SIG_F)

OUT_DIR <- file.path(path.expand(QC_ROOT), "rarefaction_check")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

msg("TAG =", TAG, "| N_ITER =", N_ITER, "| padj cutoff =", PADJ_CUT)
msg("Raw counts:", RAW_F)

read_counts_matrix <- function(path, known_acc) {
    d <- fread(path, sep = "\t", header = TRUE)
    id_col <- names(d)[1]; setnames(d, id_col, "id")
    looks_numeric <- suppressWarnings(!is.na(as.numeric(names(d))))
    if (any(looks_numeric)) {
        raw_header <- trimws(gsub('^"|"$', "", strsplit(readLines(path, n = 1), "\t")[[1]]))
        split_header <- character(0)
        for (h in raw_header) {
            if (h %in% known_acc) { split_header <- c(split_header, h); next }
            hit <- NULL
            for (a1 in known_acc) {
                if (startsWith(h, a1)) {
                    rest <- substring(h, nchar(a1) + 1)
                    if (rest %in% known_acc) { hit <- c(a1, rest); break }
                }
            }
            split_header <- c(split_header, if (!is.null(hit)) hit else h)
        }
        d <- fread(path, sep = "\t", header = FALSE, skip = 1)
        if (ncol(d) == length(split_header) + 1) setnames(d, c("id", split_header))
        else if (ncol(d) == length(split_header)) setnames(d, split_header)
        else stop("Column count mismatch in ", path)
    }
    d
}

ss <- fread(path.expand(SAMPLE_SHEET), sep = "\t", header = TRUE)
names(ss) <- trimws(gsub("^#\\s*", "", names(ss)))
setnames(ss, tolower(names(ss)))

if (!file.exists(RAW_F))  stop("Missing input file: ", RAW_F)
if (!file.exists(NORM_F)) stop("Missing input file: ", NORM_F)
if (!file.exists(SIG_F))  stop("Missing input file: ", SIG_F)

raw  <- read_counts_matrix(RAW_F,  ss$accession)
norm <- read_counts_matrix(NORM_F, ss$accession)

sample_cols <- setdiff(names(raw), "id")
col_condition <- sapply(sample_cols, function(cn) {
    hits <- ss$accession[sapply(ss$accession, function(a) grepl(a, cn, fixed = TRUE))]
    if (length(hits) == 0) return(NA_character_)
    if (length(hits) > 1) {
        stop("Column '", cn, "' matches multiple accessions (",
             paste(hits, collapse = ", "), ") -- ambiguous. Fix sample_sheet.tsv",
             " accessions or the count-matrix column naming before proceeding.")
    }
    ss$condition[ss$accession == hits[1]]
})
if (any(is.na(col_condition))) stop("Could not map raw-counts columns to conditions via sample_sheet.tsv")

missing_in_norm <- setdiff(sample_cols, names(norm))
if (length(missing_in_norm) > 0) {
    stop("Normalized matrix is missing sample column(s) present in the raw matrix: ",
         paste(missing_in_norm, collapse = ", "),
         "\n  raw: ", NORM_F)
}

x_cols  <- sample_cols[col_condition == "X_sperm"]
y_cols  <- sample_cols[col_condition == "Y_sperm"]
un_cols <- sample_cols[col_condition == "unsorted"]

cond_counts <- c(X_sperm = length(x_cols), Y_sperm = length(y_cols), unsorted = length(un_cols))
if (any(cond_counts < MIN_REPS)) {
    bad <- names(cond_counts)[cond_counts < MIN_REPS]
    stop("Too few matched columns for: ", paste(sprintf("%s (%d found)", bad, cond_counts[bad]), collapse=", "),
         " -- need >= MIN_REPS=", MIN_REPS, " each.",
         "\nFull column->condition mapping: ", paste(sprintf("%s=%s", sample_cols, col_condition), collapse=", "),
         "\nCheck the header of ", RAW_F, " directly -- this usually means a sample name",
         " failed to match any accession in ", SAMPLE_SHEET,
         " (see the header-repair warnings above, if any were printed).")
}
msg("X_sperm cols:", paste(x_cols, collapse=","), " Y_sperm cols:", paste(y_cols, collapse=","),
    " unsorted cols:", paste(un_cols, collapse=","))

lib_size <- colSums(as.matrix(raw[, ..sample_cols]))
msg("Library sizes (raw, all transcripts in this matrix):")
for (s in sample_cols) msg("  ", s, " (", col_condition[s], "): ", format(lib_size[s], big.mark=","))

target_depth <- mean(lib_size[y_cols])
msg("Rarefaction target (mean Y_sperm total depth):", format(round(target_depth), big.mark=","))
thin_frac <- setNames(pmin(1, target_depth / lib_size), names(lib_size))
stopifnot(!any(is.na(thin_frac)), identical(names(thin_frac), names(lib_size)))
msg("Thinning fractions applied (1.0 = no change, Y_sperm always 1.0):")
for (s in sample_cols) msg("  ", s, ": ", round(thin_frac[s], 3))

sig <- fread(SIG_F, sep = "\t", header = TRUE)
sig <- sig[!is.na(padj) & padj < PADJ_CUT]
lfc_col <- if ("log2FoldChange_shrunk" %in% names(sig)) "log2FoldChange_shrunk" else "log2FoldChange"

if (MOLECULE == "mRNA") {
    sig <- sig[!is.na(get(ID_COL)) & get(ID_COL) != "" & get(ID_COL) != "NA"]
    sig_ids <- unique(sig[[ID_COL]])

    used_scope <- ISOFORM_SCOPE
    if (ISOFORM_SCOPE == "all") {
        if (file.exists(ALL_F)) {
            ann_all <- fread(ALL_F, sep = "\t", header = TRUE)
            ann_all <- ann_all[!is.na(get(ID_COL)) & get(ID_COL) %in% sig_ids]
            id_map <- unique(ann_all[, .(sig_id = get(ID_COL), raw_id = transcript_id)])
            iso_src <- ann_all
            msg("ISOFORM_SCOPE=all: using unfiltered annotated table:", ALL_F)
        } else {
            warning("ISOFORM_SCOPE=all requested but the unfiltered annotated table was not found (",
                    ALL_F, "); falling back to significant isoforms only. ",
                    "Gene-level detection therefore covers only DE-significant isoforms -- ",
                    "state this in Methods.", call. = FALSE, immediate. = TRUE)
            msg("*** ISOFORM_SCOPE=all requested but", ALL_F, "is missing -- FALLING BACK to 'significant' ***")
            used_scope <- "significant"
        }
    }
    if (used_scope == "significant") {
        id_map <- unique(sig[, .(sig_id = get(ID_COL), raw_id = transcript_id)])
        iso_src <- sig
    }
    msg("mRNA isoform scope in effect:", used_scope, "|", nrow(id_map),
        "isoform rows across", length(sig_ids), "genes")
} else {
    sig_ids <- unique(sig$transcript_id)
    id_map <- unique(data.table(sig_id = sig_ids, raw_id = sig_ids))
    iso_src <- sig
    if (anyDuplicated(sig$transcript_id) > 0) {
        msg("NOTE:", sum(duplicated(sig$transcript_id)), "duplicate transcript_id row(s) in",
            basename(SIG_F), "-- de-duplicated before aggregation.")
    }
}
msg("Significant Y_vs_X", MOLECULE, "candidates (padj <", PADJ_CUT, "):", length(sig_ids))

iso_lfc_col <- if (lfc_col %in% names(iso_src)) lfc_col else "log2FoldChange"
if (!"baseMean" %in% names(iso_src)) stop("Annotated table lacks a baseMean column: cannot identify the dominant isoform")

iso_stats <- iso_src[transcript_id %in% id_map$raw_id, .(
    sig_id   = get(ID_COL),
    raw_id   = transcript_id,
    baseMean = baseMean,
    iso_padj = padj,
    iso_lfc  = get(iso_lfc_col)
)]
iso_stats <- unique(iso_stats, by = "raw_id")

prov <- iso_stats[!is.na(iso_padj) & iso_padj < PADJ_CUT]
setorderv(prov, c("sig_id", "iso_padj"))
prov <- unique(prov, by = "sig_id")[, .(sig_id, DE_padj = iso_padj, DE_lfc = iso_lfc)]
setnames(prov, "DE_lfc", paste0("DE_", lfc_col))

dom <- copy(iso_stats)
setorderv(dom, c("sig_id", "baseMean"), order = c(1L, -1L))
dom <- unique(dom, by = "sig_id")[, .(
    sig_id,
    dominant_isoform_id       = raw_id,
    dominant_isoform_baseMean = baseMean,
    dominant_isoform_lfc      = iso_lfc,
    dominant_isoform_padj     = iso_padj
)]

n_iso <- iso_stats[, .(n_isoforms_summed = .N), by = sig_id]

stats_tab <- merge(prov, dom,   by = "sig_id", all = TRUE, sort = FALSE)
stats_tab <- merge(stats_tab, n_iso, by = "sig_id", all.x = TRUE, sort = FALSE)

LFC_DIVERGENCE_CUT <- as.numeric(env("LFC_DIVERGENCE_CUT", "2"))
prov_lfc_name <- paste0("DE_", lfc_col)
stats_tab[, isoform_lfc_divergent := (
    n_isoforms_summed > 1 &
    !is.na(get(prov_lfc_name)) & !is.na(dominant_isoform_lfc) &
    (abs(get(prov_lfc_name) - dominant_isoform_lfc) > LFC_DIVERGENCE_CUT |
     sign(get(prov_lfc_name)) != sign(dominant_isoform_lfc))
)]
n_div <- sum(stats_tab$isoform_lfc_divergent, na.rm = TRUE)
msg("Isoform bases: ", sum(stats_tab$n_isoforms_summed > 1, na.rm = TRUE), " of ", nrow(stats_tab),
    " candidates have >1 isoform summed; ", n_div,
    " flagged isoform_lfc_divergent (min-padj vs dominant LFC differ by >",
    LFC_DIVERGENCE_CUT, " or in sign)")
if (n_div > 0) {
    for (g in stats_tab[isoform_lfc_divergent == TRUE][order(sig_id)]$sig_id) {
        r <- stats_tab[sig_id == g]
        msg("    DIVERGENT:", g, "| min-padj LFC", round(r[[prov_lfc_name]], 2),
            "| dominant isoform", r$dominant_isoform_id,
            "(baseMean", round(r$dominant_isoform_baseMean, 1), ") LFC",
            round(r$dominant_isoform_lfc, 2))
    }
}

aggregate_by_gene <- function(mat, id_map, sample_cols) {
    m <- merge(mat[id %in% id_map$raw_id], id_map, by.x = "id", by.y = "raw_id", allow.cartesian = TRUE)
    m[, lapply(.SD, sum), by = sig_id, .SDcols = sample_cols]
}
raw_sig  <- aggregate_by_gene(raw,  id_map, sample_cols)
norm_sig <- aggregate_by_gene(norm, id_map, sample_cols)

norm_sig <- norm_sig[raw_sig[, .(sig_id)], on = "sig_id"]
if (nrow(norm_sig) != nrow(raw_sig) || !identical(raw_sig$sig_id, norm_sig$sig_id)) {
    stop("Row alignment failed between the raw and normalized aggregated matrices.")
}
n_missing_norm <- sum(is.na(norm_sig[[ sample_cols[1] ]]))
if (n_missing_norm > 0) {
    msg("*** WARNING:", n_missing_norm, "candidate(s) present in the raw matrix are ABSENT from",
        basename(NORM_F), "-- their normalized/dilution values will be NA ***")
}
msg("Matched (post-aggregation, one row per gene/transcript):", nrow(raw_sig), "of", length(sig_ids), "candidates")

detect_call <- function(mat, cols) {
    m <- as.matrix(mat[, ..cols])
    hit <- m >= COUNT_THRESHOLD
    hit[is.na(hit)] <- FALSE
    rowSums(hit) >= MIN_REPS
}
orig_x <- detect_call(raw_sig, x_cols)
orig_y <- detect_call(raw_sig, y_cols)
orig_excl_x <- orig_x & !orig_y
orig_excl_y <- orig_y & !orig_x
msg("Original (unrarefied, RAW counts, CT=", COUNT_THRESHOLD, "): X-exclusive =", sum(orig_excl_x),
    " Y-exclusive =", sum(orig_excl_y))

orig_x_norm <- detect_call(norm_sig, x_cols)
orig_y_norm <- detect_call(norm_sig, y_cols)
orig_excl_x_norm <- orig_x_norm & !orig_y_norm
orig_excl_y_norm <- orig_y_norm & !orig_x_norm
n_agree <- sum(orig_excl_x == orig_excl_x_norm & orig_excl_y == orig_excl_y_norm)
msg("Original (unrarefied, NORMALIZED counts, CT=", COUNT_THRESHOLD, "): X-exclusive =", sum(orig_excl_x_norm),
    " Y-exclusive =", sum(orig_excl_y_norm),
    " | raw vs normalized basis agree on", n_agree, "of", length(orig_x), "candidates")

set.seed(SEED)
n_tx <- nrow(raw_sig)
robust_x_count <- integer(n_tx)
robust_y_count <- integer(n_tx)

for (it in seq_len(N_ITER)) {
    thinned <- copy(raw_sig)
    for (s in sample_cols) {
        f <- thin_frac[s]
        if (f < 1) {
            thinned[[s]] <- rbinom(n_tx, size = as.integer(round(thinned[[s]])), prob = f)
        }
    }
    ix <- detect_call(thinned, x_cols)
    iy <- detect_call(thinned, y_cols)
    robust_x_count <- robust_x_count + as.integer(ix & !iy)
    robust_y_count <- robust_y_count + as.integer(iy & !ix)
}
if (it == N_ITER) msg("Completed", N_ITER, "rarefaction iterations.")

robustness_x <- robust_x_count / N_ITER
robustness_y <- robust_y_count / N_ITER

summary_tab <- data.table(
    id = raw_sig$sig_id,
    orig_X_exclusive_RAW = orig_excl_x,
    orig_Y_exclusive_RAW = orig_excl_y,
    orig_X_exclusive_NORMALIZED = orig_excl_x_norm,
    orig_Y_exclusive_NORMALIZED = orig_excl_y_norm,
    basis_agrees = (orig_excl_x == orig_excl_x_norm) & (orig_excl_y == orig_excl_y_norm),
    robustness_rate_if_X_exclusive = ifelse(orig_excl_x, robustness_x, NA_real_),
    robustness_rate_if_Y_exclusive = ifelse(orig_excl_y, robustness_y, NA_real_),
    mean_raw_X = rowMeans(as.matrix(raw_sig[, ..x_cols])),
    mean_raw_Y = rowMeans(as.matrix(raw_sig[, ..y_cols]))
)
summary_tab <- merge(summary_tab, stats_tab, by.x = "id", by.y = "sig_id", all.x = TRUE, sort = FALSE)

summary_tab <- summary_tab[orig_X_exclusive_RAW | orig_Y_exclusive_RAW |
                           orig_X_exclusive_NORMALIZED | orig_Y_exclusive_NORMALIZED]
setorder(summary_tab, -orig_X_exclusive_RAW, -robustness_rate_if_X_exclusive, DE_padj)

summary_path <- file.path(OUT_DIR, paste0(TAG, "_rarefaction_summary.tsv"))
fwrite(summary_tab, summary_path, sep = "\t")
msg("Rarefaction summary (", nrow(summary_tab), "candidates exclusive on the raw and/or normalized basis) -> ", summary_path)
msg("  Exclusive on the NORMALIZED basis only (invisible to the raw-basis rarefaction test):",
    sum(!(summary_tab$orig_X_exclusive_RAW | summary_tab$orig_Y_exclusive_RAW)))

n_x <- sum(summary_tab$orig_X_exclusive_RAW, na.rm=TRUE)
n_y <- sum(summary_tab$orig_Y_exclusive_RAW, na.rm=TRUE)
robust_x_90 <- sum(summary_tab$robustness_rate_if_X_exclusive >= 0.9, na.rm=TRUE)
robust_y_90 <- sum(summary_tab$robustness_rate_if_Y_exclusive >= 0.9, na.rm=TRUE)
msg("Of", n_x, "originally X-exclusive:", robust_x_90, "remain exclusive in >=90% of rarefaction draws")
msg("Of", n_y, "originally Y-exclusive:", robust_y_90, "remain exclusive in >=90% of rarefaction draws")

dilution <- data.table(
    id = raw_sig$sig_id,
    mean_norm_X  = rowMeans(as.matrix(norm_sig[, ..x_cols])),
    mean_norm_Y  = rowMeans(as.matrix(norm_sig[, ..y_cols])),
    mean_norm_unsorted = rowMeans(as.matrix(norm_sig[, ..un_cols])),
    orig_X_exclusive = orig_excl_x,
    orig_Y_exclusive = orig_excl_y
)
dilution <- dilution[orig_X_exclusive | orig_Y_exclusive]
dilution[, higher_sorted := pmax(mean_norm_X, mean_norm_Y)]
dilution[, unsorted_ratio := ifelse(higher_sorted > 0, mean_norm_unsorted / higher_sorted, NA_real_)]
dilution[, dilution_note := fcase(
    is.na(unsorted_ratio),               "sorted mean is 0 -- cannot assess",
    unsorted_ratio < 0.05,                "near-zero despite confident sorted signal -- worth a closer look",
    unsorted_ratio < 0.30,                "present but diluted well below the ~0.5 expected for a 50/50 mixture",
    unsorted_ratio <= 0.70,               "consistent with the ~0.5 ratio expected under a 50/50 mixture in unsorted",
    unsorted_ratio <= 1.50,               "above the ~0.5 mixture expectation -- worth noting, not necessarily wrong",
    default = "unsorted HIGHER than either sorted condition -- unexpected, worth a closer look"
)]
setorder(dilution, -orig_X_exclusive, unsorted_ratio)

dilution_path <- file.path(OUT_DIR, paste0(TAG, "_unsorted_dilution_check.tsv"))
fwrite(dilution, dilution_path, sep = "\t")
msg("Unsorted dilution check -> ", dilution_path)
msg("  Flagged as worth a closer look:", sum(grepl("closer look", dilution$dilution_note)), "of", nrow(dilution))

msg("Done.")
