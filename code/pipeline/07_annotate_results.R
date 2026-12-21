#!/usr/bin/env Rscript
# 07_annotate_results.R - annotates every DESeq2 table: reference gene and transcript, biotype and class code for
# mRNAs; FEELnc class, partner gene, distance and overlap with annotated lncRNAs for lncRNAs.
# Also writes the padj < 0.05 lists (*.sig_padj05.annotated.tsv).

suppressPackageStartupMessages({
    required <- c("openxlsx", "data.table")
    missing  <- required[!sapply(required, requireNamespace, quietly = TRUE)]
    if (length(missing) > 0) {
        stop("Missing R packages: ", paste(missing, collapse = ", "),
             "\nInstall with: install.packages(c('openxlsx', 'data.table'))")
    }
    for (pkg in required) library(pkg, character.only = TRUE)
})

.gete <- function(k, d) { v <- Sys.getenv(k); if (nzchar(v)) v else d }

REF_NAME     <- .gete("REF_NAME", "brahmanY")
OUT_ROOT     <- .gete("OUT_ROOT",
                      file.path(Sys.getenv("PROJECT_DIR"), "results"))
LOG_DIR      <- file.path(.gete("LOG_DIR",
                      file.path(Sys.getenv("PROJECT_DIR"), "logs")),
                      "stage7_annotate", REF_NAME)

REF_ANNOT_GTF <- .gete("GENOME_GTF",
                       file.path(file.path(Sys.getenv("PROJECT_DIR"), "reference"), REF_NAME,
                                 "annotation_stringtie.gtf"))

DE_DIR     <- .gete("DE_DIR",     file.path(OUT_ROOT, "07_DE",         REF_NAME))
GFFCMP_DIR <- .gete("GFFCMP_DIR", file.path(OUT_ROOT, "05b_gffcompare", REF_NAME))
FEELNC_OUT <- .gete("FEELNC_OUT", file.path(OUT_ROOT, "06_feelnc",     REF_NAME))

MINLENS <- strsplit(.gete("MINLENS", "100 200"), "\\s+")[[1]]

mk_run <- function(ml) {
    tag <- paste0("minlen", ml)
    list(
        threshold      = tag,
        gffcmp_gtf     = file.path(GFFCMP_DIR, tag, "gffcmp.annotated.gtf"),
        feelnc_classes = file.path(FEELNC_OUT, tag, "comparison",
                                   "lncRNA_intersection.classifier.txt"),
        mrna_dir       = file.path(DE_DIR, "mRNA",   tag),
        lncrna_dir     = file.path(DE_DIR, "lncRNA", tag),
        out_dir        = file.path(OUT_ROOT, "08_annotated", REF_NAME, tag)
    )
}
RUNS <- lapply(MINLENS, mk_run)

PADJ_STRICT  <- 0.05

dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(LOG_DIR,
                     paste0("annotate_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
log_con  <- file(LOG_FILE, open = "wt")
sink(log_con, split = TRUE)
sink(log_con, type = "message")

msg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "[INFO]", ..., "\n")

msg("============================================================")
msg("Stage 7: Annotate DESeq2 results")
msg("============================================================")

get_attr <- function(strings, key) {
    pattern <- paste0(key, ' "([^"]+)"')
    m <- regmatches(strings, regexec(pattern, strings))
    sapply(m, function(x) if (length(x) >= 2) x[2] else NA_character_)
}

parse_gffcmp_lookup <- function(gtf_path) {
    msg("  Parsing ", gtf_path, " ...")
    lines <- readLines(gtf_path)
    tx_lines <- lines[grepl("\ttranscript\t", lines)]
    msg("    Transcript lines: ", length(tx_lines))
    df <- data.frame(
        transcript_id     = get_attr(tx_lines, "transcript_id"),
        ref_transcript_id = get_attr(tx_lines, "cmp_ref"),
        ref_gene_symbol   = get_attr(tx_lines, "cmp_ref_gene"),
        class_code        = get_attr(tx_lines, "class_code"),
        stringsAsFactors  = FALSE
    )
    df <- df[!is.na(df$transcript_id), ]
    df <- df[!duplicated(df$transcript_id), ]
    msg("    Unique transcripts in lookup: ", nrow(df))
    msg("    With ref_gene_symbol assigned: ", sum(!is.na(df$ref_gene_symbol)))
    return(df)
}

parse_ref_lookup <- function(ref_gtf) {
    msg("  Parsing reference annotation ", ref_gtf, " ...")
    lines <- readLines(ref_gtf)
    tx_lines <- lines[grepl("\ttranscript\t", lines)]
    msg("    Transcript lines: ", length(tx_lines))
    df <- data.frame(
        transcript_id      = get_attr(tx_lines, "transcript_id"),
        ref_gene_id        = get_attr(tx_lines, "gene_id"),
        ref_gene_symbol    = get_attr(tx_lines, "gene"),
        ref_transcript_id  = get_attr(tx_lines, "transcript_id"),
        biotype            = get_attr(tx_lines, "transcript_biotype"),
        stringsAsFactors   = FALSE
    )
    df <- df[!is.na(df$transcript_id), ]
    df <- df[!duplicated(df$transcript_id), ]
    msg("    Unique reference transcripts: ", nrow(df))
    msg("    With gene_symbol assigned: ", sum(!is.na(df$ref_gene_symbol)))
    return(df)
}

parse_feelnc_classes <- function(classes_path) {
    msg("  Parsing FEELnc classifier output: ", classes_path)
    df <- fread(classes_path, sep = "\t", header = TRUE, data.table = FALSE)
    msg("    Total rows: ", nrow(df), "  (one per lncRNA-mRNA pair)")
    df_best <- df[df$isBest == 1, , drop = FALSE]
    msg("    Best rows (one per lncRNA): ", nrow(df_best))

    out <- data.frame(
        transcript_id    = df_best$lncRNA_transcript,
        lncRNA_class     = df_best$type,
        lncRNA_subtype   = df_best$subtype,
        direction        = df_best$direction,
        location         = df_best$location,
        partner_mRNA_id  = df_best$partnerRNA_transcript,
        partner_gene     = df_best$partnerRNA_gene,
        partner_distance = df_best$distance,
        stringsAsFactors = FALSE
    )
    out <- out[!duplicated(out$transcript_id), ]
    return(out)
}

ref_lncrna_ranges <- function(ref_gtf) {
    msg("  Loading reference lncRNA coordinates from ", ref_gtf, " ...")
    con <- file(ref_gtf, open = "r")
    on.exit(close(con))
    starts <- integer()
    ends   <- integer()
    chrs   <- character()
    strands <- character()
    chunk_size <- 100000
    n_total <- 0
    repeat {
        lines <- readLines(con, n = chunk_size)
        if (length(lines) == 0) break
        keep <- grepl("\ttranscript\t", lines) & grepl('transcript_biotype "lnc_RNA"', lines)
        sub_lines <- lines[keep]
        if (length(sub_lines) > 0) {
            parts <- strsplit(sub_lines, "\t", fixed = TRUE)
            chrs    <- c(chrs,   sapply(parts, `[`, 1))
            starts  <- c(starts, as.integer(sapply(parts, `[`, 4)))
            ends    <- c(ends,   as.integer(sapply(parts, `[`, 5)))
            strands <- c(strands, sapply(parts, `[`, 7))
        }
        n_total <- n_total + length(lines)
    }
    msg("    Lines scanned: ", n_total)
    df <- data.frame(chr = chrs, start = starts, end = ends, strand = strands,
                     stringsAsFactors = FALSE)
    msg("    Reference lnc_RNA transcripts loaded: ", nrow(df))
    return(df)
}

build_de_lncrna_coords <- function(lncrna_intersection_gtf, ids) {
    if (!file.exists(lncrna_intersection_gtf)) return(NULL)
    lines <- readLines(lncrna_intersection_gtf)
    keep <- grepl("\texon\t", lines)
    lines <- lines[keep]
    parts <- strsplit(lines, "\t", fixed = TRUE)
    tids  <- get_attr(lines, "transcript_id")
    keep2 <- tids %in% ids
    if (sum(keep2) == 0) return(NULL)
    df <- data.frame(
        transcript_id = tids[keep2],
        chr           = sapply(parts[keep2], `[`, 1),
        start         = as.integer(sapply(parts[keep2], `[`, 4)),
        end           = as.integer(sapply(parts[keep2], `[`, 5)),
        strand        = sapply(parts[keep2], `[`, 7),
        stringsAsFactors = FALSE
    )
    df <- aggregate(cbind(start = df$start, end = df$end) ~ transcript_id + chr + strand,
                    data = df, FUN = function(v) c(min = min(v), max = max(v)))
    out <- data.frame(
        transcript_id = df$transcript_id,
        chr           = df$chr,
        strand        = df$strand,
        start         = df$start[, "min"],
        end           = df$end[,   "max"],
        stringsAsFactors = FALSE
    )
    return(out)
}

flag_in_reference <- function(de_coords_df, ref_df) {
    if (is.null(de_coords_df) || nrow(de_coords_df) == 0) {
        return(data.frame(overlaps = logical(0), basis = character(0),
                          stringsAsFactors = FALSE))
    }
    overlaps_v <- logical(nrow(de_coords_df))
    basis_v    <- character(nrow(de_coords_df))
    ref_split  <- split(ref_df, paste0(ref_df$chr, "|", ref_df$strand))

    for (i in seq_len(nrow(de_coords_df))) {
        de_chr    <- de_coords_df$chr[i]
        de_strand <- de_coords_df$strand[i]
        de_s      <- de_coords_df$start[i]
        de_e      <- de_coords_df$end[i]

        if (is.na(de_strand) || de_strand == "." || de_strand == "") {
            keys <- paste0(de_chr, "|", c("+", "-"))
            basis_v[i] <- "either_strand_no_strand_evidence"
        } else {
            keys <- paste0(de_chr, "|", de_strand)
            basis_v[i] <- "same_strand"
        }

        hit <- FALSE
        for (k in keys) {
            ref_subset <- ref_split[[k]]
            if (is.null(ref_subset)) next
            if (any(ref_subset$start <= de_e & ref_subset$end >= de_s)) {
                hit <- TRUE
                break
            }
        }
        overlaps_v[i] <- hit
    }
    return(data.frame(overlaps = overlaps_v, basis = basis_v,
                      stringsAsFactors = FALSE))
}

annotate_mrna_results <- function(results_tsv, ref_lookup, mstrg_lookup) {
    res <- read.table(results_tsv, sep = "\t", header = TRUE,
                      stringsAsFactors = FALSE, na.strings = "NA")

    res$ref_gene_symbol   <- NA_character_
    res$ref_transcript_id <- NA_character_
    res$ref_gene_id       <- NA_character_
    res$biotype           <- NA_character_
    res$class_code        <- NA_character_

    is_ref <- res$transcript_id %in% ref_lookup$transcript_id
    if (any(is_ref)) {
        m <- match(res$transcript_id[is_ref], ref_lookup$transcript_id)
        res$ref_gene_symbol[is_ref]   <- ref_lookup$ref_gene_symbol[m]
        res$ref_transcript_id[is_ref] <- ref_lookup$ref_transcript_id[m]
        res$ref_gene_id[is_ref]       <- ref_lookup$ref_gene_id[m]
        res$biotype[is_ref]           <- ref_lookup$biotype[m]
        res$class_code[is_ref]        <- "ref"
    }

    is_mstrg <- grepl("^MSTRG\\.", res$transcript_id) &
                res$transcript_id %in% mstrg_lookup$transcript_id
    if (any(is_mstrg)) {
        m <- match(res$transcript_id[is_mstrg], mstrg_lookup$transcript_id)
        res$ref_gene_symbol[is_mstrg]   <- mstrg_lookup$ref_gene_symbol[m]
        res$ref_transcript_id[is_mstrg] <- mstrg_lookup$ref_transcript_id[m]
        res$class_code[is_mstrg]        <- mstrg_lookup$class_code[m]
    }

    return(res)
}

annotate_lncrna_results <- function(results_tsv, classes_df,
                                    ref_lnc_df = NULL, lncrna_intersection_gtf = NULL) {
    res <- read.table(results_tsv, sep = "\t", header = TRUE,
                      stringsAsFactors = FALSE, na.strings = "NA")
    matched <- match(res$transcript_id, classes_df$transcript_id)
    res$lncRNA_class     <- classes_df$lncRNA_class[matched]
    res$lncRNA_subtype   <- classes_df$lncRNA_subtype[matched]
    res$direction        <- classes_df$direction[matched]
    res$location         <- classes_df$location[matched]
    res$partner_mRNA_id  <- classes_df$partner_mRNA_id[matched]
    res$partner_gene     <- classes_df$partner_gene[matched]
    res$partner_distance <- classes_df$partner_distance[matched]
    if (!is.null(ref_lnc_df) && !is.null(lncrna_intersection_gtf)) {
        sig_ids <- res$transcript_id[!is.na(res$padj) & res$padj < PADJ_STRICT]
        if (length(sig_ids) > 0) {
            de_coords <- build_de_lncrna_coords(lncrna_intersection_gtf, sig_ids)
            if (!is.null(de_coords)) {
                in_ref <- flag_in_reference(de_coords, ref_lnc_df)
                lookup <- setNames(in_ref$overlaps, de_coords$transcript_id)
                res$overlaps_reference_lncRNA <- lookup[res$transcript_id]
                res$overlaps_reference_lncRNA[is.na(res$overlaps_reference_lncRNA)] <- NA
                basis_lookup <- setNames(in_ref$basis, de_coords$transcript_id)
                res$reference_match_basis <- basis_lookup[res$transcript_id]
            }
        }
    }
    return(res)
}

gene_level_collapse <- function(annotated_res) {
    df <- annotated_res
    df$gene_key <- ifelse(!is.na(df$ref_gene_symbol),
                          df$ref_gene_symbol,
                          df$ref_gene_id)
    df <- df[!is.na(df$gene_key), ]
    if (nrow(df) == 0) return(df)
    df <- df[order(df$gene_key, df$padj, na.last = TRUE), ]
    df <- df[!duplicated(df$gene_key), ]
    df <- df[order(df$padj), ]
    df$gene_key <- NULL
    return(df)
}

write_excel_workbook <- function(annotated, sig, gene_level = NULL,
                                  out_xlsx) {
    wb <- createWorkbook()
    addWorksheet(wb, "all_results")
    writeData(wb, "all_results", annotated)
    freezePane(wb, "all_results", firstRow = TRUE)

    addWorksheet(wb, "significant_05")
    writeData(wb, "significant_05", sig)
    freezePane(wb, "significant_05", firstRow = TRUE)

    if (!is.null(gene_level)) {
        addWorksheet(wb, "gene_level")
        writeData(wb, "gene_level", gene_level)
        freezePane(wb, "gene_level", firstRow = TRUE)
    }
    saveWorkbook(wb, out_xlsx, overwrite = TRUE)
}

ref_lnc_df <- ref_lncrna_ranges(REF_ANNOT_GTF)

ref_tx_lookup <- parse_ref_lookup(REF_ANNOT_GTF)

CONTRASTS <- c("Y_vs_X", "X_vs_unsorted", "Y_vs_unsorted", "sorted_vs_unsorted")

for (run in RUNS) {
    msg("")
    msg("############################################################")
    msg("# Threshold: ", run$threshold)
    msg("############################################################")

    dir.create(file.path(run$out_dir, "mRNA"),   recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(run$out_dir, "lncRNA"), recursive = TRUE, showWarnings = FALSE)

    mrna_lookup <- parse_gffcmp_lookup(run$gffcmp_gtf)
    classes_df  <- parse_feelnc_classes(run$feelnc_classes)

    lnc_int_gtf <- file.path(dirname(run$feelnc_classes), "lncRNA_intersection.gtf")
    if (!file.exists(lnc_int_gtf)) {
        msg("  [WARN] lncRNA GTF not found: ", lnc_int_gtf)
        msg("         reference-overlap/novelty annotation will be skipped.")
    }

    msg("")
    msg("--- mRNA annotation ---")
    mrna_summary <- list()
    for (cnt in CONTRASTS) {
        tsv <- file.path(run$mrna_dir, "results", paste0(cnt, ".tsv"))
        if (!file.exists(tsv)) {
            msg("  [SKIP] missing: ", tsv)
            next
        }
        msg("  ", cnt)
        ann <- annotate_mrna_results(tsv, ref_tx_lookup, mrna_lookup)
        sig <- ann[!is.na(ann$padj) & ann$padj < PADJ_STRICT, ]
        gl  <- gene_level_collapse(ann)
        sig_gl <- gl[!is.na(gl$padj) & gl$padj < PADJ_STRICT, ]

        write.table(ann,
                    file = file.path(run$out_dir, "mRNA", paste0(cnt, ".annotated.tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        write.table(sig,
                    file = file.path(run$out_dir, "mRNA", paste0(cnt, ".sig_padj05.annotated.tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        write.table(gl,
                    file = file.path(run$out_dir, "mRNA", paste0(cnt, ".gene_level.tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

        write_excel_workbook(
            annotated  = ann,
            sig        = sig,
            gene_level = gl,
            out_xlsx   = file.path(run$out_dir, "mRNA", paste0(cnt, ".xlsx"))
        )

        n_total       <- nrow(ann)
        n_sig         <- nrow(sig)
        n_sig_named   <- sum(!is.na(sig$ref_gene_symbol))
        n_genes_sig   <- nrow(sig_gl)
        msg("    transcripts in results : ", n_total)
        msg("    DE transcripts (p<0.05) : ", n_sig,
            "  (named gene: ", n_sig_named,
            "; novel: ", n_sig - n_sig_named, ")")
        msg("    DE genes (collapsed)    : ", n_genes_sig)
        mrna_summary[[cnt]] <- c(total = n_total, sig = n_sig,
                                  sig_named = n_sig_named,
                                  sig_novel = n_sig - n_sig_named,
                                  genes_sig = n_genes_sig)
    }

    msg("")
    msg("--- lncRNA annotation ---")
    lncrna_summary <- list()
    for (cnt in CONTRASTS) {
        tsv <- file.path(run$lncrna_dir, "results", paste0(cnt, ".tsv"))
        if (!file.exists(tsv)) {
            msg("  [SKIP] missing: ", tsv)
            next
        }
        msg("  ", cnt)
        ann <- annotate_lncrna_results(tsv, classes_df,
                                       ref_lnc_df = ref_lnc_df,
                                       lncrna_intersection_gtf = lnc_int_gtf)
        sig <- ann[!is.na(ann$padj) & ann$padj < PADJ_STRICT, ]

        write.table(ann,
                    file = file.path(run$out_dir, "lncRNA", paste0(cnt, ".annotated.tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        write.table(sig,
                    file = file.path(run$out_dir, "lncRNA", paste0(cnt, ".sig_padj05.annotated.tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

        write_excel_workbook(
            annotated  = ann,
            sig        = sig,
            gene_level = NULL,
            out_xlsx   = file.path(run$out_dir, "lncRNA", paste0(cnt, ".xlsx"))
        )

        n_total <- nrow(ann)
        n_sig   <- nrow(sig)
        n_classified <- sum(!is.na(sig$lncRNA_class))
        n_known <- if ("overlaps_reference_lncRNA" %in% names(sig)) {
            sum(sig$overlaps_reference_lncRNA, na.rm = TRUE)
        } else NA
        n_novel <- if (!is.na(n_known)) n_sig - n_known else NA
        n_nostrand <- if ("reference_match_basis" %in% names(sig)) {
            sum(sig$reference_match_basis == "either_strand_no_strand_evidence",
                na.rm = TRUE)
        } else NA
        if (n_sig > 0 && n_classified > 0) {
            class_breakdown <- table(sig$lncRNA_class, useNA = "ifany")
            subtype_breakdown <- table(sig$lncRNA_subtype, useNA = "ifany")
            msg("    lncRNAs in results      : ", n_total)
            msg("    DE lncRNAs (p<0.05)     : ", n_sig)
            msg("    classified by FEELnc    : ", n_classified)
            if (!is.na(n_known))
                msg("    overlap ref annotation  : ", n_known,
                    "  (novel: ", n_novel, ")")
            if (!is.na(n_nostrand))
                msg("    no strand evidence       : ", n_nostrand)
            msg("    by class:")
            cb_names <- names(class_breakdown)
            cb_names[is.na(cb_names)] <- "unclassified"
            for (i in seq_along(class_breakdown)) {
                msg("      ", sprintf("%-12s", cb_names[i]), ": ", class_breakdown[[i]])
            }
        } else {
            msg("    lncRNAs in results      : ", n_total)
            msg("    DE lncRNAs (p<0.05)     : ", n_sig)
        }
        lncrna_summary[[cnt]] <- c(total = n_total, sig = n_sig,
                                    classified = n_classified,
                                    known = n_known, novel = n_novel)
    }

    msg("")
    msg("--- ", run$threshold, " summary ---")
    msg("Outputs in: ", run$out_dir)
}

msg("")
msg("============================================================")
msg("STAGE 7 COMPLETE")
msg("Log: ", LOG_FILE)
msg("============================================================")

sink(type = "message")
sink()
close(log_con)
