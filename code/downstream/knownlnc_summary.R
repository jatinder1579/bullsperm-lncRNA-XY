# knownlnc_summary.R - numbers of selected, tested and DE known lncRNAs, and the biotypes of the reference
# transcripts matched by assembled transcripts (gffcompare classes =, c, m).
# Usage: Rscript knownlnc_summary.R <results_dir> <out_dir>

args <- commandArgs(trailingOnly = TRUE); ROOT <- args[1]; OUT <- args[2]
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
PRIMARY <- file.path(Sys.getenv("PROJECT_DIR"), "results")
REFGTF  <- file.path(Sys.getenv("PROJECT_DIR"), "reference/%s/annotation_stringtie.gtf")
XACC <- c(brahmanY = "NC_040105.1", ARSUCD2 = "NC_037357.1"); YACC <- c(brahmanY = "CM011803.1", ARSUCD2 = "NC_082638.1")
attr1 <- function(x, key) { m <- regmatches(x, regexec(paste0(key, ' "([^"]+)"'), x)); vapply(m, function(v) if (length(v) > 1) v[2] else NA_character_, "") }
summ <- list(); de_list <- list(); bt <- list()
for (ref in c("brahmanY", "ARSUCD2")) {
  rl <- readLines(sprintf(REFGTF, ref)); rl <- rl[grepl("\ttranscript\t", rl)]
  rg <- attr1(rl, "gene"); rg[is.na(rg)] <- attr1(rl[is.na(rg)], "gene_id"); names(rg) <- attr1(rl, "transcript_id")
  for (ml in c("200", "100")) {
    gl <- readLines(file.path(PRIMARY, "05b_gffcompare", ref, paste0("minlen", ml), "gffcmp.annotated.gtf"))
    gl <- gl[grepl("\ttranscript\t", gl)]
    tx <- attr1(gl, "transcript_id"); seqid <- sub("\t.*", "", gl); cref <- attr1(gl, "cmp_ref")
    seq <- setNames(seqid, tx); sym <- setNames(unname(rg[cref]), tx)
    for (set in c("mRNA", "knownlncRNA")) {
      f <- file.path(ROOT, "07_DE", ref, set, paste0("minlen", ml), "inputs", "classcode_eqcm_by_reference_biotype.tsv")
      if (file.exists(f)) { d <- read.delim(f); d$ref <- ref; d$track <- ml; d$run <- set; bt[[length(bt) + 1]] <- d }
    }
    base <- file.path(ROOT, "07_DE", ref, "knownlncRNA", paste0("minlen", ml))
    ex <- read.delim(file.path(base, "inputs", "knownlncRNA_exon_structure.tsv"), stringsAsFactors = FALSE)
    st <- setNames(ex$structure, ex$transcript_id)
    yx <- read.delim(file.path(base, "results", "Y_vs_X.tsv"), stringsAsFactors = FALSE)
    nc <- read.delim(file.path(base, "normalized", "normalized_counts_knownlncRNA.tsv"), row.names = 1, check.names = FALSE)
    t <- yx[!is.na(yx$padj), ]; s <- t[t$padj < 0.05, ]
    cls <- function(ids) ifelse(seq[ids] == XACC[ref], "X", ifelse(seq[ids] == YACC[ref], "Y", "other"))
    summ[[length(summ) + 1]] <- data.frame(ref, track = ml,
      selected = nrow(ex), selected_mono = sum(ex$structure == "monoexonic"),
      postfilter = nrow(nc), postfilter_mono = sum(st[rownames(nc)] == "monoexonic", na.rm = TRUE),
      tested = nrow(t), tested_mono = sum(st[t$transcript_id] == "monoexonic", na.rm = TRUE),
      DE = nrow(s), DE_mono = sum(st[s$transcript_id] == "monoexonic", na.rm = TRUE),
      DE_higher_in_Y = sum(s$log2FoldChange > 0), DE_lower_in_Y = sum(s$log2FoldChange < 0),
      DE_X = sum(cls(s$transcript_id) == "X"), DE_Y = sum(cls(s$transcript_id) == "Y"),
      tested_X = sum(cls(t$transcript_id) == "X"), tested_Y = sum(cls(t$transcript_id) == "Y"),
      pct_DE = round(100 * nrow(s) / nrow(t), 2))
    if (nrow(s)) de_list[[length(de_list) + 1]] <- data.frame(ref, track = ml, transcript_id = s$transcript_id,
      gene = unname(sym[s$transcript_id]), structure = unname(st[s$transcript_id]), chrom = unname(cls(s$transcript_id)),
      log2FC = round(s$log2FoldChange, 2), log2FC_shrunk = round(s$log2FoldChange_shrunk, 2), padj = signif(s$padj, 3))
  }
}
w <- function(x, f) write.table(do.call(rbind, x), file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)
w(summ, "knownlnc_summary.tsv"); w(de_list, "knownlnc_DE_Y_vs_X.tsv"); w(bt, "classcode_eqcm_biotype_composition.tsv")
cat("written to", OUT, "\n")
