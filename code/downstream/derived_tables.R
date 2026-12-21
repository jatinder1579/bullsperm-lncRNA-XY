# derived_tables.R - direction of X- and Y-linked transcripts (Tables S16, S17), abundance ratios without a
# significance filter (S19), DE direction by chromosome class (S20), condition-only transcripts and blood-cell markers.
# Usage: Rscript derived_tables.R <results_dir> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
ROOT <- args[1]; OUT <- args[2]
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
PRIMARY <- file.path(Sys.getenv("PROJECT_DIR"), "results")
REFGTF  <- file.path(Sys.getenv("PROJECT_DIR"), "reference/%s/annotation_stringtie.gtf")
SHEET   <- file.path(Sys.getenv("PROJECT_DIR"), "code/pipeline/sample_sheet.tsv")
XACC <- c(brahmanY = "NC_040105.1", ARSUCD2 = "NC_037357.1")
YACC <- c(brahmanY = "CM011803.1",  ARSUCD2 = "NC_082638.1")
REFS <- c("brahmanY", "ARSUCD2"); MLS <- c("200", "100")
MARKERS <- c("PTPRC","CD3E","LYZ","S100A8","S100A9","CSF1R","AIF1","ITGAM","TYROBP","HBB","HBA1","HBA",
             "CD68","CD14","CD19","CD4","CD8A","MS4A1")

sh <- read.table(SHEET, comment.char = "", header = FALSE, sep = "\t", skip = 2, col.names = c("acc","cond","rep"))
libs <- split(sh$acc, sh$cond)

attr1 <- function(x, key) { m <- regmatches(x, regexec(paste0(key, ' "([^"]+)"'), x)); vapply(m, function(v) if (length(v) > 1) v[2] else NA_character_, "") }
tx_info <- function(ref, ml) {
  l <- readLines(file.path(PRIMARY, "05b_gffcompare", ref, paste0("minlen", ml), "gffcmp.annotated.gtf"))
  l <- l[grepl("\ttranscript\t", l)]
  f <- do.call(rbind, strsplit(sub("\t[^\t]*$", "", l), "\t"))
  data.frame(tx = attr1(l, "transcript_id"), seqid = f[, 1], gene = attr1(l, "gene_name"),
             ref_gene = attr1(l, "ref_gene_id"), cmp_ref = attr1(l, "cmp_ref"), stringsAsFactors = FALSE)
}
ref_symbols_xy <- function(ref) {
  l <- readLines(sprintf(REFGTF, ref)); l <- l[grepl("\ttranscript\t", l)]
  s <- sub("\t.*", "", l); g <- attr1(l, "gene"); g[is.na(g)] <- attr1(l[is.na(g)], "gene_id")
  intersect(unique(g[s == XACC[ref]]), unique(g[s == YACC[ref]]))
}
ref_tx_gene <- function(ref) {
  l <- readLines(sprintf(REFGTF, ref)); l <- l[grepl("\ttranscript\t", l)]
  g <- attr1(l, "gene"); g[is.na(g)] <- attr1(l[is.na(g)], "gene_id"); setNames(g, attr1(l, "transcript_id"))
}
chrom_class <- function(seqid, ref) ifelse(seqid == XACC[ref], "X", ifelse(seqid == YACC[ref], "Y", "other"))
rd <- function(p) read.delim(p, stringsAsFactors = FALSE, check.names = FALSE)

s16 <- s17 <- s19 <- s20 <- leuk <- excl <- list()
for (ref in REFS) {
  xy_sym <- ref_symbols_xy(ref); rtg <- ref_tx_gene(ref)
  for (ml in MLS) {
    ti <- tx_info(ref, ml)
    sym <- unname(rtg[ti$tx]); miss <- is.na(sym); sym[miss] <- unname(rtg[ti$cmp_ref[miss]])
    miss <- is.na(sym); sym[miss] <- ifelse(is.na(ti$gene[miss]), ti$ref_gene[miss], ti$gene[miss]); names(sym) <- ti$tx
    seq <- setNames(ti$seqid, ti$tx)
    base <- file.path(ROOT, "07_DE", ref, "mRNA", paste0("minlen", ml))
    yx <- rd(file.path(base, "results", "Y_vs_X.tsv"))
    xu <- rd(file.path(base, "results", "X_vs_unsorted.tsv"))
    for (nm in c("yx", "xu")) { d <- get(nm); d$cls <- chrom_class(seq[d$transcript_id], ref); assign(nm, d) }
    t <- yx[!is.na(yx$padj), ]
    x <- t[t$cls == "X", ]; xs <- x[x$padj < 0.05, ]; xn <- x[x$padj >= 0.05, ]
    s16[[length(s16) + 1]] <- data.frame(ref, track = ml, X_tested = nrow(x), lower_in_Y = sum(x$log2FoldChange < 0),
      higher_in_Y = sum(x$log2FoldChange > 0), pct_lower = round(100 * mean(x$log2FoldChange < 0), 1),
      sig_n = nrow(xs), sig_pct_lower = round(100 * mean(xs$log2FoldChange < 0), 1),
      nonsig_n = nrow(xn), nonsig_pct_lower = round(100 * mean(xn$log2FoldChange < 0), 1))
    y <- t[t$cls == "Y", ]
    if (nrow(y) > 0) {
      ys <- y[y$padj < 0.05, ]; yn <- y[y$padj >= 0.05, ]
      dual <- !is.na(sym[y$transcript_id]) & sym[y$transcript_id] %in% xy_sym
      s17[[length(s17) + 1]] <- data.frame(ref, track = ml, Y_tested = nrow(y), higher_in_Y = sum(y$log2FoldChange > 0),
        lower_in_Y = sum(y$log2FoldChange < 0), pct_higher = round(100 * mean(y$log2FoldChange > 0), 1),
        sig_n = nrow(ys), sig_pct_higher = round(100 * mean(ys$log2FoldChange > 0), 1),
        nonsig_n = nrow(yn), nonsig_pct_higher = round(100 * mean(yn$log2FoldChange > 0), 1),
        dual_XY_symbol_tx = sum(dual), pct_higher_excl_dual = round(100 * mean(y$log2FoldChange[!dual] > 0), 1),
        sig_genes = paste(sort(unique(paste0(sym[ys$transcript_id], ifelse(ys$log2FoldChange > 0, "(+)", "(-)")))), collapse = ","))
    }
    for (nm in c("yx", "xu")) {
      d <- get(nm); d <- d[!is.na(d$padj) & d$padj < 0.05, ]
      s20[[length(s20) + 1]] <- data.frame(ref, track = ml, contrast = ifelse(nm == "yx", "Y_vs_X", "X_vs_unsorted"),
        X_pos = sum(d$cls == "X" & d$log2FoldChange > 0), X_neg = sum(d$cls == "X" & d$log2FoldChange < 0),
        Y_pos = sum(d$cls == "Y" & d$log2FoldChange > 0), Y_neg = sum(d$cls == "Y" & d$log2FoldChange < 0),
        other_sig = sum(d$cls == "other"),
        autosomal_placed_sig = sum(d$cls == "other" & grepl("^NC_", seq[d$transcript_id])))
    }
    sets <- list(mRNA_multi = file.path(base, "normalized", "normalized_counts_mRNA.tsv"),
                 lncRNA_multi = file.path(PRIMARY, "07_DE", ref, "lncRNA", paste0("minlen", ml), "normalized", "normalized_counts_lncRNA.tsv"),
                 lncRNA_mono  = file.path(PRIMARY, "mono_arm", ref, "07_DE", "lncRNA", paste0("minlen", ml), "normalized", "normalized_counts_lncRNA.tsv"))
    for (sn in names(sets)) {
      nc <- read.delim(sets[[sn]], row.names = 1, check.names = FALSE)
      ci <- chrom_class(seq[rownames(nc)], ref)
      for (cl in c("X", "Y")) {
        m <- nc[ci == cl & !is.na(ci), , drop = FALSE]; if (nrow(m) == 0) next
        mx <- rowMeans(m[, libs$X_sperm]); my <- rowMeans(m[, libs$Y_sperm])
        hi <- if (cl == "X") mx else my; lo <- if (cl == "X") my else mx
        r <- log2((hi + 1) / (lo + 1)); nz <- r[r != 0]
        s19[[length(s19) + 1]] <- data.frame(ref, set = sn, track = ml, class = cl, n = length(r),
          mean_ratio = round(mean(hi) / mean(lo), 2), median_ratio = round(2^median(r), 2),
          pct_concordant = round(100 * mean(nz > 0), 1),
          wilcoxon_p = signif(wilcox.test(r, mu = 0, alternative = "greater")$p.value, 2),
          sign_p = signif(binom.test(sum(nz > 0), length(nz), 0.5, alternative = "greater")$p.value, 2))
      }
    }
    for (sn in c("mRNA_multi", "lncRNA_multi")) {
      nc <- read.delim(sets[[sn]], row.names = 1, check.names = FALSE)
      lv <- list(transcript = nc)
      if (sn == "mRNA_multi") { gg <- sym[rownames(nc)]; ok <- !is.na(gg); lv$gene <- rowsum(nc[ok, ], gg[ok]) }
      for (lev in names(lv)) {
        m <- lv[[lev]]
        det <- sapply(c("unsorted", "X_sperm", "Y_sperm"), function(cn) rowSums(m[, libs[[cn]]] >= 5) >= 2)
        only <- function(k) det[, k] & rowSums(det) == 1
        u <- rowMeans(m[only("unsorted"), libs$unsorted, drop = FALSE])
        excl[[length(excl) + 1]] <- data.frame(ref, set = sn, track = ml, level = lev,
          unsorted_only = sum(only("unsorted")), X_only = sum(only("X_sperm")), Y_only = sum(only("Y_sperm")),
          u_median = round(median(u), 1), u_mean = round(mean(u), 1), u_max = round(max(u), 1),
          u_pct_above10 = round(100 * mean(u > 10), 0))
      }
    }
    if (ml == "200") {
      nc <- read.delim(file.path(base, "normalized", "normalized_counts_mRNA.tsv"), row.names = 1, check.names = FALSE)
      g <- sym[rownames(nc)]
      for (mk in MARKERS) {
        m <- nc[!is.na(g) & g == mk, , drop = FALSE]
        if (nrow(m) == 0) { leuk[[length(leuk) + 1]] <- data.frame(ref, marker = mk, n_tx = 0, X = NA, Y = NA, unsorted = NA); next }
        v <- colSums(m)
        leuk[[length(leuk) + 1]] <- data.frame(ref, marker = mk, n_tx = nrow(m), X = round(mean(v[libs$X_sperm]), 1),
          Y = round(mean(v[libs$Y_sperm]), 1), unsorted = round(mean(v[libs$unsorted]), 1))
      }
    }
  }
}
w <- function(x, f) write.table(do.call(rbind, x), file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)
w(s16, "S16_X_direction.tsv"); w(s17, "S17_Y_direction.tsv"); w(s19, "S19_gradient.tsv")
w(s20, "S20_sig_direction_by_class.tsv"); w(leuk, "leukocyte_markers_min200.tsv")
w(excl, "R63_condition_exclusive.tsv")
cat("derived tables written to", OUT, "\n")
