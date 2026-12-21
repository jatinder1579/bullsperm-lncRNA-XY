# s5_impact.R - sex-linkage tests before and after removing the flagged transcripts. Usage: Rscript s5_impact.R OUT_DIR

args <- commandArgs(trailingOnly = TRUE); OUT <- args[1]
RR      <- Sys.getenv("PROJECT_DIR")
PRIMARY <- file.path(Sys.getenv("PROJECT_DIR"), "results")
rd <- function(p) read.delim(p, stringsAsFactors = FALSE, check.names = FALSE)
log <- character(); say <- function(...) { s <- paste0(...); log <<- c(log, s); cat(s, "\n") }

ta   <- rd(file.path(OUT, "s1_tested_all.tsv"))
cp   <- rd(file.path(OUT, "s3_copies.tsv"))
blk  <- rd(file.path(OUT, "s2_par_blocks.tsv"))
gl   <- rd(file.path(OUT, "s1_gene_locations_XY.tsv"))
dual <- readLines(file.path(OUT, "s1_dual_XY_symbols_ARSUCD2.txt"))
sc   <- rd(file.path(OUT, "s1_scope_symbols.tsv"))
bx <- gl[gl$ref == "brahmanY" & gl$seqid == "NC_040105.1" & gl$gene %in% dual & !grepl("^(TRN|MIR)", gl$gene), ]
bx <- bx[order(bx$start), ]; cl <- cumsum(c(1, bx$start[-1] - cummax(bx$end)[-nrow(bx)] >= 5e6)); big <- bx[cl == as.integer(names(which.max(table(cl)))), ]
bxs <- min(big$start); bxe <- max(big$end); if (bxs <= 2e6) bxs <- 1; if (146092946 - bxe <= 2e6) bxe <- 146092946
blk <- rbind(blk, data.frame(seqid = "NC_040105.1", start = bxs, end = bxe, n_dual_genes = nrow(big)))
inblk <- function(seqid, s, e) { b <- blk[match(seqid, blk$seqid), ]; !is.na(b$start) & e >= b$start & s <= b$end }

cp$id <- sub("^[^_]+__[XY]__", "", cp$query); cp$track <- sub("^t", "", sub("__.*", "", cp$query))
tcopy <- with(cp[grepl("^t", cp$query) & cp$flag == "copy", ], paste(track, id))
rsym  <- unique(sub("__.*", "", sub("^r__[XY]__", "", cp$query[grepl("^r__", cp$query) & cp$flag == "copy"])))
par_sym <- unique(gl$gene[gl$ref == "ARSUCD2" & inblk(gl$seqid, gl$start, gl$end)])
flag_sym <- sort(unique(c(dual, rsym, par_sym)))
ta$f_dual <- !is.na(ta$symbol) & ta$symbol %in% dual
ta$f_par  <- ta$cls %in% c("X", "Y") & inblk(ta$seqid, ta$start, ta$end)
ta$f_copy <- ta$ref == "ARSUCD2" & paste(ta$track, ta$transcript_id) %in% tcopy
ta$f_rsym <- !is.na(ta$symbol) & ta$symbol %in% c(rsym, par_sym)
ta$flag   <- ta$cls %in% c("X", "Y") & (ta$f_dual | ta$f_par | ta$f_copy | ta$f_rsym)
ta$flag_new <- ta$flag & !(ta$cls == "Y" & ta$f_dual & !(ta$f_par | ta$f_copy | ta$f_rsym))
fl <- ta[ta$flag, c("ref", "track", "transcript_id", "cls", "seqid", "start", "end", "symbol", "log2FoldChange", "padj", "sig",
                    "f_dual", "f_par", "f_copy", "f_rsym")]
write.table(fl, file.path(OUT, "s5_flagged_tested_transcripts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say(sprintf("brahmanY X PAR block (from %d ARSUCD2 dual symbols on the Brahman X): %d-%d", nrow(big), bxs, bxe))
say("FLAGGED TESTED SEX-LINKED TRANSCRIPTS (dual X/Y symbol, in PAR block, >=95%/80% copy, or symbol flagged in ARSUCD2)")
for (k in unique(paste(ta$ref, ta$track))) { d <- ta[paste(ta$ref, ta$track) == k & ta$cls %in% c("X", "Y"), ]
  say(sprintf("  %-13s X: %d of %d flagged (%d sig)   Y: %d of %d flagged (%d sig; %d not dual-annotated)", k,
    sum(d$flag & d$cls == "X"), sum(d$cls == "X"), sum(d$flag & d$cls == "X" & d$sig),
    sum(d$flag & d$cls == "Y"), sum(d$cls == "Y"), sum(d$flag & d$cls == "Y" & d$sig), sum(d$flag & !d$f_dual & d$cls == "Y"))) }

s15 <- function(d) {
  r <- do.call(rbind, lapply(c("brahmanY", "ARSUCD2"), function(ref) do.call(rbind, lapply(c("200", "100"), function(ml) {
    t <- d[d$ref == ref & d$track == ml, ]; DT <- sum(t$sig); BT <- nrow(t)
    do.call(rbind, lapply(c("X", "Y", "SEX"), function(cl) {
      on <- if (cl == "SEX") t$cls %in% c("X", "Y") else t$cls == cl
      DC <- sum(on & t$sig); BC <- sum(on)
      f <- fisher.test(matrix(c(DC, DT - DC, BC - DC, (BT - BC) - (DT - DC)), 2))
      data.frame(ref, minlen = ml, class = cl, DE_on_class = DC, DE_total = DT, BG_on_class = BC, BG_total = BT,
                 odds_ratio = unname(f$estimate), ci_low = f$conf.int[1], ci_high = f$conf.int[2], p_value = f$p.value)
    }))
  }))))
  r$p_adj_BH <- p.adjust(r$p_value, "BH"); r
}
p15 <- rd(file.path(RR, "qc_report", "sexlinked_mrna_results.tsv"))
v0 <- s15(ta); v1 <- s15(ta[!ta$flag, ])
ctl15 <- all(v0$DE_on_class == p15$DE_on_class, v0$BG_total == p15$BG_total, v0$BG_on_class == p15$BG_on_class,
             abs(v0$odds_ratio - p15$odds_ratio) < 1e-6 | (is.na(p15$odds_ratio)), abs(v0$p_adj_BH - p15$p_adj_BH) < 1e-12 * pmax(1, p15$p_adj_BH))
say(""); say("POSITIVE CONTROL S15 (recomputed vs published qc_report/sexlinked_mrna_results.tsv): ", ifelse(ctl15, "PASS", "FAIL"))
o15 <- rbind(cbind(version = "published", v0), cbind(version = "excluding_flagged", v1))
write.table(o15, file.path(OUT, "s5_S15_before_after.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("S15 (X and Y rows): DE on class / DE total; tested on class / tested; OR (95% CI); BH p")
for (i in which(v0$class != "SEX")) say(sprintf("  %-8s %s %s  before %d/%d; %d/%d; OR %.2f (%.2f-%.2f); %.2g   after %d/%d; %d/%d; OR %.2f (%.2f-%.2f); %.2g",
  v0$ref[i], v0$minlen[i], v0$class[i], v0$DE_on_class[i], v0$DE_total[i], v0$BG_on_class[i], v0$BG_total[i], v0$odds_ratio[i], v0$ci_low[i], v0$ci_high[i], v0$p_adj_BH[i],
  v1$DE_on_class[i], v1$DE_total[i], v1$BG_on_class[i], v1$BG_total[i], v1$odds_ratio[i], v1$ci_low[i], v1$ci_high[i], v1$p_adj_BH[i]))

s16 <- function(d) do.call(rbind, lapply(split(d[d$cls == "X", ], paste(d$ref[d$cls == "X"], d$track[d$cls == "X"])), function(x) {
  xs <- x[x$sig, ]; xn <- x[!x$sig, ]
  data.frame(ref = x$ref[1], track = x$track[1], X_tested = nrow(x), pct_lower = round(100 * mean(x$log2FoldChange < 0), 1),
             sig_n = nrow(xs), sig_pct_lower = round(100 * mean(xs$log2FoldChange < 0), 1),
             nonsig_n = nrow(xn), nonsig_pct_lower = round(100 * mean(xn$log2FoldChange < 0), 1)) }))
s17 <- function(d) do.call(rbind, lapply(split(d[d$cls == "Y", ], d$track[d$cls == "Y"]), function(y) {
  ys <- y[y$sig, ]; yn <- y[!y$sig, ]
  data.frame(ref = y$ref[1], track = y$track[1], Y_tested = nrow(y), pct_higher = round(100 * mean(y$log2FoldChange > 0), 1),
             sig_n = nrow(ys), sig_pct_higher = round(100 * mean(ys$log2FoldChange > 0), 1),
             nonsig_n = nrow(yn), nonsig_pct_higher = round(100 * mean(yn$log2FoldChange > 0), 1),
             dual_XY_symbol_tx = sum(y$f_dual), pct_higher_excl_dual = round(100 * mean(y$log2FoldChange[!y$f_dual] > 0), 1),
             sig_genes = paste(sort(unique(paste0(ys$symbol, ifelse(ys$log2FoldChange > 0, "(+)", "(-)")))), collapse = ",")) }))
p16 <- rd(file.path(RR, "qc_report/derived/S16_X_direction.tsv")); p17 <- rd(file.path(RR, "qc_report/derived/S17_Y_direction.tsv"))
a16 <- s16(ta); b16 <- s16(ta[!ta$flag, ]); a17 <- s17(ta); b17 <- s17(ta[!ta$flag, ])
m16 <- merge(p16, a16, by = c("ref", "track")); m17 <- merge(p17, a17, by = c("ref", "track"))
ctl16 <- nrow(m16) == 4 && all(m16$X_tested.x == m16$X_tested.y, m16$pct_lower.x == m16$pct_lower.y, m16$sig_pct_lower.x == m16$sig_pct_lower.y, m16$nonsig_pct_lower.x == m16$nonsig_pct_lower.y)
ctl17 <- nrow(m17) == 2 && all(m17$Y_tested.x == m17$Y_tested.y, m17$pct_higher.x == m17$pct_higher.y, m17$sig_pct_higher.x == m17$sig_pct_higher.y,
  m17$dual_XY_symbol_tx.x == m17$dual_XY_symbol_tx.y, m17$pct_higher_excl_dual.x == m17$pct_higher_excl_dual.y, m17$sig_genes.x == m17$sig_genes.y)
say(""); say("POSITIVE CONTROL S16: ", ifelse(ctl16, "PASS", "FAIL"), "   S17: ", ifelse(ctl17, "PASS", "FAIL"))
write.table(rbind(cbind(version = "published", a16), cbind(version = "excluding_flagged", b16)), file.path(OUT, "s5_S16_before_after.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rbind(cbind(version = "published", a17), cbind(version = "excluding_flagged", b17)), file.path(OUT, "s5_S17_before_after.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("S16 X-linked lower in Y_sperm, % (all / sig / non-sig; n tested, n sig): before -> after")
for (i in seq_len(nrow(a16))) say(sprintf("  %-8s %s  %.1f/%.1f/%.1f (%d, %d) -> %.1f/%.1f/%.1f (%d, %d)", a16$ref[i], a16$track[i],
  a16$pct_lower[i], a16$sig_pct_lower[i], a16$nonsig_pct_lower[i], a16$X_tested[i], a16$sig_n[i],
  b16$pct_lower[i], b16$sig_pct_lower[i], b16$nonsig_pct_lower[i], b16$X_tested[i], b16$sig_n[i]))
say("S17 ARSUCD2 Y-linked higher in Y_sperm, % (all / sig / non-sig; n tested, n sig): before -> after")
for (i in seq_len(nrow(a17))) say(sprintf("  %s  %.1f/%.1f/%.1f (%d, %d); excl. duals %.1f -> %.1f/%.1f/%.1f (%d, %d)", a17$track[i],
  a17$pct_higher[i], a17$sig_pct_higher[i], a17$nonsig_pct_higher[i], a17$Y_tested[i], a17$sig_n[i], a17$pct_higher_excl_dual[i],
  b17$pct_higher[i], b17$sig_pct_higher[i], b17$nonsig_pct_higher[i], b17$Y_tested[i], b17$sig_n[i]))
say("  sig genes before: ", paste(a17$track, a17$sig_genes, collapse = " | "))
say("  sig genes after : ", paste(b17$track, b17$sig_genes, collapse = " | "))

ys <- ta[ta$ref == "ARSUCD2" & ta$cls == "Y" & ta$sig, c("track", "transcript_id", "symbol", "start", "end", "log2FoldChange", "padj", "f_dual", "f_par", "f_copy", "f_rsym")]
write.table(ys, file.path(OUT, "s5_R5_sigY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say(""); say("R5 SIGNIFICANT Y-LINKED TRANSCRIPTS (ARSUCD2): flags")
for (i in seq_len(nrow(ys))) say(sprintf("  %s %-16s %-14s Y:%d-%d  LFC %+.2f padj %.3g  dual=%s PAR=%s copy=%s symbolflag=%s", ys$track[i], ys$transcript_id[i], ys$symbol[i],
  ys$start[i], ys$end[i], ys$log2FoldChange[i], ys$padj[i], ys$f_dual[i], ys$f_par[i], ys$f_copy[i], ys$f_rsym[i]))

say(""); say("FLAGGED SYMBOLS (ARSUCD2 PAR-block genes, dual X/Y, >=95%/80% reference copies): ", length(flag_sym))
mem <- sc[sc$symbol %in% flag_sym, c("symbol", "sources", "ARSUCD2_class", "brahmanY_class", "crossref")]
mem$PAR_block <- mem$symbol %in% par_sym; mem$dual <- mem$symbol %in% dual; mem$ref_copy <- mem$symbol %in% rsym
write.table(mem, file.path(OUT, "s5_flagged_symbols_membership.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
say("  in R6.3 panel: ", paste(mem$symbol[grepl("panel_R6.3", mem$sources)], collapse = ", "), if (!any(grepl("panel_R6.3", mem$sources))) "none")
for (ref in c("ARSUCD2", "brahmanY")) say("  in R7 SEXLINKED query (", ref, "): ",
  paste(mem$symbol[grepl(paste0("R7_SEXLINKED_", ref), mem$sources)], collapse = ", "))
say("  cross-reference notes for all scope symbols: ", paste(names(table(sc$crossref)), table(sc$crossref), sep = " = ", collapse = "; "))

say(""); say("lncRNA ADD-ON (ARSUCD2, Y_vs_X): tested / significant lncRNAs on X and Y, and those inside the PAR blocks")
co <- function(p) { l <- readLines(p); l <- l[grepl("\t(transcript|exon)\t", l)]; f <- do.call(rbind, strsplit(sub("\t[^\t]*$", "", l), "\t"))
  d <- data.frame(id = sub('.*transcript_id "([^"]+)".*', "\\1", l), seqid = f[, 1], s = as.integer(f[, 4]), e = as.integer(f[, 5]))
  d <- d[d$seqid %in% blk$seqid, ]; a <- aggregate(cbind(s) ~ id + seqid, d, min); a$e <- aggregate(e ~ id + seqid, d, max)$e; a }
for (arm in c("multi", "mono")) for (ml in c("200", "100")) {
  de <- if (arm == "multi") file.path(RR, "results/07_DE/ARSUCD2/lncRNA", paste0("minlen", ml), "results/Y_vs_X.tsv")
        else file.path(RR, "results/mono_arm/ARSUCD2/07_DE/lncRNA", paste0("minlen", ml), "results/Y_vs_X.tsv")
  g  <- if (arm == "multi") file.path(PRIMARY, "05b_gffcompare/ARSUCD2", paste0("minlen", ml), "gffcmp.annotated.gtf")
        else file.path(RR, "results/mono_arm/ARSUCD2/06_feelnc", paste0("minlen", ml), "comparison/lncRNA_intersection.gtf")
  t <- rd(de); t <- t[!is.na(t$padj), ]; c <- co(g); m <- merge(t, c, by.x = "transcript_id", by.y = "id")
  m$inpar <- inblk(m$seqid, m$s, m$e)
  for (ch in blk$seqid) { d <- m[m$seqid == ch, ]
    say(sprintf("  %-5s %s %s: tested %d (sig %d); inside PAR block %d (sig %d)%s", arm, ml, ch, nrow(d), sum(d$padj < 0.05), sum(d$inpar), sum(d$inpar & d$padj < 0.05),
      if (any(d$inpar & d$padj < 0.05)) paste0(" -> ", paste(sprintf("%s %+.2f", d$transcript_id[d$inpar & d$padj < 0.05], d$log2FoldChange[d$inpar & d$padj < 0.05]), collapse = ", ")) else "")) }
}
writeLines(log, file.path(OUT, "s5_summary.txt"))
