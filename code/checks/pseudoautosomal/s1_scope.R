# s1_scope.R - chromosome of every gene symbol in both annotations, the tested sex-linked transcripts, and the
# query GTFs for the BLAST step. Usage: Rscript s1_scope.R OUT_DIR

args <- commandArgs(trailingOnly = TRUE); OUT <- args[1]
RR      <- Sys.getenv("PROJECT_DIR")
PRIMARY <- file.path(Sys.getenv("PROJECT_DIR"), "results")
REFGTF  <- file.path(Sys.getenv("PROJECT_DIR"), "reference/%s/annotation_stringtie.gtf")
XACC <- c(brahmanY = "NC_040105.1", ARSUCD2 = "NC_037357.1")
YACC <- c(brahmanY = "CM011803.1",  ARSUCD2 = "NC_082638.1")
REFS <- c("brahmanY", "ARSUCD2"); MLS <- c("200", "100")
PANEL   <- c("BGN","GATA1","HDAC6","IGSF1","NAP1L3","PDHA1","PRRG3","WAS","SYP","DKC1","SLC6A8",
             "PRAF2","FAM50A","ZBTB33","ZMYM3")
XYPAIRS <- c("USP9X","USP9Y","DDX3X","DDX3Y","EIF1AX","EIF1AY","ZFX","ZFY","KDM6A","UTY",
             "KDM5C","KDM5D","AMELX","AMELY","PLCXD1")

attr1 <- function(x, key) { m <- regmatches(x, regexec(paste0(key, ' "([^"]+)"'), x)); vapply(m, function(v) if (length(v) > 1) v[2] else NA_character_, "") }
gtf_lines <- function(path, feature, seqids = NULL) {
  aw <- if (is.null(seqids)) sprintf("$3==\"%s\"", feature)
        else sprintf("$3==\"%s\" && (%s)", feature, paste0("$1==\"", seqids, "\"", collapse = " || "))
  readLines(pipe(sprintf("awk -F'\\t' '%s' %s", aw, path)))
}
cols <- function(l) do.call(rbind, strsplit(sub("\t[^\t]*$", "", l), "\t"))
chrom_class <- function(seqid, ref, len) ifelse(seqid == XACC[ref], "X", ifelse(seqid == YACC[ref], "Y",
  ifelse(grepl("^NC_", seqid) & len[seqid] > 1e6, "autosome", ifelse(grepl("^NC_", seqid), "MT", "unplaced"))))
fai <- function(ref) { f <- read.delim(paste0(sub("annotation_stringtie.gtf", "genome.fa.fai", sprintf(REFGTF, ref))), header = FALSE)
  setNames(f$V2, f$V1) }

reftx <- list(); xy_sym <- list()
for (ref in REFS) {
  l <- gtf_lines(sprintf(REFGTF, ref), "transcript"); f <- cols(l)
  g <- attr1(l, "gene"); g[is.na(g)] <- attr1(l[is.na(g)], "gene_id")
  reftx[[ref]] <- data.frame(ref, seqid = f[, 1], start = as.integer(f[, 4]), end = as.integer(f[, 5]), strand = f[, 7],
    tx = attr1(l, "transcript_id"), gene = g, biotype = attr1(l, "transcript_biotype"), stringsAsFactors = FALSE)
  reftx[[ref]]$cls <- chrom_class(reftx[[ref]]$seqid, ref, fai(ref))
  r <- reftx[[ref]]; xy_sym[[ref]] <- intersect(unique(r$gene[r$seqid == XACC[ref]]), unique(r$gene[r$seqid == YACC[ref]]))
  cat(ref, ": reference transcripts", nrow(r), "; symbols on both X and Y", length(xy_sym[[ref]]), "\n")
}
writeLines(sort(xy_sym$ARSUCD2), file.path(OUT, "s1_dual_XY_symbols_ARSUCD2.txt"))

gl <- do.call(rbind, lapply(REFS, function(ref) {
  r <- reftx[[ref]]; r <- r[r$cls %in% c("X", "Y"), ]
  a <- do.call(rbind, lapply(split(r, paste(r$seqid, r$gene)), function(d) data.frame(ref, seqid = d$seqid[1], cls = d$cls[1],
    gene = d$gene[1], start = min(d$start), end = max(d$end), n_tx = nrow(d),
    biotypes = paste(sort(unique(ifelse(is.na(d$biotype), "NA", d$biotype))), collapse = ","), stringsAsFactors = FALSE)))
  a$dual_XY <- a$gene %in% xy_sym[[ref]]
  a[order(a$seqid, a$start), ]
}))
write.table(gl, file.path(OUT, "s1_gene_locations_XY.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

tested <- list(); gff <- list()
for (ref in REFS) {
  rtg <- setNames(reftx[[ref]]$gene, reftx[[ref]]$tx); len <- fai(ref)
  for (ml in MLS) {
    p <- file.path(PRIMARY, "05b_gffcompare", ref, paste0("minlen", ml), "gffcmp.annotated.gtf")
    l <- gtf_lines(p, "transcript"); f <- cols(l)
    ti <- data.frame(tx = attr1(l, "transcript_id"), seqid = f[, 1], start = as.integer(f[, 4]), end = as.integer(f[, 5]),
                     strand = f[, 7], gene = attr1(l, "gene_name"), ref_gene = attr1(l, "ref_gene_id"),
                     cmp_ref = attr1(l, "cmp_ref"), class_code = attr1(l, "class_code"), stringsAsFactors = FALSE)
    sym <- unname(rtg[ti$tx]); miss <- is.na(sym); sym[miss] <- unname(rtg[ti$cmp_ref[miss]])
    miss <- is.na(sym); sym[miss] <- ifelse(is.na(ti$gene[miss]), ti$ref_gene[miss], ti$gene[miss])
    ti$symbol <- sym; rownames(ti) <- ti$tx
    yx <- read.delim(file.path(RR, "results/07_DE", ref, "mRNA", paste0("minlen", ml), "results", "Y_vs_X.tsv"), stringsAsFactors = FALSE)
    t <- yx[!is.na(yx$padj), c("transcript_id", "baseMean", "log2FoldChange", "padj")]
    m <- ti[t$transcript_id, ]
    stopifnot(!any(is.na(m$tx)))
    tested[[paste(ref, ml)]] <- data.frame(ref, track = ml, t, seqid = m$seqid, cls = chrom_class(m$seqid, ref, len),
      start = m$start, end = m$end, strand = m$strand, symbol = m$symbol, cmp_ref = m$cmp_ref, class_code = m$class_code,
      sig = t$padj < 0.05, stringsAsFactors = FALSE)
    if (ref == "ARSUCD2") gff[[ml]] <- p
  }
}
tested <- do.call(rbind, tested)
write.table(tested, file.path(OUT, "s1_tested_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sx <- tested[tested$cls %in% c("X", "Y"), ]
write.table(sx, file.path(OUT, "s1_tested_sexlinked.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(table(paste(sx$ref, sx$track), sx$cls))

src <- list()
add <- function(s, tag) for (v in unique(s[!is.na(s)])) src[[v]] <<- unique(c(src[[v]], tag))
for (ref in REFS) for (cl in c("X", "Y")) add(sx$symbol[sx$ref == ref & sx$cls == cl], paste0("tested_", cl, "_", ref))
add(sx$symbol[sx$ref == "ARSUCD2" & sx$cls == "Y" & sx$sig], "sig_Y_ARSUCD2")
add(PANEL, "panel_R6.3"); add(XYPAIRS, "XY_pair_watch")
add(unique(grep("^TSPY", reftx$ARSUCD2$gene, value = TRUE)), "XY_pair_watch")
for (ref in REFS) for (ml in MLS) {
  q <- readLines(file.path(RR, "qc_report", sprintf(".aut_q_SEXLINKED_%s_%s.txt", ref, ml)))
  add(q, paste0("R7_SEXLINKED_", ref))
}
add(xy_sym$ARSUCD2, "dual_XY_ARSUCD2")
where <- function(ref, s) { r <- reftx[[ref]][reftx[[ref]]$gene == s, ]
  if (!nrow(r)) return(c("absent", "")); c(paste(sort(unique(r$cls)), collapse = "+"), paste(sort(unique(r$seqid)), collapse = ",")) }
sc <- do.call(rbind, lapply(names(src), function(s) {
  a <- where("ARSUCD2", s); b <- where("brahmanY", s)
  aa <- setdiff(strsplit(a[1], "\\+")[[1]], "Y"); bb <- strsplit(b[1], "\\+")[[1]]
  note <- if (a[1] == "absent" || b[1] == "absent") "absent_in_one_reference"
          else if (grepl("Y", a[1]) && !length(aa) && "X" %in% bb) "Y_in_ARSUCD2_X_in_brahmanY"
          else if (grepl("Y", a[1]) && !length(aa)) "Y_only_in_ARSUCD2 (graft unannotated: expected)"
          else if (!setequal(aa, bb)) "chromosome_class_differs" else "consistent"
  data.frame(symbol = s, sources = paste(sort(src[[s]]), collapse = ";"), ARSUCD2_class = a[1], ARSUCD2_seqids = a[2],
             brahmanY_class = b[1], brahmanY_seqids = b[2], crossref = note, stringsAsFactors = FALSE)
}))
sc <- sc[order(sc$crossref, sc$symbol), ]
write.table(sc, file.path(OUT, "s1_scope_symbols.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("scope symbols:", nrow(sc), "\n"); print(table(sc$crossref))

XY <- c(XACC["ARSUCD2"], YACC["ARSUCD2"])
qa <- character()
for (ml in MLS) {
  ids <- sx$transcript_id[sx$ref == "ARSUCD2" & sx$track == ml]
  l <- readLines(pipe(sprintf("awk -F'\\t' '($1==\"%s\" || $1==\"%s\") && ($3==\"transcript\" || $3==\"exon\")' %s", XY[1], XY[2], gff[[ml]])))
  id <- attr1(l, "transcript_id"); l <- l[id %in% ids]; id <- id[id %in% ids]
  stopifnot(setequal(unique(id), ids))
  ch <- sub("\t.*", "", l)
  new <- paste0("t", ml, "__", ifelse(ch == XY[1], "X", "Y"), "__", id)
  qa <- c(qa, mapply(function(x, a, b) sub(paste0('transcript_id "', a, '"'), paste0('transcript_id "', b, '"'), x, fixed = TRUE), l, id, new, USE.NAMES = FALSE))
}
writeLines(qa, file.path(OUT, "s3_query_tested.gtf"))
ex <- gtf_lines(sprintf(REFGTF, "ARSUCD2"), "exon", XY); ef <- cols(ex)
e <- data.frame(seqid = ef[, 1], len = as.integer(ef[, 5]) - as.integer(ef[, 4]) + 1, tx = attr1(ex, "transcript_id"), stringsAsFactors = FALSE)
tl <- aggregate(len ~ seqid + tx, e, sum)
r <- reftx$ARSUCD2; r <- r[r$cls %in% c("X", "Y") & r$gene %in% sc$symbol, c("seqid", "tx", "gene", "cls")]
r <- merge(r, tl, by = c("seqid", "tx")); r <- r[order(r$seqid, r$gene, -r$len), ]
r <- r[!duplicated(paste(r$seqid, r$gene)), ]
key <- paste(e$seqid, e$tx); rk <- paste(r$seqid, r$tx)
keep <- ex[key %in% rk]; kk <- key[key %in% rk]; kid <- e$tx[key %in% rk]
rr <- setNames(paste0("r__", r$cls, "__", r$gene, "__", r$tx), rk)
qb <- mapply(function(x, a, k) sub(paste0('transcript_id "', a, '"'), paste0('transcript_id "', rr[[k]], '"'), x, fixed = TRUE), keep, kid, kk, USE.NAMES = FALSE)
writeLines(qb, file.path(OUT, "s3_query_reference.gtf"))
cat("BLAST queries: tested transcripts", length(unique(attr1(qa, "transcript_id"))), "; reference transcripts", nrow(r), "\n")
