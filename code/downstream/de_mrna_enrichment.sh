#!/usr/bin/env bash
# de_mrna_enrichment.sh - g:Profiler enrichment (GO, KEGG, Reactome; FDR < 0.05) of the Y_vs_X DE mRNA genes,
# with all tested genes as background. Run from PROJECT_DIR.

set -uo pipefail

TAB=$(printf '\t')

RES="${PROJECT_DIR:?}/results"
OUT="qc_report"
mkdir -p "${OUT}"

command -v Rscript >/dev/null 2>&1 || { echo "[ERROR] Rscript not found"; exit 1; }

col_idx () { head -1 "$1" | awk -F'\t' -v w="$2" '{for(i=1;i<=NF;i++) if($i==w){print i;exit}}'; }

probe_symbol_attr () {
    local gtf="$1"
    for attr in gene_name ref_gene_name cmp_ref_gene gene_id; do
        local n
        n=$(head -20000 "${gtf}" | grep -c "${attr} \"" || true)
        if [[ "${n}" -gt 0 ]]; then echo "${attr}"; return 0; fi
    done
    return 1
}

echo "=================================================================="
echo " DE mRNA enrichment - probing inputs"
echo "=================================================================="

for REF in brahmanY ARSUCD2; do
    for ML in 200 100; do
        DE_TSV="${RES}/07_DE/${REF}/mRNA/minlen${ML}/results/Y_vs_X.tsv"
        GTF="${RES}/05b_gffcompare/${REF}/minlen${ML}/gffcmp.annotated.gtf"
        [[ -s "${DE_TSV}" && -s "${GTF}" ]] || { echo "[SKIP] ${REF} min${ML}: missing input"; continue; }

        IDC=$(col_idx "${DE_TSV}" "transcript_id")
        PADJ=$(col_idx "${DE_TSV}" "padj")
        if [[ -z "${IDC}" || -z "${PADJ}" ]]; then
            echo "[ERROR] ${DE_TSV}: header lacks transcript_id/padj - skipping"; continue
        fi

        ATTR=$(probe_symbol_attr "${GTF}") || {
            echo "[ERROR] ${GTF}: no usable gene-symbol attribute found"
            echo "        (tried: gene_name, ref_gene_name, cmp_ref_gene, gene_id)"
            echo "        Inspect a transcript line and tell me the attribute name:"
            echo "        awk -F'\\t' '\$3==\"transcript\"{print \$9; exit}' ${GTF}"
            continue
        }
        echo "[${REF} min${ML}] padj=col${PADJ}  symbol attribute='${ATTR}'"

        LOOK="${OUT}/.sym_${REF}_${ML}.tsv"
        awk -F'\t' -v A="${ATTR}" '
            match($9, /transcript_id "[^"]+"/) {
                t = substr($9, RSTART+15, RLENGTH-16)
                re = A " \"[^\"]+\""
                if (match($9, re)) {
                    s = substr($9, RSTART+length(A)+2, RLENGTH-length(A)-3)
                    if (s != "" && s != "-") print t "\t" s
                }
            }' "${GTF}" | sort -u -k1,1 > "${LOOK}"

        BG="${OUT}/.mrna_bg_${REF}_${ML}.txt"
        QY="${OUT}/.mrna_de_${REF}_${ML}.txt"
        awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" 'NR>1 && $pc!="NA" && $pc!=""{print $ic}' "${DE_TSV}" \
            | sort -u | join -t "${TAB}" -1 1 -2 1 - "${LOOK}" 2>/dev/null | cut -f2 | sort -u > "${BG}"
        awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" 'NR>1 && $pc!="NA" && $pc!="" && $pc+0<0.05{print $ic}' "${DE_TSV}" \
            | sort -u | join -t "${TAB}" -1 1 -2 1 - "${LOOK}" 2>/dev/null | cut -f2 | sort -u > "${QY}"

        NQ=$(wc -l < "${QY}" | tr -d ' '); NB=$(wc -l < "${BG}" | tr -d ' ')
        echo "           query genes=${NQ}  background genes=${NB}"
        [[ "${NQ}" -ge 10 ]] || echo "           [WARN] query <10 genes - enrichment will be underpowered"
    done
done

echo
echo "=================================================================="
echo " Running enrichment (gprofiler2, organism=btaurus)"
echo "=================================================================="

Rscript --vanilla - "${OUT}" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
OUT <- args[1]

if (!requireNamespace("gprofiler2", quietly = TRUE)) {
    stop("Package 'gprofiler2' required. install.packages('gprofiler2')")
}
suppressMessages(library(gprofiler2))

lines <- c("# DE mRNA GO/pathway enrichment - Y_vs_X, padj<0.05",
           "",
           "Query: DE mRNA gene symbols. Background: all TESTED mRNA gene",
           "symbols (non-NA padj) from the same results table. Organism:",
           "Bos taurus. Sources: GO:BP/CC/MF, KEGG, REAC. FDR<0.05.",
           "")

n_ok <- 0
for (ref in c("brahmanY", "ARSUCD2")) {
  for (ml in c("200", "100")) {
    qf <- file.path(OUT, sprintf(".mrna_de_%s_%s.txt", ref, ml))
    bf <- file.path(OUT, sprintf(".mrna_bg_%s_%s.txt", ref, ml))
    if (!file.exists(qf) || !file.exists(bf)) next
    q <- readLines(qf); b <- readLines(bf)
    q <- q[nzchar(q)]; b <- b[nzchar(b)]
    tag <- sprintf("%s_min%s", ref, ml)
    lines <- c(lines, sprintf("## %s - minlen%s", ref, ml), "",
               sprintf("Query genes: %d | Background genes: %d", length(q), length(b)))
    if (length(q) < 5 || length(b) < 5) {
      lines <- c(lines, "", "_Too few genes - skipped._", ""); next
    }
    res <- tryCatch(
      gost(query = q, organism = "btaurus", custom_bg = b,
           sources = c("GO:BP","GO:CC","GO:MF","KEGG","REAC"),
           correction_method = "fdr", user_threshold = 0.05, evcodes = TRUE),
      error = function(e) { cat("[ERROR] gost failed for", tag, ":", conditionMessage(e), "\n"); NULL })
    if (is.null(res) || is.null(res$result) || nrow(res$result) == 0) {
      cat("[RESULT]", tag, ": 0 significant terms\n")
      lines <- c(lines, "", "_No significant terms (FDR<0.05)._", ""); next
    }
    r <- res$result[order(res$result$p_value), ]
    lc <- vapply(r, is.list, logical(1))
    if (any(lc)) r[lc] <- lapply(r[lc], function(x) vapply(x, function(e) paste(unlist(e), collapse=","), character(1)))
    write.table(r, file.path(OUT, sprintf("enrichment_mRNA_%s.tsv", tag)),
                sep = "\t", quote = FALSE, row.names = FALSE)
    n_ok <- n_ok + 1
    cat("[RESULT]", tag, ":", nrow(r), "significant terms\n")
    top <- head(r[, c("source","term_name","p_value","term_size","intersection_size")], 15)
    lines <- c(lines, "", sprintf("%d significant terms. Top %d:", nrow(r), nrow(top)), "",
               "| source | term | p_value | term_size | overlap |", "|---|---|---|---|---|")
    for (i in seq_len(nrow(top))) {
      lines <- c(lines, sprintf("| %s | %s | %.2e | %d | %d |",
        top$source[i], top$term_name[i], top$p_value[i],
        top$term_size[i], top$intersection_size[i]))
    }
    lines <- c(lines, "")
  }
}
writeLines(lines, file.path(OUT, "enrichment_mRNA_SUMMARY.md"))
cat("\nCombinations with >=1 significant term:", n_ok, "/ 4\n")
cat("Summary:", file.path(OUT, "enrichment_mRNA_SUMMARY.md"), "\n")
RSCRIPT
