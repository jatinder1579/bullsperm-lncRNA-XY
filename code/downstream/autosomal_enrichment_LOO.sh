#!/usr/bin/env bash
# autosomal_enrichment_LOO.sh - as autosomal_enrichment.sh, on the DE results without library SRR24754570
# (loo_v2_mRNAonly.R). Run from PROJECT_DIR.

set -uo pipefail
TAB=$(printf '\t')

RES="${PROJECT_DIR:?}/results"
LOO_DIR="${PROJECT_DIR:?}/results/09_sensitivity_loo570"
OUT="qc_report_LOO"
mkdir -p "${OUT}"

BRAHMANY_X="NC_040105.1"; BRAHMANY_Y="CM011803.1"
ARSUCD2_X="NC_037357.1";  ARSUCD2_Y="NC_082638.1"

command -v Rscript >/dev/null 2>&1 || { echo "[ERROR] Rscript not found"; exit 1; }

col_idx () { head -1 "$1" | awk -F'\t' -v w="$2" '{for(i=1;i<=NF;i++) if($i==w){print i;exit}}'; }

probe_symbol_attr () {
    local gtf="$1"
    for attr in gene_name ref_gene_name cmp_ref_gene gene_id; do
        local n; n=$(head -20000 "${gtf}" | grep -c "${attr} \"" || true)
        if [[ "${n}" -gt 0 ]]; then echo "${attr}"; return 0; fi
    done
    return 1
}

echo "=================================================================="
echo " Autosomal vs sex-linked DE mRNA enrichment - LEAVE-ONE-OUT (SRR24754570 dropped)"
echo " Output isolated to: ${OUT}/  (primary qc_report/ untouched)"
echo "=================================================================="

for REF in brahmanY ARSUCD2; do
    if [[ "${REF}" == "brahmanY" ]]; then XACC="${BRAHMANY_X}"; YACC="${BRAHMANY_Y}"
    else XACC="${ARSUCD2_X}"; YACC="${ARSUCD2_Y}"; fi

    for ML in 200 100; do
        DE_TSV="${LOO_DIR}/Y_vs_X_${REF}_mRNA_minlen${ML}_LOOv2_drop570.tsv"
        GTF="${RES}/05b_gffcompare/${REF}/minlen${ML}/gffcmp.annotated.gtf"
        [[ -s "${DE_TSV}" && -s "${GTF}" ]] || { echo "[SKIP] ${REF} min${ML}: missing input (${DE_TSV})"; continue; }

        IDC=$(col_idx "${DE_TSV}" "transcript_id"); PADJ=$(col_idx "${DE_TSV}" "padj")
        [[ -n "${IDC}" && -n "${PADJ}" ]] || { echo "[ERROR] ${DE_TSV}: header lacks transcript_id/padj"; continue; }
        ATTR=$(probe_symbol_attr "${GTF}") || { echo "[ERROR] ${GTF}: no symbol attribute"; continue; }

        SYM="${OUT}/.aut_sym_${REF}_${ML}.tsv"
        CHR="${OUT}/.aut_chr_${REF}_${ML}.tsv"
        awk -F'\t' -v A="${ATTR}" -v SYMF="${SYM}" -v CHRF="${CHR}" '
            match($9, /transcript_id "[^"]+"/) {
                t = substr($9, RSTART+15, RLENGTH-16)
                print t "\t" $1 > CHRF
                re = A " \"[^\"]+\""
                if (match($9, re)) {
                    s = substr($9, RSTART+length(A)+2, RLENGTH-length(A)-3)
                    if (s != "" && s != "-") print t "\t" s > SYMF
                }
            }' "${GTF}"
        sort -u -k1,1 "${SYM}" -o "${SYM}"
        sort -u -k1,1 "${CHR}" -o "${CHR}"

        BGID="${OUT}/.aut_bgid_${REF}_${ML}.txt"
        DEID="${OUT}/.aut_deid_${REF}_${ML}.txt"
        awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" 'NR>1 && $pc!="NA" && $pc!=""{print $ic}' "${DE_TSV}" | sort -u > "${BGID}"
        awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" 'NR>1 && $pc!="NA" && $pc!="" && $pc+0<0.05{print $ic}' "${DE_TSV}" | sort -u > "${DEID}"

        AUTID="${OUT}/.aut_autid_${REF}_${ML}.txt"
        SEXID="${OUT}/.aut_sexid_${REF}_${ML}.txt"
        join -t "${TAB}" -1 1 -2 1 "${DEID}" "${CHR}" 2>/dev/null \
            | awk -F'\t' -v X="${XACC}" -v Y="${YACC}" -v A="${AUTID}" -v S="${SEXID}" \
                '{ if ($2==X || $2==Y) print $1 > S; else if ($2 ~ /^NC_/) print $1 > A }'
        touch "${AUTID}" "${SEXID}"

        to_sym () { join -t "${TAB}" -1 1 -2 1 <(sort -u "$1") "${SYM}" 2>/dev/null | cut -f2 | sort -u; }
        to_sym "${BGID}" > "${OUT}/.aut_bg_${REF}_${ML}.txt"
        to_sym "${DEID}" > "${OUT}/.aut_q_ALL_${REF}_${ML}.txt"
        to_sym "${AUTID}" > "${OUT}/.aut_q_AUTOSOMAL_${REF}_${ML}.txt"
        to_sym "${SEXID}" > "${OUT}/.aut_q_SEXLINKED_${REF}_${ML}.txt"

        NB=$(wc -l < "${OUT}/.aut_bg_${REF}_${ML}.txt" | tr -d ' ')
        NA_=$(wc -l < "${OUT}/.aut_q_ALL_${REF}_${ML}.txt" | tr -d ' ')
        NU=$(wc -l < "${OUT}/.aut_q_AUTOSOMAL_${REF}_${ML}.txt" | tr -d ' ')
        NS=$(wc -l < "${OUT}/.aut_q_SEXLINKED_${REF}_${ML}.txt" | tr -d ' ')
        NDE=$(wc -l < "${DEID}" | tr -d ' '); NSEXT=$(wc -l < "${SEXID}" | tr -d ' ')
        PCT=$(awk -v a="${NSEXT}" -v b="${NDE}" 'BEGIN{printf "%.1f", (b>0?100*a/b:0)}')
        echo "[${REF} min${ML}] DE transcripts=${NDE}, of which sex-linked=${NSEXT} (${PCT}%)"
        echo "           genes -> background=${NB}  ALL=${NA_}  AUTOSOMAL=${NU}  SEXLINKED=${NS}"

        if [[ "${NDE}" -lt 1300 ]]; then
            echo "           *** WARNING: DE count looks like the PRIMARY result, not LOO."
            echo "           *** Check DE_TSV is actually reading the *_LOOv2_drop570.tsv file."
        fi
    done
done

echo
echo "=================================================================="
echo " Enrichment (gprofiler2, btaurus, custom background) - LOO run"
echo "=================================================================="

Rscript --vanilla - "${OUT}" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE); OUT <- args[1]
if (!requireNamespace("gprofiler2", quietly = TRUE))
    stop("Package 'gprofiler2' required. install.packages('gprofiler2')")
suppressMessages(library(gprofiler2))

lines <- c("# Autosomal vs sex-linked DE mRNA enrichment - LEAVE-ONE-OUT (SRR24754570 dropped)", "",
 "Same test as autosomal_enrichment.sh, run against the SRR24754570",
 "leave-one-out DE files (v2, all 8 remaining libraries) instead of the",
 "primary Y_vs_X.tsv. Compare this table's ALL/AUTOSOMAL/SEXLINKED term",
 "counts against the primary run's qc_report/autosomal_enrichment.md.", "",
 "Organism: Bos taurus. Sources: GO:BP/CC/MF, KEGG, REAC. FDR<0.05.", "")

read_ids <- function(f) { if (!file.exists(f)) return(character(0)); x <- readLines(f); x[nzchar(x)] }
summary_rows <- list()

for (ref in c("brahmanY","ARSUCD2")) for (ml in c("200","100")) {
    bg <- read_ids(file.path(OUT, sprintf(".aut_bg_%s_%s.txt", ref, ml)))
    if (length(bg) < 5) next
    lines <- c(lines, sprintf("## %s - minlen%s", ref, ml), "",
               sprintf("Background: %d genes", length(bg)), "")
    for (set in c("ALL","AUTOSOMAL","SEXLINKED")) {
        q <- read_ids(file.path(OUT, sprintf(".aut_q_%s_%s_%s.txt", set, ref, ml)))
        tag <- sprintf("%s_%s_min%s", set, ref, ml)
        if (length(q) < 5) {
            lines <- c(lines, sprintf("### %s - %d genes", set, length(q)), "",
                       "_Too few genes to test (expected for SEXLINKED; treat as uninformative)._", "")
            summary_rows[[tag]] <- data.frame(set=set, ref=ref, minlen=ml,
                n_genes=length(q), n_terms=NA_integer_, top_term=NA_character_,
                stringsAsFactors=FALSE)
            next
        }
        res <- tryCatch(gost(query=q, organism="btaurus", custom_bg=bg,
                    sources=c("GO:BP","GO:CC","GO:MF","KEGG","REAC"),
                    correction_method="fdr", user_threshold=0.05, evcodes=TRUE),
                  error=function(e){ cat("[ERROR]", tag, ":", conditionMessage(e), "\n"); NULL })
        if (is.null(res) || is.null(res$result) || nrow(res$result)==0) {
            cat("[RESULT]", tag, ": 0 significant terms\n")
            lines <- c(lines, sprintf("### %s - %d genes", set, length(q)), "",
                       "_No significant terms (FDR<0.05)._", "")
            summary_rows[[tag]] <- data.frame(set=set, ref=ref, minlen=ml,
                n_genes=length(q), n_terms=0L, top_term=NA_character_, stringsAsFactors=FALSE)
            next
        }
        r <- res$result[order(res$result$p_value), ]
        lc <- vapply(r, is.list, logical(1))
        if (any(lc)) r[lc] <- lapply(r[lc], function(x) vapply(x, function(e) paste(unlist(e), collapse=","), character(1)))
        write.table(r, file.path(OUT, sprintf("enrichment_%s.tsv", tag)),
                    sep="\t", quote=FALSE, row.names=FALSE)
        cat("[RESULT]", tag, ":", nrow(r), "significant terms\n")
        summary_rows[[tag]] <- data.frame(set=set, ref=ref, minlen=ml,
            n_genes=length(q), n_terms=nrow(r), top_term=r$term_name[1], stringsAsFactors=FALSE)
        top <- head(r[, c("source","term_name","p_value","term_size","intersection_size")], 10)
        lines <- c(lines, sprintf("### %s - %d genes, %d significant terms", set, length(q), nrow(r)), "",
                   "| source | term | p_value | term_size | overlap |", "|---|---|---|---|---|")
        for (i in seq_len(nrow(top)))
            lines <- c(lines, sprintf("| %s | %s | %.2e | %d | %d |", top$source[i],
                top$term_name[i], top$p_value[i], top$term_size[i], top$intersection_size[i]))
        lines <- c(lines, "")
    }
}

sr <- do.call(rbind, summary_rows)
if (!is.null(sr)) {
    write.table(sr, file.path(OUT,"autosomal_enrichment_summary_LOO.tsv"),
                sep="\t", quote=FALSE, row.names=FALSE, na="NA")
    lines <- c(lines, "---", "", "## Verdict table (LOO - SRR24754570 dropped)", "",
      "| ref | minlen | ALL terms | AUTOSOMAL terms | SEXLINKED terms | interpretation |",
      "|---|---|---|---|---|---|")
    for (ref in unique(sr$ref)) for (ml in unique(sr$minlen)) {
        a <- sr$n_terms[sr$set=="ALL" & sr$ref==ref & sr$minlen==ml]
        u <- sr$n_terms[sr$set=="AUTOSOMAL" & sr$ref==ref & sr$minlen==ml]
        s <- sr$n_terms[sr$set=="SEXLINKED" & sr$ref==ref & sr$minlen==ml]
        if (!length(a) || !length(u)) next
        interp <- if (is.na(u)) "autosomal set too small" else
                  if (u > 0) "**signal survives without sex-linked genes**" else
                  "signal lost -> consistent with chromosome-content effect"
        lines <- c(lines, sprintf("| %s | %s | %s | %s | %s | %s |", ref, ml,
            ifelse(is.na(a),"NA",a), ifelse(is.na(u),"NA",u), ifelse(is.na(s),"NA",s), interp))
    }
    lines <- c(lines, "",
      "**Compare directly against the primary run's verdict table**",
      "(qc_report/autosomal_enrichment.md) - same ref/minlen rows, same",
      "term-counting method, differing only in SRR24754570's presence.")
}
writeLines(lines, file.path(OUT,"autosomal_enrichment_LOO.md"))
cat("\nSummary: ", file.path(OUT,"autosomal_enrichment_LOO.md"), "\n", sep="")
RSCRIPT
