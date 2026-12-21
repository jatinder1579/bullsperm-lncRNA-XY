#!/usr/bin/env bash
# lncrna_autosomal_enrichment.sh - cis-partner enrichment of DE lncRNAs: all (ALL), autosomal (AUTOSOMAL) and
# sex-linked (SEXLINKED) lncRNAs; background set by BG_MODE (arm: partners of all tested lncRNAs of the arm).

set -uo pipefail
export LC_ALL=C

BG_MODE="${BG_MODE:-arm}"
case "${BG_MODE}" in
    arm|union) ;;
    *) echo "[ERROR] BG_MODE must be 'arm' or 'union' (got '${BG_MODE}')"; exit 1 ;;
esac

TAB=$(printf '\t')
RES="${PROJECT_DIR:?}/results"
OUT="qc_report"
mkdir -p "${OUT}"

BRAHMANY_X="NC_040105.1"; BRAHMANY_Y="CM011803.1"
ARSUCD2_X="NC_037357.1";  ARSUCD2_Y="NC_082638.1"

command -v Rscript >/dev/null 2>&1 || { echo "[ERROR] Rscript not found"; exit 1; }

col_idx () { head -1 "$1" | awk -F'\t' -v w="$2" '{for(i=1;i<=NF;i++) if($i==w){print i;exit}}'; }

echo "=================================================================="
echo " lncRNA ALL / AUTOSOMAL / SEXLINKED cis-partner enrichment"
echo " background mode: ${BG_MODE}  (arm = this arm only; union = multi+mono)"
echo "=================================================================="

for REF in brahmanY ARSUCD2; do
    if [[ "${REF}" == "brahmanY" ]]; then XACC="${BRAHMANY_X}"; YACC="${BRAHMANY_Y}"
    else XACC="${ARSUCD2_X}"; YACC="${ARSUCD2_Y}"; fi

    for ARM in multi mono; do
        for ML in 200 100; do
            if [[ "${ARM}" == "multi" ]]; then
                DE_TSV="${RES}/07_DE/${REF}/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CONS_GTF="${RES}/06_codpot/${REF}/minlen${ML}/consensus/lncRNA_consensus.gtf"
                CLS_TBL="${RES}/06_feelnc/${REF}/minlen${ML}/comparison/lncRNA_intersection.classifier.txt"
            else
                DE_TSV="${RES}/mono_arm/${REF}/07_DE/lncRNA/minlen${ML}/results/Y_vs_X.tsv"
                CONS_GTF="${RES}/06_codpot_mono/${REF}/minlen${ML}/final/minlen${ML}/consensus/lncRNA_consensus.gtf"
                CLS_TBL="${RES}/mono_arm/${REF}/06_feelnc/minlen${ML}/comparison/lncRNA_intersection.classifier.txt"
            fi
            [[ -s "${DE_TSV}" && -s "${CONS_GTF}" && -s "${CLS_TBL}" ]] || {
                echo "[SKIP] ${REF}/${ARM}/min${ML}: missing input"; continue; }

            HDR=$(head -1 "${CLS_TBL}")
            case "${HDR}" in
                isBest*lncRNA_gene*lncRNA_transcript*partnerRNA_gene*partnerRNA_transcript*) ;;
                *) echo "[WARN] ${CLS_TBL}: unexpected header -- skipping"; continue ;;
            esac

            IDC=$(col_idx "${DE_TSV}" "transcript_id"); PADJ=$(col_idx "${DE_TSV}" "padj")
            [[ -n "${IDC}" && -n "${PADJ}" ]] || { echo "[ERROR] ${DE_TSV}: no transcript_id/padj"; continue; }

            CHR="${OUT}/.lauto_chr_${REF}_${ARM}_${ML}.tsv"
            awk -F'\t' 'match($9,/transcript_id "[^"]+"/){
                t=substr($9,RSTART+15,RLENGTH-16); print t"\t"$1 }' "${CONS_GTF}" \
                | sort -u -k1,1 > "${CHR}"

            DEID="${OUT}/.lauto_deid_${REF}_${ARM}_${ML}.txt"
            awk -F'\t' -v ic="${IDC}" -v pc="${PADJ}" \
                'NR>1 && $pc!="NA" && $pc!="" && $pc+0<0.05 {print $ic}' "${DE_TSV}" | sort -u > "${DEID}"

            AUTID="${OUT}/.lauto_autid_${REF}_${ARM}_${ML}.txt"
            SEXID="${OUT}/.lauto_sexid_${REF}_${ARM}_${ML}.txt"
            : > "${AUTID}"; : > "${SEXID}"
            join -t "${TAB}" -1 1 -2 1 "${DEID}" "${CHR}" 2>/dev/null \
                | awk -F'\t' -v X="${XACC}" -v Y="${YACC}" -v A="${AUTID}" -v S="${SEXID}" \
                    '{ if ($2==X || $2==Y) print $1 > S; else print $1 > A }'

            P2G="${OUT}/.lauto_p2g_${REF}_${ARM}_${ML}.tsv"
            awk -F'\t' 'NR>1 && $1==1 && $3!="" && $4!="" {print $3"\t"$4}' "${CLS_TBL}" \
                | sort -u -k1,1 > "${P2G}"

            BGF="${OUT}/.lauto_bg_${REF}_${ARM}_${ML}.txt"
            if [[ "${BG_MODE}" == "union" ]]; then
                CLS_MULTI="${RES}/06_feelnc/${REF}/minlen${ML}/comparison/lncRNA_intersection.classifier.txt"
                CLS_MONO="${RES}/mono_arm/${REF}/06_feelnc/minlen${ML}/comparison/lncRNA_intersection.classifier.txt"
                : > "${BGF}.tmp"
                for cf in "${CLS_MULTI}" "${CLS_MONO}"; do
                    [[ -s "${cf}" ]] && awk -F'\t' 'NR>1 && $1==1 && $4!="" {print $4}' "${cf}" >> "${BGF}.tmp"
                done
                sort -u "${BGF}.tmp" > "${BGF}"; rm -f "${BGF}.tmp"
            else
                awk -F'\t' 'NR>1 && $1==1 && $4!="" {print $4}' "${CLS_TBL}" | sort -u > "${BGF}"
            fi

            to_partners () { join -t "${TAB}" -1 1 -2 1 <(sort -u "$1") "${P2G}" 2>/dev/null | cut -f2 | sort -u; }
            to_partners "${DEID}"  > "${OUT}/.lauto_q_ALL_${REF}_${ARM}_${ML}.txt"
            to_partners "${AUTID}" > "${OUT}/.lauto_q_AUTOSOMAL_${REF}_${ARM}_${ML}.txt"
            to_partners "${SEXID}" > "${OUT}/.lauto_q_SEXLINKED_${REF}_${ARM}_${ML}.txt"

            NDE=$(wc -l < "${DEID}" | tr -d ' ')
            NAU=$(wc -l < "${AUTID}" | tr -d ' ')
            NSX=$(wc -l < "${SEXID}" | tr -d ' ')
            QA=$(wc -l < "${OUT}/.lauto_q_ALL_${REF}_${ARM}_${ML}.txt" | tr -d ' ')
            QU=$(wc -l < "${OUT}/.lauto_q_AUTOSOMAL_${REF}_${ARM}_${ML}.txt" | tr -d ' ')
            QS=$(wc -l < "${OUT}/.lauto_q_SEXLINKED_${REF}_${ARM}_${ML}.txt" | tr -d ' ')
            NB=$(wc -l < "${OUT}/.lauto_bg_${REF}_${ARM}_${ML}.txt" | tr -d ' ')
            echo "[${REF}/${ARM}/min${ML}] DE lncRNA=${NDE} (autosomal=${NAU} sexlinked=${NSX})"
            echo "            partner genes -> ALL=${QA} AUTOSOMAL=${QU} SEXLINKED=${QS} | background=${NB}"
        done
    done
done

echo
echo "=================================================================="
echo " Enrichment (gprofiler2, btaurus)"
echo "=================================================================="

Rscript --vanilla - "${OUT}" "${BG_MODE}" <<'RSCRIPT'
args <- commandArgs(trailingOnly=TRUE); OUT <- args[1]; BG_MODE <- args[2]
if (!requireNamespace("gprofiler2", quietly=TRUE))
    stop("Package 'gprofiler2' required. install.packages('gprofiler2')")
suppressMessages(library(gprofiler2))

lines <- c("# lncRNA cis-partner enrichment: ALL vs AUTOSOMAL vs SEXLINKED", "",
 sprintf("**Background mode: `%s`**", BG_MODE),
 if (BG_MODE == "arm")
   "Background = isBest partner genes from THIS arm's classifier table only."
 else
   "Background = multi + mono classifier tables unioned (matches cis_enrichment.R).",
 "",
 "The two modes do not give the same answer and should not be compared with",
 "each other or mixed in one table. On brahmanY minlen200 the arm background",
 "is 6,503 genes vs 17,127 for the union, and the same query returned 0 vs 1",
 "significant term. Whichever mode produced a number must travel with it.", "",
 "DE lncRNAs (Y_vs_X, padj<0.05) split by THEIR OWN chromosome; query =",
 "their isBest cis partner genes.", "",
 "**Power caveat.** The undivided cis query is already only ~26-56 genes.",
 "Each subset here is smaller still, so a null AUTOSOMAL result is not",
 "evidence that the signal was chromosome content -- unlike the mRNA case",
 "in autosomal_enrichment.md, where AUTOSOMAL is nearly as large as ALL.",
 "Conversely, a LARGE term count from a handful of genes (e.g. 58 terms from",
 "6 SEXLINKED genes) is redundancy, not discovery -- check the cluster count",
 "in enrichment_reduced_SUMMARY.md before reporting any such row.",
 "Query sizes are printed beside every result; read them together.", "",
 "Organism: Bos taurus. Sources: GO:BP/CC/MF, KEGG, REAC. FDR<0.05.", "")

read_ids <- function(f) { if (!file.exists(f)) return(character(0)); x <- readLines(f); x[nzchar(x)] }
rows <- list()

for (ref in c("brahmanY","ARSUCD2")) for (arm in c("multi","mono")) for (ml in c("200","100")) {
    bg <- read_ids(file.path(OUT, sprintf(".lauto_bg_%s_%s_%s.txt", ref, arm, ml)))
    if (length(bg) < 5) next
    lines <- c(lines, sprintf("## %s - %s-exonic - minlen%s", ref, arm, ml), "",
               sprintf("Background: %d partner genes", length(bg)), "")
    for (set in c("ALL","AUTOSOMAL","SEXLINKED")) {
        q <- read_ids(file.path(OUT, sprintf(".lauto_q_%s_%s_%s_%s.txt", set, ref, arm, ml)))
        tag <- sprintf("lnc_%s_%s_%s_min%s", set, ref, arm, ml)
        if (length(q) < 5) {
            lines <- c(lines, sprintf("### %s - %d genes", set, length(q)), "",
                       "_Too few genes to test - uninformative, not a null result._", "")
            rows[[tag]] <- data.frame(set=set, ref=ref, arm=arm, minlen=ml, bg_mode=BG_MODE,
                n_bg=length(bg), n_genes=length(q), n_terms=NA_integer_, top_term=NA_character_,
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
            rows[[tag]] <- data.frame(set=set, ref=ref, arm=arm, minlen=ml, bg_mode=BG_MODE,
                n_bg=length(bg), n_genes=length(q), n_terms=0L, top_term=NA_character_,
                stringsAsFactors=FALSE)
            next
        }
        r <- res$result[order(res$result$p_value), ]
        lc <- vapply(r, is.list, logical(1))
        if (any(lc)) r[lc] <- lapply(r[lc], function(x) vapply(x, function(e) paste(unlist(e), collapse=","), character(1)))
        write.table(r, file.path(OUT, sprintf("enrichment_%s_bg%s.tsv", tag, BG_MODE)),
                    sep="\t", quote=FALSE, row.names=FALSE)
        cat("[RESULT]", tag, ":", nrow(r), "significant terms\n")
        rows[[tag]] <- data.frame(set=set, ref=ref, arm=arm, minlen=ml, bg_mode=BG_MODE,
            n_bg=length(bg), n_genes=length(q), n_terms=nrow(r), top_term=r$term_name[1],
            stringsAsFactors=FALSE)
        top <- head(r[, c("source","term_name","p_value","term_size","intersection_size")], 10)
        lines <- c(lines, sprintf("### %s - %d genes, %d significant terms", set, length(q), nrow(r)), "",
                   "| source | term | p_value | term_size | overlap |", "|---|---|---|---|---|")
        for (i in seq_len(nrow(top)))
            lines <- c(lines, sprintf("| %s | %s | %.2e | %d | %d |", top$source[i],
                top$term_name[i], top$p_value[i], top$term_size[i], top$intersection_size[i]))
        lines <- c(lines, "")
    }
}

sr <- do.call(rbind, rows)
if (!is.null(sr)) {
    write.table(sr, file.path(OUT, sprintf("lncrna_autosomal_enrichment_summary_bg%s.tsv", BG_MODE)),
                sep="\t", quote=FALSE, row.names=FALSE, na="NA")
    lines <- c(lines, "---", "", "## Query-size table (read results against this)", "",
      "| ref | arm | minlen | background | ALL n | AUTOSOMAL n | SEXLINKED n |",
      "|---|---|---|---|---|---|---|")
    for (ref in unique(sr$ref)) for (arm in unique(sr$arm)) for (ml in unique(sr$minlen)) {
        g <- function(s) { v <- sr$n_genes[sr$set==s & sr$ref==ref & sr$arm==arm & sr$minlen==ml]
                           if (length(v)) v[1] else NA }
        nb <- sr$n_bg[sr$ref==ref & sr$arm==arm & sr$minlen==ml]
        nb <- if (length(nb)) nb[1] else NA
        a <- g("ALL"); u <- g("AUTOSOMAL"); s2 <- g("SEXLINKED")
        if (is.na(a)) next
        lines <- c(lines, sprintf("| %s | %s | %s | %s | %s | %s | %s |", ref, arm, ml, nb, a, u, s2))
    }
}
writeLines(lines, file.path(OUT, sprintf("lncrna_autosomal_enrichment_bg%s.md", BG_MODE)))
cat("\nSummary: ", file.path(OUT, sprintf("lncrna_autosomal_enrichment_bg%s.md", BG_MODE)), "\n", sep="")
cat("Background mode: ", BG_MODE, "\n", sep="")
RSCRIPT
