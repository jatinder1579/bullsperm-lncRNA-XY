#!/usr/bin/env bash
# 05_cpat.sh - coding-potential calls with CPAT, using a model trained on cattle.
#   bash 05_cpat.sh train                      # hexamer table and logit model
#   bash 05_cpat.sh cutoff                     # coding-probability cutoff by 10-fold CV
#   REF_NAME=brahmanY bash 05_cpat.sh predict  # same for REF_NAME=ARSUCD2
#   bash 05_cpat.sh all                        # train, cutoff, predict
# Output: ${CODPOT_DIR}/minlen<ML>/cpat/cpat_noncoding_ids.txt

set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/00_config.sh"
source "${SCRIPT_DIR}/05_codpot_common.sh"
check_conda_env

TOKENS="${*:-}"
[[ -n "${TOKENS}" ]] || { echo "usage: bash 05_cpat.sh [train|cutoff|predict|all]"; exit 1; }
[[ "${TOKENS}" == "all" ]] && TOKENS="train cutoff predict"

HEXAMER="${CPAT_MODEL_DIR}/cattle_Hexamer.tsv"
LOGIT_PREFIX="${CPAT_MODEL_DIR}/cattle"
LOGIT_MODEL="${LOGIT_PREFIX}.logit.RData"
FEATURE_XLS="${LOGIT_PREFIX}.feature.xls"
CUTOFF_TXT="${CPAT_MODEL_DIR}/cattle_cutoff.txt"
CV_PLOT="${CPAT_MODEL_DIR}/cattle_cutoff_ROC.pdf"

# CPAT 3 dropped the .py suffix; use whichever name is installed
resolve_bin () {
    if   command -v "$1" >/dev/null 2>&1; then echo "$1"
    elif command -v "$2" >/dev/null 2>&1; then echo "$2"
    else cp_die "Neither '$1' nor '$2' found. Install: pip3 install CPAT"; fi
}

# drop records without sequence; keep the first word of each header
clean_fa () {
    awk 'BEGIN{RS=">"; ORS=""}
         NR>1 {
            hdr=$0; sub(/\n.*/,"",hdr); sub(/[ \t].*/,"",hdr);
            seq=$0; sub(/^[^\n]*\n/,"",seq); gsub(/[\n\r]/,"",seq);
            if (hdr != "" && seq ~ /[ACGTacgt]/) print ">"hdr"\n"seq"\n";
         }' "$1" > "$2"
}

do_train () {
    cp_banner "CPAT | train cattle model"
    mkdir -p "${CPAT_MODEL_DIR}"

    local MK_HEX MK_LOGIT
    MK_HEX="$(resolve_bin make_hexamer_tab make_hexamer_tab.py)"   || exit 1
    MK_LOGIT="$(resolve_bin make_logitModel make_logitModel.py)"   || exit 1
    command -v gffread >/dev/null 2>&1 || cp_die "gffread not found"
    command -v Rscript >/dev/null 2>&1 || cp_die "Rscript not found (make_logitModel needs R)"
    cp_log "[CPAT] ${MK_HEX} / ${MK_LOGIT}"

    local LNC_FA="${REF_LOCAL}/annotation_lncRNA_only.fa"
    local MRNA_FA="${REF_LOCAL}/annotation_mRNA_sample5k.fa"
    local MRNA_GTF="${REF_LOCAL}/annotation_mRNA_sample5k.gtf"
    local LOCAL_GENOME="${REF_LOCAL}/genome.fa"
    for f in "${LNC_FA}" "${MRNA_FA}" "${MRNA_GTF}" "${LOCAL_GENOME}"; do
        [[ -s "${f}" ]] || cp_die "Missing ${f} - run 05_feelnc_prep.sh first"
    done

    # gffread -x: CDS of the 5,000 training mRNAs (the hexamer table needs CDS)
    local CDS_FA="${CPAT_MODEL_DIR}/cattle_cds.fa"
    if [[ -s "${CDS_FA}" && "${CDS_FA}" -nt "${MRNA_GTF}" ]]; then
        cp_log "[SKIP] CDS already extracted: ${CDS_FA}"
    else
        cp_log "[TRAIN] extracting CDS (start->stop, no UTR) via gffread -x"
        gffread -x "${CDS_FA}" -g "${LOCAL_GENOME}" "${MRNA_GTF}" \
            || cp_die "gffread -x failed"
    fi
    [[ -s "${CDS_FA}" ]] || cp_die "CDS FASTA empty"

    local CDS_C="${CPAT_MODEL_DIR}/cattle_cds.clean.fa"
    local LNC_C="${CPAT_MODEL_DIR}/cattle_lnc.clean.fa"
    local MRNA_C="${CPAT_MODEL_DIR}/cattle_mrna.clean.fa"
    clean_fa "${CDS_FA}"  "${CDS_C}"
    clean_fa "${LNC_FA}"  "${LNC_C}"
    clean_fa "${MRNA_FA}" "${MRNA_C}"

    local N_CDS N_LNC N_MRNA
    N_CDS=$(grep -c '^>' "${CDS_C}"  || true)
    N_LNC=$(grep -c '^>' "${LNC_C}"  || true)
    N_MRNA=$(grep -c '^>' "${MRNA_C}" || true)
    cp_log "[TRAIN] CDS=${N_CDS}  mRNA=${N_MRNA}  lncRNA=${N_LNC}"
    [[ "${N_CDS}"  -ge 100 ]] || cp_die "too few CDS training seqs (${N_CDS})"
    [[ "${N_LNC}"  -ge 100 ]] || cp_die "too few lncRNA training seqs (${N_LNC})"
    [[ "${N_MRNA}" -ge 100 ]] || cp_die "too few mRNA training seqs (${N_MRNA})"

    # warn if the coding and non-coding sets differ in size by more than 1.5x
    awk -v a="${N_MRNA}" -v b="${N_LNC}" \
        'BEGIN{ r=(a>b)?a/b:b/a; if (r>1.5) { printf "[WARN] classes unbalanced (%.2f:1) - CPAT prefers ~1:1\n", r } else { printf "[TRAIN] class balance OK (%.2f:1)\n", r } }'

    # make_hexamer_tab: -c coding sequences (CDS), -n non-coding sequences (lncRNA)
    if [[ -s "${HEXAMER}" && "${HEXAMER}" -nt "${CDS_C}" ]]; then
        cp_log "[SKIP] hexamer table present: ${HEXAMER}"
    else
        cp_log "[TRAIN] ${MK_HEX} -> ${HEXAMER}"
        "${MK_HEX}" -c "${CDS_C}" -n "${LNC_C}" > "${HEXAMER}" || cp_die "${MK_HEX} failed"
    fi
    [[ -s "${HEXAMER}" ]] || cp_die "hexamer table empty"

    # make_logitModel: -x hexamer table, -c whole mRNAs (it finds the ORF itself), -n lncRNAs, -o output prefix
    if [[ -s "${LOGIT_MODEL}" && -s "${FEATURE_XLS}" && "${LOGIT_MODEL}" -nt "${HEXAMER}" ]]; then
        cp_log "[SKIP] logit model present: ${LOGIT_MODEL}"
    else
        cp_log "[TRAIN] ${MK_LOGIT} -> ${LOGIT_PREFIX}.*"
        ( cd "${CPAT_MODEL_DIR}" && \
          "${MK_LOGIT}" -x "${HEXAMER}" -c "${MRNA_C}" -n "${LNC_C}" -o cattle ) \
          || cp_die "${MK_LOGIT} failed"
    fi
    [[ -s "${LOGIT_MODEL}" ]] || cp_die "logit model not produced"
    [[ -s "${FEATURE_XLS}" ]] || cp_die "feature table not produced (needed for cutoff)"

    cp_log "[TRAIN] done: ${LOGIT_MODEL}"
}

do_cutoff () {
    cp_banner "CPAT | derive cattle cutoff (10-fold CV)"
    [[ -s "${FEATURE_XLS}" ]] || cp_die "Missing ${FEATURE_XLS} - run: bash 05_cpat.sh train"
    command -v Rscript >/dev/null 2>&1 || cp_die "Rscript not found"

    # 10-fold cross-validated logistic regression; cutoff = highest Youden's J (sensitivity + specificity - 1)
    Rscript - "${FEATURE_XLS}" "${CUTOFF_TXT}" "${CV_PLOT}" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
d <- read.table(args[1], header = TRUE, sep = "\t", stringsAsFactors = FALSE)

need <- c("mRNA", "ORF", "Fickett", "Hexamer", "Label")
miss <- setdiff(need, colnames(d))
if (length(miss) > 0)
  stop(paste0("feature table missing: ", paste(miss, collapse = ", "),
              "\n  found: ", paste(colnames(d), collapse = ", ")))

d <- d[stats::complete.cases(d[, need]), ]
d$Label <- as.integer(d$Label)
n_cod <- sum(d$Label == 1); n_non <- sum(d$Label == 0)
cat(sprintf("[R] rows: %d coding, %d noncoding\n", n_cod, n_non))
if (n_cod < 100 || n_non < 100) stop("too few rows in one class")

set.seed(42)
idx   <- sample(rep(1:10, length.out = nrow(d)))
probs <- rep(NA_real_, nrow(d))
for (k in 1:10) {
  fit <- suppressWarnings(glm(Label ~ mRNA + ORF + Fickett + Hexamer,
                              family = binomial(link = "logit"), data = d[idx != k, ]))
  probs[idx == k] <- predict(fit, newdata = d[idx == k, ], type = "response")
}

grid <- seq(0.001, 0.999, by = 0.001); lab <- d$Label
st <- function(t) {
  p  <- as.integer(probs >= t)
  tp <- sum(p == 1 & lab == 1); fn <- sum(p == 0 & lab == 1)
  tn <- sum(p == 0 & lab == 0); fp <- sum(p == 1 & lab == 0)
  se <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  sp <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
  c(sens = se, spec = sp, J = se + sp - 1, acc = (tp + tn) / length(lab))
}
m    <- t(vapply(grid, st, numeric(4)))
best <- which.max(m[, "J"])
cut  <- grid[best]
r    <- rank(probs)
auc  <- (sum(r[lab == 1]) - n_cod * (n_cod + 1) / 2) / (n_cod * n_non)

cat(sprintf("[R] cutoff %.3f | sens %.3f | spec %.3f | acc %.3f | AUC %.3f\n",
            cut, m[best,"sens"], m[best,"spec"], m[best,"acc"], auc))
writeLines(sprintf("%.3f", cut), args[2])

invisible(tryCatch({
  pdf(args[3], width = 10, height = 5); par(mfrow = c(1, 2))
  plot(1 - m[,"spec"], m[,"sens"], type="l", lwd=2, xlab="1 - Specificity",
       ylab="Sensitivity", main=sprintf("ROC (AUC = %.3f)", auc))
  abline(0, 1, lty=3, col="grey"); points(1-m[best,"spec"], m[best,"sens"], pch=19, col="red")
  plot(grid, m[,"acc"], type="l", lwd=2, xlab="Coding-probability cutoff",
       ylab="Accuracy", main=sprintf("Optimum = %.3f", cut))
  abline(v=cut, lty=2, col="red"); dev.off()
}, error=function(e) cat("[R] (plot skipped)\n")))
RSCRIPT
    [[ $? -eq 0 && -s "${CUTOFF_TXT}" ]] || cp_die "cutoff derivation failed"

    local CUT; CUT="$(cat "${CUTOFF_TXT}")"
    cat <<EOF

============================================================
 CATTLE CPAT CUTOFF = ${CUT}
 ROC / accuracy plot : ${CV_PLOT}
 Reference (TG-ROC)  : human .364 | mouse .44 | fly .39 | zfish .38
============================================================
EOF
    # stop if the cutoff is outside 0.30-0.50 (published cutoffs for other species)
    if awk -v c="${CUT}" 'BEGIN{ exit !(c < 0.30 || c > 0.50) }'; then
        echo "[WARN] ${CUT} is outside the 0.30-0.50 range published for other"
        echo "       species. Check that:"
        echo "         - the hexamer coding set really is CDS (not mRNA)"
        echo "         - the two classes are ~balanced"
        echo "         - ${FEATURE_XLS} has sane feature ranges"
        echo "       Inspect ${CV_PLOT}, then re-run with CPAT_CUTOFF=<value> if"
        echo "       you accept it."
        return 1
    fi
    cp_log "[CUTOFF] ${CUT} is within the expected mammalian band"
    echo "Cutoff: ${CUT}"
}

do_predict () {
    local CPAT_BIN; CPAT_BIN="$(resolve_bin cpat cpat.py)" || exit 1
    [[ -s "${HEXAMER}"     ]] || cp_die "Missing ${HEXAMER} - run: bash 05_cpat.sh train"
    [[ -s "${LOGIT_MODEL}" ]] || cp_die "Missing ${LOGIT_MODEL} - run: bash 05_cpat.sh train"

    # cutoff from CPAT_CUTOFF if set, otherwise from the cutoff step
    local CUT
    if   [[ -n "${CPAT_CUTOFF:-}" ]]; then CUT="${CPAT_CUTOFF}"; cp_log "[CPAT] cutoff from env: ${CUT}"
    elif [[ -s "${CUTOFF_TXT}"    ]]; then CUT="$(cat "${CUTOFF_TXT}")"; cp_log "[CPAT] cutoff from file: ${CUT}"
    else cp_die "No cutoff. Run: bash 05_cpat.sh cutoff  (or export CPAT_CUTOFF=<v>).
        The cutoff is species-specific; do not assume 0.5."; fi
    awk -v c="${CUT}" 'BEGIN{ exit !(c+0 > 0 && c+0 < 1) }' \
        || cp_die "cutoff '${CUT}' is not a probability in (0,1)"

    local ML
    for ML in ${MINLENS}; do
        cp_banner "CPAT | predict | ref=${REF_NAME} minlen=${ML} cutoff=${CUT}"

        local CAND_FA OUT_DIR PREFIX IDS
        CAND_FA="$(cp_candidates_fa "${ML}")" || exit 1
        OUT_DIR="${CODPOT_DIR}/minlen${ML}/cpat"
        PREFIX="${OUT_DIR}/cpat"
        IDS="${OUT_DIR}/cpat_noncoding_ids.txt"
        mkdir -p "${OUT_DIR}"

        # -x/-d cattle hexamer table and logit model; --antisense: ORFs on both strands (libraries are unstranded);
        # --top-orf=5: score up to 5 ORFs per transcript; --min-orf=75: minimum ORF length (nt);
        # --best-orf=p: report the ORF with the highest coding probability
        if [[ -s "${PREFIX}.ORF_prob.best.tsv" && "${PREFIX}.ORF_prob.best.tsv" -nt "${CAND_FA}" ]]; then
            cp_log "[SKIP] CPAT output up to date"
        else
            cp_log "[CPAT] running ${CPAT_BIN} --antisense ..."
            "${CPAT_BIN}" -x "${HEXAMER}" -d "${LOGIT_MODEL}" -g "${CAND_FA}" \
                --antisense --top-orf=5 --min-orf=75 --best-orf=p \
                --log-file="${OUT_DIR}/CPAT_run_info.log" -o "${PREFIX}" \
                || cp_die "cpat failed (see ${OUT_DIR}/CPAT_run_info.log)"
        fi

        local BEST="${PREFIX}.ORF_prob.best.tsv"
        local NOORF="${PREFIX}.no_ORF.txt"
        [[ -s "${BEST}" ]] || cp_die "CPAT produced no best-ORF table: ${BEST}"

        # non-coding = no ORF found (no_ORF.txt) or best-ORF Coding_prob below the cutoff
        : > "${IDS}.tmp"
        local N_NOORF=0
        if [[ -s "${NOORF}" ]]; then
            awk 'NF { sub(/^>/,"",$1); print $1 }' "${NOORF}" >> "${IDS}.tmp"
            N_NOORF=$(awk 'NF' "${NOORF}" | wc -l)
        fi

        # columns found by name; seq_ID is the transcript id (ID is the ORF id)
        awk -v cut="${CUT}" '
            NR==1 { for (i=1;i<=NF;i++) h[$i]=i
                    if (!("Coding_prob" in h)) {
                        print "[ERROR] best-ORF table lacks Coding_prob" > "/dev/stderr"; exit 1 }
                    if      ("seq_ID" in h) id=h["seq_ID"]
                    else if ("ID"     in h) id=h["ID"]
                    else { print "[ERROR] best-ORF table lacks seq_ID/ID" > "/dev/stderr"; exit 1 }
                    cp=h["Coding_prob"]; next }
            NF && ($cp+0) < (cut+0) { t=$id; sub(/_ORF_[0-9]+$/,"",t); print t }
        ' "${BEST}" >> "${IDS}.tmp" || cp_die "failed parsing ${BEST}"

        mv "${IDS}.tmp" "${IDS}"
        local N; N="$(cp_write_ids "${IDS}" CPAT)" || exit 1
        cp_check_ids_overlap "${IDS}" "${CAND_FA}" CPAT

        local N_CAND; N_CAND=$(grep -c '^>' "${CAND_FA}")
        cat <<EOF

------------------------------------------------------------
 CPAT  ref=${REF_NAME} minlen=${ML}
 candidates    : ${N_CAND}
 no ORF found  : ${N_NOORF}   (non-coding by definition)
 non-coding    : ${N}  -> ${IDS}
------------------------------------------------------------
EOF
    done
}

for t in ${TOKENS}; do
    case "${t}" in
        train)   do_train   || exit 1 ;;
        cutoff)  do_cutoff  || exit 1 ;;
        predict) do_predict || exit 1 ;;
        *) cp_die "unknown token '${t}' (train|cutoff|predict|all)" ;;
    esac
done
echo
echo "[DONE] 05_cpat.sh ${TOKENS}"
