#!/usr/bin/env python3
"""05_feelnc.py - FEELnc_filter on the lncRNA candidates (MODE=filter), or FEELnc_classifier (MODE=classify).
Settings come from environment variables: REF_NAME, MINLEN, FEELNC_MONOEX, THREADS."""

import os, sys, subprocess, logging, time
from pathlib import Path
from datetime import datetime

def gete(k, d=None):
    v = os.environ.get(k, d)
    if v is None:
        sys.exit(f"[ERROR] env var {k} not set (source 00_config.sh, set REF_NAME/MINLEN)")
    return v

REF_NAME   = gete("REF_NAME", "brahmanY")
MINLEN     = gete("MINLEN", "200")
MODE       = gete("MODE", "filter").lower()
_LEGACY_PERL = gete("FEELNC_PERL", "")
FEELNC_FILTER_PERL = gete(
    "FEELNC_FILTER_PERL", _LEGACY_PERL if _LEGACY_PERL else "perl").split()
FEELNC_CLASSIFIER_PERL = gete(
    "FEELNC_CLASSIFIER_PERL",
    _LEGACY_PERL if _LEGACY_PERL else
    f"{os.environ.get('CONDA_EXE', 'conda')} run -n pfam_scan_env perl").split()
FEELNC_DIR = Path(gete("FEELNC_DIR"))
REF_LOCAL  = Path(gete("REF_LOCAL"))
FEELNC_OUT = Path(gete("FEELNC_OUT"))
GFFCMP_DIR = Path(gete("GFFCMP_DIR"))
LOG_ROOT   = Path(gete("LOG_DIR"))
THREADS    = int(gete("THREADS", "14"))

if MODE not in ("filter", "classify"):
    sys.exit(f"[ERROR] MODE must be 'filter' or 'classify' (got '{MODE}').\n"
             f"        Codpot modes were removed - coding potential is now the\n"
             f"        CPAT/CNCI/CPC2/Pfam consensus.")

ANNOT_GTF      = REF_LOCAL / "annotation_stringtie.gtf"
GENOME_FA      = REF_LOCAL / "genome.fa"
CANDIDATES_GTF = GFFCMP_DIR / f"minlen{MINLEN}" / "candidates.gtf"
OUT_BASE       = FEELNC_OUT / f"minlen{MINLEN}"
COMP           = OUT_BASE / "comparison"
LOG_BASE       = LOG_ROOT / "stage5_feelnc" / REF_NAME
LOG_BASE.mkdir(parents=True, exist_ok=True)
OUT_BASE.mkdir(parents=True, exist_ok=True)

FILTERED_GTF = OUT_BASE / "candidates.filtered.gtf"

MIN_SIZE = int(MINLEN)
MONOEX   = os.environ.get("FEELNC_MONOEX", "-1")

def _detect_mrna_biotype(gtf):
    try:
        with open(gtf) as fh:
            for i, line in enumerate(fh):
                if i > 200000:
                    break
                if 'transcript_biotype "protein_coding"' in line:
                    return "protein_coding"
    except OSError:
        pass
    return "mRNA"

BIOTYPE_FILTER = os.environ.get(
    "FEELNC_BIOTYPE", f"transcript_biotype={_detect_mrna_biotype(ANNOT_GTF)}")

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    handlers=[logging.FileHandler(
                  LOG_BASE / f"feelnc_{MODE}_{REF_NAME}_minlen{MINLEN}_{datetime.now():%Y%m%d_%H%M%S}.log"),
              logging.StreamHandler(sys.stdout)])
log = logging.getLogger(__name__)

def feelnc_env():
    env = os.environ.copy()
    lib = str(FEELNC_DIR / "lib")
    env["PERL5LIB"] = f"{lib}:{env.get('PERL5LIB','')}".rstrip(":")
    env["FEELNCPATH"] = str(FEELNC_DIR)
    return env

def run_stdout(cmd, step, stdout_path, stderr_path, env=None):
    cmd = [str(c) for c in cmd]
    log.info("=" * 60)
    log.info(f"STEP: {step} (stdout->{stdout_path})")
    log.info("CMD:  " + " ".join(cmd))
    t0 = time.time()
    with open(stdout_path, "w") as o, open(stderr_path, "w") as e:
        rc = subprocess.run(cmd, stdout=o, stderr=e, env=env).returncode
    log.info(f"rc={rc}  elapsed={time.time()-t0:.1f}s")
    if rc != 0:
        log.error(f"FAILED: {step} - see {stderr_path}")
        try:
            for line in open(stderr_path).readlines()[-40:]:
                log.error("  " + line.rstrip())
        except OSError:
            pass
        sys.exit(1)

def tx_ids(gtf):
    ids = set()
    for line in open(gtf):
        if line.startswith("#") or 'transcript_id "' not in line:
            continue
        ids.add(line.split('transcript_id "')[1].split('"')[0])
    return ids

for f in (GENOME_FA, ANNOT_GTF):
    if not Path(f).exists():
        sys.exit(f"[ERROR] missing prerequisite: {f}\n"
                 f"        Run 05_feelnc_prep.sh REF_NAME={REF_NAME} first.")
    if Path(f).stat().st_size == 0:
        sys.exit(f"[ERROR] prerequisite is EMPTY: {f}")

_needed = "FEELnc_filter.pl" if MODE == "filter" else "FEELnc_classifier.pl"
_p = FEELNC_DIR / "scripts" / _needed
if not _p.exists():
    sys.exit(f"[ERROR] missing FEELnc script: {_p}")

env = feelnc_env()

if MODE == "filter":
    if not CANDIDATES_GTF.exists() or CANDIDATES_GTF.stat().st_size == 0:
        sys.exit(f"[ERROR] missing candidates: {CANDIDATES_GTF}\n"
                 f"        Run Stage 4b first.")

    log.info(f"FEELnc_filter | ref={REF_NAME} minlen={MINLEN}")
    log.info(f"  in : {CANDIDATES_GTF} ({len(tx_ids(CANDIDATES_GTF))} transcripts)")

    FF = FEELNC_DIR / "scripts" / "FEELnc_filter.pl"
    run_stdout([*FEELNC_FILTER_PERL, str(FF), "-i", CANDIDATES_GTF, "-a", ANNOT_GTF,
                # -s minimum length; --monoex -1 removes mono-exonic transcripts, 1 keeps them; --biotype: overlap with annotated mRNAs is removed
                "--biotype", BIOTYPE_FILTER, "-s", MIN_SIZE, "--monoex", MONOEX,
                "-p", THREADS],
               "FEELnc_filter", FILTERED_GTF,
               OUT_BASE / "feelnc_filter.stderr.log", env=env)

    n = len(tx_ids(FILTERED_GTF))
    if n == 0:
        log.error(f"FEELnc_filter produced ZERO transcripts in {FILTERED_GTF}")
        log.error("  The codpot consensus would then have nothing to score.")
        sys.exit(1)
    log.info(f"  out: {FILTERED_GTF} ({n} transcripts)")
    log.info("=" * 60)
    log.info("NEXT: score these with the codpot consensus:")
    log.info(f"  REF_NAME={REF_NAME} bash scripts/05_cpat.sh predict")
    log.info(f"  REF_NAME={REF_NAME} bash scripts/05f_cnci.sh")
    log.info(f"  REF_NAME={REF_NAME} bash scripts/05g_cpc2.sh")
    log.info(f"  REF_NAME={REF_NAME} bash scripts/05h_pfam.sh")
    log.info(f"  REF_NAME={REF_NAME} bash scripts/05i_codpot_consensus.sh")

elif MODE == "classify":
    lnc_gtf = COMP / "lncRNA_intersection.gtf"
    if not lnc_gtf.exists() or lnc_gtf.stat().st_size == 0:
        sys.exit(f"[ERROR] missing consensus GTF: {lnc_gtf}\n"
                 f"        Run the codpot consensus first:\n"
                 f"          REF_NAME={REF_NAME} bash scripts/05i_codpot_consensus.sh\n"
                 f"        (This file used to be written by 05_feelnc.py's own\n"
                 f"         shuffle-trained step; that step no longer exists.)")

    n_in = len(tx_ids(lnc_gtf))
    log.info(f"FEELnc_classifier | ref={REF_NAME} minlen={MINLEN}")
    log.info(f"  in : {lnc_gtf} ({n_in} consensus lncRNAs)")

    FCL = FEELNC_DIR / "scripts" / "FEELnc_classifier.pl"
    out_tbl = COMP / "lncRNA_intersection.classifier.txt"
    run_stdout([*FEELNC_CLASSIFIER_PERL, str(FCL), "-i", lnc_gtf, "-a", ANNOT_GTF,
                "-l", str(LOG_BASE / f"classifier_minlen{MINLEN}.log")],
               "classifier_consensus",
               out_tbl,
               COMP / "lncRNA_intersection.classifier.stderr.log",
               env=env)

    _lines = out_tbl.read_text().splitlines(keepends=True)
    _h = next((i for i, l in enumerate(_lines) if l.startswith("isBest\t")), None)
    if _h is None:
        log.error(f"no 'isBest' header line in {out_tbl}")
        sys.exit(1)
    if _h > 0:
        log.warning(f"  dropped {_h} non-table line(s) before the header in {out_tbl.name}")
        out_tbl.write_text("".join(_lines[_h:]))

    if out_tbl.stat().st_size == 0:
        log.error(f"classifier produced an EMPTY table: {out_tbl}")
        log.error("  07_annotate_results.R parses this file - it must not be empty.")
        sys.exit(1)

    try:
        import collections
        hdr, counts = None, collections.Counter()
        with open(out_tbl) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if hdr is None:
                    hdr = parts
                    continue
                if len(parts) == len(hdr):
                    row = dict(zip(hdr, parts))
                    for key in ("type", "location", "subtype", "direction"):
                        if key in row:
                            counts[f"{key}={row[key]}"] += 1
        if counts:
            log.info("  classifier breakdown (top 12):")
            for k, v in counts.most_common(12):
                log.info(f"    {k:<28} {v}")
    except Exception as e:
        log.warning(f"  (could not summarize classifier output: {e})")

    log.info("=" * 60)
    log.info(f"FEELnc classify DONE | ref={REF_NAME} minlen={MINLEN}")
    log.info(f"  table: {out_tbl}  -> parsed by 07_annotate_results.R")
    log.info(f"  ids  : {COMP/'ids_intersection.txt'} -> read by 06b_deseq2_lncRNA.R")
