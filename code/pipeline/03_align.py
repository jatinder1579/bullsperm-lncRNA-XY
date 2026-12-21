#!/usr/bin/env python3
"""03_align.py - aligns the trimmed reads of each library to one reference (REF_NAME) with HISAT2, then sorts and
indexes the BAM files with samtools. Settings come from 00_config.sh."""

import os, subprocess, time, shutil, sys

def env(name, default=None):
    v = os.environ.get(name, default)
    if v is None:
        sys.exit(f"[ERROR] required env var {name} not set - source 00_config.sh / set REF_NAME")
    return v

REF_NAME       = env("REF_NAME", "brahmanY")
HISAT2_INDEX   = env("HISAT2_INDEX")
KNOWN_SS       = env("KNOWN_SS")
TRIM_DIR       = env("TRIM_DIR")
ALIGN_DIR      = env("ALIGN_DIR")
WORK_DIR       = env("ALIGN_WORK")
SAMPLE_SHEET   = env("SAMPLE_SHEET")
LOG_DIR        = env("LOG_DIR")
STRANDEDNESS   = env("STRANDEDNESS", "RF")

HISAT2_THREADS = int(env("HISAT2_THREADS", "6"))
SORT_THREADS   = int(env("SORT_THREADS", "6"))
SORT_MEM       = env("SORT_MEM", "512M")
MAX_RETRIES    = 3

LOG_FILE = os.path.join(LOG_DIR, f"03_align_{REF_NAME}.log")
os.makedirs(ALIGN_DIR, exist_ok=True)
os.makedirs(WORK_DIR,  exist_ok=True)
os.makedirs(LOG_DIR,   exist_ok=True)

STRAND_FLAG = {"RF": "RF", "FR": "FR", "unstranded": None}[STRANDEDNESS]

def log(msg):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_FILE, "a") as f:
        f.write(line + "\n")

def bam_ok(p):
    return subprocess.run(["samtools", "quickcheck", p]).returncode == 0

def process(acc, t1, t2):
    final_bam = f"{ALIGN_DIR}/{acc}.sorted.bam"
    final_bai = f"{final_bam}.bai"
    unsorted  = f"{WORK_DIR}/{acc}.{REF_NAME}.unsorted.bam"
    sort_pref = f"{WORK_DIR}/{acc}.{REF_NAME}.st"

    if os.path.exists(final_bam) and bam_ok(final_bam):
        log(f"[SKIP]  {acc} - valid BAM exists")
        return True

    for attempt in range(1, MAX_RETRIES + 1):
        if attempt > 1:
            log(f"[RETRY] {acc} attempt {attempt}/{MAX_RETRIES}")
            time.sleep(10)

        for p in (unsorted, final_bam, final_bai):
            if os.path.exists(p):
                os.remove(p)

        hisat2_cmd = [
            "hisat2", "-p", str(HISAT2_THREADS),
            "-x", HISAT2_INDEX, "-1", t1, "-2", t2,
            # splice sites from the reference annotation
            "--known-splicesite-infile", KNOWN_SS,
            "--no-temp-splicesite",
            # --dta: alignments suited to StringTie; --no-mixed/--no-discordant: concordant pairs only
            "--dta", "--no-mixed", "--no-discordant", "--new-summary",
        ]
        if STRAND_FLAG:
            hisat2_cmd[hisat2_cmd.index("-x"):hisat2_cmd.index("-x")] = \
                ["--rna-strandness", STRAND_FLAG]
        log(f"[ALIGN] {acc} -> unsorted BAM in H_ROOT (hisat2 -p {HISAT2_THREADS} | view -b)")
        log("        " + " ".join(hisat2_cmd) + " | samtools view -b -o " + unsorted)

        with open(unsorted, "wb") as bam_out, open(LOG_FILE, "a") as log_fh:
            p_hisat = subprocess.Popen(hisat2_cmd, stdout=subprocess.PIPE,
                                       stderr=log_fh)
            p_view = subprocess.Popen(
                ["samtools", "view", "-b", "-@", "2", "-"],
                stdin=p_hisat.stdout, stdout=bam_out)
            p_hisat.stdout.close()
            p_view.communicate()
            rc_hisat = p_hisat.wait()
            rc_view  = p_view.returncode

        if rc_hisat != 0 or rc_view != 0 or not bam_ok(unsorted):
            log(f"[ERROR] align/compress failed for {acc} (hisat2={rc_hisat} view={rc_view})")
            if os.path.exists(unsorted): os.remove(unsorted)
            continue

        log(f"[SORT]  {acc} -> {final_bam}  (-m {SORT_MEM}, -T on H:)")
        rc = subprocess.run([
            "samtools", "sort",
            "-@", str(SORT_THREADS), "-m", SORT_MEM,
            "-T", sort_pref, "-o", final_bam, unsorted,
        ]).returncode
        if os.path.exists(unsorted):
            os.remove(unsorted)
        if rc != 0 or not bam_ok(final_bam):
            log(f"[ERROR] sort/validate failed for {acc}")
            if os.path.exists(final_bam): os.remove(final_bam)
            continue

        subprocess.run(["samtools", "index", "-@", str(SORT_THREADS), final_bam])
        log(f"[DONE]  {acc}\n")
        return True

    log(f"[FAIL]  {acc} after {MAX_RETRIES} attempts")
    return False

if not os.path.exists(KNOWN_SS) or os.path.getsize(KNOWN_SS) == 0:
    sys.exit(f"[ERROR] known_ss.txt missing/empty: {KNOWN_SS}\n"
             f"        Run 03a_build_reference.sh for REF_NAME={REF_NAME} first.")
if not any(os.path.exists(f"{HISAT2_INDEX}.{i}.ht2") for i in range(1, 9)):
    sys.exit(f"[ERROR] HISAT2 index not found at {HISAT2_INDEX}")

samples = []
with open(SAMPLE_SHEET) as f:
    for line in f:
        line = line.strip()
        if line and not line.startswith("#"):
            samples.append(line.split("\t")[0])

free_gb = shutil.disk_usage(WORK_DIR).free / (1024**3)
log("=" * 60)
log(f" HISAT2 alignment | reference={REF_NAME}")
log(f" Samples={len(samples)} | known_ss={KNOWN_SS}")
log(f" H_ROOT work free={free_gb:.0f} GB | strand={STRANDEDNESS}")
log("=" * 60)
if free_gb < 30:
    log("[WARN] <30 GB free in H_ROOT - unsorted BAM + sort temp need ~15 GB/sample")

for acc in samples:
    t1 = f"{TRIM_DIR}/{acc}_1_val_1.fq.gz"
    t2 = f"{TRIM_DIR}/{acc}_2_val_2.fq.gz"
    if not (os.path.exists(t1) and os.path.exists(t2)):
        log(f"[ERROR] trimmed FASTQ missing for {acc}: {t1}")
        continue
    process(acc, t1, t2)

log("=== alignment complete for reference " + REF_NAME + " ===")
