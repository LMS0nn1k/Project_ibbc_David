#!/bin/bash

# NOTE: we do NOT use "set -e" here, because one failed sample must not stop the
# other 100+ samples. Failures are detected and logged sample by sample.
set -uo pipefail

# 1. DEFAULT SETTINGS

# Project (same name used in diretorios.sh)
project_name="Project_ibbc_David"
project_dir="$HOME/$project_name"

# Input: how the paired files are named. Sample name = file name without the suffix.
R1_SUFFIX="1.trimP.fastq.gz"
R2_SUFFIX="2.trimP.fastq.gz"

# General
THREADS=4                 # CPU threads used by each tool
STEPS="qc_raw,fastp,qc_clean,organelle"   # steps to run (comma separated)
FORCE=0                   # 1 = ignore ".done" markers and redo everything selected
TAG=""                    # optional label for a re-run, adds a suffix to output folders
SAMPLES_FILE=""           # optional text file with sample names (one per line)

# fastp parameters
FASTP_QUALITY=20          # -q : minimum phred quality for a base to be "qualified"
FASTP_MIN_LENGTH=50       # -l : reads shorter than this are discarded

# GetOrganelle parameters
GO_TYPE="embplant_pt"     # -F : embplant_pt, embplant_mt, embplant_nr, animal_mt, fungus_mt, ...
GO_ROUNDS=15              # -R : maximum extension rounds
GO_KMERS="21,45,65,85,105" # -k : k-mer sizes

# 2. COMMAND LINE OPTIONS (overwrites the ones above)

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

  -p NAME   project folder name in \$HOME      (default: $project_name)
  -s FILE   file with sample names to run (one per line); default: all samples found
  -S STEPS  steps to run, comma separated:  qc_raw,fastp,qc_clean,organelle
  -t N      threads per tool                   (default: $THREADS)
  -f        force: redo even if the step was already done
  -T TAG    tag for a re-run; results go to folders with the suffix _TAG
  -q N      fastp minimum base quality         (default: $FASTP_QUALITY)
  -l N      fastp minimum read length          (default: $FASTP_MIN_LENGTH)
  -F TYPE   GetOrganelle genome type           (default: $GO_TYPE)
  -h        show this help
EOF
}

while getopts "p:s:S:t:fT:q:l:F:h" opt; do
    case "$opt" in
        p) project_name="$OPTARG"; project_dir="$HOME/$project_name" ;;
        s) SAMPLES_FILE="$OPTARG" ;;
        S) STEPS="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        f) FORCE=1 ;;
        T) TAG="$OPTARG" ;;
        q) FASTP_QUALITY="$OPTARG" ;;
        l) FASTP_MIN_LENGTH="$OPTARG" ;;
        F) GO_TYPE="$OPTARG" ;;
        h) usage; exit 0 ;;
        *) usage; exit 1 ;;
    esac
done

# 3. PATHS (all built from project_dir, so the script is portable)

raw_dir="$project_dir/1_raw_data"
analysis_dir="$project_dir/4_data_analysis"
log_dir="$project_dir/5_scripts/logs"

# Output folders. If a TAG is given, it is appended
sfx=""; [ -n "$TAG" ] && sfx="_$TAG"
qc_raw_dir="$analysis_dir/01_fastqc_raw$sfx"
fastp_dir="$analysis_dir/02_fastp$sfx"
qc_clean_dir="$analysis_dir/03_fastqc_clean$sfx"
organelle_dir="$analysis_dir/04_getorganelle$sfx"
status_dir="$analysis_dir/.status$sfx"      # holds the ".done" markers

# One log file per execution (date + hour), so every run is kept.
mkdir -p "$log_dir" "$status_dir"
log_file="$log_dir/processar_fastq_$(date '+%Y%m%d_%H%M%S').log"


# 4. HELPER FUNCTIONS

# log LEVEL MESSAGE -> prints on screen and appends to the log file with date/hour.
log() {
    echo "$(date '+%Y-%m-%d %H:%M:%S') [$1] $2" | tee -a "$log_file"
}

# step_selected NAME -> true if NAME is in the STEPS list.
step_selected() {
    [[ ",$STEPS," == *",$1,"* ]]
}

# already_done STEP SAMPLE -> true if the step was done and we are not forcing.
already_done() {
    [ "$FORCE" -eq 0 ] && [ -f "$status_dir/${1}_${2}.done" ]
}

mark_done() { touch "$status_dir/${1}_${2}.done"; }
clear_done() { rm -f "$status_dir/${1}_${2}.done"; }

# check_tool NAME -> stops the script if a needed program is not installed.
check_tool() {
    if ! command -v "$1" >/dev/null 2>&1; then
        log "ERROR" "Program not found in PATH: $1 (activate your conda environment?)"
        exit 1
    fi
}

# 5. STEP FUNCTIONS (each one processes ONE sample; return 0 = success)

# Step 1 - FastQC on raw reads
run_qc_raw() {
    local s="$1"
    fastqc -t "$THREADS" --outdir "$qc_raw_dir" \
        "$raw_dir/${s}${R1_SUFFIX}" "$raw_dir/${s}${R2_SUFFIX}" \
        >> "$log_dir/${s}_qc_raw${sfx}.log" 2>&1
}

# Step 2 - fastp: adapter detection for paired-end + quality/length filtering.
# Produces cleaned reads plus an html and json report per sample.
run_fastp() {
    local s="$1"
    fastp \
        -i "$raw_dir/${s}${R1_SUFFIX}" -I "$raw_dir/${s}${R2_SUFFIX}" \
        -o "$fastp_dir/${s}_clean_R1.fastq.gz" -O "$fastp_dir/${s}_clean_R2.fastq.gz" \
        --detect_adapter_for_pe \
        --qualified_quality_phred "$FASTP_QUALITY" \
        --length_required "$FASTP_MIN_LENGTH" \
        --thread "$THREADS" \
        --html "$fastp_dir/${s}_fastp.html" --json "$fastp_dir/${s}_fastp.json" \
        >> "$log_dir/${s}_fastp${sfx}.log" 2>&1
}

# Step 3 - FastQC on cleaned reads (to confirm that fastp improved the data)
run_qc_clean() {
    local s="$1"
    fastqc -t "$THREADS" --outdir "$qc_clean_dir" \
        "$fastp_dir/${s}_clean_R1.fastq.gz" "$fastp_dir/${s}_clean_R2.fastq.gz" \
        >> "$log_dir/${s}_qc_clean${sfx}.log" 2>&1
}

# Step 4 - GetOrganelle: assembles the organelle genome from the cleaned reads.
# --overwrite lets us re-run a sample when the output folder already exists.
run_organelle() {
    local s="$1"
    get_organelle_from_reads.py \
        -1 "$fastp_dir/${s}_clean_R1.fastq.gz" -2 "$fastp_dir/${s}_clean_R2.fastq.gz" \
        -o "$organelle_dir/$s" \
        -F "$GO_TYPE" -R "$GO_ROUNDS" -k "$GO_KMERS" -t "$THREADS" \
        --overwrite \
        >> "$log_dir/${s}_organelle${sfx}.log" 2>&1
}

# 6. START

log "INFO" "===== START: processar_fastq.sh ====="
log "INFO" "Project: $project_dir | Steps: $STEPS | Threads: $THREADS | Force: $FORCE | Tag: ${TAG:-none}"
log "INFO" "Suffixes: R1=$R1_SUFFIX R2=$R2_SUFFIX"
log "INFO" "fastp: quality=$FASTP_QUALITY min_length=$FASTP_MIN_LENGTH"
log "INFO" "GetOrganelle: type=$GO_TYPE rounds=$GO_ROUNDS kmers=$GO_KMERS"

if [ ! -d "$raw_dir" ]; then
    log "ERROR" "Raw data directory does not exist: $raw_dir (run diretorios.sh first)"
    exit 1
fi

# Only check the programs that the selected steps really need.
if step_selected qc_raw || step_selected qc_clean; then check_tool fastqc; fi
if step_selected fastp;     then check_tool fastp; fi
if step_selected organelle; then check_tool get_organelle_from_reads.py; fi

# Record tool versions
if step_selected qc_raw || step_selected qc_clean; then log "INFO" "$(fastqc --version 2>&1)"; fi
if step_selected fastp;     then log "INFO" "$(fastp --version 2>&1)"; fi
if step_selected organelle; then log "INFO" "GetOrganelle: $(get_organelle_from_reads.py --version 2>&1 | head -n 1)"; fi

# Create only the output folders needed.
step_selected qc_raw    && mkdir -p "$qc_raw_dir"
step_selected fastp     && mkdir -p "$fastp_dir"
step_selected qc_clean  && mkdir -p "$qc_clean_dir"
step_selected organelle && mkdir -p "$organelle_dir"

# 7. BUILD THE SAMPLE LIST

samples=()
if [ -n "$SAMPLES_FILE" ]; then
    # Samples chosen by the user (re-runs). Ignores empty lines and lines starting with #.
    if [ ! -f "$SAMPLES_FILE" ]; then
        log "ERROR" "Samples file not found: $SAMPLES_FILE"
        exit 1
    fi
    while IFS= read -r line; do
        line="${line%%#*}"; line="$(echo "$line" | xargs)"   # remove comments/spaces
        [ -n "$line" ] && samples+=("$line")
    done < "$SAMPLES_FILE"
else
    # All samples found automatically in the raw data directory.
    for r1 in "$raw_dir"/*"$R1_SUFFIX"; do
        [ -e "$r1" ] || continue
        samples+=("$(basename "$r1" "$R1_SUFFIX")")
    done
fi

if [ "${#samples[@]}" -eq 0 ]; then
    log "ERROR" "No samples found in $raw_dir with suffix $R1_SUFFIX"
    exit 1
fi
log "INFO" "Samples to process: ${#samples[@]}"

# 8. MAIN LOOP: sample by sample, step by step

failed=()      # "sample:step" of everything that failed
n_ok=0; n_skip=0

# process_step STEP SAMPLE FUNCTION
process_step() {
    local step="$1" s="$2" func="$3"

    if already_done "$step" "$s"; then
        log "SKIP" "$s - $step already done (use -f to redo)"
        n_skip=$((n_skip + 1))
        return 0
    fi

    clear_done "$step" "$s"
    log "RUN " "$s - $step started"
    if "$func" "$s"; then
        mark_done "$step" "$s"
        log "OK  " "$s - $step finished"
        n_ok=$((n_ok + 1))
        return 0
    else
        log "FAIL" "$s - $step failed (see $log_dir/${s}_${step}${sfx}.log)"
        failed+=("$s:$step")
        return 1
    fi
}

for s in "${samples[@]}"; do
    log "INFO" "----- Sample: $s -----"

    # Both raw files must exist, otherwise skip the sample and keep going.
    if [ ! -f "$raw_dir/${s}${R1_SUFFIX}" ] || [ ! -f "$raw_dir/${s}${R2_SUFFIX}" ]; then
        log "FAIL" "$s - R1/R2 file(s) missing in $raw_dir"
        failed+=("$s:missing_files")
        continue
    fi

    # A step that fails stops the next steps of THAT sample only
    step_selected qc_raw    && { process_step qc_raw    "$s" run_qc_raw    || continue; }
    step_selected fastp     && { process_step fastp     "$s" run_fastp     || continue; }
    step_selected qc_clean  && { process_step qc_clean  "$s" run_qc_clean  || continue; }
    step_selected organelle && { process_step organelle "$s" run_organelle || continue; }
done

# 9. FINAL SUMMARY

log "INFO" "===== SUMMARY ====="
log "INFO" "Samples: ${#samples[@]} | Steps OK: $n_ok | Skipped: $n_skip | Failures: ${#failed[@]}"

if [ "${#failed[@]}" -gt 0 ]; then
    # Write the failed samples to a file that can be used directly with -s to re-run them.
    failed_file="$log_dir/failed_samples_$(date '+%Y%m%d_%H%M%S').txt"
    printf '%s\n' "${failed[@]}" | cut -d: -f1 | sort -u > "$failed_file"
    log "WARN" "Failed (sample:step): ${failed[*]}"
    log "WARN" "List of failed samples saved in $failed_file"
    log "WARN" "Re-run them with:  $(basename "$0") -s $failed_file -f"
    exit 1
fi

log "INFO" "All done. Log: $log_file"
exit 0
