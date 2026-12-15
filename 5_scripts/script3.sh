#!/bin/bash

# This script collects the results of script2.sh into one summary table.
#
# With 100+ samples it is impossible to open each report by hand. This script:
#   - reads the fastp .json report of every sample (reads before/after, % kept, Q30, GC)
#   - checks the GetOrganelle output of every sample (complete / incomplete / no assembly,
#     number of sequences and total length in bp)
#   - copies the assembled fasta files to a single folder
#   - writes everything to a tab separated table (.tsv, opens in Excel) and to the log
#   - writes the list of samples without a complete assembly, which can be given
#     directly to processar_fastq.sh (-s) to re-run them with other parameters
#
# Needs: python3 (only to read the fastp json files).

# No "set -e": one sample with missing results must not stop the summary.
set -uo pipefail

# 1. DEFAULT SETTINGS (same names/folders used in processar_fastq.sh)

project_name="Project_ibbc_David"
project_dir="$HOME/$project_name"
TAG=""        # same tag used in processar_fastq.sh (-T), empty for the default run

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

  -p NAME   project folder name in \$HOME   (default: $project_name)
  -T TAG    tag of the run to summarise      (same as -T in processar_fastq.sh)
  -h        show this help
EOF
}

while getopts "p:T:h" opt; do
    case "$opt" in
        p) project_name="$OPTARG"; project_dir="$HOME/$project_name" ;;
        T) TAG="$OPTARG" ;;
        h) usage; exit 0 ;;
        *) usage; exit 1 ;;
    esac
done

# 2. PATHS (must match the folders created by processar_fastq.sh)

analysis_dir="$project_dir/4_data_analysis"
log_dir="$project_dir/5_scripts/logs"

sfx=""; [ -n "$TAG" ] && sfx="_$TAG"
fastp_dir="$analysis_dir/02_fastp$sfx"
organelle_dir="$analysis_dir/04_getorganelle$sfx"

# Output of this script
summary_dir="$analysis_dir/05_summary$sfx"
assemblies_dir="$summary_dir/assemblies"
summary_tsv="$summary_dir/summary_samples.tsv"
redo_list="$summary_dir/samples_to_redo.txt"

mkdir -p "$log_dir" "$summary_dir" "$assemblies_dir"
log_file="$log_dir/resumo_resultados_$(date '+%Y%m%d_%H%M%S').log"

# log LEVEL MESSAGE -> screen + log file with date/hour
log() {
    echo "$(date '+%Y-%m-%d %H:%M:%S') [$1] $2" | tee -a "$log_file"
}

# 3. CHECKS

log "INFO" "===== START: resumo_resultados.sh ====="
log "INFO" "Project: $project_dir | Tag: ${TAG:-none}"

if ! command -v python3 >/dev/null 2>&1; then
    log "ERROR" "python3 not found (needed to read the fastp json files)"
    exit 1
fi

if [ ! -d "$fastp_dir" ]; then
    log "ERROR" "fastp results not found: $fastp_dir (run processar_fastq.sh first)"
    exit 1
fi

# 4. HELPER FUNCTIONS

# fastp_stats JSON -> prints tab separated: raw_reads  clean_reads  pct_kept  q30_after_pct  gc_after_pct
# (reads = R1 + R2 together, as reported by fastp). Prints NA values if the file is unreadable.
fastp_stats() {
    python3 - "$1" <<'PY'
import json, sys
try:
    d = json.load(open(sys.argv[1]))["summary"]
    b, a = d["before_filtering"], d["after_filtering"]
    kept = 100.0 * a["total_reads"] / b["total_reads"] if b["total_reads"] else 0
    print("\t".join(map(str, [b["total_reads"], a["total_reads"], round(kept, 2),
                              round(a["q30_rate"] * 100, 2), round(a["gc_content"] * 100, 2)])))
except Exception:
    print("\t".join(["NA"] * 5))
PY
}

# fasta_stats FILE -> prints: number_of_sequences  total_length_bp
fasta_stats() {
    awk '/^>/ {n++; next} {len += length($0)} END {print n+0 "\t" len+0}' "$1"
}

# 5. MAIN LOOP: one line of the table per sample

# Table header
printf 'sample\traw_reads\tclean_reads\tpct_kept\tq30_after_pct\tgc_after_pct\tassembly_status\tn_sequences\ttotal_length_bp\tfasta_file\n' > "$summary_tsv"
: > "$redo_list"

n_total=0; n_complete=0; n_incomplete=0; n_none=0

# Samples = the ones that have a fastp json report.
for json in "$fastp_dir"/*_fastp.json; do
    [ -e "$json" ] || { log "ERROR" "No fastp json files found in $fastp_dir"; exit 1; }

    s="$(basename "$json" _fastp.json)"
    n_total=$((n_total + 1))

    # --- fastp numbers ---
    stats="$(fastp_stats "$json")"

    # --- GetOrganelle result ---
    # GetOrganelle names its final sequences "*path_sequence.fasta".
    # "complete" in the file name = circular, fully resolved genome;
    # "scaffolds" in the file name = assembled but not complete.
    status="no_assembly"; n_seq="NA"; length="NA"; fasta_out="NA"
    sample_out="$organelle_dir/$s"

    if [ -d "$sample_out" ]; then
        complete_fa="$(find "$sample_out" -maxdepth 1 -name '*complete*path_sequence.fasta' | sort | head -n 1)"
        other_fa="$(find "$sample_out" -maxdepth 1 -name '*path_sequence.fasta' | sort | head -n 1)"

        if [ -n "$complete_fa" ]; then
            status="complete"; chosen="$complete_fa"
        elif [ -n "$other_fa" ]; then
            status="incomplete"; chosen="$other_fa"
        else
            chosen=""
        fi

        if [ -n "$chosen" ]; then
            read -r n_seq length <<< "$(fasta_stats "$chosen")"
            # Copy to the common folder with a clear name: sample.status.fasta
            fasta_out="$assemblies_dir/${s}.${status}.fasta"
            cp "$chosen" "$fasta_out"
        fi
    fi

    case "$status" in
        complete)   n_complete=$((n_complete + 1)) ;;
        incomplete) n_incomplete=$((n_incomplete + 1)); echo "$s" >> "$redo_list" ;;
        *)          n_none=$((n_none + 1));             echo "$s" >> "$redo_list" ;;
    esac

    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "$stats" "$status" "$n_seq" "$length" "$fasta_out" \
        >> "$summary_tsv"
    log "INFO" "$s - $status"
done

# 6. FINAL SUMMARY

log "INFO" "===== SUMMARY ====="
log "INFO" "Samples: $n_total | Complete: $n_complete | Incomplete: $n_incomplete | No assembly: $n_none"
log "INFO" "Table: $summary_tsv"
log "INFO" "Assemblies copied to: $assemblies_dir"

if [ -s "$redo_list" ]; then
    log "WARN" "Samples without a complete assembly: $redo_list"
    log "WARN" "Re-run them with:  processar_fastq.sh -s $redo_list -S organelle -f [-T newtag]"
fi

log "INFO" "All done. Log: $log_file"
exit 0
