#!/bin/bash
# Collects the paired-end reads into 1_raw_data and checks them

set -uo pipefail

# 1. DEFAULT SETTINGS

project_name="Project_ibbc_David"
project_dir="$HOME/$project_name"
R1_SUFFIX="1.trimP.fastq.gz"
R2_SUFFIX="2.trimP.fastq.gz"

SOURCE_DIR="/home/fc59550/BpG/aula_tp3"       # -d : folder to search for reads (empty = skip PART A)
EXACT_NAMES=""      # -s : exact sample names, separated by spaces
PREFIXES=""         # -P : sample name prefixes, separated by spaces
MODE="copy"         # -m : copy | link | move
ASSUME_YES=0        # -y : do not ask for confirmation
COUNT_READS=0       # -c : count reads in PART B

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

  -p NAME   project folder name in \$HOME      (default: $project_name)
  -d DIR    source folder to search for reads (also searches its subfolders);
            without -d nothing is collected, only 1_raw_data is verified
  -s NAMES  only these exact sample names, e.g. -s "PTn1 SCw13"
  -P PREFS  only samples starting with these prefixes, e.g. -P "PT SC"
  -m MODE   copy (default), link (symbolic links, no extra disk space) or move
  -y        do not ask for confirmation before collecting
  -c        also count reads and compare R1 vs R2 (slower)
  -h        show this help
EOF
}

while getopts "p:d:s:P:m:ych" opt; do
    case "$opt" in
        p) project_name="$OPTARG"; project_dir="$HOME/$project_name" ;;
        d) SOURCE_DIR="$OPTARG" ;;
        s) EXACT_NAMES="$OPTARG" ;;
        P) PREFIXES="$OPTARG" ;;
        m) MODE="$OPTARG" ;;
        y) ASSUME_YES=1 ;;
        c) COUNT_READS=1 ;;
        h) usage; exit 0 ;;
        *) usage; exit 1 ;;
    esac
done

case "$MODE" in
    copy|link|move) ;;
    *) echo "ERROR: -m must be copy, link or move"; exit 1 ;;
esac

# 2. PATHS

raw_dir="$project_dir/1_raw_data"
meta_dir="$project_dir/2_metadata"
log_dir="$project_dir/5_scripts/logs"

good_list="$meta_dir/samples.txt"
bad_list="$meta_dir/samples_with_problems.txt"
check_tsv="$meta_dir/reads_check.tsv"

if [ ! -d "$raw_dir" ] || [ ! -d "$meta_dir" ]; then
    echo "ERROR: project folders not found in $project_dir. Run diretorios.sh first."
    exit 1
fi
mkdir -p "$log_dir"
log_file="$log_dir/verificar_reads_$(date '+%Y%m%d_%H%M%S').log"

log() {
    echo "$(date '+%Y-%m-%d %H:%M:%S') [$1] $2" | tee -a "$log_file"
}

# 3. HELPER FUNCTIONS

# sample_of FILE -> sample name (file name without the R1/R2 suffix)
sample_of() {
    local s
    s="$(basename "$1" "$R1_SUFFIX")"
    basename "$s" "$R2_SUFFIX"
}

# matches_selection SAMPLE -> true if the sample was requested (or nothing was requested)
matches_selection() {
    local s_lower="${1,,}" n
    if [ -z "$EXACT_NAMES" ] && [ -z "$PREFIXES" ]; then return 0; fi
    for n in $EXACT_NAMES; do
        [ "$s_lower" = "${n,,}" ] && return 0
    done
    for n in $PREFIXES; do
        case "$s_lower" in "${n,,}"*) return 0 ;; esac
    done
    return 1
}

# check_file FILE -> prints "ok" or the problem found (follows symbolic links)
check_file() {
    if [ ! -e "$1" ]; then echo "missing"; return; fi
    if [ ! -s "$1" ]; then echo "empty"; return; fi
    if ! gzip -t "$1" 2>/dev/null; then echo "corrupted_gzip"; return; fi
    echo "ok"
}

# count_lines FILE -> number of lines of the uncompressed fastq
count_lines() {
    gzip -dc "$1" | awk 'END {print NR}'
}

# 4. COLLECT THE READS INTO 1_raw_data

collect_reads() {
    local search proj_real f s n name any file dest

    if [ ! -d "$SOURCE_DIR" ]; then
        log "ERROR" "Source folder does not exist: $SOURCE_DIR"; return 1
    fi
    search="$(cd "$SOURCE_DIR" && pwd -P)"
    proj_real="$(cd "$project_dir" && pwd -P)"

    # Never search inside the project (it already holds its inputs and results).
    case "$search/" in
        "$proj_real/"*) log "ERROR" "Choose a source folder outside this project: $proj_real"; return 1 ;;
    esac
    log "INFO" "PART A - Searching: $search | Mode: $MODE"
    log "INFO" "Selection: exact names='${EXACT_NAMES:-all}' prefixes='${PREFIXES:-all}'"

    # Find files with the R1/R2 suffixes. -prune skips the project tree; "_fp_" skips
    # fastp outputs. A file name alone cannot prove that a file is raw: check the paths.
    local found=()
    mapfile -t found < <(find "$search" -path "$proj_real" -prune -o \
        \( -type f -o -type l \) \( -name "*$R1_SUFFIX" -o -name "*$R2_SUFFIX" \) \
        ! -name '*_fp_*' -print 2>>"$log_file" | sort)

    if [ "${#found[@]}" -eq 0 ]; then
        log "ERROR" "No reads found in $search with suffixes $R1_SUFFIX / $R2_SUFFIX"; return 1
    fi
    log "INFO" "Read files found: ${#found[@]}"

    # Every requested name/prefix must match at least one found sample.
    for n in $EXACT_NAMES $PREFIXES; do
        any=no
        for f in "${found[@]}"; do
            s="$(sample_of "$f")"
            if [[ " $EXACT_NAMES " == *" $n "* ]]; then
                [ "${s,,}" = "${n,,}" ] && any=yes
            else
                case "${s,,}" in "${n,,}"*) any=yes ;; esac
            fi
        done
        if [ "$any" = "no" ]; then
            log "ERROR" "No reads matched this name or prefix: $n"; return 1
        fi
    done

    # Build the transfer list and check everything BEFORE touching any file.
    local to_transfer=() problem=no n_present=0
    declare -A seen_names=()
    for f in "${found[@]}"; do
        s="$(sample_of "$f")"
        matches_selection "$s" || continue
        name="$(basename "$f")"
        dest="$raw_dir/$name"

        # Same file name in two different folders cannot share one destination.
        if [ -n "${seen_names[$name]:-}" ] && [ "${seen_names[$name]}" != "$f" ]; then
            log "ERROR" "Same file name in more than one folder: $name"
            log "ERROR" "  ${seen_names[$name]}"; log "ERROR" "  $f"
            problem=yes; continue
        fi
        seen_names[$name]="$f"

        # Already in raw_data: keep it (never overwrite). Makes re-running safe.
        if [ -e "$dest" ] || [ -L "$dest" ]; then
            log "SKIP" "Already in 1_raw_data: $name"
            n_present=$((n_present + 1)); continue
        fi
        if [ ! -r "$f" ] || [ ! -s "$f" ]; then
            log "ERROR" "Unreadable or empty file: $f"; problem=yes; continue
        fi
        to_transfer+=("$f")
    done

    if [ "$problem" = "yes" ]; then
        log "ERROR" "Nothing was transferred. Fix the problems above or narrow the search."
        return 1
    fi
    if [ "${#to_transfer[@]}" -eq 0 ]; then
        log "INFO" "Nothing new to transfer ($n_present file(s) already in 1_raw_data)."
        return 0
    fi

    for f in "${to_transfer[@]}"; do
        log "PLAN" "$MODE: $f -> $raw_dir/$(basename "$f")"
    done
    log "INFO" "Files to $MODE: ${#to_transfer[@]} | Already present: $n_present"

    if [ "$ASSUME_YES" -eq 0 ]; then
        read -r -p "Proceed with this operation? [y/N]: " ans
        if [ "$ans" != "y" ] && [ "$ans" != "Y" ]; then
            log "INFO" "Cancelled by the user. Nothing was transferred."
            return 1
        fi
    fi

    # Transfer. -n never replaces an existing destination. Stop at the first failure.
    for f in "${to_transfer[@]}"; do
        file="$(basename "$f")"; dest="$raw_dir/$file"
        case "$MODE" in
            copy) cp -n -- "$f" "$dest" >> "$log_file" 2>&1 ;;
            link) ln -s -- "$f" "$dest" >> "$log_file" 2>&1 ;;
            move) mv -n -- "$f" "$dest" >> "$log_file" 2>&1 && [ ! -e "$f" ] ;;
        esac
        if [ $? -ne 0 ]; then
            log "ERROR" "$MODE failed for $f (see $log_file)"; return 1
        fi
        log "OK  " "$MODE: $file"
    done
    log "INFO" "PART A finished: ${#to_transfer[@]} file(s) transferred."
    return 0
}

# 5. START

log "INFO" "===== START: verificar_reads.sh ====="
log "INFO" "Project: $project_dir | Count reads: $COUNT_READS"

if [ -n "$SOURCE_DIR" ]; then
    collect_reads || { log "ERROR" "Collection failed. Stopping before verification."; exit 1; }
else
    log "INFO" "No source folder given (-d): skipping PART A, verifying 1_raw_data only."
fi

# 6. VERIFY THE READS IN 1_raw_data

log "INFO" "PART B - Verifying reads in $raw_dir"

# Sample names from R1 and from R2 files, so orphans of either side are found.
mapfile -t all_samples < <(
    {
        for f in "$raw_dir"/*"$R1_SUFFIX"; do [ -e "$f" ] && basename "$f" "$R1_SUFFIX"; done
        for f in "$raw_dir"/*"$R2_SUFFIX"; do [ -e "$f" ] && basename "$f" "$R2_SUFFIX"; done
    } | sort -u
)

if [ "${#all_samples[@]}" -eq 0 ]; then
    log "ERROR" "No reads found in $raw_dir with suffixes $R1_SUFFIX / $R2_SUFFIX"
    exit 1
fi
log "INFO" "Samples found: ${#all_samples[@]}"

printf 'sample\tr1_status\tr2_status\treads_r1\treads_r2\tresult\n' > "$check_tsv"
: > "$good_list"
: > "$bad_list"
n_good=0; n_bad=0

for s in "${all_samples[@]}"; do
    r1="$raw_dir/${s}${R1_SUFFIX}"
    r2="$raw_dir/${s}${R2_SUFFIX}"

    st1="$(check_file "$r1")"
    st2="$(check_file "$r2")"
    reads1="NA"; reads2="NA"
    result="ok"

    if [ "$st1" != "ok" ] || [ "$st2" != "ok" ]; then
        result="problem"
    elif [ "$COUNT_READS" -eq 1 ]; then
        # FASTQ has 4 lines per read: lines must be a multiple of 4 and R1/R2 must match.
        l1="$(count_lines "$r1")"; l2="$(count_lines "$r2")"
        reads1=$((l1 / 4)); reads2=$((l2 / 4))
        if [ $((l1 % 4)) -ne 0 ] || [ $((l2 % 4)) -ne 0 ]; then
            result="problem"; st1="${st1}+truncated_fastq"
        elif [ "$reads1" -ne "$reads2" ]; then
            result="problem"; st1="${st1}+r1_r2_different_reads"
        fi
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "$st1" "$st2" "$reads1" "$reads2" "$result" >> "$check_tsv"

    if [ "$result" = "ok" ]; then
        echo "$s" >> "$good_list"; n_good=$((n_good + 1)); log "OK  " "$s"
    else
        echo "$s" >> "$bad_list"; n_bad=$((n_bad + 1))
        log "FAIL" "$s - R1: $st1 | R2: $st2 | reads: $reads1 / $reads2"
    fi
done

# 7. FINAL SUMMARY

log "INFO" "===== SUMMARY ====="
log "INFO" "Samples: ${#all_samples[@]} | OK: $n_good | With problems: $n_bad"
log "INFO" "Good samples list:  $good_list"
log "INFO" "Detailed table:     $check_tsv"

if [ "$n_bad" -gt 0 ]; then
    log "WARN" "Samples with problems: $bad_list"
    log "WARN" "Fix or replace those files. To run only the good samples:  processar_fastq.sh -s $good_list"
    exit 1
fi

log "INFO" "All samples are fine. Log: $log_file"
exit 0
