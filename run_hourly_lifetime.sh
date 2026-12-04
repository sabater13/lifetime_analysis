#!/bin/bash

BASE_DIR="/global/cfs/cdirs/dune/www/data/2x2/nearline_run3/flowed_charge"

OUTPUT_DIR="/pscratch/sd/e/esabater/2x2_lifetime/lifetime_analysis/lifetime_hourly"

SCRIPT="/pscratch/sd/e/esabater/2x2_lifetime/lifetime_analysis/lifetime_quick_fit.py"

WINDOW_START_EPOCH=$(date -u -d "2026-11-17 02:00:00" +%s)
WINDOW_END_EPOCH=$(date -u -d "2026-12-04 14:00:00" +%s)

WINDOW_SIZE=7200
MAX_JOBS=2

mkdir -p "$OUTPUT_DIR/plots" "$OUTPUT_DIR/jsons"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# ============================================================
# Discover files
# ============================================================

echo "========================================================"
echo "Hourly lifetime analysis"
echo "========================================================"

echo "Window size: $WINDOW_SIZE seconds"
echo "Parallel jobs: $MAX_JOBS"
echo ""

mapfile -d '' ALL_FILES < <(
    find "$BASE_DIR" \
        -type f \
        -name "packet-*.FLOW.hdf5" \
        -print0 2>/dev/null
)

echo "Found ${#ALL_FILES[@]} files."

# ============================================================
# Assign files to windows
# ============================================================

declare -A WINDOW_FILES
declare -A WINDOW_COUNTS

n_valid=0
n_outside=0
n_invalid=0

echo "Assigning files to windows..."

for file in "${ALL_FILES[@]}"; do

    filename=${file##*/}

    if [[ "$filename" =~ ([0-9]{4})_([0-9]{2})_([0-9]{2})_([0-9]{2})_([0-9]{2})_([0-9]{2}) ]]; then

        ts="${BASH_REMATCH[1]}-${BASH_REMATCH[2]}-${BASH_REMATCH[3]} ${BASH_REMATCH[4]}:${BASH_REMATCH[5]}:${BASH_REMATCH[6]}"

        epoch=$(date -u -d "$ts" +%s 2>/dev/null) || {
            n_invalid=$((n_invalid + 1))
            continue
        }

        if (( epoch < WINDOW_START_EPOCH || epoch >= WINDOW_END_EPOCH )); then
            n_outside=$((n_outside + 1))
            continue
        fi

        win_start=$((WINDOW_START_EPOCH +
            ((epoch - WINDOW_START_EPOCH) / WINDOW_SIZE) * WINDOW_SIZE))

        WINDOW_FILES[$win_start]+="$file"$'\n'

        WINDOW_COUNTS[$win_start]=$(( ${WINDOW_COUNTS[$win_start]:-0} + 1 ))

        n_valid=$((n_valid + 1))

    else
        n_invalid=$((n_invalid + 1))
    fi

done

echo "Valid files: $n_valid"
echo "Outside range: $n_outside"
echo "Invalid filenames: $n_invalid"
echo ""

# ============================================================
# Run one fit
# ============================================================

run_fit() {

    local win_start=$1
    local files_text=$2

    local win_end=$((win_start + WINDOW_SIZE))

    if (( win_end > WINDOW_END_EPOCH )); then
        win_end=$WINDOW_END_EPOCH
    fi

    local start_str
    local end_str
    local label

    start_str=$(date -u -d "@$win_start" "+%Y-%m-%dT%H:%M:%SZ")
    end_str=$(date -u -d "@$win_end" "+%Y-%m-%dT%H:%M:%SZ")
    label=$(date -u -d "@$win_start" "+%Y%m%d_%H%M")

    local out_plot="$OUTPUT_DIR/plots/lifetime_${label}.png"
    local out_json="$OUTPUT_DIR/jsons/lifetime_${label}.json"

    local -a selected_files=()

    # IMPORTANT:
    # Read filenames and explicitly discard empty lines.
    while IFS= read -r file; do
        [[ -n "$file" ]] && selected_files+=("$file")
    done <<< "$files_text"

    if (( ${#selected_files[@]} == 0 )); then
        echo "[$label] No valid filenames. Skipping."
        return 1
    fi

    echo "[$label] Starting with ${#selected_files[@]} files"

    python3 "$SCRIPT" "${selected_files[@]}" \
        --output-plot "$out_plot" \
        --output-json "$out_json" \
        --window-start "$start_str" \
        --window-end "$end_str"

    local status=$?

    if (( status == 0 )); then
        echo "[$label] SUCCESS"
        return 0
    else
        echo "[$label] ERROR (exit code $status)"
        return "$status"
    fi
}

# ============================================================
# Parallel job management
# ============================================================

PIDS=()
N_WINDOWS=0
N_FAILED=0

wait_oldest_job() {

    local pid=${PIDS[0]}

    if wait "$pid"; then
        :
    else
        N_FAILED=$((N_FAILED + 1))
    fi

    PIDS=("${PIDS[@]:1}")
}

for ((win_start=WINDOW_START_EPOCH;
      win_start<WINDOW_END_EPOCH;
      win_start+=WINDOW_SIZE)); do

    count=${WINDOW_COUNTS[$win_start]:-0}

    if (( count == 0 )); then
        continue
    fi

    # Wait if maximum number of jobs is reached
    while (( ${#PIDS[@]} >= MAX_JOBS )); do
        wait_oldest_job
    done

    files_text=${WINDOW_FILES[$win_start]}

    run_fit "$win_start" "$files_text" &

    PIDS+=("$!")
    N_WINDOWS=$((N_WINDOWS + 1))

done

# Wait for remaining jobs
while (( ${#PIDS[@]} > 0 )); do
    wait_oldest_job
done

# ============================================================
# Summary
# ============================================================

echo ""
echo "========================================================"
echo "Analysis finished"
echo "========================================================"

echo "Non-empty windows: $N_WINDOWS"
echo "Failed fits: $N_FAILED"

echo "JSON: $OUTPUT_DIR/jsons/"
echo "Plots: $OUTPUT_DIR/plots/"

echo "========================================================"

if (( N_FAILED > 0 )); then
    exit 1
fi
