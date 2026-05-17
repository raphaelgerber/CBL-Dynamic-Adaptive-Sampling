#!/bin/bash
echo "Building project..."

make


trap "echo 'Caught Ctrl+C. Exiting...'; exit 1" SIGINT


PROGRAM="make benchmark_datastructureAdaptiveSampling"
OUTDIR="results/datastructureComparison/adaptive_sampling/outputs"
TIME_CMD="/usr/bin/time -v"


mkdir -p "$OUTDIR"
CSV_FILE="log.csv"
echo "datastructure,file,time_s,memory_mb" > "$OUTDIR/$CSV_FILE"

# argument sets to test
declare -a ARG_DATASTRUCTURE_ID=("1" "2" "3" "4" "5" "6")
declare -a ARG_DATASTRUCTURE_NAME=("CBL" "UnorderedSet" "RobinHood" "Hopscotch" "Emhash" "Abseil")

declare -a ARG_DATA=(
    "data/ZymoData/c5/Reads.fasta"
    "data/ZymoData/c10/Reads.fasta"
    "data/ZymoData/c20/Reads.fasta"
    "data/ZymoData/c50/Reads.fasta"
    "data/ZymoData/c100/Reads.fasta"
)

# ---- MAIN LOOP ----
echo "==> Benchmarking adaptive sampling of different datastructures..."

for i in ${!ARG_DATASTRUCTURE_ID[@]}; do
    structure_id=${ARG_DATASTRUCTURE_ID[$i]}
    structure_name=${ARG_DATASTRUCTURE_NAME[$i]}
    
    echo "--- Benchmarking Structure: $structure_name (ID: $structure_id) ---"

    for filepath in "${ARG_DATA[@]}"; do
        shortname=$(basename "$(dirname "$filepath")")
        echo "    Running on file: $shortname"

        
        args="$structure_id $filepath"
        tmp_output=$(mktemp)

        eval "$TIME_CMD $PROGRAM ARGS=\"$args\"" &> "$tmp_output"
        
        time_s=$(grep "User time (seconds):" "$tmp_output" | awk '{print $4}')
        memory_kb=$(grep "Maximum resident set size (kbytes):" "$tmp_output" | awk '{print $6}')
        
        if [[ -z "$time_s" ]] || [[ -z "$memory_kb" ]]; then
            echo "Error parsing time/memory for $structure_name on $filepath."
            rm "$tmp_output"
            continue
        fi

        memory_mb=$(awk "BEGIN { printf \"%.2f\", $memory_kb/1024 }")

        echo "$structure_name,$shortname,$time_s,$memory_mb" >> "$OUTDIR/$CSV_FILE"

        rm "$tmp_output"
    done
done

echo "Benchmark finished. Results saved to $OUTDIR/$CSV_FILE"