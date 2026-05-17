#!/bin/bash

echo "Building project..."
make

trap "echo 'Caught Ctrl+C. Exiting...'; exit 1" SIGINT
# ---- CONFIGURATION ----
PROGRAM="make benchmark_errorCorrectionMemory"       
OUTDIR="results/errorCorrectionMemory/outputs"
TIME_CMD="/usr/bin/time -v"


# Define different argument sets to test
declare -a ARG_PREFIX_LEN=(
    "300"
    "350"
    "400"
    "450"
    "500"
    "550"
    "600"
    "650"
    "700"
    "750"
    "800"
    "850"
    "900"
    "950"
    "1000"
)

declare -a ARG_PRUNE=(
    "0"
    "1"
)

declare -a ARG_DATA=(
    "data/ZymoData/c5/Reads.fasta"
    "data/ZymoData/c10/Reads.fasta"
    "data/ZymoData/c20/Reads.fasta"
    "data/ZymoData/c50/Reads.fasta"
    "data/ZymoData/c100/Reads.fasta"
)

# Create output directory if it doesn't exist
mkdir -p "$OUTDIR"
CSV_FILE="error_memory_summary.csv"
echo "prefix_len,prune,data,kmers_inserted,user_time,memory_mb" > "$OUTDIR/$CSV_FILE"


# error memory
echo "==> running error benchmark to measure memory usage: ..."
for prefix_len in "${ARG_PREFIX_LEN[@]}"; do
    for prune in "${ARG_PRUNE[@]}"; do
        for data in "${ARG_DATA[@]}"; do
            echo "==> Running benchmark with PrefixLength=$prefix_len, Prune=$prune, Data=$data"

            # Prepare the arguments for the program
            args="$prefix_len $length_tol $errors_allowed $prune $data"
            tmp_output=$(mktemp)

            # Run the program and measure time/memory
            eval "$TIME_CMD $PROGRAM ARGS=\"$args\"" &> "$tmp_output"
            
            # Extract data
            kmers=$(grep -oP "kmers inserted: \K[0-9]+" "$tmp_output")
            user_time=$(grep -oP "User time \(seconds\): \K[0-9.]+(?=)" "$tmp_output")
            memory_kb=$(grep -oP "Maximum resident set size \(kbytes\): \K[0-9]+" "$tmp_output")
            memory_mb=$(awk "BEGIN { printf \"%.2f\", $memory_kb/1000 }")

            # Shorten data path to just number (e.g., c5 → 5)
            short_data=$(echo "$data" | grep -oP 'c\K[0-9]+')

            # Fallback if parsing failed
            [[ -z "$kmers" ]] && kmers="N/A"
            [[ -z "$user_time" ]] && user_time="N/A"
            [[ -z "$memory_mb" ]] && memory_mb="N/A"
            echo "$prefix_len,$prune,$short_data,$kmers,$user_time,$memory_mb" >> "$OUTDIR/$CSV_FILE"

            echo "Logged → $OUTDIR/$CSV_FILE"
            rm "$tmp_output"
        done
    done
done


echo "Benchmark error Correction Memory complete."




