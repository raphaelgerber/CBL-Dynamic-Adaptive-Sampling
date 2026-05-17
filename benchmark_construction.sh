#!/bin/bash

echo "Building project..."
make

trap "echo 'Caught Ctrl+C. Exiting...'; exit 1" SIGINT
# ---- CONFIGURATION ----
PROGRAM="make benchmark_datastructureConstruction"
OUTDIR="results/datastructureComparison/construction/outputs"
TIME_CMD="/usr/bin/time -v"



# Define different argument sets to test

declare -a ARG_DATASTRUCTURE=( "1" "2" "3" "4" "5" "6")
declare -a ARG_NUM_KMER=(
    "1000000" "72000000" "143000000" "215000000" "286000000" "358000000" "429000000" "501000000" "572000000" "644000000" "715000000" "787000000" "858000000" "930000000" "1001000000"
)

# Create output directory if it doesn't exist
mkdir -p "$OUTDIR"
CSV_FILE="log.csv"
echo "data_structure,num_kmers,size_mb,time_s" > "$OUTDIR/$CSV_FILE"


# ---- MAIN LOOP ----
echo "==> benchmarking graph construction of different datastructures: ..."
for data_structure in "${ARG_DATASTRUCTURE[@]}"; do
    for num_kmer in "${ARG_NUM_KMER[@]}"; do
        echo "==> Constructing datastructure=$data_structure with $num_kmer kmers"

        # Prepare the arguments for the program
        args="$data_structure $num_kmer"
        tmp_output=$(mktemp)

        # Run the program and measure time/memory
        eval "$TIME_CMD $PROGRAM ARGS=\"$args\"" &> "$tmp_output"
        
        # Extract data
        struct_name=$(grep -oP "seconds for datastructure \K.+" "$tmp_output")
        time_s=$(grep -oP "Graph constructed in \K[0-9.]+" "$tmp_output")
        memory_kb=$(grep -oP "Maximum resident set size \(kbytes\): \K[0-9]+" "$tmp_output")
        memory_mb=$(awk "BEGIN { printf \"%.2f\", $memory_kb/1000 }")

        # Shorten data path to just number (e.g., c5 → 5)
        short_data=$(echo "$data" | grep -oP 'c\K[0-9]+')

        # Fallback if parsing failed
        [[ -z "$kmers" ]] && kmers="N/A"
        [[ -z "$user_time" ]] && user_time="N/A"
        [[ -z "$memory_mb" ]] && memory_mb="N/A"
        echo "$struct_name,$num_kmer,$memory_mb,$time_s" >> "$OUTDIR/$CSV_FILE"

        echo "Logged → $OUTDIR/$CSV_FILE"
        rm "$tmp_output"
    done
done
echo "Construction benchmark complete."




