#!/bin/bash
set -euo pipefail

# Default values
REF_DIR="all_references"
OUTPUT_DIR="results"
SEGMENTS="l1"
QUERY_FILE="" # Initialize empty

# Parse command-line arguments
while getopts "q:r:o:s:" opt;
do
  case $opt in
    q) QUERY_FILE="$OPTARG"
    ;;
    r) REF_DIR="$OPTARG"
    ;;
    o) OUTPUT_DIR="$OPTARG"
    ;;
    s) SEGMENTS="$OPTARG"
    ;;
    \?) echo "Invalid option -$OPTARG" >&2
        exit 1
    ;;
  esac
done

# Check if query file is provided
if [ -z "$QUERY_FILE" ]; then
    echo "Error: Query file not provided. Use -q option." >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# Loop through each segment provided in the SEGMENTS variable
# For this workflow, we assume one query file corresponds to one segment analysis
for segment_name in $SEGMENTS; do
    
    echo "Processing segment: $segment_name"
    
    seg_out="$OUTPUT_DIR/$segment_name"
    mkdir -p "$seg_out"
    log_file="$seg_out/${segment_name}.log"

    {
        echo "=== Starting segment: $segment_name ==="
        echo "Start time: $(date)"
        echo

        # 1. Align reference sequences
        mafft --auto "$REF_DIR/${segment_name}_reassort.fasta" > "$seg_out/${segment_name}_reassort.aln"

        # 2. Add query sequence to alignment
        mafft --auto --keeplength --add "$QUERY_FILE" \
            "$seg_out/${segment_name}_reassort.aln" > "$seg_out/${segment_name}_mafft.aln"

        # 3. Generate pairwise distance matrix
        clustalo -i "$seg_out/${segment_name}_mafft.aln" \
                 --distmat-out="$seg_out/${segment_name}_distances.mat" \
                 --full --force
        
        # Corrected iqtree command
        iqtree -s "$seg_out/${segment_name}_mafft.aln" -m GTR -bb 1000 -nt AUTO -redo -pre "$seg_out/${segment_name}_iqtree"
        
        echo
        echo "Finished segment: $segment_name"
        echo "Outputs saved in: $seg_out"
        echo "End time: $(date)"
        echo "====================================="
    } &> "$log_file"

done