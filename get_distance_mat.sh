#!/bin/bash
set -euo pipefail  # optional but recommended: makes the script safer

module load clustal-omega
input_dir="/work/elgazzar/osaminu/projects/reovirus_pipeline/nearest_neigh/query"
ref_dir="/work/elgazzar/osaminu/projects/reovirus_pipeline/nearest_neigh/all_references"
output_dir="/work/elgazzar/osaminu/projects/reovirus_pipeline/nearest_neigh/results"

mkdir -p "$output_dir"

for queryfile in "$input_dir"/{l1,l2,l3,m1,m2,m3,s1,s2,s3,s4}_input.fasta; do
    segment=$(basename "$queryfile" _input.fasta)

    echo "Processing segment: $segment"
    
    seg_out="$output_dir/$segment"
    mkdir -p "$seg_out"
    log_file="$seg_out/${segment}.log"

    {
        echo "=== Starting segment: $segment ==="
        echo "Start time: $(date)"
        echo

        # 1. Align reference sequences
        #mafft --auto "$ref_dir/${segment}_reassort.fasta" > "$seg_out/${segment}_reassort.aln"

        # 2. Add query sequence to alignment
        mafft --auto --keeplength --add "$input_dir/${segment}_input.fasta" \
            "$seg_out/${segment}_reassort.aln" > "$seg_out/${segment}_mafft.aln"

        # 3. Generate pairwise distance matrix
        clustalo -i "$seg_out/${segment}_mafft.aln" \
                 --distmat-out="$seg_out/${segment}_distances.mat" \
                 --full --force
        iqtree3 -s "$seg_out/${segment}_mafft.aln" -m GTR -bb 1000 -nt AUTO -redo -pre "$seg_out/${segment}_iqtree"
        # source /work/elgazzar/osaminu/projects/reovirus/treecluster/bin/activate
        # TreeCluster.py -i "$seg_out/${segment}_iqtree.treefile" \
        #         -o "$seg_out/${segment}_clusters.txt" \
        #         -t 0.035 \
        #         -m max_clade

        echo
        echo "Finished segment: $segment"
        echo "Outputs saved in: $seg_out"
        echo "End time: $(date)"
        echo "====================================="
    } &> "$log_file"

done

