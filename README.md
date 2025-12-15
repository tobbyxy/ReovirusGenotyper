# Reovirus Genotyping Pipeline

This pipeline assigns genotypes to Reovirus query sequences based on phylogenetic analysis of multiple segments.

## Dependencies

*   **micromamba**: For creating a reproducible environment.
*   **Pipeline Environment**: A micromamba environment containing all the necessary tools.

To create the environment, run the following command:

```bash
micromamba create -n reovirus-env -c bioconda -c conda-forge iqtree clustalo mafft pandas numpy matplotlib -y
```

## Input Files

The pipeline requires the following input files:

*   A directory containing the reference sequences for each segment, with filenames like `l1_reassort.fasta`, `l2_reassort.fasta`, etc. (default: `all_references/`)
*   A directory containing query sequences, with filenames like `l1_input.fasta`. (default: `.`)
*   `arv_meta.txt`: Metadata for the reference sequences, including their genotypes for each segment.
*   `sam_genotype_def.txt`: Definitions for multi-segment genotypes based on cluster combinations.
*   `query_header.txt`: A file containing the header of the query sequence.

## Workflow

The pipeline consists of two main steps:

1.  **Phylogenetic Analysis (`run_analysis.sh`)**:
    *   This script takes the reference and query sequences and performs the following for each segment:
        *   Aligns the reference sequences using `mafft`.
        *   Adds the query sequence to the alignment using `mafft`.
        *   Generates a pairwise distance matrix from the alignment using `clustalo`.
        *   Constructs a phylogenetic tree using `iqtree`.
    *   The output of this step is stored in the `results/` directory by default.

2.  **Genotype Assignment (`clean_mna.py`)**:
    *   This script takes the distance matrices generated in the previous step and assigns a genotype to the query sequences.
    *   It uses the `arv_meta.txt` and `sam_genotype_def.txt` files to map clusters to genotypes.
    *   The final output is a CSV file with the genotype assignment for the query sequence.

## How to Run

1.  **Activate the environment**:
    ```bash
    micromamba activate reovirus-env
    ```

2.  **Run the phylogenetic analysis**:
    ```bash
    bash run_analysis.sh -s "l1"
    ```
    This will process the `l1` segment using the default directory paths. You can customize the run with the following options:
    *   `-i <input_dir>`: Directory for query files.
    *   `-r <ref_dir>`: Directory for reference files.
    *   `-o <output_dir>`: Directory for results.
    *   `-s "<segments>"`: A space-separated list of segments to process (e.g., "l1 l2 m1").

    The script will run in the background. You can monitor its progress by checking the log files inside the output directory for each segment.

3.  **Run the genotype assignment**:
    Once `run_analysis.sh` has finished, you can run the genotype assignment script.
    ```bash
    python clean_mna.py \
        --results-dir results \
        --genotype-meta arv_meta.txt \
        --genotype-def sam_genotype_def.txt \
        --query-header query_header.txt \
        --output-dir genotype_results \
        --segments l1
    ```

## Output

The final genotype assignment will be in the `genotype_results/final_genotype_calls.csv` file.

## To do's
upload box should be able to differntiate between segments and allow loop processing
I shoudl be able to run the genotype calling without starting from scratch (independent)
output genotype in a Table and should have download button
users should have option of visualizing and downloading a tree
