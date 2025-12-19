import subprocess
import os
import sys
import json
import argparse

def update_status(status_file, status_message, details=""):
    with open(status_file, 'w') as f:
        json.dump({'status': status_message, 'details': details}, f)

def main():
    parser = argparse.ArgumentParser(description="Run the reovirus pipeline locally.")
    parser.add_argument("--run-id", required=True, help="Unique ID for this run.")
    parser.add_argument("--query-fasta", required=True, help="Path to the query fasta file.")
    parser.add_argument("--genotype-meta", required=True, help="Path to the genotype metadata file.")
    parser.add_argument("--genotype-def", required=True, help="Path to the genotype definition file.")
    parser.add_argument("--segments", required=True, help="Space-separated list of segments.")
    args = parser.parse_args()

    run_dir = os.path.join('tmp_analysis_runs', args.run_id)
    status_file = os.path.join(run_dir, 'status.json')
    
    os.makedirs(run_dir, exist_ok=True)
    update_status(status_file, "Starting analysis...")

    try:
        # Step 1: Run run_analysis.sh
        update_status(status_file, "Running phylogenetic analysis...")
        
        run_analysis_cmd = [
            'bash', '../run_analysis.sh',
            '-q', f'../{args.query_fasta}',
            '-r', '../all_references',
            '-o', os.path.join(run_dir, 'results'),
            '-s', args.segments
        ]
        
        run_analysis_process = subprocess.run(
            run_analysis_cmd, 
            capture_output=True, 
            text=True,
            check=False,
            cwd='dash_app' # Run from dash_app directory
        )
        
        if run_analysis_process.returncode != 0:
            raise Exception(f"run_analysis.sh failed: {run_analysis_process.stderr}")

        # Step 2: Create query_header.txt
        update_status(status_file, "Preparing for genotype assignment...")
        query_header_file = os.path.join(run_dir, 'query_header.txt')
        with open(args.query_fasta, 'r') as f_in, open(query_header_file, 'w') as f_out:
            for line in f_in:
                if line.startswith('>'):
                    f_out.write(line[1:].strip().split()[0] + '\n')

        # Step 3: Run clean_mna.py
        update_status(status_file, "Assigning genotypes...")
        clean_mna_cmd = [
            'python', '../clean_mna.py',
            '--results-dir', os.path.join(run_dir, 'results'),
            '--genotype-meta', f'../{args.genotype_meta}',
            '--genotype-def', f'../{args.genotype_def}',
            '--query-header', query_header_file,
            '--output-dir', os.path.join(run_dir, 'genotype_results'),
            '--segments', args.segments
        ]

        clean_mna_process = subprocess.run(
            clean_mna_cmd, 
            capture_output=True, 
            text=True,
            check=False,
            cwd='dash_app' # Run from dash_app directory
        )

        if clean_mna_process.returncode != 0:
            raise Exception(f"clean_mna.py failed: {clean_mna_process.stderr}")

        update_status(status_file, "Complete")

    except Exception as e:
        update_status(status_file, "Error", str(e))
        sys.exit(1)

if __name__ == "__main__":
    main()
