import subprocess
import os
import sys
import json
import argparse
import logging

def update_status(status_file, status_message, details=""):
    with open(status_file, 'w') as f:
        json.dump({'status': status_message, 'details': details}, f)

def main():
    parser = argparse.ArgumentParser(description="Run Step 2 of the reovirus pipeline (Genotype Assignment).")
    parser.add_argument("--run-id", required=True, help="Unique ID of the run to process.")
    parser.add_argument("--genotype-meta", required=True, help="Path to the genotype metadata file.")
    parser.add_argument("--genotype-def", required=True, help="Path to the genotype definition file.")
    args = parser.parse_args()

    run_dir = os.path.join('tmp_analysis_runs', args.run_id)
    
    # Set up logging
    log_file = os.path.join(run_dir, 'run_step2_local.log')
    logging.basicConfig(level=logging.INFO,
                        format='%(asctime)s - %(levelname)s - %(message)s',
                        filename=log_file,
                        filemode='w')
    
    logging.info(f"Starting run_step2_local.py with args: {args}")

    status_file_step1 = os.path.join(run_dir, 'status.json')
    status_file_step2 = os.path.join(run_dir, 'status_step2.json')
    
    os.makedirs(os.path.join(run_dir, 'genotype_results'), exist_ok=True)
    update_status(status_file_step2, "Starting genotype assignment...")
    logging.info("Updated status to 'Starting genotype assignment...'")


    try:
        # Read info from step 1 status file
        if not os.path.exists(status_file_step1):
            raise Exception("status.json from Step 1 not found!")
        
        logging.info("Reading Step 1 status file...")
        with open(status_file_step1, 'r') as f:
            step1_data = json.load(f)
        
        query_fasta_path = step1_data.get('query_fasta_path')
        segments = step1_data.get('segments')
        logging.info(f"Retrieved from Step 1: query_fasta_path={query_fasta_path}, segments={segments}")


        if not query_fasta_path or not segments:
            raise Exception("Could not retrieve query_fasta_path or segments from Step 1 status.")


        # Create query_header.txt
        update_status(status_file_step2, "Preparing for genotype assignment...")
        logging.info("Creating query_header.txt...")
        query_header_file = os.path.join(run_dir, 'query_header.txt')
        with open(query_fasta_path, 'r') as f_in, open(query_header_file, 'w') as f_out:
            for line in f_in:
                if line.startswith('>'):
                    f_out.write(line[1:].strip().split()[0] + '\n')
        logging.info("Finished creating query_header.txt.")

        # Run clean_mna.py
        update_status(status_file_step2, "Assigning genotypes...")
        logging.info("Running clean_mna.py...")
        clean_mna_cmd = [
            'python', 'clean_mna.py',
            '--results-dir', os.path.join(run_dir, 'results'),
            '--genotype-meta', args.genotype_meta,
            '--genotype-def', args.genotype_def,
            '--query-header', query_header_file,
            '--output-dir', os.path.join(run_dir, 'genotype_results')
        ]
        # Dynamically add segments, as it's now a list
        if segments:
            clean_mna_cmd.append('--segments')
            clean_mna_cmd.extend(segments)
        
        logging.info(f"Constructed command: {' '.join(clean_mna_cmd)}")

        clean_mna_process = subprocess.run(
            clean_mna_cmd, 
            capture_output=True, 
            text=True,
            check=False
        )

        logging.info(f"subprocess.run for clean_mna.py completed.")
        logging.info(f"  returncode: {clean_mna_process.returncode}")
        logging.info(f"  stdout: {clean_mna_process.stdout}")
        logging.info(f"  stderr: {clean_mna_process.stderr}")

        if clean_mna_process.returncode != 0:
            raise Exception(f"clean_mna.py failed: {clean_mna_process.stderr}")

        update_status(status_file_step2, "Complete")
        logging.info("Updated status to 'Complete'")

    except Exception as e:
        logging.error(f"An exception occurred: {e}", exc_info=True)
        update_status(status_file_step2, "Error", str(e))
        sys.exit(1)

if __name__ == "__main__":
    main()
