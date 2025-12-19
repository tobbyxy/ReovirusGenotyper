import subprocess
import os
import sys
import json
import argparse
import logging
import re

def update_status(status_file, status_message, details="", query_fasta_path=None, segments=None):
    status_data = {'status': status_message, 'details': details}
    if query_fasta_path:
        status_data['query_fasta_path'] = query_fasta_path
    if segments:
        # Ensure segments is a list for JSON serialization
        if isinstance(segments, str):
            status_data['segments'] = segments.split()
        else:
            status_data['segments'] = segments
        
    with open(status_file, 'w') as f:
        json.dump(status_data, f)

def parse_fasta_by_segment(fasta_file_path):
    """
    Parses a FASTA file, grouping sequences by segment specified in the header.
    Expected header format: >segment|sequence_name
    Returns a dictionary: {segment_name: [(header, sequence), ...]}.
    """
    sequences_by_segment = {}
    current_segment = None
    current_header = None
    current_sequence_lines = []

    with open(fasta_file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith('>'):
                if current_header and current_segment:
                    # Save the previous sequence
                    sequences_by_segment.setdefault(current_segment, []).append(
                        (current_header, "".join(current_sequence_lines))
                    )
                
                # Parse new header
                match = re.match(r'>(\S+)\|(.+)', line)
                if match:
                    current_segment = match.group(1).upper() # Standardize segment to uppercase
                    current_header = line # Keep original header for output
                else:
                    # If header doesn't match convention, assign to a default segment or skip
                    logging.warning(f"Header '{line}' does not match 'segment|sequence_name' convention. Skipping or assigning to default.")
                    current_segment = "DEFAULT" # Or raise an error, or just add to the list of all segments
                    current_header = line
                current_sequence_lines = []
            else:
                current_sequence_lines.append(line)
        
        # Add the last sequence
        if current_header and current_segment:
            sequences_by_segment.setdefault(current_segment, []).append(
                (current_header, "".join(current_sequence_lines))
            )
            
    return sequences_by_segment

def main():
    parser = argparse.ArgumentParser(description="Run Step 1 of the reovirus pipeline (Phylogenetic Analysis).")
    parser.add_argument("--run-id", required=True, help="Unique ID for this run.")
    parser.add_argument("--query-fasta", required=True, help="Path to the query fasta file.")
    # The --segments argument from the UI is now advisory/legacy.
    # The actual segments processed will be derived from FASTA headers.
    parser.add_argument("--segments", default="", help="Space-separated list of segments (from UI, now derived from FASTA headers).")
    args = parser.parse_args()

    run_dir = os.path.join('tmp_analysis_runs', args.run_id)
    os.makedirs(run_dir, exist_ok=True)

    # Set up logging
    log_file = os.path.join(run_dir, 'run_step1_local.log')
    logging.basicConfig(level=logging.INFO,
                        format='%(asctime)s - %(levelname)s - %(message)s',
                        filename=log_file,
                        filemode='w')
    
    logging.info(f"Starting run_step1_local.py with args: {args}")

    status_file = os.path.join(run_dir, 'status.json')
    update_status(status_file, "Starting phylogenetic analysis...")
    logging.info("Updated status to 'Starting phylogenetic analysis...'")

    processed_segments_list = []
    
    try:
        logging.info(f"Parsing query FASTA file: {args.query_fasta}")
        sequences_by_segment = parse_fasta_by_segment(args.query_fasta)
        
        if not sequences_by_segment:
            raise Exception("No sequences found or parsed from query FASTA file.")

        logging.info(f"Found segments in query FASTA: {', '.join(sequences_by_segment.keys())}")

        for segment_name, sequences in sequences_by_segment.items():
            logging.info(f"Processing segment: {segment_name} with {len(sequences)} sequences.")
            
            # Create a temporary FASTA file for the current segment's sequences
            temp_fasta_path = os.path.join(run_dir, f"query_{args.run_id}_{segment_name.lower()}.fasta")
            with open(temp_fasta_path, 'w') as temp_f:
                for header, sequence in sequences:
                    temp_f.write(f"{header}\n{sequence}\n")
            logging.info(f"Created temporary FASTA for segment {segment_name}: {temp_fasta_path}")

            # Construct and run the analysis command for this specific segment
            run_analysis_cmd = [
                'bash', 'run_analysis.sh',
                '-q', temp_fasta_path, # Use the temporary FASTA for this segment
                '-r', 'all_references',
                '-o', os.path.join(run_dir, 'results'),
                '-s', segment_name.lower() # Pass the current segment (lowercase for run_analysis.sh file paths)
            ]
            logging.info(f"Constructed command for segment {segment_name}: {' '.join(run_analysis_cmd)}")
            
            run_analysis_process = subprocess.run(
                run_analysis_cmd, 
                capture_output=True, 
                text=True,
                check=False
            )
            
            logging.info(f"subprocess.run for segment {segment_name} completed.")
            logging.info(f"  returncode: {run_analysis_process.returncode}")
            logging.info(f"  stdout: {run_analysis_process.stdout}")
            logging.info(f"  stderr: {run_analysis_process.stderr}")
            
            if run_analysis_process.returncode != 0:
                raise Exception(f"run_analysis.sh for segment {segment_name} failed: {run_analysis_process.stderr}")
            
            processed_segments_list.append(segment_name)
            logging.info(f"Segment {segment_name} processed successfully.")

        # Update status with all segments that were successfully processed
        update_status(status_file, "Step 1 Complete", query_fasta_path=args.query_fasta, segments=processed_segments_list)
        logging.info(f"Updated status to 'Step 1 Complete' with segments: {', '.join(processed_segments_list)}")

    except Exception as e:
        logging.error(f"An exception occurred: {e}", exc_info=True)
        update_status(status_file, "Error", str(e))
        sys.exit(1)

if __name__ == "__main__":
    main()