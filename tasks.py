from celery import Celery
import subprocess
import os
import shutil
import uuid
import pandas as pd # To read the final CSV

# Celery configuration
# Assuming Redis is running on localhost:6379
CELERY_BROKER_URL = os.getenv('CELERY_BROKER_URL', 'redis://localhost:6379/0')
CELERY_RESULT_BACKEND = os.getenv('CELERY_RESULT_BACKEND', 'redis://localhost:6379/0')

celery_app = Celery(
    'pipeline_tasks',
    broker=CELERY_BROKER_URL,
    backend=CELERY_RESULT_BACKEND
)

# Base directory where temporary results will be stored
BASE_TEMP_DIR = os.path.join(os.getcwd(), 'tmp_analysis_runs')
os.makedirs(BASE_TEMP_DIR, exist_ok=True)

@celery_app.task(bind=True)
def run_pipeline_task(self, query_fasta_path, genotype_meta_path, genotype_def_path, output_base_dir, segments_list):
    """
    Celery task to run the bioinformatics pipeline.
    """
    task_id = self.request.id
    current_run_dir = os.path.join(BASE_TEMP_DIR, task_id)
    os.makedirs(current_run_dir, exist_ok=True)

    try:
        # Step 1: Run run_analysis.sh
        self.update_state(state='PROGRESS', meta={'status': 'Running phylogenetic analysis (MAFFT, ClustalO, IQ-TREE)...'})
        
        # Determine paths relative to the current working directory for the shell script
        # Assuming query_fasta_path is already in the 'uploads' directory
        query_fasta_filename = os.path.basename(query_fasta_path)
        
        # The run_analysis.sh script expects input files to be in the input_dir
        # We will copy the uploaded query fasta to a temporary input_dir within current_run_dir
        temp_input_dir = os.path.join(current_run_dir, 'query_input')
        os.makedirs(temp_input_dir, exist_ok=True)
        shutil.copy(query_fasta_path, temp_input_dir)

        # Assuming segments_list is a list like ['l1']
        segment = segments_list[0] # For now, we only process one segment at a time from a single fasta upload
        
        run_analysis_cmd = [
            'micromamba', 'run', '-n', 'reovirus-env', 'bash', 'run_analysis.sh',
            '-i', temp_input_dir,
            '-r', 'all_references', # Assuming all_references is in the main project root
            '-o', os.path.join(current_run_dir, 'results'),
            '-s', segment
        ]
        
        run_analysis_process = subprocess.run(
            run_analysis_cmd, 
            capture_output=True, 
            text=True, 
            check=False # Do not raise exception on non-zero exit codes immediately
        )
        
        if run_analysis_process.returncode != 0:
            raise Exception(f"run_analysis.sh failed with error:\n{run_analysis_process.stderr}\n{run_analysis_process.stdout}")

        # Step 2: Run clean_mna.py
        self.update_state(state='PROGRESS', meta={'status': 'Assigning genotypes...'
        })

        # The query_header.txt needs to be created from the query_fasta_path
        query_header_file = os.path.join(current_run_dir, 'query_header.txt')
        # This assumes a simple fasta header, e.g., >my_seq_id
        # A more robust solution would parse the fasta to get the first header
        with open(query_fasta_path, 'r') as f_in, open(query_header_file, 'w') as f_out:
            for line in f_in:
                if line.startswith('>'):
                    f_out.write(line[1:].strip().split()[0] + '\n') # Take only the ID part

        clean_mna_cmd = [
            'micromamba', 'run', '-n', 'reovirus-env', 'python', 'clean_mna.py',
            '--results-dir', os.path.join(current_run_dir, 'results'),
            '--genotype-meta', genotype_meta_path,
            '--genotype-def', genotype_def_path,
            '--query-header', query_header_file,
            '--output-dir', os.path.join(current_run_dir, 'genotype_results'),
            '--segments', segment # For now, only the single segment
        ]

        clean_mna_process = subprocess.run(
            clean_mna_cmd, 
            capture_output=True, 
            text=True, 
            check=False
        )
        
        if clean_mna_process.returncode != 0:
            raise Exception(f"clean_mna.py failed with error:\n{clean_mna_process.stderr}\n{clean_mna_process.stdout}")

        # Final result file
        final_results_path = os.path.join(current_run_dir, 'genotype_results', 'final_genotype_calls.csv')
        
        if not os.path.exists(final_results_path):
            raise Exception(f"Final results file not found at: {final_results_path}")

        # Read results and return as JSON or base64 encoded string
        # For simplicity, returning the path for now, Dash app will read it
        return {'status': 'SUCCESS', 'result_file': final_results_path}

    except Exception as e:
        self.update_state(state='FAILURE', meta={'status': str(e)})
        return {'status': 'FAILURE', 'error': str(e)}
    
    finally:
        # Clean up temporary input directory if it was created
        if os.path.exists(temp_input_dir):
            shutil.rmtree(temp_input_dir)
        # Keep the main run directory for debugging for now, can be removed later
        # shutil.rmtree(current_run_dir)
