import dash
import dash_bootstrap_components as dbc
from dash import dcc, html, Input, Output, State, dash_table
import os
import base64
import datetime
import pandas as pd
import uuid
import json
import subprocess

# --- App Initialization ---
UPLOADS_DIR = 'uploads'
os.makedirs(UPLOADS_DIR, exist_ok=True)
RUNS_DIR = 'tmp_analysis_runs'
os.makedirs(RUNS_DIR, exist_ok=True)

FONT_AWESOME = "https://use.fontawesome.com/releases/v5.15.4/css/all.css"
app = dash.Dash(__name__, external_stylesheets=[dbc.themes.BOOTSTRAP, FONT_AWESOME])

# --- Helper Functions ---
def save_sequence_to_fasta(sequence_content, filename_prefix="user_sequence"):
    """Saves sequence content from textarea to a FASTA file."""
    unique_filename = f"{filename_prefix}_{uuid.uuid4().hex[:8]}.fasta"
    filepath = os.path.join(UPLOADS_DIR, unique_filename)
    with open(filepath, "w") as f:
        if not sequence_content.strip().startswith('>'):
            f.write(f">user_query\n")
        f.write(sequence_content.strip())
        if not sequence_content.strip().endswith('\n'):
            f.write('\n')
    return filepath

# --- App Layout ---
navbar = dbc.NavbarSimple(
    brand="Reovirus Genotyper",
    brand_href="#",
    color="primary",
    dark=True,
    className="mb-4"
)

app.layout = html.Div([
    navbar,
    dbc.Container([
        dbc.Row([
            # Step 1 Card
            dbc.Col(dbc.Card([
                dbc.CardHeader(html.H4("Step 1: Run Phylogenetic Analysis")),
                dbc.CardBody([
                    html.Div("Paste your FASTA sequence:"),
                    dcc.Textarea(id='sequence-input', placeholder='>MyQuery\nATGC...', style={'width': '100%', 'height': 150}),
                    html.Div("Segments to process (space-separated):"),
                    dbc.Input(id='segments-input-step1', type='text', value='l1'),
                    dbc.Button([html.I(className="fas fa-play mr-2"), " Run Step 1"], id='run-step1-button', color="primary", className="mt-3"),
                    html.Div(id='status-step1', className="mt-3")
                ])
            ]), width=6, className="mb-4"),

            # Step 2 Card
            dbc.Col(dbc.Card([
                dbc.CardHeader(html.H4("Step 2: Assign Genotypes")),
                dbc.CardBody([
                    html.Div("Select a completed Step 1 run:"),
                    dcc.Dropdown(id='runs-dropdown'),
                    html.Div("Genotype Metadata File:"),
                    dbc.Input(id='genotype-meta-input', type='text', value='arv_meta.txt'),
                    html.Div("Genotype Definition File:"),
                    dbc.Input(id='genotype-def-input', type='text', value='sam_genotype_def.txt'),
                    dbc.Button([html.I(className="fas fa-cogs mr-2"), " Assign Genotype"], id='run-step2-button', color="success", className="mt-3"),
                    html.Div(id='status-step2', className="mt-3")
                ])
            ]), width=6, className="mb-4"),
        ]),

        # Results Area
        dbc.Row(dbc.Col(
            dcc.Loading(id="loading-spinner", type="default", children=dbc.Card(dbc.CardBody(id='results-output'))),
            width=12
        )),

        dcc.Store(id='run-id-step1-store'),
        dcc.Store(id='run-id-step2-store'),
        dcc.Interval(id='interval-step1', interval=2000, disabled=True),
        dcc.Interval(id='interval-step2', interval=2000, disabled=True),
    ], fluid=True)
])

# --- Callbacks ---
@app.callback(
    Output('runs-dropdown', 'options'),
    [Input('interval-step1', 'n_intervals'),
     Input('interval-step2', 'n_intervals')]
)
def populate_runs_dropdown(n1, n2):
    completed_runs = []
    if os.path.exists(RUNS_DIR):
        for run_id in os.listdir(RUNS_DIR):
            status_file = os.path.join(RUNS_DIR, run_id, 'status.json')
            if os.path.exists(status_file):
                with open(status_file, 'r') as f:
                    try:
                        status_data = json.load(f)
                        if status_data.get('status') == 'Step 1 Complete':
                            completed_runs.append({'label': run_id, 'value': run_id})
                    except json.JSONDecodeError:
                        continue # Skip malformed status files
    return completed_runs

@app.callback(
    [Output('run-id-step1-store', 'data'),
     Output('status-step1', 'children'),
     Output('interval-step1', 'disabled')],
    [Input('run-step1-button', 'n_clicks')],
    [State('sequence-input', 'value'),
     State('segments-input-step1', 'value')],
    prevent_initial_call=True
)
def run_step1_callback(n_clicks, sequence_content, segments):
    if not sequence_content or not sequence_content.strip():
        return dash.no_update, html.Div([html.I(className="fas fa-exclamation-triangle mr-2"), "Please paste a sequence."], className="text-danger"), True

    run_id = str(uuid.uuid4())
    query_fasta_path = save_sequence_to_fasta(sequence_content, f"query_{run_id[:8]}")

    command = [
        'micromamba', 'run', '-n', 'reovirus-env', 'python', 'dash_app/run_step1_local.py',
        '--run-id', run_id, '--query-fasta', query_fasta_path, '--segments', segments
    ]
    subprocess.Popen(command)

    return run_id, html.Div([dbc.Spinner(size="sm"), " Running Step 1..."]), False

@app.callback(
    [Output('run-id-step2-store', 'data'),
     Output('status-step2', 'children'),
     Output('interval-step2', 'disabled')],
    [Input('run-step2-button', 'n_clicks')],
    [State('runs-dropdown', 'value'),
     State('genotype-meta-input', 'value'),
     State('genotype-def-input', 'value')],
    prevent_initial_call=True
)
def run_step2_callback(n_clicks, run_id, meta_file, def_file):
    if not run_id:
        return dash.no_update, html.Div([html.I(className="fas fa-exclamation-triangle mr-2"), "Please select a completed run."], className="text-danger"), True

    print(f"--- Running Step 2 ---")
    print(f"Run ID: {run_id}")
    print(f"Meta File: {meta_file}")
    print(f"Def File: {def_file}")
    
    command = [
        'micromamba', 'run', '-n', 'reovirus-env', 'python', 'dash_app/run_step2_local.py',
        '--run-id', run_id,
        '--genotype-meta', meta_file, 
        '--genotype-def', def_file
    ]
    print(f"Command: {' '.join(command)}")
    subprocess.Popen(command)

    return run_id, html.Div([dbc.Spinner(size="sm"), " Running Step 2..."]), False


@app.callback(
    [Output('status-step1', 'children', allow_duplicate=True),
     Output('interval-step1', 'disabled', allow_duplicate=True)],
    [Input('interval-step1', 'n_intervals')],
    [State('run-id-step1-store', 'data')],
    prevent_initial_call=True
)
def update_step1_progress(n, run_id):
    if not run_id:
        raise dash.exceptions.PreventUpdate

    status_file = os.path.join(RUNS_DIR, run_id, 'status.json')
    if os.path.exists(status_file):
        with open(status_file, 'r') as f:
            try:
                status_data = json.load(f)
                status = status_data.get('status', 'Unknown')
                if status == 'Step 1 Complete':
                    return html.Div([html.I(className="fas fa-check-circle mr-2"), "Step 1 Complete!"], className="text-success"), True
                elif status == 'Error':
                    return html.Div([html.I(className="fas fa-times-circle mr-2"), f" Error: {status_data.get('details')}"]), True
                else:
                    return html.Div([dbc.Spinner(size="sm"), f" {status}..."]), False
            except json.JSONDecodeError:
                return html.Div("Waiting for status..."), False

    return html.Div([dbc.Spinner(size="sm"), " Initializing..."]), False

@app.callback(
    [Output('status-step2', 'children', allow_duplicate=True),
     Output('results-output', 'children', allow_duplicate=True),
     Output('interval-step2', 'disabled', allow_duplicate=True)],
    [Input('interval-step2', 'n_intervals')],
    [State('run-id-step2-store', 'data')],
    prevent_initial_call=True
)
def update_step2_progress(n, run_id):
    if not run_id:
        raise dash.exceptions.PreventUpdate

    status_file = os.path.join(RUNS_DIR, run_id, 'status_step2.json')
    if os.path.exists(status_file):
        with open(status_file, 'r') as f:
            try:
                status_data = json.load(f)
                status = status_data.get('status', 'Unknown')

                if status == 'Complete':
                    results_csv = os.path.join(RUNS_DIR, run_id, 'genotype_results', 'final_genotype_calls.csv')
                    if os.path.exists(results_csv):
                        df = pd.read_csv(results_csv)
                        table = dbc.Table.from_dataframe(df, striped=True, bordered=True, hover=True)
                        return "Step 2 Complete!", html.Div([html.H4("Final Genotype"), table]), True
                    else:
                        return "Error: Results file not found.", html.Div(), True
                elif status == 'Error':
                    return f"Error: {status_data.get('details')}", html.Div(), True
                else:
                    return html.Div([dbc.Spinner(size="sm"), f" {status}..."]), False
            except json.JSONDecodeError:
                return html.Div("Waiting for status..."), False

    return html.Div([dbc.Spinner(size="sm"), " Initializing..."]), False


if __name__ == '__main__':
    print("\n--- To run the Reovirus Genotyping Dash App ---")
    print("1. Make sure required meta files are in the project root.")
    print("2. Start the Dash app: micromamba run -n reovirus-env python dash_app/app.py")
    print("-----------------------------------------------\n")
    app.run(debug=True)
