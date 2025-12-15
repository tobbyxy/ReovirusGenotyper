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

# Add Font Awesome for icons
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
    children=[
        dbc.NavItem(dbc.NavLink("GitHub", href="https://github.com/")), # Placeholder link
    ],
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
            dbc.Col([
                dbc.Card([
                    dbc.CardHeader(html.H4("1. Enter Your Query Sequence")),
                    dbc.CardBody([
                        dcc.Textarea(
                            id='sequence-input',
                            placeholder='>MyQuerySequence\nATGCGTACGTACGTACGTAGCTAGCTAGCTAGCTAGC',
                            style={'width': '100%', 'height': 200, 'font-family': 'monospace'}
                        ),
                        html.Div(id='sequence-input-status', className="mt-2")
                    ])
                ]),
            ], width=12, className="mb-4"),

            dbc.Col([
                dbc.Card([
                    dbc.CardHeader(html.H4("2. Configure Analysis Parameters")),
                    dbc.CardBody([
                        dbc.Row([
                            dbc.Col(dbc.Label("Genotype Metadata File:"), width=12),
                            dbc.Col(dbc.Input(id='genotype-meta-input', type='text', value='arv_meta.txt'), width=12),
                        ]),
                        dbc.Row([
                            dbc.Col(dbc.Label("Genotype Definition File:"), width=12, className="mt-3"),
                            dbc.Col(dbc.Input(id='genotype-def-input', type='text', value='sam_genotype_def.txt'), width=12),
                        ]),
                        dbc.Row([
                            dbc.Col(dbc.Label("Segments to process:"), width=12, className="mt-3"),
                            dbc.Col(dbc.Input(id='segments-input', type='text', value='l1'), width=12),
                        ]),
                    ])
                ]),
            ], width=12, className="mb-4"),

            dbc.Col([
                dbc.Card([
                    dbc.CardHeader(html.H4("3. Run and Get Results")),
                    dbc.CardBody([
                        dbc.Button([html.I(className="fas fa-play mr-2"), " Run Analysis"], id='run-button', n_clicks=0, color="primary"),
                        html.Div(id='status-output', className="mt-3")
                    ])
                ]),
            ], width=12, className="mb-4"),
            
            dbc.Col(id='results-col', width=12, className="mb-4", children=[
                dcc.Loading(
                    id="loading-spinner",
                    type="default",
                    children=dbc.Card(dbc.CardBody(id='results-output'))
                )
            ]),
        ]),
        
        dcc.Store(id='run-id-store'),
        dcc.Interval(id='interval-component', interval=2*1000, n_intervals=0, disabled=True),
    ], fluid=True)
])

# --- Callbacks ---
@app.callback(Output('sequence-input-status', 'children'), Input('sequence-input', 'value'), prevent_initial_call=True)
def update_sequence_input_status(value):
    if value:
        return html.Div([html.I(className="fas fa-check-circle mr-2"), "Sequence entered."], className="text-success")
    return html.Div([html.I(className="fas fa-info-circle mr-2"), "No sequence entered yet."], className="text-muted")

@app.callback(
    Output('run-id-store', 'data'),
    Output('status-output', 'children', allow_duplicate=True),
    Output('interval-component', 'disabled', allow_duplicate=True),
    Output('results-output', 'children', allow_duplicate=True),
    Input('run-button', 'n_clicks'),
    State('sequence-input', 'value'),
    State('genotype-meta-input', 'value'),
    State('genotype-def-input', 'value'),
    State('segments-input', 'value'),
    prevent_initial_call=True
)
def run_analysis_callback(n_clicks, sequence_content, meta_file, def_file, segments):
    if n_clicks > 0:
        if not sequence_content or not sequence_content.strip():
            return dash.no_update, html.Div([html.I(className="fas fa-exclamation-triangle mr-2"), "Please paste a sequence first."], className="text-danger"), True, dash.no_update

        run_id = str(uuid.uuid4())
        query_fasta_path = save_sequence_to_fasta(sequence_content, filename_prefix=f"{segments.split()[0]}_input")

        command = [
            'micromamba', 'run', '-n', 'reovirus-env', 'python', 'dash_app/run_pipeline_local.py',
            '--run-id', run_id, '--query-fasta', query_fasta_path,
            '--genotype-meta', meta_file, '--genotype-def', def_file, '--segments', segments
        ]
        
        subprocess.Popen(command)
        
        status_msg = html.Div([dbc.Spinner(size="sm"), " Analysis started..."], className="text-info")
        return run_id, status_msg, False, html.Div() # Enable interval, clear previous results
    return dash.no_update, "Status: Waiting to start...", True, dash.no_update

@app.callback(
    Output('status-output', 'children', allow_duplicate=True),
    Output('results-output', 'children', allow_duplicate=True),
    Output('interval-component', 'disabled'),
    Input('interval-component', 'n_intervals'),
    State('run-id-store', 'data'),
    prevent_initial_call=True
)
def update_progress(n, run_id):
    if not run_id:
        raise dash.exceptions.PreventUpdate

    status_file = os.path.join(RUNS_DIR, run_id, 'status.json')
    if os.path.exists(status_file):
        with open(status_file, 'r') as f:
            status_data = json.load(f)
        
        status = status_data.get('status', 'Unknown')
        details = status_data.get('details', '')

        if status == "Complete":
            results_csv = os.path.join(RUNS_DIR, run_id, 'genotype_results', 'final_genotype_calls.csv')
            if os.path.exists(results_csv):
                df = pd.read_csv(results_csv)
                table = dbc.Table.from_dataframe(df, striped=True, bordered=True, hover=True, className="mt-3")
                status_msg = html.Div([html.I(className="fas fa-check-circle mr-2"), " Analysis Complete!"], className="text-success")
                results_div = html.Div([
                    html.H4("Analysis Results"), table,
                    html.A(dbc.Button([html.I(className="fas fa-download mr-2"), "Download Results CSV"], color="success"),
                           href=f'/download_results?run_id={run_id}', target='_blank', download='final_genotype_calls.csv', className="mt-3")
                ])
                return status_msg, results_div, True
            else:
                status_msg = html.Div([html.I(className="fas fa-times-circle mr-2"), " Error: Results file not found."], className="text-danger")
                return status_msg, html.Div(f"Error: Final results CSV not found at {results_csv}"), True
        
        elif status == "Error":
            status_msg = html.Div([html.I(className="fas fa-times-circle mr-2"), f" Error: {details}"], className="text-danger")
            return status_msg, html.Div(f"Pipeline failed. Details: {details}"), True
        
        else: # In progress
            status_msg = html.Div([dbc.Spinner(size="sm"), f" {status} - {details}"], className="text-info")
            return status_msg, dash.no_update, False
            
    return html.Div([dbc.Spinner(size="sm"), " Initializing..."], className="text-muted"), dash.no_update, False

from flask import send_from_directory, request

@app.server.route('/download_results')
def download_results():
    run_id = request.args.get('run_id')
    if not run_id:
        return "No run_id provided", 400
    
    run_path = os.path.join(RUNS_DIR, run_id)
    if os.path.exists(run_path) and os.path.abspath(run_path).startswith(os.path.abspath(RUNS_DIR)):
        return send_from_directory(
            directory=os.path.join(run_path, 'genotype_results'), 
            path='final_genotype_calls.csv', 
            as_attachment=True
        )
    return "File not found or invalid run_id.", 404

if __name__ == '__main__':
    print("\n--- To run the Reovirus Genotyping Dash App ---")
    print("1. Make sure required meta files are in the project root.")
    print("2. Start the Dash app: micromamba run -n reovirus-env python dash_app/app.py")
    print("-----------------------------------------------\n")
    app.run(debug=True)