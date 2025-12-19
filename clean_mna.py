import pandas as pd
import numpy as np
import os
import argparse

def parse_distance_matrix(distance_file):
    """
    Parse distance matrix file with format:
    - First line: total number of sequences
    - Subsequent lines: sequence_name followed by distance values
    """
    with open(distance_file, 'r') as f:
        lines = f.readlines()
    
    n_sequences = int(lines[0].strip())
    
    sequence_names = []
    distance_matrix = []
    
    for line in lines[1:]:
        parts = line.strip().split()
        if len(parts) > 1:
            sequence_names.append(parts[0])
            distances = [float(x) for x in parts[1:]]
            distance_matrix.append(distances)
    
    distance_matrix = np.array(distance_matrix)
    
    return sequence_names, distance_matrix

def load_genotype_mapping(genotype_file, segments):
    """
    Load genotype mapping from file for multiple segments.
    Returns a dictionary: {isolate_name: cluster_number}
    """
    df = pd.read_csv(genotype_file, sep='\t')
    
    genotype_maps = {}
    for segment in segments:
        upper_segment = segment.upper() # Convert to uppercase
        if upper_segment in df.columns:
            genotype_maps[upper_segment] = dict(zip(df['Isolate'], df[upper_segment]))
        else:
            print(f"Warning: Segment '{segment}' (looked for column '{upper_segment}') not found in genotype file")
    
    return genotype_maps

def load_genotype_definitions(filepath=None, data=None):
    """
    Load genotype definitions from file or data.
    """
    if filepath is not None:
        try:
            df = pd.read_csv(filepath, sep='\t')
        except:
            df = pd.read_csv(filepath)
    elif data is not None:
        if isinstance(data, str):
            from io import StringIO
            df = pd.read_csv(StringIO(data), sep='\t')
        elif isinstance(data, dict):
            df = pd.DataFrame(data)
        else:
            raise ValueError("data must be string or dict")
    else:
        raise ValueError("Must provide either filepath or data")
    
    if 'genotype' in df.columns:
        genotype_col = 'genotype'
    elif 'Genotype' in df.columns:
        genotype_col = 'Genotype'
    else:
        raise ValueError("Genotype definitions must contain a 'genotype' or 'Genotype' column")
    
    if genotype_col != 'genotype':
        df = df.rename(columns={genotype_col: 'genotype'})

    for col in df.columns:
        if col != 'genotype':
            df[col] = pd.to_numeric(df[col], errors='coerce').astype("Int64")

    return df

def load_query_list(query_file):
    """
    Load query sequence names from a file (one name per line).
    """
    with open(query_file, 'r') as f:
        queries = [line.strip() for line in f if line.strip()]
    print(f"Loaded {len(queries)} query sequences from file")
    return queries

def assign_clusters(sequence_names, distance_matrix, reference_genotypes, query_names_list=None):
    """
    Assign genotypes to query sequences based on nearest neighbor.
    """
    reference_indices = []
    reference_names = []
    
    for idx, name in enumerate(sequence_names):
        if name in reference_genotypes:
            reference_indices.append(idx)
            reference_names.append(name)
    
    query_indices = []
    query_names = []
    
    if query_names_list is not None:
        for q_name in query_names_list:
            if q_name in sequence_names:
                idx = sequence_names.index(q_name)
                query_indices.append(idx)
                query_names.append(q_name)
            else:
                print(f"Warning: Query '{q_name}' not found in distance matrix")
    else:
        for idx, name in enumerate(sequence_names):
            if name not in reference_genotypes:
                query_indices.append(idx)
                query_names.append(name)
    
    results = []
    
    for q_idx, q_name in zip(query_indices, query_names):
        distances_to_refs = []
        
        for r_idx in reference_indices:
            dist = distance_matrix[q_idx][r_idx]
            distances_to_refs.append(dist)
        
        min_dist_idx = np.argmin(distances_to_refs)
        nearest_ref_name = reference_names[min_dist_idx]
        assigned_cluster = reference_genotypes[nearest_ref_name]
        
        results.append({
            'query_name': q_name,
            'nearest_reference': nearest_ref_name,
            'cluster': assigned_cluster
        })
    
    return pd.DataFrame(results)

def call_genotypes_by_clusters(cluster_assignments, genotype_definitions, segment_names):
    """
    Assign genotypes to sequences based on their cluster number combinations.
    """
    results = []
    
    for idx, row in cluster_assignments.iterrows():
        query_name = row['query_name']
        
        cluster_values = {}
        for seg in segment_names:
            col_name = f'{seg}_cluster'
            if col_name in row:
                val = row[col_name]
                if pd.notna(val):
                    cluster_values[seg] = int(val)
                else:
                    cluster_values[seg] = None
        
        match_conditions = True
        for seg in segment_names:
            if seg in cluster_values and seg in genotype_definitions.columns:
                match_conditions = match_conditions & (genotype_definitions[seg] == cluster_values[seg])
        
        match = genotype_definitions[match_conditions]
        
        if len(match) > 0:
            genotype = match.iloc[0]['genotype']
            match_type = 'exact'
        else:
            cluster_combo = '-'.join([str(cluster_values.get(seg, 'NA')) for seg in segment_names])
            genotype = cluster_combo
            match_type = 'no_match'
        
        result = row.to_dict()
        
        result['genotype'] = genotype
        result['match_type'] = match_type
        
        results.append(result)
    
    result_df = pd.DataFrame(results)
    
    cols = ['query_name', 'genotype', 'match_type']
    remaining_cols = [col for col in result_df.columns if col not in cols]
    result_df = result_df[cols + remaining_cols]
    
    return result_df

def process_multiple_segments(distance_files, genotype_file, segments, 
                             genotype_definitions_file=None, genotype_definitions_data=None,
                             query_sequences=None, output_dir='output'):
    """
    Process multiple segments at once.
    """
    os.makedirs(output_dir, exist_ok=True)
    
    print("=== Multi-Segment Viral Genotype Assignment ===\n")
    
    print("Loading reference genotypes...")
    genotype_maps = load_genotype_mapping(genotype_file, segments)
    print(f"Loaded genotypes for {len(genotype_maps)} segments\n")
    
    genotype_definitions = None
    if genotype_definitions_file or genotype_definitions_data:
        print("Loading genotype definitions...")
        genotype_definitions = load_genotype_definitions(
            filepath=genotype_definitions_file, 
            data=genotype_definitions_data
        )
        print(f"Loaded {len(genotype_definitions)} genotype definitions")
        print(f"Genotypes: {', '.join(genotype_definitions['genotype'].astype(str).tolist())}\n")
    
    all_results = {}
    
    for segment in segments:
        if segment not in distance_files:
            print(f"Warning: No distance file specified for segment {segment}")
            continue
            
        if segment not in genotype_maps:
            print(f"Warning: No genotype data for segment {segment}")
            continue
        
        print(f"\n{'='*60}")
        print(f"Processing segment: {segment}")
        print(f"{'='*60}")
        
        print(f"  Parsing distance matrix: {distance_files[segment]}")
        sequence_names, distance_matrix = parse_distance_matrix(distance_files[segment])
        
        reference_genotypes = genotype_maps[segment]
        print(f"  Reference sequences: {len(reference_genotypes)}")
        
        print(f"  Assigning clusters...")
        results = assign_clusters(sequence_names, distance_matrix, reference_genotypes, query_sequences)
        print(f"  Assigned clusters to {len(results)} query sequences")

        if 'cluster' in results.columns:
            results['cluster'] = pd.to_numeric(results['cluster'], errors='coerce').astype("Int64")
            
        output_file = os.path.join(output_dir, f'genotype_assignments_{segment}.csv')
        results.to_csv(output_file, index=False)
        print(f"  Saved to: {output_file}")
        
        all_results[segment] = results
        
        print(f"\n  Cluster distribution:")
        cluster_counts = results['cluster'].value_counts().sort_index()
        for cluster, count in cluster_counts.items():
            print(f"    Cluster {cluster}: {count} sequences")
    
    print(f"\n{'='*60}")
    print("Creating combined output...")
    print(f"{'='*60}")
    
    if all_results:
        # Before combining, extract a 'base_name' from the 'query_name'
        # e.g., 'L1|SampleA' becomes 'SampleA'
        for segment in all_results:
            # Handle cases where there might not be a '|'
            all_results[segment]['base_name'] = all_results[segment]['query_name'].apply(
                lambda x: x.split('|', 1)[1] if '|' in x else x
            )

        combined = None
        for segment, results in all_results.items():
            # Rename columns to be segment-specific
            results_renamed = results.rename(columns={
                'nearest_reference': f'{segment}_nearest_ref',
                'cluster': f'{segment}_cluster',
                'query_name': f'{segment}_full_header' # Keep the original full header for reference
            })
            
            # Keep only the base_name and the newly renamed segment-specific columns
            cols_to_merge = ['base_name', f'{segment}_nearest_ref', f'{segment}_cluster', f'{segment}_full_header']
            
            if combined is None:
                combined = results_renamed[cols_to_merge]
            else:
                # Merge on the 'base_name'
                combined = combined.merge(results_renamed[cols_to_merge], on='base_name', how='outer')

        # Rename the 'base_name' back to 'query_name' for the final report
        combined = combined.rename(columns={'base_name': 'query_name'})

        for seg in segments:
                col = f"{seg}_cluster"
                if col in combined.columns:
                    combined[col] = pd.to_numeric(combined[col], errors="coerce").astype("Int64")

        combined_file = os.path.join(output_dir, 'genotype_assignments_combined.csv')
        combined.to_csv(combined_file, index=False)
        print(f"\nCombined results saved to: {combined_file}")
        print(f"Total query sequences: {len(combined)}")
        
        if genotype_definitions is not None:
            print(f"\n{'='*60}")
            print("Calling genotypes based on cluster combinations...")
            print(f"{'='*60}")
            
            final_genotypes = call_genotypes_by_clusters(
                cluster_assignments=combined,
                genotype_definitions=genotype_definitions,
                segment_names=segments
            )
            
            final_file = os.path.join(output_dir, 'final_genotype_calls.csv')
            final_genotypes.to_csv(final_file, index=False)
            print(f"\nFinal genotype calls saved to: {final_file}")
            
            print(f"\nGenotype distribution:")
            genotype_counts = final_genotypes['genotype'].value_counts()
            for genotype, count in genotype_counts.items():
                queries_with_genotype = final_genotypes[final_genotypes['genotype'] == genotype]['query_name'].tolist()
                queries_str = ', '.join(queries_with_genotype)
                print(f"{queries_str} {genotype}: {count} sequences")
            
            match_stats = final_genotypes['match_type'].value_counts()
            print(f"\nMatch statistics:")
            for match_type, count in match_stats.items():
                print(f"  {match_type}: {count} sequences")
        
    print("\n✓ All segments processed successfully!")
    return all_results

def main():
    parser = argparse.ArgumentParser(description="Assign genotypes to reovirus sequences based on distance matrices.")
    parser.add_argument("--results-dir", required=True, help="Directory containing the output of run_analysis.sh")
    parser.add_argument("--genotype-meta", required=True, help="Path to the genotype metadata file (arv_meta.txt)")
    parser.add_argument("--genotype-def", required=True, help="Path to the genotype definition file (sam_genotype_def.txt)")
    parser.add_argument("--query-header", required=True, help="Path to the file with the query sequence header")
    parser.add_argument("--output-dir", default="genotype_results", help="Directory to save the final genotype results")
    parser.add_argument("--segments", nargs='+', default=['l1', 'l2', 'l3', 'm1', 'm2', 'm3', 's1', 's2', 's3', 's4'], help="List of segments to process")
    
    args = parser.parse_args()

    # Convert all segments to uppercase to match the column names in genotype_meta
    args.segments = [s.upper() for s in args.segments]

    distance_files = {
        segment: os.path.join(args.results_dir, segment.lower(), f"{segment.lower()}_distances.mat")
        for segment in args.segments
    }

    query_sequences = load_query_list(args.query_header)

    process_multiple_segments(
        distance_files=distance_files,
        genotype_file=args.genotype_meta,
        segments=args.segments,
        genotype_definitions_file=args.genotype_def,
        query_sequences=query_sequences,
        output_dir=args.output_dir
    )

if __name__ == "__main__":
    main()
