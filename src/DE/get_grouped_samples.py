import pandas as pd

def get_grouped_samples(
    activity_path,
    metadata_path,
    group_column,
    group_values=("mutated", "unmutated"),
    sep_metadata="\t"
):
    """
    Load activity and metadata tables, clean and extract sample groups for DE testing.
    
    Parameters:
    - activity_path (str): path to promoter activity table (samples in columns).
    - metadata_path (str): path to metadata table.
    - group_column (str): name of column in metadata indicating sample groups.
    - group_values (tuple): names of the two groups to compare (default: ("mutated", "unmutated")).
    - sep_metadata (str): separator for metadata file (default: tab).
    
    Returns:
    - mutated_samples_final (list of str)
    - unmutated_samples_final (list of str)
    """
    
    # Load activity data
    activity_df = pd.read_csv(activity_path, index_col=0)
    expression_sample_ids = set(activity_df.columns)

    # Load metadata
    metadata_df = pd.read_csv(metadata_path, sep=sep_metadata)
    metadata_df['participant_id'] = metadata_df['participant_id'].astype(str).str.strip()
    metadata_df[group_column] = metadata_df[group_column].astype(str).str.lower().str.strip()
    
    # Filter metadata for valid groups
    metadata_df = metadata_df[metadata_df[group_column].isin(group_values)]
    
    # Sample condition dictionary (optional usage)
    sample_condition = metadata_df.set_index('participant_id')[group_column].to_dict()

    # Divide samples
    group1_samples = metadata_df[metadata_df[group_column] == group_values[0]]['participant_id']
    group2_samples = metadata_df[metadata_df[group_column] == group_values[1]]['participant_id']

    # Only keep samples that exist in the expression matrix
    group1_final = list(set(group1_samples) & expression_sample_ids)
    group2_final = list(set(group2_samples) & expression_sample_ids)

    print(f"# {group_values[0]} samples: {len(group1_final)}")
    print(f"# {group_values[1]} samples: {len(group2_final)}")

    return group1_final, group2_final
