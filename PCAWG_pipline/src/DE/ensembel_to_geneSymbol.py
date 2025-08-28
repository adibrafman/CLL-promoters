import pandas as pd
import requests
import time
from tqdm import tqdm

def convert_geneid_to_symbol(ensembl_ids, output_file=None, sleep_time=0.1, verbose=True):
    """
    Converts Ensembl gene IDs (with/without versions) to gene symbols via Ensembl REST API.

    Parameters:
    - ensembl_ids: list or pandas Series of gene IDs
    - output_file: if set, saves the result to CSV
    - sleep_time: delay between requests
    - verbose: print progress and warnings

    Returns:
    - pandas DataFrame with gene_id and gene_symbol columns
    """

    # Convert Series to list of strings
    if isinstance(ensembl_ids, pd.Series):
        ensembl_ids = ensembl_ids.dropna().astype(str).tolist()
    elif isinstance(ensembl_ids, list):
        ensembl_ids = [str(x) for x in ensembl_ids if pd.notnull(x)]
    else:
        raise ValueError("Input must be a list or pandas Series of Ensembl gene IDs.")

    # Clean versions
    cleaned_ids = [g.split('.')[0] for g in ensembl_ids]

    server = "https://rest.ensembl.org"
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    symbol_map = {}

    for ensg in tqdm(cleaned_ids, desc="Converting Ensembl IDs", disable=not verbose):
        try:
            url = f"{server}/lookup/id/{ensg}?expand=0"
            response = requests.get(url, headers=headers)
            if response.ok:
                data = response.json()
                symbol_map[ensg] = data.get("display_name", None)
            else:
                if verbose:
                    print(f"Failed to fetch {ensg}: HTTP {response.status_code}")
            time.sleep(sleep_time)
        except Exception as e:
            if verbose:
                print(f"Error with {ensg}: {e}")
            time.sleep(sleep_time)

    result_df = pd.DataFrame({
        "geneId": list(symbol_map.keys()),
        "geneSymbol": list(symbol_map.values())
    })

    if output_file:
        result_df.to_csv(output_file, index=False)
        if verbose:
            print(f"Saved to: {output_file}")

    return result_df



import pandas as pd
import sqlite3

import pandas as pd
import sqlite3


def remove_immuno_Y_MT_genes(
    df: pd.DataFrame,
    sqlite_path: str,
    output_path: str
) -> pd.DataFrame:
    """
    Annotates a DataFrame with gene symbols and chromosome info,
    filters out immunoglobulin and Y/MT chromosome genes, and saves the result.

    Parameters:
    - df: DataFrame with a column 'geneId' (can have version numbers)
    - sqlite_path: path to GENCODE SQLite annotation database
    - output_path: where to save the final annotated CSV

    Returns:
    - Annotated and filtered DataFrame
    """

    # Connect to SQLite and extract gene-chromosome mapping
    conn = sqlite3.connect(sqlite_path)
    query = """
    SELECT DISTINCT gene.gene_id as gene_id, transcript.tx_chrom as chrom
    FROM gene
    JOIN transcript ON gene._tx_id = transcript._tx_id
    """
    gene_annot = pd.read_sql(query, conn)
    conn.close()

    # Merge with chromosome annotations
    merged = df.merge(gene_annot, left_on="geneId", right_on="gene_id", how="left")

    # Filter out immunoglobulin genes
    merged = merged[~merged["geneSymbol"].str.startswith(("IGH", "IGK", "IGL"), na=False)]

    # Filter out Y and mitochondrial chromosomes
    merged = merged[~merged["chrom"].isin(["Y", "chrY", "MT", "chrM"])]

    # Clean columns (if they exist)
    merged = merged.drop(columns=["gene_id", "transcriptName"], errors="ignore")

    merged = merged.drop_duplicates(keep="first")

    cols = list(merged.columns)
    if "promoterId" in cols:
        cols.insert(0, cols.pop(cols.index("promoterId")))
        merged = merged[cols]

    # Save to file
    merged.to_csv(output_path, index=False)
    print(f"Saved annotated results to: {output_path}")

    return merged
