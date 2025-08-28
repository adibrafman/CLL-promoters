import pandas as pd
import requests
import time
from tqdm import tqdm

# Step 0: Read Ensembl gene IDs from CSV file
df = pd.read_csv("/data01/private/projects/alternative_promoters/proactiv/result_for_all_samples_withv36/IGHV_condition/up_genes.csv")  # Update path if needed
up_genes = df.iloc[:, 0].dropna().astype(str).tolist()

# Step 1: Remove version numbers from Ensembl IDs
ensembl_ids = [g.split('.')[0] for g in up_genes]

# Step 2: Query Ensembl REST API to convert Ensembl ID to gene symbol (with progress bar)
symbol_map = {}
server = "https://rest.ensembl.org"
headers = {"Content-Type": "application/json", "Accept": "application/json"}

for ensg in tqdm(ensembl_ids, desc="Converting Ensembl IDs"):
    try:
        url = f"{server}/lookup/id/{ensg}?expand=0"
        response = requests.get(url, headers=headers)
        if response.ok:
            data = response.json()
            if "display_name" in data:
                symbol_map[ensg] = data["display_name"]
        else:
            print(f"Could not fetch symbol for {ensg}")
        time.sleep(0.1)  # Respect API rate limit
    except Exception as e:
        print(f"Error with {ensg}: {e}")

# Step 3: Extract gene symbols and save to CSV
converted_gene_symbols = list(symbol_map.values())
print(f"Converted {len(converted_gene_symbols)} out of {len(ensembl_ids)} Ensembl IDs to gene symbols.")

# Save results
pd.DataFrame(converted_gene_symbols, columns=["Gene Symbol"]).to_csv("converted_gene_symbols.csv", index=False)
print("Saved converted symbols to 'converted_gene_symbols.csv'")