import os
import pandas as pd
import sys

# get the folder path from the command line argument
if len(sys.argv) != 2:
    print("Usage: fix_id_and_column_name.py <folder_path>")
    sys.exit(1)
folder_path = sys.argv[1]

# Define which files require column renaming of "Unnamed: 0"
files_with_promoter_id = {
    "geneExpression.csv",
    "relativePromoterActivity.csv",
    "promoterCounts.csv",
    "normalizedPromoterCounts.csv",
    "absolutePromoterActivity.csv"
}

# List of all files to process
files_to_process = [
    "relativePromoterActivity.csv",
    "promoterCounts.csv",
    "normalizedPromoterCounts.csv",
    "geneExpression.csv",
    "absolutePromoterActivity.csv"
]

for file_name in files_to_process:
    file_path = os.path.join(folder_path, file_name)
    
    if not os.path.exists(file_path):
        print(f"File not found: {file_path}")
        continue
    
    print(f"Processing file: {file_name}")
    
    # Load the CSV file
    df = pd.read_csv(file_path)

    # Rename 'Unnamed: 0' to 'promoterId' if needed
    if file_name in files_with_promoter_id and "Unnamed: 0" in df.columns:
        df = df.rename(columns={"Unnamed: 0": "promoterId"})

    # Replace '.' with '-' in all column names
    df.columns = df.columns.str.replace('.', '-', regex=False)

    # Save the cleaned DataFrame back to the same file
    df.to_csv(file_path, index=False)
    print(f"File saved to: {file_path}")