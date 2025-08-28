# proActiv and downstream analysis instructions

## Input Data

### Metadata
Located in the path:  
`/private/projects/alternative_promoters/data/cllmap_master_table.20220622.tsv`

### BAM files
Located in the folder:  
`/private/resources/to_sort/bams_hg38_gdc/`  
Number of files: **733**  
We are working with the new data that we can post the IDs.

### Promoter annotation
This is a pre-computed annotation object required by **proActiv**.  

It defines genomic promoter regions based on a transcript database (TxDb) such as **GENCODE**.

Two options:

1. **Use a pre-computed annotation**  
   Use the flag:  
   ```
   --annotation=rds:/path/to/promoterAnnotation.rds
   ```

2. **Build from TxDb / SQLite**  
   Use the flag:  
   ```
   --annotation=txdb:/path/to/gencode.annotation.sqlite
   ```

By default – if you don’t use the annotation flag – the script searches for the pre-computed annotation in:  
`/private/projects/alternative_promoters/proactiv/annotation/promoterAnnotation_hg38.rds`

We use **GENCODE v36** instead of v34 (used in proActiv examples) to maintain consistency with the SALMON run from the PCAWG pipeline.

---

## Running

<b>Always run outside conda environment!!!</b>

To run the pipeline, use the script located at:  
`alternative_promoters/proactiv/src/runProActiv/runProActivWithConditionsIGHV.R`

From the terminal:
```
Rscript runProActivWithConditionsIGHV.R <output_path> [--annotation=rds:/path.rds|txdb:/path.sqlite] [--genome=hg38] [--ncores=20]
```

- `<output_path>` = full path to the `.rds` file where results will be saved.  
- `--annotation=`  
  - `rds:/full/path/to/promoterAnnotation_hg38.rds` – use a precomputed annotation.  
  - `txdb:/full/path/to/gencode.v36.annotation.sqlite` – build from TxDb/SQLite (first run).  
- `--genome=` – BAM genome build (default: `hg38`).  
- `--ncores=` – number of CPU cores for `proActiv()` (default: `20`).  

### Examples

**Use precomputed annotation (RDS):**
```
Rscript runProActivWithConditionsIGHV.R /private/projects/alternative_promoters/proactiv/result_for_all_samples_withv36/IGHV_condition/proActiv_corr_results_ighv.rds --annotation=rds:/private/projects/alternative_promoters/proactiv/annotation/promoterAnnotation_hg38.rds --genome=hg38 --ncores=20
```

**Run with TxDb / SQLite (first run):**
```
Rscript runProActivWithConditionsIGHV.R /private/projects/alternative_promoters/proactiv/result_for_all_samples_withv36/IGHV_condition/proActiv_corr_results_ighv.rds --annotation=txdb:/private/projects/alternative_promoters/data/gencode.v36.annotation.sqlite --genome=hg38 --ncores=20
```

---

## Output

The script produces an `.rds` object at the specified output path.

To convert the RDS object to CSV files, run the script located at:  
`/private/projects/alternative_promoters/proactiv/src/runProActiv/prepare_result/fromRDSToCSV.R`

From the terminal:
```
Rscript fromRDSToCSV.R <input_rds_path> <output_dir>
```

**Example:**
```
Rscript fromRDSToCSV.R /private/projects/alternative_promoters/proactiv/result_for_all_samples_withv36/IGHV_condition/proActiv_corr_results_ighv.rds /private/projects/alternative_promoters/proactiv/result_for_all_samples_withv36/IGHV_condition
```

---

## Post-processing

### Fixing IDs and Column Names

After converting the RDS results to CSV files, the tables contain:

- An index column named `Unnamed: 0` that should be renamed to `promoterId`.  
- Column names with dots (`.`) instead of dashes (`-`).  

To fix these, use the Python script:  
`/private/projects/alternative_promoters/proactiv/src/runProActiv/prepare_result/fix_id_and_column_name.py`

Command:
```
python fix_id_and_column_name.py <folder_path>
```

**Example:**
```
python fix_id_and_column_name.py /private/projects/alternative_promoters/proactiv/result_for_all_samples_withv36/IGHV_condition
```

---

## Jupyter Notebooks

### `ighv_condition.ipynb`
**Path:**  
`/private/projects/alternative_promoters/proactiv/src/read_the_data/ighv_condition.ipynb`

This notebook provides downstream analysis of the IGHV condition results.  
It applies filtering steps to retain only promoters with sufficient expression and removes null values.

There are two possible biological reasons for NA values:
1. Internal promoters  
2. Promoters for transcripts with only one exon (no introns)

---

### `batch_correction.ipynb`
**Path:**  
`/private/projects/alternative_promoters/proactiv/src/batch_correction/batch_correction.ipynb`

This notebook performs batch correction and downstream analyses on promoter activity and gene expression data.

**Main steps include:**
- Batch effect correction using technical covariates.  
- Recalculating relative activity from the corrected data.  
- Differential expression analyses (absolute and relative) to identify significant changes between MCLL and UCLL.  
- Differential analyses on the PCAWG dataset.  
- Comparison of DE results between the two pipelines (proActiv vs PCAWG).  

---

### `clustering.ipynb`
**Path:**  
`/private/projects/alternative_promoters/proactiv/src/clustering/clustering.ipynb`

This notebook focuses on clustering analyses of promoter activity in CLL.  
Initial clustering attempts were performed on **proActiv** results, but the main clustering workflows and downstream analyses were carried out using the **PCAWG promoter-activity dataset**, which provided more stable and interpretable results.

**Main steps include:**
- Biclustering of samples and promoters within each CLL subtype (UCLL / MCLL).  
- Identification of promoters enriched in each sample cluster.  
- Motif enrichment (HOMER) for cluster-specific promoters, within each CLL subtype.  
- Comparison of TF enrichments between UCLL and MCLL clusters.  
  
  
  
# Alternative Promoter Analysis – PCAWG Pipeline

## Requirements

Before running, make sure the following input files are available in the `data/` directory:

- `gencode.v36.annotation.sqlite` – GENCODE v36 annotation (TxDb object)  
- `metadata.tsv` – Metadata file for the samples  
- `enst_tpm_values_salmon_hg38.tsv` – Transcript expression table (TPM values)  

---

## How to Run

### Step 1 – Run the PCAWG pipeline

Start with the R script:

```bash
Rscript pcawg_pipline.R
```

This will generate the following output files:

- `promoterExpression_raw.csv` – Raw promoter expression  
- `geneExpression.csv` – Gene expression table  
- `idConversionTable.csv` – Mapping of transcripts to TSS, promoters, and genes  

---

### Step 2 – Identify significant promoters

Open and run the Jupyter notebook:

```bash
significants_pcawg.ipynb
```

This notebook will produce:

- `pcawg_promoterRel_filtered.csv` – Relative promoter expression (after filtering)  
- Tables of significant promoters for the PCAWG pipeline  
- A list of promoters found significant in both pipelines (PCAWG & proActiv)  

---

## Results

The outputs include **promoter-level expression matrices** and a **list of significant alternative promoters**, which can be used for downstream analysis such as **survival** or **machine learning models**.
