import os, math
import pandas as pd
from bs4 import BeautifulSoup
import re
import numpy as np


def change_presentation(df, col_name, char1="", char2=""):
    df[col_name] = pd.to_numeric(df[col_name].astype(str).str.replace(char1, "").str.replace(char2, ""), errors="coerce")
    return df

def family_final(df, p_col="P-value", q_col="q-value (Benjamini)", delta_col="% Delta Enrichment"):
    """
    Group by family, compute only stats for columns that exist.
    Returns one row per FamilyFinal with dynamic columns: q_min, p_min, delta_med, n.
    """
    d = df.copy()
    d["FamilyFinal"] = d["Family"].fillna(d["TF"])

    # coerce to numeric when present
    for c in (p_col, q_col, delta_col):
        if c in d.columns:
            d[c] = pd.to_numeric(d[c], errors="coerce")

    # build aggregation dict only for existing columns
    agg_ops = {}
    if q_col in d.columns:      agg_ops[q_col] = "min"     # -> q_min
    if p_col in d.columns:      agg_ops[p_col] = "min"     # -> p_min
    if delta_col in d.columns:  agg_ops[delta_col] = "median"  # -> delta_med
    if "TF" in d.columns:       agg_ops["TF"] = "count"    # -> n

    if not agg_ops:
        # nothing to aggregate; return unique families
        return d[["FamilyFinal"]].drop_duplicates().reset_index(drop=True)

    fam = d.groupby("FamilyFinal", as_index=False).agg(agg_ops)

    # rename to stable output names
    rename_map = {}
    if q_col in d.columns:      rename_map[q_col] = "q_min"
    if p_col in d.columns:      rename_map[p_col] = "p_min"
    if delta_col in d.columns:  rename_map[delta_col] = "delta_med"
    if "TF" in d.columns:       rename_map["TF"] = "n"

    fam = fam.rename(columns=rename_map)
    return fam

def fix_columns_vals(df):
    df["FamilyFinal"] = df["FamilyFinal"].str.strip()
    df["TF"] = df["TF"].str.strip()
    return df

def parse_known(base):
    fp = os.path.join(base, "knownResults.txt")
    if not os.path.exists(fp):
        print(f"File not found: {fp}")
        return pd.DataFrame()

    known = pd.read_csv(fp, sep="\t", engine="python")


    known = change_presentation(known, "% of Target Sequences with Motif", "%")
    known = change_presentation(known, "% of Background Sequences with Motif", "%")
    known = change_presentation(known, "P-value")

    known['neglog10p'] = known['P-value'].map(lambda x: -np.log10(x) if pd.notna(x) and x>0 else pd.NA)

    known["% Delta Enrichment"] = (
    known["% of Target Sequences with Motif"]
    - known["% of Background Sequences with Motif"]
    )

    # Extract the name of the TF (before the parentheses)
    known["TF"]     = known["Motif Name"].str.extract(r"^([^(/]+)").squeeze()
    # Extract the name of the DNA-binding family (if exist - inside parentheses)
    known["Family"] = known["Motif Name"].str.extract(r"\(([^)]+)\)").squeeze()

    known_fam = family_final(known)
    return known, known_fam


def parse_denovo(base):
    fp = os.path.join(base, "homerResults.html")
    if not os.path.exists(fp):
        return pd.DataFrame()

    with open(fp, "rb") as f:
        soup = BeautifulSoup(f.read(), "lxml")
    table = soup.find("table")
    if table is None:
        return pd.DataFrame()

    rows = table.find_all("tr")
    header = [td.get_text(strip=True) for td in rows[0].find_all(["td","th"])]
    data = []
    for r in rows[1:]:
        tds = r.find_all("td")
        if not tds: continue
        data.append([td.get_text(strip=True) for td in tds])
    denovo = pd.DataFrame(data, columns=header)

    denovo = change_presentation(denovo, "% of Targets", "%", ",")
    denovo = change_presentation(denovo, "% of Background", "%", ",")
    denovo = change_presentation(denovo, "P-value")
    denovo = change_presentation(denovo, "log P-pvalue")

    # rename the column "log P-pvalue" to "log P-value"
    denovo = denovo.rename(columns={"log P-pvalue": "log P-value"})

    # remove "Motif File" column
    denovo = denovo.drop(columns=["Motif File"], errors="ignore")

    denovo['neglog10p'] = denovo['P-value'].map(lambda x: -np.log10(x) if pd.notna(x) and x>0 else pd.NA)

    denovo["% Delta Enrichment"] = denovo["% of Targets"] - denovo["% of Background"]


    s = denovo["Best Match/Details"].astype(str)
    denovo["TF"]     = s.str.extract(r'^\s*([^(/]+)')
    denovo["Family"] = s.str.extract(r'^[^(/]+\(([^)]+)\)')
    denovo["Similarity"] = pd.to_numeric(
    s.str.findall(r'\((\d+(?:\.\d+)?)\)').str[-1],
    errors="coerce"
    )
    denovo_fam = family_final(denovo)

    return denovo, denovo_fam

def unify_all(known_mcll, known_ucll, denovo_mcll=None, denovo_ucll=None):
    k1 = known_mcll.assign(source="known",  comparison="MCLL_up")
    k2 = known_ucll.assign(source="known",  comparison="UCLL_up")
    # d1 = denovo_mcll.assign(source="denovo", comparison="MCLL_up")
    # d2 = denovo_ucll.assign(source="denovo", comparison="UCLL_up")
    # all_df = pd.concat([k1,k2,d1,d2], ignore_index=True)
    all_df = pd.concat([k1,k2], ignore_index=True)
    # keep only needed columns
    cols = ["TF","Family","comparison","neglog10p","% Delta Enrichment", "source",
            "P-value","Log P-value", "q-value (Benjamini)"]
    cols = [c for c in cols if c in all_df.columns]
    return all_df[cols]  # ensure TF present
