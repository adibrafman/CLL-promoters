def get_df(instance):
    """
    Convert a DataFrame or a file path to a DataFrame.
    
    Parameters:
    - instance: DataFrame or file path (str).
    
    Returns:
    - pd.DataFrame
    """
    if isinstance(instance, pd.DataFrame):
        return instance
    elif isinstance(instance, str):
        return pd.read_csv(instance)
    else:
        raise ValueError("Input must be a DataFrame or a file path (str).")

def common_genes(path1, path2, key="geneSymbol"):
    """
    Find common genes between two CSV files containing gene symbols.
    
    Parameters:
    - path1: Path to the first CSV file.
    - path2: Path to the second CSV file.
    
    Returns:
    - A set of common gene symbols.
    """
    import pandas as pd
    df1 = get_df(path1)
    df2 = get_df(path2)
    if key not in df1.columns or key not in df2.columns:
        raise ValueError(f"Both DataFrames must contain the '{key}' column.")

    genes1 = set(df1[key].dropna().unique())
    genes2 = set(df2[key].dropna().unique())

    intersect = genes1.intersection(genes2)

    # if null is present, remove it
    if None in intersect:
        intersect.remove(None)
    elif 'nan' in intersect:
        intersect.remove('nan')

    return intersect



import pandas as pd
import numpy as np
from typing import Literal, Dict, Any, Tuple, Optional

Method = Literal["absolute", "relative"]

def _canon(s: pd.Series) -> pd.Series:
    """Light canonicalization to stabilize joins."""
    return s.astype(str).str.strip().str.lower()

def prep_results(
    path: str,
    method: Method,
    key: Literal["geneSymbol", "promoterId"] = "geneSymbol",
    padj_cutoff: float = 0.1,
    abs_fc_cutoff: float = 1.0,
    rel_change_cutoff: float = 20.0,
    pipeline_name: Optional[str] = None,
) -> pd.DataFrame:
    """
    Load a CSV of results, filter to significant rows, and add 'direction'.
    Keeps only the columns required for comparison.
    """
    df = get_df(path)

    # If promoterId accidentally became the index in prior exports
    if "promoterId" not in df.columns and (df.index.name or "").lower() == "promoterid":
        df = df.reset_index()

    # Basic validation
    if "padj" not in df.columns or "promoterId" not in df.columns:
        raise ValueError("Input must contain 'padj' and 'promoterId' columns.")

    if method == "absolute":
        if "logFC" or "log2FoldChange" in df.columns:
            logfc_col = "logFC" if "logFC" in df.columns else "log2FoldChange"
        else:
            raise ValueError("Absolute method requires 'logFC'.")

        df = df[(df["padj"] < padj_cutoff) & (df[logfc_col].abs() > abs_fc_cutoff)].copy()
        df["direction"] = np.where(df[logfc_col] > 0, "up", "down")
        df["__value__"] = df[logfc_col]
    else:
        if "rel_change" not in df.columns:
            raise ValueError("Relative method requires 'rel_change'.")
        df = df[(df["padj"] < padj_cutoff) & (df["rel_change"].abs() > rel_change_cutoff)].copy()
        df["direction"] = np.where(df["rel_change"] > 0, "up", "down")
        df["__value__"] = df["rel_change"]

    # Choose join key; fallback to promoterId if geneSymbol missing/empty
    use_key = key if (key in df.columns and not df[key].isna().all()) else "promoterId"
    df[use_key] = _canon(df[use_key])

    out = df[[use_key, "promoterId", "direction", "__value__", "padj"]].rename(columns={use_key: "key"})
    if pipeline_name:
        out["pipeline"] = pipeline_name
    return out

def compare_pipelines(
    path_a: str,
    path_b: str,
    method: Method,
    key: Literal["geneSymbol", "promoterId"] = "geneSymbol",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare two pipelines:
    - prepares both tables (filter + direction)
    - inner-joins on the selected key
    - computes 'agreement' (same direction)
    Returns (comparison_table, summary_table).
    """
    a = prep_results(path_a, method=method, key=key)
    b = prep_results(path_b, method=method, key=key)

    comp = a.merge(b, on="key", how="inner", suffixes=("_A", "_B"))

    # Name value columns based on method
    val_col = "logFC" if method == "absolute" else "rel_change"
    comp = comp.rename(columns={"__value___A": f"{val_col}_A",
                                "__value___B": f"{val_col}_B",
                                "padj_A": "padj_A", "padj_B": "padj_B"})

    comp["agreement"] = comp["direction_A"] == comp["direction_B"]

    # Nice column order
    keep = ["key",
            "promoterId_A", "promoterId_B",
            "direction_A", "direction_B",
            f"{val_col}_A", f"{val_col}_B",
            "padj_A", "padj_B",
            "agreement"]
    comp = comp[keep]

    # Summary
    n_common = len(comp)
    n_agree = int(comp["agreement"].sum())
    summary = pd.DataFrame([{
        "n_common": n_common,
        "n_agree": n_agree,
        "n_disagree": n_common - n_agree,
        "agree_rate": (n_agree / n_common) if n_common else np.nan
    }])

    return comp, summary


def _set_summary(name_A: str, keys_A: set, name_B: str, keys_B: set) -> pd.DataFrame:
    """
    Build a one-row summary of set sizes and intersection size.
    """
    inter = keys_A & keys_B
    return pd.DataFrame([{
        "set_A": name_A, "set_B": name_B,
        "n_A": len(keys_A), "n_B": len(keys_B),
        "n_intersection": len(inter)
    }])

def build_all_intersections(
    abs_pcawg, abs_proact, rel_pcawg, rel_proact,
    key: Literal["geneSymbol","promoterId"] = "geneSymbol",
    padj_cutoff: float = 0.1, abs_fc_cutoff: float = 1.0, rel_change_cutoff: float = 20.0
) -> Dict[str, Any]:
    """
    Produce:
      - comp_abs + summary_abs   (ABS: PCAWG vs proActiv)  [uses your compare_pipelines]
      - comp_rel + summary_rel   (REL: PCAWG vs proActiv)  [uses your compare_pipelines]
      - intersection summary between SUM_ABS and SUM_REL (keys overlapping)
      - SUM_ABS vs each REL separately (REL_PCAWG / REL_proActiv)
      - SUM_REL vs each ABS separately (ABS_PCAWG / ABS_proActiv)

    Returns a dict of DataFrames (comparisons + summaries) and raw key sets.
    """

    # 1) Per-method comparisons across pipelines (using YOUR compare_pipelines)
    comp_abs, summary_abs = compare_pipelines(
        path_a=abs_pcawg, path_b=abs_proact, method="absolute", key=key
    )
    comp_rel, summary_rel = compare_pipelines(
        path_a=rel_pcawg, path_b=rel_proact, method="relative", key=key
    )

    # SUM sets = keys common to both pipelines for that method
    sum_abs_keys = set(comp_abs["key"])
    sum_rel_keys = set(comp_rel["key"])

    # 2) Also need each pipeline's own significant key set per method
    #    (Use your existing prep_results so the same filtering is applied)
    A_abs = prep_results(abs_pcawg, method="absolute", key=key,
                         padj_cutoff=padj_cutoff, abs_fc_cutoff=abs_fc_cutoff,
                         rel_change_cutoff=rel_change_cutoff, pipeline_name="PCAWG")
    B_abs = prep_results(abs_proact, method="absolute", key=key,
                         padj_cutoff=padj_cutoff, abs_fc_cutoff=abs_fc_cutoff,
                         rel_change_cutoff=rel_change_cutoff, pipeline_name="proActiv")
    A_rel = prep_results(rel_pcawg, method="relative", key=key,
                         padj_cutoff=padj_cutoff, abs_fc_cutoff=abs_fc_cutoff,
                         rel_change_cutoff=rel_change_cutoff, pipeline_name="PCAWG")
    B_rel = prep_results(rel_proact, method="relative", key=key,
                         padj_cutoff=padj_cutoff, abs_fc_cutoff=abs_fc_cutoff,
                         rel_change_cutoff=rel_change_cutoff, pipeline_name="proActiv")

    abs_pcawg_keys   = set(A_abs["key"])
    abs_proactiv_keys= set(B_abs["key"])
    rel_pcawg_keys   = set(A_rel["key"])
    rel_proactiv_keys= set(B_rel["key"])

    # 3) SUM_ABS ∩ SUM_REL
    sum_abs_vs_sum_rel = _set_summary("SUM_ABS", sum_abs_keys, "SUM_REL", sum_rel_keys)

    # 4) SUM_ABS ∩ (each REL separately)
    sum_abs_vs_rel_pcawg    = _set_summary("SUM_ABS", sum_abs_keys, "REL_PCAWG", rel_pcawg_keys)
    sum_abs_vs_rel_proactiv = _set_summary("SUM_ABS", sum_abs_keys, "REL_proActiv", rel_proactiv_keys)

    # 5) SUM_REL ∩ (each ABS separately)
    sum_rel_vs_abs_pcawg    = _set_summary("SUM_REL", sum_rel_keys, "ABS_PCAWG", abs_pcawg_keys)
    sum_rel_vs_abs_proactiv = _set_summary("SUM_REL", sum_rel_keys, "ABS_proActiv", abs_proactiv_keys)

    # Consolidated counts table
    all_intersection_counts = pd.concat([
        sum_abs_vs_sum_rel,
        sum_abs_vs_rel_pcawg, sum_abs_vs_rel_proactiv,
        sum_rel_vs_abs_pcawg, sum_rel_vs_abs_proactiv
    ], ignore_index=True)

    return {
        # Your per-method pipeline comparisons
        "comp_abs": comp_abs, "summary_abs": summary_abs,
        "comp_rel": comp_rel, "summary_rel": summary_rel,

        # Intersection summaries as requested
        "sum_abs_vs_sum_rel": sum_abs_vs_sum_rel,
        "sum_abs_vs_rel_pcawg": sum_abs_vs_rel_pcawg,
        "sum_abs_vs_rel_proactiv": sum_abs_vs_rel_proactiv,
        "sum_rel_vs_abs_pcawg": sum_rel_vs_abs_pcawg,
        "sum_rel_vs_abs_proactiv": sum_rel_vs_abs_proactiv,

        # One consolidated view
        "all_intersection_counts": all_intersection_counts,

        # Raw key sets if you need to inspect the actual lists
        "sets": {
            "SUM_ABS_keys": sum_abs_keys,
            "SUM_REL_keys": sum_rel_keys,
            "ABS_PCAWG_keys": abs_pcawg_keys,
            "ABS_proActiv_keys": abs_proactiv_keys,
            "REL_PCAWG_keys": rel_pcawg_keys,
            "REL_proActiv_keys": rel_proactiv_keys,
            "ABS_and_REL_keys": (sum_abs_keys & sum_rel_keys),
        }
    }