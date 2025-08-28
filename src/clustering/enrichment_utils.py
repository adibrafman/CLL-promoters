import re
import pandas as pd
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri
from rpy2.robjects.conversion import localconverter
from rpy2.robjects.packages import importr
from rpy2.robjects.vectors import ListVector
from pathlib import Path
import numpy as np
from pathlib import Path
from scipy.sparse import coo_matrix

pandas2ri.activate()

# ---------------------------
# Utilities
# ---------------------------

def load_group_series(df: pd.DataFrame, sample_order: pd.Index) -> pd.Series:
    """
    Read a Sample,Cluster DataFrame and return a pandas Series aligned to the given sample order.
    Expected columns in DataFrame: 'Sample', 'Cluster'.
    """
    assert {"Sample", "Cluster"} <= set(df.columns), \
        "df_groups must contain columns: 'Sample' and 'Cluster'."
    groups = df.set_index("Sample")["Cluster"]
    missing = set(sample_order) - set(groups.index)
    if missing:
        raise ValueError(f"Samples missing in group CSV: {sorted(missing)[:10]} ...")
    return groups.loc[sample_order]


def sanitize_r_levels(groups: pd.Series) -> tuple[pd.Series, dict]:
    """
    Make group level names R-safe (replace non-alphanumeric with '_', prefix 'X' if starts with digit).
    Returns the sanitized Series and a mapping {original -> sanitized}.
    """
    def _safe(x: str) -> str:
        n = re.sub(r"[^0-9A-Za-z_]", "_", str(x))
        return f"X{n}" if re.match(r"^[0-9]", n) else n

    original = groups.astype(str)
    sanitized = original.map(_safe)
    mapping = dict(zip(original.unique(), sanitized.unique()))
    return sanitized, mapping


def ensure_limma_installed():
    """
    Ensure the 'limma' R package is available in the current R session.
    """
    utils = importr("utils")
    try:
        importr("limma")
    except Exception:
        utils.install_packages("limma")
        importr("limma")


# ---------------------------
# Core runner
# ---------------------------

def run_limma_scaled_external(
    scaled_df: pd.DataFrame,
    groups_df: pd.DataFrame,
    r_script_path: str,
    contrasts: list[str] | None = None,   # יישאר כאן אבל נתעלם ממנו
) -> dict:
    ensure_limma_installed()
    groups = load_group_series(groups_df, scaled_df.columns)
    groups_clean, level_map = sanitize_r_levels(groups)

    ro.r["source"](r_script_path)

    # ⬇️ קריאה לפונקציית ה-R החדשה (OVR בלבד)
    run_fn = ro.globalenv["run_de_limma_scaled_ovr"]

    with localconverter(ro.default_converter + pandas2ri.converter):
        X_r = pandas2ri.py2rpy(scaled_df)
        group_r = pandas2ri.py2rpy(groups_clean.astype("category"))

    # contrasts לא רלוונטי בפונקציה הזו
    res = run_fn(X_r, group_r, covars=ro.NULL)

    out: dict = {"pairwise": {}, "level_mapping": level_map}

    res_names = list(res.names)
    if "design_colnames" in res_names:
        out["design_columns"] = list(res.rx2("design_colnames"))
    else:
        with localconverter(ro.default_converter):
            design_r = res.rx2("design")
            out["design_columns"] = list(ro.r("colnames")(design_r))

    # אין top_global בגרסת OVR — נחזיר DataFrame ריק לתאימות
    empty_df = pd.DataFrame()
    out["top_global"] = empty_df

    # למפות results -> pairwise לתאימות עם שאר הקוד
    results = res.rx2("results")
    if isinstance(results, ListVector):
        names = [str(n) for n in list(results.names)]
        for i, nm in enumerate(names, start=1):
            out["pairwise"][nm] = pandas2ri.rpy2py(results.rx2(i))

    return out


def melt_pairwise_to_long(pairwise: dict) -> pd.DataFrame:
    """
    Combine all pairwise topTables into one long DataFrame with a 'contrast' column.
    """
    frames = []
    for name, df in pairwise.items():
        df2 = df.copy()
        df2.insert(0, "contrast", name)
        frames.append(df2)
    return pd.concat(frames, axis=0) if frames else pd.DataFrame()



def enriched_promoters_clusters(scaled_df, sample_clusters, script, adj_cutoff=0.05, fc_cutoff=0):
    res = run_limma_scaled_external(
        scaled_df=scaled_df,
        groups_df=sample_clusters,
        r_script_path=script,
        contrasts=None
    )
    orig2san = res["level_mapping"]
    san2orig = {v: k for k, v in orig2san.items()}

    enriched = {}
    for key, df in res["pairwise"].items():  
        k = key.split('-')[0]                
        pretty = san2orig.get(k, k)
        enriched[pretty] = (
            df.query(f"`adj.P.Val` <= {adj_cutoff} and logFC > {fc_cutoff}")
              .sort_values(["adj.P.Val", "logFC"], ascending=[True, False])
        )
    return enriched





def assert_exists(p: Path):
    if not p.exists():
        raise FileNotFoundError(f"File not found: {p}")
    return p.resolve()


# --- Compute BED coords around TSS respecting strand ---
def tss_window(row, up=200, dn=50):
    # In your ranges: width=1 and start=end=TSS
    tss = int(row["start"])
    if row["strand"] == "+":
        s = tss - up
        e = tss + dn
    else:
        s = tss - dn
        e = tss + up
    # BED is 0-based half-open; clip negative starts
    s = max(0, int(s))
    e = max(s+1, int(e))  # ensure at least length 1
    return pd.Series({"bed_start": s, "bed_end": e})


def compute_overlaps(bed_df):
    """
    Overlaps only within the same strand.
    Returns:
      edges: pairs with overlap + Jaccard
      per_prom: summary per promoter
    """
    out = []
    for (chrom, strand), g in bed_df.groupby(["seqnames", "strand"], sort=False):
        g = g.sort_values("bed_start").reset_index(drop=True)
        starts = g["bed_start"].to_numpy()
        ends   = g["bed_end"].to_numpy()
        ids    = g["promoterId"].astype(str).to_numpy()

        for i in range(len(g)):
            j = i + 1
            end_i   = ends[i]
            start_i = starts[i]
            id_i    = ids[i]
            len_i   = end_i - start_i

            while j < len(g) and starts[j] < end_i:
                ov = min(end_i, ends[j]) - max(start_i, starts[j])
                if ov > 0:
                    id_j  = ids[j]
                    if id_i != id_j:
                        len_j  = ends[j] - starts[j]
                        union  = len_i + len_j - ov
                        jacc   = ov / union if union > 0 else 0.0
                        a, b   = (id_i, id_j) if id_i < id_j else (id_j, id_i)
                        out.append((a, b, int(ov), len_i, len_j, float(jacc)))
                j += 1

    edges = pd.DataFrame(out, columns=["src","dst","overlap","len_a","len_b","jaccard"]).drop_duplicates(["src","dst"])
    per_prom = (edges.groupby("src", as_index=False)
                     .agg(n_overlaps=("dst","nunique"),
                          total_bp=("overlap","sum"),
                          max_jaccard=("jaccard","max"))
                     .rename(columns={"src":"promoterId"}))
    return edges, per_prom

def trim_upstream_strand(bed_df, min_len=1, max_passes=10):
    """
    Iteratively trim overlaps only on the same strand.
    '+' strand: upstream = earlier start → trim its end
    '-' strand: upstream = later start  → trim its start
    """
    bed = bed_df.copy()
    bed["bed_start"] = bed["bed_start"].astype(int)
    bed["bed_end"]   = bed["bed_end"].astype(int)
    bed = bed.sort_values(["seqnames", "bed_start", "bed_end"]).reset_index(drop=True)

    for _ in range(max_passes):
        changed = False
        # Process per chromosome and strand
        for (_, strand), g in bed.groupby(["seqnames", "strand"], sort=False):
            g = g.sort_values("bed_start")
            idx = g.index.to_numpy()
            for k in range(len(idx) - 1):
                i, j = idx[k], idx[k+1]
                si, ei = bed.at[i, "bed_start"], bed.at[i, "bed_end"]
                sj, ej = bed.at[j, "bed_start"], bed.at[j, "bed_end"]

                if sj >= ei:  # No overlap
                    continue

                if strand == "+":  # Upstream = i
                    new_end = min(ei, sj)
                    if new_end - si < min_len:
                        bed.drop(index=i, inplace=True)  # Remove if too short
                    else:
                        bed.at[i, "bed_end"] = new_end
                    changed = True

                else:  # strand == "-" → Upstream = j
                    new_start = max(sj, ei)
                    if ej - new_start < min_len:
                        bed.drop(index=j, inplace=True)  # Remove if too short
                    else:
                        bed.at[j, "bed_start"] = new_start
                    changed = True

        if not changed:
            break
        bed = bed.sort_values(["seqnames", "bed_start", "bed_end"]).reset_index(drop=True)

    return bed



def write_bed(ids, path):
    # ids = ids.join(ids.apply(tss_window, axis=1))

    # Make the index a column again
    ids = ids.reset_index().rename(columns={"index": "promoterId"})

    # Reorder columns for BED format
    bed_df = ids[["seqnames", "bed_start", "bed_end", "promoterId", "strand"]]

    # HOMER expects 0-based half-open
    bed_df.to_csv(path, sep="\t", header=False, index=False)