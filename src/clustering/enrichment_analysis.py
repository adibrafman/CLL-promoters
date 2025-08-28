import parse_homer
import enrichment_utils as eu
import pandas as pd
import numpy as np
from pathlib import Path

def all_clusters_enrich_sig (base_dir, adj_cutoff = 0.05):
    base_dir = Path(base_dir)
    n_dirs = len([p for p in base_dir.iterdir() if p.is_dir() and p.name.endswith("_homer_out")])

    rows = []

    for i in range(1, n_dirs + 1):
        path = base_dir / f"{i}_homer_out" / "homer_out" / f"{i}_targets_vs_{i}_background_hg38_hg38"
        if path.exists():
            known, known_fam = parse_homer.parse_known(path)
            known_sig = known[(known["q-value (Benjamini)"] < adj_cutoff)].copy()

            if not known_sig.empty:
                known_sig["source"] = "known"
                known_sig["cluster"] = i
                rows.append(known_sig)

    all_hits = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    return all_hits


# Get a list of promoterIds
def get_sig_promoters(df, adj_p=0.05, logfc_pos=True):
    sig = df[df["adj.P.Val"] < adj_p].copy()
    if logfc_pos:
        sig = sig[sig["logFC"] > 0]
    return sig.index.tolist()


def build_overlap_matrix_percent(enriched_u, promoter_clusters_df, 
                                 adj_p=0.05, logfc_pos=True,
                                 denom="sig"):
    """
    denom:
      - "sig"  : percentage relative to the number of significant promoters of each sample-cluster 
                 (rows sum to ~100%)
      - "prom" : percentage relative to the number of promoters in each promoter-cluster 
                 (columns sum to ~100% if all sample-clusters are combined)
      - "union": percentage relative to the union of the two sets in the cell (Jaccard × 100)
    """
    # Ensure correct types
    promoter_clusters_df = promoter_clusters_df.copy()
    promoter_clusters_df["promoterId"] = promoter_clusters_df["promoterId"].astype(str)
    promoter_clusters_df["Cluster"]    = pd.to_numeric(promoter_clusters_df["Cluster"], errors="coerce").astype("Int64")

    sample_clusters = sorted(enriched_u.keys())
    promoter_clusters = sorted(promoter_clusters_df["Cluster"].dropna().unique().tolist())

    # Mapping: promoter_cluster -> set of promoters
    prom_cluster2set = {
        c: set(promoter_clusters_df.loc[promoter_clusters_df["Cluster"] == c, "promoterId"].astype(str))
        for c in promoter_clusters
    }

    # Mapping: sample_cluster -> set of significant promoters
    sample_cluster2sig = {}
    for sc in sample_clusters:
        sig_ids = set(get_sig_promoters(enriched_u[sc], adj_p=adj_p, logfc_pos=logfc_pos))
        sample_cluster2sig[sc] = sig_ids

    # Overlap counts and percentage matrices
    overlap_counts = pd.DataFrame(0, index=sample_clusters, columns=promoter_clusters, dtype=int)
    perc = pd.DataFrame(0.0, index=sample_clusters, columns=promoter_clusters, dtype=float)

    for sc in sample_clusters:
        S = sample_cluster2sig[sc]
        for pc in promoter_clusters:
            P = prom_cluster2set[pc]
            inter = S & P
            overlap_counts.loc[sc, pc] = len(inter)

            if denom == "sig":
                denom_val = len(S) if len(S) > 0 else np.nan
            elif denom == "prom":
                denom_val = len(P) if len(P) > 0 else np.nan
            elif denom == "union":
                union_val = len(S | P)
                denom_val = union_val if union_val > 0 else np.nan
            else:
                raise ValueError("denom must be one of: 'sig', 'prom', 'union'.")

            perc.loc[sc, pc] = (100.0 * len(inter) / denom_val) if denom_val and not np.isnan(denom_val) else 0.0

    return overlap_counts, perc