import numpy as np, pandas as pd, matplotlib.pyplot as plt

def aggregate_best_per_tf(homer_all):
    d = homer_all.copy()
    d = d.dropna(subset=["TF","q-value (Benjamini)"])
    d = d[d["q-value (Benjamini)"] > 0]
    d["neglog10q"] = -np.log10(d["q-value (Benjamini)"])
    
    # best (min p) for each TF and direction
    best = (d.sort_values("q-value (Benjamini)")
              .groupby(["TF","comparison"], as_index=False)
              .agg(q_min=("q-value (Benjamini)","min"),
                   neglog10q_best=("neglog10q","max"),
                   n_motifs=("q-value (Benjamini)","size")))
    return best

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def plot_dumbbell(best, topn=20, figsize=(10, 8), fdr_cutoff=0.1):
    """
    Dumbbell plot of TF motif enrichment by FDR.
    Shows -log10(q) on x-axis and marks FDR cutoff.
    """

    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt

    best["neglog10q"] = -np.log10(best["q-value (Benjamini)"])
    # Rank TFs by max -log10(q) across comparisons
    tf_rank = (
        best.pivot_table(index="TF", columns="comparison", values="neglog10q", aggfunc="max")
            .fillna(0)
            .assign(rank=lambda x: x.max(axis=1))
            .sort_values("rank", ascending=False)
            .head(topn)
            .index.tolist()
    )

    sub = best[best["TF"].isin(tf_rank)].copy()
    sub["TF"] = pd.Categorical(sub["TF"], categories=tf_rank, ordered=True)

    m = sub.pivot_table(index="TF", columns="comparison", values="neglog10q", aggfunc="max").reindex(tf_rank)

    fig, ax = plt.subplots(figsize=figsize)

    # Dumbbell lines (gray)
    for i, tf in enumerate(tf_rank):
        x1 = m.loc[tf, "MCLL_up"] if "MCLL_up" in m.columns else np.nan
        x2 = m.loc[tf, "UCLL_up"] if "UCLL_up" in m.columns else np.nan
        ax.plot([x1, x2], [i, i], lw=1, color="#999999", alpha=0.7)

    # Points
    ax.scatter(m.get("MCLL_up", pd.Series(index=tf_rank)), range(len(tf_rank)),
               s=60, marker="o", label="MCLL_up", color="tab:blue", alpha=0.9)
    ax.scatter(m.get("UCLL_up", pd.Series(index=tf_rank)), range(len(tf_rank)),
               s=60, marker="^", label="UCLL_up", color="tab:orange", alpha=0.9)

    # Mark FDR cutoff (q=0.1 → -log10=1)
    cutoff_line = -np.log10(fdr_cutoff)
    ax.axvline(cutoff_line, color="red", linestyle="--", lw=1)
    ax.text(cutoff_line-0.05, len(tf_rank) / 2, f"FDR ≤ {fdr_cutoff}",
            va="center", ha="left", fontsize=9, color="red", rotation=90)

    # Axis/labels
    ax.set_yticks(range(len(tf_rank)))
    ax.set_yticklabels(tf_rank)
    ax.set_xlabel(r"$-\log_{10}(q)$")
    ax.set_title(f"TF motif enrichment by FDR (Top {topn} by max −log10(q))")
    ax.legend(frameon=False, loc="upper right")
    plt.tight_layout()
    plt.show()


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def plot_swarm(
    homer_all: pd.DataFrame,
    topn: int = 20,
    select_by: str = "p",          # "p" או "q": לפי מה לבחור את ה-TopN Families
    seed: int = 42,
    figsize=(12, 6),
    min_neglog10: float = 0.0,     # סף תצוגה על ציר ה-y
    fdr_alpha: float = 0.1,        # סף FDR לקווים ולתיוג "significant"
    qcol: str = "q-value (Benjamini)",
    annotate: str | None = "significant",   # None | "significant" | "topk"
    annotate_topk: int = 1,        # רלוונטי כש-annotate="topk": כמה נקודות לכל Family
    max_labels: int = 80,          # הגבלת תוויות כדי לא להציף
):
    """
    מצייר swarm של Families לפי -log10(p), ומציג q-values:
      - קווי סף FDR לכל comparison.
      - תוויות q על נקודות לפי annotate.
    מאפשר לבחור את TopN Families לפי p או לפי q.

    homer_all חייב לכלול: 'Family','comparison','source','neglog10p','P-value', qcol
    """

    rng = np.random.default_rng(seed)
    d = homer_all.copy()

    # שמירה על עמודות נדרשות
    required = {"Family", "comparison", "source", "neglog10p", "P-value", qcol}
    missing = required - set(d.columns)
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    # סינון בסיסי
    d = d.dropna(subset=["Family", "neglog10p", "P-value", qcol])
    d = d[d["P-value"] > 0]

    # בחירת TopN Families
    if select_by.lower() == "q":
        fam_rank = (d.groupby("Family", as_index=False)[qcol]
                      .min()
                      .sort_values(qcol, na_position="last")
                      .head(topn)["Family"].tolist())
    else:  # "p" (ברירת מחדל)
        fam_rank = (d.groupby("Family", as_index=False)["P-value"]
                      .min()
                      .sort_values("P-value")
                      .head(topn)["Family"].tolist())

    use = d[d["Family"].isin(fam_rank)].copy()
    if min_neglog10 > 0:
        use = use[use["neglog10p"] >= min_neglog10]

    # סדר יציב על ציר ה-X
    use["Family"] = pd.Categorical(use["Family"], categories=fam_rank, ordered=True)

    # מיפויי אסתטיקה (אפשר להרחיב לפי הצורך)
    comp2offset = {"MCLL_up": -0.15, "UCLL_up": +0.15}
    comp2color  = {"MCLL_up": "tab:orange", "UCLL_up": "tab:blue"}
    src2marker  = {"known": "o", "denovo": "^"}

    def _offset_for(comp): return comp2offset.get(comp, 0.0)
    def _color_for(comp):  return comp2color.get(comp, "gray")

    fig, ax = plt.subplots(figsize=figsize)

    # ציור נקודות עם jitter
    for comp, subc in use.groupby("comparison"):
        x_codes = subc["Family"].cat.codes.values.astype(float)
        xs = x_codes + _offset_for(comp) + rng.normal(0, 0.03, size=len(subc))

        # נשמור את x לתיוגים בהמשך
        subc = subc.assign(_x=xs)
        # ציור לפי מקור המוטיב
        for src in ["known", "denovo"]:
            mask = (subc["source"] == src)
            if mask.any():
                ax.scatter(
                    subc.loc[mask, "_x"].values,
                    subc.loc[mask, "neglog10p"].values,
                    s=28, alpha=0.85,
                    marker=src2marker.get(src, "o"),
                    color=_color_for(comp),
                    label=f"{comp} · {src}"
                )
        use.loc[subc.index, "_x"] = subc["_x"].values

    for comp, sub in d.groupby("comparison"):
        passed = sub[sub[qcol] <= fdr_alpha]
        if len(passed) == 0:
            continue
        y_thresh = (-np.log10(passed["P-value"])).min()  # שקול ל-min neglog10p בקרב q<=alpha
        ax.axhline(y_thresh, ls="--", lw=1, alpha=0.7, color=_color_for("basic"))
        ax.text(
            len(fam_rank) - 0.5, y_thresh + 0.1,
            f"BH {fdr_alpha:g}",
            ha="right", va="bottom", fontsize=9, alpha=0.9,
            color=_color_for("basic")
        )

    # === תיוג q-values על נקודות ===
    labels_added = 0
    if annotate is not None and not use.empty:
        to_annot = pd.DataFrame()
        if annotate == "significant":
            to_annot = use[use[qcol] <= fdr_alpha].copy()
        elif annotate == "topk":
            # לכל Family ניקח k נקודות הכי מובהקות לפי P-value
            to_annot = (use.sort_values(["Family", "P-value"])
                            .groupby("Family", as_index=False, group_keys=False)
                            .head(annotate_topk)
                            .copy())
        else:
            raise ValueError("annotate must be None, 'significant', or 'topk'.")

        # הגבלת כמות תוויות כדי לא להציף
        if len(to_annot) > max_labels:
            to_annot = to_annot.nsmallest(max_labels, columns="P-value").copy()

        for _, row in to_annot.iterrows():
            ax.annotate(
                f"q={row[qcol]:.2g}",
                xy=(row["_x"], row["neglog10p"]),
                xytext=(2, 4), textcoords="offset points",
                fontsize=8, alpha=0.9, color="black"
            )
            labels_added += 1

    # צירים ולג'נד
    ax.set_xticks(range(len(fam_rank)))
    ax.set_xticklabels(fam_rank, rotation=45, ha="right")
    ax.set_ylabel(r"$-\log_{10}(p)$")
    top_by = "q" if select_by.lower()=="q" else "p"
    ax.set_title(f"Motif families (Top {topn} by {top_by})"
                 + (f" (labeled={labels_added})" if labels_added else ""))

    # דה-דופ ללג'נד
    h, l = ax.get_legend_handles_labels()
    uniq = dict(zip(l, h))
    ax.legend(uniq.values(), uniq.keys(), frameon=False, ncol=2, loc="upper right")

    plt.tight_layout()
    plt.show()



import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def plot_tf_enrichment_matrix(
    df,
    subtype,
    clusters=None,
    known_only=True,
    q_thresh=0.10,
    p_thresh=1e-5,
    top_per_cluster=30,
    max_tfs=40,
    sort_by="q",
    col_spacing=1.0,      # Controls spacing between clusters
    cmap=plt.cm.tab20     # Colormap for assigning different colors to TFs
):
    CLS_COL = "cluster"
    SRC_COL = "source"
    TF_COL  = "TF"
    Q_COL   = "q-value (Benjamini)"
    P_COL   = "P-value"

    d = df.copy()

    # Filter to "known" motifs only (if source column exists)
    if known_only and SRC_COL in d.columns:
        d = d[d[SRC_COL].astype(str).str.lower().eq("known")]

    # Ensure numeric values for q and p
    for c in [Q_COL, P_COL]:
        if c in d.columns:
            d[c] = pd.to_numeric(d[c], errors="coerce")

    # Determine cluster order if not provided
    if clusters is None:
        clusters = sorted(pd.to_numeric(d[CLS_COL], errors="coerce").dropna().astype(int).unique().tolist())

    # Significance filtering
    has_q = Q_COL in d.columns
    mask_q = d[Q_COL] < q_thresh if has_q else False
    mask_p = d[P_COL] <= p_thresh if P_COL in d.columns else False
    d = d[mask_q | mask_p].copy()

    # Compute enrichment score = −log10(q) or −log10(p)
    def _neglog10(x): 
        with np.errstate(divide="ignore"):
            return -np.log10(x)
    if has_q and d[Q_COL].notna().any():
        d["score"] = _neglog10(d[Q_COL])
        if P_COL in d.columns:
            d.loc[d["score"].isna(), "score"] = _neglog10(d.loc[d["score"].isna(), P_COL])
    else:
        d["score"] = _neglog10(d[P_COL])

    # Select top TFs per cluster
    selected_tfs = []
    for c in clusters:
        sub = d[d[CLS_COL] == c].copy()
        if sub.empty:
            continue
        if sort_by == "p":
            sub = sub.sort_values(P_COL, ascending=True)
        else:
            sub = sub.sort_values("score", ascending=False)
        selected_tfs.extend(sub[TF_COL].astype(str).head(top_per_cluster).tolist())
    tf_order = pd.Index(pd.unique(selected_tfs)).tolist()
    if max_tfs and len(tf_order) > max_tfs:
        tf_order = tf_order[:max_tfs]

    # Build matrix: TF (rows) × Cluster (columns), values = score
    mat = (
        d[d[TF_COL].astype(str).isin(tf_order) & d[CLS_COL].isin(clusters)]
        .pivot_table(index=TF_COL, columns=CLS_COL, values="score", aggfunc="max")
        .reindex(index=tf_order, columns=clusters)
        .fillna(0.0)
    )

    # Remove clusters with no TFs (all zero)
    mat = mat.loc[:, (mat > 0).any(axis=0)]

    # Order TFs by maximum score
    tf_sorted = mat.assign(_max=mat.max(axis=1)).sort_values("_max", ascending=False).drop(columns="_max").index
    mat = mat.loc[tf_sorted]

    # Assign a unique color to each TF
    colors = {tf: cmap(i % cmap.N) for i, tf in enumerate(mat.index)}

    # Plotting
    n_tf, n_cls = mat.shape
    h = max(4, 0.35*n_tf)
    w = max(6, col_spacing*n_cls)
    plt.figure(figsize=(w, h))

    vmax = mat.to_numpy().max() if np.isfinite(mat.to_numpy()).any() else 1.0

    for i, tf in enumerate(mat.index):
        for j, cl in enumerate(mat.columns):
            score = mat.iloc[i, j]
            if score > 0:
                plt.scatter(j*col_spacing, i, 
                            s=(score/vmax)*300,   # size proportional to score
                            color=colors[tf], 
                            alpha=0.8, edgecolor="k", linewidth=0.3)

    # Axis formatting
    plt.xticks([j*col_spacing for j in range(n_cls)], mat.columns, rotation=0)
    plt.yticks(range(n_tf), mat.index)
    plt.xlabel("Cluster")
    plt.ylabel("TF")
    plt.title(f"{subtype} | TF motif enrichment across clusters (size ∝ −log10(q))")
    plt.grid(axis="x", alpha=0.2)
    plt.gca().invert_yaxis()
    plt.tight_layout()
    plt.show()

    # return mat


def plot_overlap_heatmap(perc_df, title=None, cmap="viridis", annotate=True):
    """Draws a heatmap of overlap percentages (rows = sample clusters, columns = promoter clusters)."""
    data = perc_df.values
    fig_h = max(4, 0.5 * perc_df.shape[0])
    fig_w = max(6, 0.6 * perc_df.shape[1])
    plt.figure(figsize=(fig_w, fig_h))

    im = plt.imshow(data, aspect="auto", interpolation="nearest", cmap=cmap)
    plt.colorbar(im, label="% overlap")

    plt.xticks(np.arange(perc_df.shape[1]), perc_df.columns.tolist(), rotation=0)
    plt.yticks(np.arange(perc_df.shape[0]), perc_df.index.tolist())
    plt.xlabel("Promoter clusters")
    plt.ylabel("Sample clusters")
    if title:
        plt.title(title)

    if annotate:
        for i in range(perc_df.shape[0]):
            for j in range(perc_df.shape[1]):
                val = perc_df.iloc[i, j]
                plt.text(j, i, f"{val:.1f}%", ha="center", va="center",
                         fontsize=9, 
                         color="white" if val > perc_df.values.max()/2 else "black")

    plt.tight_layout()
    plt.show()