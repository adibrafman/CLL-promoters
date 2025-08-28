plot_volcano_rel_change <- function(
  ttest_df,
  rel_change_cutoff = 20,
  padj_cutoff = 0.1,
  top_n = 10,
  label_by = "promoterId",
  title = "Promoter Changes by Relative Activity (%)"
  ) {
  library(ggplot2)
  library(ggrepel)

  # set status based on relative change and adjusted p-value
  ttest_df$status <- "NS"
  ttest_df$status[ttest_df$padj < padj_cutoff & ttest_df$rel_change > rel_change_cutoff] <- "Up"
  ttest_df$status[ttest_df$padj < padj_cutoff & ttest_df$rel_change < -rel_change_cutoff] <- "Down"

  # labels for the most significant promoters
  top_promoters <- ttest_df[order(-abs(ttest_df$rel_change)), ][1:top_n, label_by]
  ttest_df$label <- ifelse(ttest_df[[label_by]] %in% top_promoters, ttest_df[[label_by]], "")

  # Plot the graph
  p <- ggplot(ttest_df, aes(x = rel_change, y = -log10(padj), color = status, label = label)) +
    geom_point(alpha = 0.6, size = 2.5) +
    scale_color_manual(values = c("Down" = "blue", "Up" = "red", "NS" = "gray")) +
    geom_vline(xintercept = c(-rel_change_cutoff, rel_change_cutoff), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "black") +
    geom_text_repel(max.overlaps = 15, size = 3.5) +
    labs(
      title = title,
      x = "Relative Change in Promoter Activity (%)",
      y = "-log10 Adjusted p-value",
      color = "Status"
    ) +
    theme_minimal(base_size = 14)

  print(p)
}
