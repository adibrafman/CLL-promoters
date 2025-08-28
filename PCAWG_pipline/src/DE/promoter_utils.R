calc_rel_promoter_activity <- function(mapping_path, expr) {
  # 1. Load and sanitize promoter-to-gene mapping
  prom_map <- read.csv(mapping_path, stringsAsFactors = FALSE)[, c("promoterId", "geneId")]
  colnames(prom_map) <- c("promoterID", "geneID")
  
  # Keep only promoters that exist in the expression matrix
  prom_map <- prom_map[prom_map$promoterID %in% rownames(expr), ]
  
  # Check for promoterID duplicates with different geneIDs
  dups <- prom_map$promoterID[duplicated(prom_map$promoterID)]
  if (length(dups) > 0) {
    # allow duplicates only if they all map to the same gene
    bad <- vapply(dups, function(pid) {
      length(unique(prom_map$geneID[prom_map$promoterID == pid])) > 1
    }, logical(1))
    if (any(bad)) {
      stop("Some promoterIDs map to multiple different geneIDs:\n",
           paste(dups[bad], collapse = ", "))
    }
    # otherwise keep a single line per promoter
    prom_map <- prom_map[!duplicated(prom_map$promoterID), ]
  }
  
  # Sanity check
  stopifnot(all(prom_map$promoterID %in% rownames(expr)))
  
  # 2. Match row order to expr
  prom_map <- prom_map[match(rownames(expr), prom_map$promoterID), ]
  stopifnot(all(rownames(expr) == prom_map$promoterID))
  
  # 3. Convert to linear counts and filter zero promoters
  lin_counts <- pmax(2^expr - 1, 0)
  keep <- rowSums(lin_counts) > 0
  lin_counts <- lin_counts[keep, ]
  expr       <- expr[keep, ]
  prom_map   <- prom_map[keep, ]
  
  # 4. Calculate relative promoter activity
  gene_totals <- rowsum(lin_counts, group = prom_map$geneID)  # genes × samples
  gene_totals_expanded <- gene_totals[prom_map$geneID, ]      # same rows as promoters
  
  rel_activity <- lin_counts / (gene_totals_expanded + 1)  # avoid division by zero
  
  return(rel_activity)
}




run_de_rel_analysis <- function(
  expr_path,
  metadata_path,
  output_path,
  group_col = "ighv_mut",
  sample_col = "participant_id",
  valid_groups = c("unmutated", "mutated"),
  rel_change_cutoff = 20,
  padj_cutoff = 0.1,
  prom_map = NULL  # optional named vector: names = promoterId, values = geneId
) {
  # Load required libraries
  library(dplyr)

  # Read expression data and metadata
  expr_data <- read.csv(expr_path, row.names = 1)
  metadata <- read.csv(metadata_path, sep = "\t")

  cat("Loaded expression matrix with", nrow(expr_data), "promoters and", ncol(expr_data), "samples\n")
  cat("Loaded metadata with", nrow(metadata), "rows\n")

  # Prepare sample IDs
  meta_ids <- trimws(metadata[[sample_col]])
  expr_ids <- colnames(expr_data)


  # Auto-detect and normalize sample ID delimiters
  if (any(grepl("\\.", expr_ids)) && any(grepl("-", meta_ids))) {
    cat("Normalizing sample IDs: converting '-' in metadata to '.' to match expression data\n")
    meta_ids <- gsub("-", ".", meta_ids)
  } else if (any(grepl("-", expr_ids)) && any(grepl("\\.", meta_ids))) {
    cat("Normalizing sample IDs: converting '.' in metadata to '-' to match expression data\n")
    meta_ids <- gsub("\\.", "-", meta_ids)
  }

  # Apply cleaned IDs into metadata
  metadata[[sample_col]] <- meta_ids


  # Clean metadata and filter by valid group and presence in expression data
  metadata_clean <- metadata %>%
    mutate(
      !!group_col := tolower(trimws(.data[[group_col]]))
    ) %>%
    filter(
      .data[[group_col]] %in% valid_groups,
      .data[[sample_col]] %in% colnames(expr_data)
    )

  cat("After filtering: ", nrow(metadata_clean), "valid participants\n")
  cat("Group counts:\n")
  print(table(metadata_clean[[group_col]]))

  # Set samples and condition vector
  samples <- metadata_clean[[sample_col]]
  expr_filtered <- expr_data[, samples]
  condition <- factor(metadata_clean[[group_col]], levels = valid_groups)
  names(condition) <- samples

  # Split sample names by group
  group1 <- samples[condition == valid_groups[1]]
  group2 <- samples[condition == valid_groups[2]]

  cat("Group sizes: ", valid_groups[1], "=", length(group1), ",", valid_groups[2], "=", length(group2), "\n")

  # Run t-test and compute relative change for each promoter
ttest_results <- apply(expr_filtered, 1, function(row) {
  x <- row[group1]
  y <- row[group2]

  if (length(na.omit(x)) >= 2 & length(na.omit(y)) >= 2) {
    # avoid explosion of t-test
    result <- tryCatch({
      if (sd(x, na.rm = TRUE) == 0 || sd(y, na.rm = TRUE) == 0) {
        return(data.frame(rel_change = NA, pval = NA))
      }

      mean_x <- mean(x, na.rm = TRUE)
      mean_y <- mean(y, na.rm = TRUE)
      rel_change <- 100 * (mean_x - mean_y) / ((mean_x + mean_y) / 2)
      res <- t.test(x, y)

      data.frame(rel_change = rel_change, pval = res$p.value)
    }, error = function(e) {
      # in case of error - return NULL
      return(data.frame(rel_change = NA, pval = NA))
    })

    return(result)
  } else {
    return(data.frame(rel_change = NA, pval = NA))
  }
})

  # Format results
  ttest_df <- do.call(rbind, ttest_results)
  ttest_df$padj <- p.adjust(ttest_df$pval, method = "BH")
  ttest_df$promoterId <- rownames(ttest_df)

  if (!is.null(prom_map)) {
    ttest_df$geneId <- prom_map[ttest_df$promoterId]
  }

  # Debug summaries
  cat("P-value summary:\n")
  print(summary(ttest_df$pval))
  cat("Relative change summary:\n")
  print(summary(ttest_df$rel_change))

  # Filter significant results
  sig <- subset(ttest_df, padj < padj_cutoff & abs(rel_change) > rel_change_cutoff)

  cat("Significant promoters (t-test, relative % change):", nrow(sig), "\n")

  # Export
  write.csv(sig, file = output_path, row.names = TRUE)

  return(list(
  sig = sig,
  full = ttest_df
  ))
}

run_de_ttest_analysis <- function(
  expr_path,
  metadata_path,
  group_col = "ighv_mut",
  sample_col = "participant_id",
  valid_groups = c("unmutated", "mutated"),
  group_levels = c("unmutated", "mutated"),
  logfc_cutoff = 1,
  padj_cutoff = 0.05,
  eps = 1e-6,
  prom_map = NULL  # named vector: names = promoterId, values = geneId
) {

  # Load required libraries
  library(dplyr)

  # Read expression data and metadata
  expr_data <- read.csv(expr_path, row.names = 1)
  metadata <- read.csv(metadata_path, sep = "\t")

  cat("Loaded expression matrix with", nrow(expr_data), "promoters and", ncol(expr_data), "samples\n")
  cat("Loaded metadata with", nrow(metadata), "rows\n")

  # Prepare sample IDs
  meta_ids <- trimws(metadata[[sample_col]])
  expr_ids <- colnames(expr_data)

  # Auto-detect and normalize sample ID delimiters
  if (any(grepl("\\.", expr_ids)) && any(grepl("-", meta_ids))) {
    cat("Normalizing sample IDs: converting '-' in metadata to '.' to match expression data\n")
    meta_ids <- gsub("-", ".", meta_ids)
  } else if (any(grepl("-", expr_ids)) && any(grepl("\\.", meta_ids))) {
    cat("Normalizing sample IDs: converting '.' in metadata to '-' to match expression data\n")
    meta_ids <- gsub("\\.", "-", meta_ids)
  }

  # Apply cleaned IDs into metadata
  metadata[[sample_col]] <- meta_ids

  # Clean metadata and filter by valid group and presence in expression data
  metadata_clean <- metadata %>%
    mutate(!!group_col := tolower(trimws(.data[[group_col]]))) %>%
    filter(
      .data[[group_col]] %in% valid_groups,
      .data[[sample_col]] %in% colnames(expr_data)
    )

  cat("After filtering: ", nrow(metadata_clean), "valid participants\n")
  cat("Group counts:\n")
  print(table(metadata_clean[[group_col]]))

  # Set samples and condition vector
  samples <- metadata_clean[[sample_col]]
  expr_filtered <- expr_data[, samples, drop = FALSE]
  condition <- factor(metadata_clean[[group_col]], levels = valid_groups)
  names(condition) <- samples

  # Split sample names by group
  group1 <- samples[condition == valid_groups[1]]  # unmutated
  group2 <- samples[condition == valid_groups[2]]  # mutated

  cat("Group sizes: ", valid_groups[1], "=", length(group1), ",", valid_groups[2], "=", length(group2), "\n")

  # Run t-test and compute logFC for each promoter
  ttest_results <- apply(expr_filtered, 1, function(row) {
    x <- row[group1]
    y <- row[group2]

    if (length(na.omit(x)) >= 2 & length(na.omit(y)) >= 2) {
      # avoid explosion of t-test
      result <- tryCatch({
        if (sd(x, na.rm = TRUE) == 0 || sd(y, na.rm = TRUE) == 0) {
          return(data.frame(logFC = NA_real_, pval = NA_real_))
        }

        logFC <- log2(mean(x, na.rm = TRUE) + eps) - log2(mean(y, na.rm = TRUE) + eps)
        res <- t.test(x, y)

        data.frame(logFC = logFC, pval = res$p.value)
      }, error = function(e) {
        return(data.frame(logFC = NA_real_, pval = NA_real_))
      })

      return(result)
    } else {
      return(data.frame(logFC = NA_real_, pval = NA_real_))
    }
  })

  # Format results
  ttest_df <- do.call(rbind, ttest_results)
  ttest_df$padj <- p.adjust(ttest_df$pval, method = "BH")
  ttest_df$promoterId <- rownames(ttest_df)

  if (!is.null(prom_map)) {
    ttest_df$geneId <- prom_map[ttest_df$promoterId]
  }

  # Filter significant results
  sig <- subset(ttest_df, padj < padj_cutoff & abs(logFC) > logfc_cutoff)

  cat("Significant promoters (log2FC & BH p-adj):", nrow(sig), "\n")
  cat(sprintf("Orientation note: logFC > 0 => higher in '%s'; logFC < 0 => higher in '%s'\n",
              valid_groups[1], valid_groups[2]))

  return(list(
    full = ttest_df,
    sig = sig
  ))
}




#' Differential analysis for standardized (z-scored) data with >2 groups
#'
#' @param X            Numeric matrix, rows = features (e.g., promoters), cols = samples.
#'                     Assumes you've already standardized per feature (mean≈0, sd≈1).
#' @param group        Vector/factor of group labels, length == ncol(X).
#' @param covars       Optional data.frame of additional covariates (per sample). Columns will be added to the design.
#' @param contrasts    Either:
#'                      - "all-pairs" (default): every pairwise contrast among groups
#'                      - character vector of contrast formulas (e.g., c("B-A","C-A","C-B"))
#'                      - NULL to skip pairwise testing and only run the global test
#' @param adjust.method Multiple testing correction (default "BH").
#' @param robust       Use robust eBayes? (default TRUE)
#' @param trend        Trend moderation? For z-scored data usually FALSE. (default FALSE)
#' @param sort.by      Field to sort by in topTable (default "P")
#' @param number       Number of rows to return per contrast (default Inf)
#'
#' @return A list:
#'   - design, fit, fit_ebayes
#'   - top_global: data.frame of global F-test per feature
#'   - pairwise: named list of data.frames for each contrast (if requested)
#'   - contrast.matrix (if applicable)
run_de_limma_scaled <- function(
  X,
  group,
  covars = NULL,
  contrasts = "all-pairs",
  adjust.method = "BH",
  robust = TRUE,
  trend = FALSE,
  sort.by = "P",
  number = Inf
) {
  library(limma)

  # Basic checks
  stopifnot(is.matrix(X) || is.data.frame(X))
  X <- as.matrix(X)
  if (is.null(colnames(X))) colnames(X) <- paste0("S", seq_len(ncol(X)))
  if (is.null(rownames(X))) rownames(X) <- paste0("F", seq_len(nrow(X)))
  if (length(group) != ncol(X)) {
    stop("length(group) must equal ncol(X).")
  }

  # Ensure factor with clean levels
  group <- factor(group)
  if (nlevels(group) < 2) stop("Need at least 2 groups.")
  # Build design: no intercept for direct group means; add covariates if provided
  if (!is.null(covars)) {
    if (nrow(covars) != ncol(X)) stop("nrow(covars) must equal ncol(X).")
    design <- model.matrix(~ 0 + group + ., data = cbind(data.frame(group=group), covars))
    # Clean column names
    colnames(design) <- make.names(colnames(design))
  } else {
    design <- model.matrix(~ 0 + group)
    colnames(design) <- levels(group)
  }


  # Fit linear model
  fit <- lmFit(X, design)

  # Global F-test (any difference among group coefficients)
  # If covariates exist, test only the group coefficients
  grp_cols <- which(colnames(design) %in% levels(group))

  if (length(grp_cols) == 0) {
    # Fallback: if names aren't prefixed, assume the pure no-intercept group columns
    grp_cols <- which(colnames(design) %in% levels(group))
  }
  fit_ebayes <- eBayes(fit, robust = robust, trend = trend)
  top_global <- topTable(fit_ebayes, coef = grp_cols, number = number, sort.by = "F",
                       adjust.method = adjust.method)

  # Build pairwise contrasts (optional)
  contrast.matrix <- NULL
  pairwise_results <- NULL

  if (!is.null(contrasts)) {
    if (is.character(contrasts) && length(contrasts) == 1 && contrasts == "all-pairs") {
      glev <- levels(group)
      if (length(glev) < 2) stop("Not enough groups for pairwise contrasts.")
      # All pairwise combinations: B-A, C-A, C-B, etc.
      con_str <- apply(combn(glev, 2), 2, function(v) paste0(v[2], "-", v[1]))
    } else if (is.character(contrasts)) {
      con_str <- contrasts
    } else {
      stop("`contrasts` must be NULL, 'all-pairs', or a character vector of contrast formulas.")
    }

    contrast.matrix <- makeContrasts(contrasts = con_str, levels = design)
    fit2 <- contrasts.fit(fit, contrast.matrix)
    fit2 <- eBayes(fit2, robust = robust, trend = trend)

    pairwise_results <- lapply(colnames(contrast.matrix), function(cc) {
      topTable(fit2, coef = cc, number = number, sort.by = sort.by, adjust.method = adjust.method)
    })
    names(pairwise_results) <- colnames(contrast.matrix)
  }

  out <- list(
    design = design,
    fit = fit,
    fit_ebayes = fit_ebayes,
    top_global = top_global,
    pairwise = pairwise_results,
    contrast.matrix = contrast.matrix,
    design_colnames = colnames(design)
  )

  class(out) <- c("limma_de_scaled", class(out))
  return(out)
}

# Helper for string concatenation
`%+%` <- function(a, b) paste0(a, b)
