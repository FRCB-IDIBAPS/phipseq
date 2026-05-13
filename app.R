options(shiny.maxRequestSize = 2000 * 1024^2)

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(DT)
  library(dplyr)
  library(tibble)
  library(SummarizedExperiment)
  library(PhIPData)
  library(edgeR)
  library(matrixStats)
  library(ggplot2)
  library(ggpointdensity)
  library(ggrepel)
  library(tidyr)
  library(sva)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(gridExtra)
  library(cowplot)
  library(scales)
  library(plotly)
})

# ── UI helpers ─────────────────────────────────────────────────────────────────

step_nav_item <- function(num, label, state) {
  cls <- paste("step-item", paste0("step-", state))
  ico <- switch(state,
    current = icon("circle-dot",   class = "step-icon"),
    done    = icon("circle-check", class = "step-icon"),
    locked  = icon("circle",       class = "step-icon")
  )
  tags$div(class = cls, ico, tags$span(class = "step-label", paste0(num, ". ", label)))
}

val_card <- function(state, title, detail) {
  cls <- paste("val-card", paste0("val-", state))
  ico <- switch(state,
    ok   = icon("circle-check",        class = "val-icon"),
    warn = icon("triangle-exclamation",class = "val-icon"),
    miss = icon("circle-xmark",        class = "val-icon")
  )
  tags$div(class = cls, ico,
    tags$div(tags$div(class = "val-title",  title),
             tags$div(class = "val-detail", detail))
  )
}

compact_dt <- function(df, pageLen = 8) {
  datatable(df, rownames = FALSE, class = "compact stripe hover",
            options = list(pageLength = pageLen, scrollX = TRUE,
                           dom = "tip", ordering = FALSE))
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ── Auto-detection helpers ─────────────────────────────────────────────────────

detect_group_col <- function(df) {
  if (is.null(df)) return(NULL)
  cols_l <- tolower(names(df))
  idx <- which(cols_l == "group")
  if (length(idx)) return(names(df)[idx[1]])
  idx <- grep("^sampletype$|^sample_type$|^sample_group$", cols_l)
  if (length(idx)) return(names(df)[idx[1]])
  for (col in names(df)) {
    vals <- unique(tolower(as.character(df[[col]])))
    if (length(vals) <= 8 &&
        (any(vals %in% c("trt","treatment","treated")) ||
         any(vals %in% c("ctrl","control","input")))) return(col)
  }
  names(df)[1]
}

detect_group_vals <- function(df, col) {
  actual <- unique(as.character(df[[col]]))
  lower  <- tolower(actual)
  find   <- function(pats) {
    idx <- which(lower %in% pats)
    if (!length(idx)) idx <- which(grepl(paste(pats, collapse = "|"), lower))
    if (length(idx)) actual[idx[1]] else actual[1]
  }
  list(
    trt   = find(c("trt","treatment","treated","serum")),
    ctrl  = find(c("ctrl","control","input","lib","library")),
    beads = find(c("beads","bead","mock","negative","neg"))
  )
}

detect_rep_col <- function(df, group_col, trt_val) {
  if (is.null(df) || is.null(group_col)) return(NULL)
  trt_df <- df[as.character(df[[group_col]]) == trt_val, , drop = FALSE]
  if (nrow(trt_df) < 2) return(names(df)[1])
  cols_l <- tolower(gsub("[^a-z0-9]", "_", names(df)))
  pats   <- c("technical_replicate_id","replicate_id","rep_id","^id$","ptid")
  for (pat in pats) {
    idx <- grep(pat, cols_l)
    for (i in idx) {
      col <- names(df)[i]
      if (col == group_col) next
      tab <- table(trt_df[[col]])
      if (any(tab > 1) && length(tab) < nrow(trt_df)) return(col)
    }
  }
  for (col in setdiff(names(df), group_col)) {
    tab <- table(trt_df[[col]])
    if (any(tab > 1) && length(tab) < nrow(trt_df)) return(col)
  }
  names(df)[1]
}

# ── Processing helpers ─────────────────────────────────────────────────────────

# Align uploaded sample metadata rownames to the counts matrix colnames.
# Strategy:
#   1. Find a column whose values are all unique AND all present in counts_cn
#      → use those values as rownames, reindex to counts_cn order (NA for gaps)
#   2. Fallback if same size: assign counts_cn directly (order-based)
#   3. Return NULL if alignment is impossible
align_sample_meta <- function(df, counts_cn) {
  if (is.null(df)) return(NULL)
  if (all(rownames(df) %in% counts_cn) && length(rownames(df)) == length(counts_cn))
    return(df[counts_cn, , drop = FALSE])   # already aligned, just reorder

  for (col in names(df)) {
    vals <- as.character(df[[col]])
    if (length(unique(vals)) == nrow(df) && all(vals %in% counts_cn)) {
      rownames(df) <- vals
      # Reindex: NA rows inserted for any counts sample absent from the upload
      idx    <- match(counts_cn, rownames(df))
      result <- df[idx, , drop = FALSE]
      rownames(result) <- counts_cn
      return(result)
    }
  }
  # Fallback: same number of rows → assume same order as counts
  if (nrow(df) == length(counts_cn)) {
    rownames(df) <- counts_cn
    return(df)
  }
  NULL   # cannot align
}


collapse_trt_replicates <- function(counts, sm, group_col, trt_val, rep_col,
                                     method = "sum") {
  trt_mask  <- as.character(sm[[group_col]]) == trt_val
  trt_sm    <- sm[ trt_mask, , drop = FALSE]
  nontrt_sm <- sm[!trt_mask, , drop = FALSE]
  rep_ids   <- as.character(trt_sm[[rep_col]])

  agg_fn <- if (method == "mean") rowMeans else rowSums
  trt_coll <- do.call(cbind, lapply(
    split(rownames(trt_sm), rep_ids),
    function(ids) agg_fn(counts[, ids, drop = FALSE], na.rm = TRUE)
  ))
  trt_meta <- trt_sm[match(colnames(trt_coll), rep_ids), , drop = FALSE]
  rownames(trt_meta) <- colnames(trt_coll)

  list(
    counts      = cbind(trt_coll, counts[, rownames(nontrt_sm), drop = FALSE]),
    sample_meta = rbind(trt_meta, nontrt_sm)
  )
}

# Find first matching column name from a list of candidates (case-insensitive).
detect_col_name <- function(available, candidates) {
  for (cand in candidates) {
    idx <- which(tolower(available) == tolower(cand))
    if (length(idx)) return(available[idx[1]])
  }
  if (length(available)) available[1] else NULL
}

# PCA + Kruskal-Wallis test for each PC × attribute pair.
run_pca_kw <- function(mat, metadata, attrs, n_pcs = 15) {
  n_use <- max(2L, min(n_pcs, nrow(mat) - 1L, ncol(mat) - 1L))
  pca   <- prcomp(t(mat), center = TRUE, scale. = FALSE)
  ptab  <- pca$x[, seq_len(n_use), drop = FALSE]
  pct   <- round(pca$sdev[seq_len(n_use)]^2 / sum(pca$sdev^2) * 100, 1)
  ok    <- intersect(attrs, names(metadata))
  pmat  <- matrix(NA_real_, nrow = length(ok), ncol = n_use,
                  dimnames = list(ok, paste0("PC", seq_len(n_use))))
  for (a in ok) {
    grp <- as.factor(metadata[[a]])
    if (nlevels(grp) < 2) next
    for (k in seq_len(n_use))
      tryCatch(pmat[a, k] <- kruskal.test(ptab[, k] ~ grp)$p.value,
               error = function(e) NULL)
  }
  list(pca_table = ptab, pct_var = pct, pval_mat = pmat, npepts = nrow(mat))
}

# PCA scatter plot coloured by batch, shaped by group.
pca_scatter_gg <- function(pca_res, metadata, batch_col, group_col, title) {
  df <- data.frame(pca_res$pca_table[, 1:2, drop = FALSE])
  if (!is.null(batch_col) && batch_col %in% names(metadata))
    df$batch <- as.factor(metadata[rownames(df), batch_col])
  if (!is.null(group_col) && group_col %in% names(metadata))
    df$group <- as.factor(metadata[rownames(df), group_col])
  p <- ggplot(df, aes(x = PC1, y = PC2)) +
    xlab(paste0("PC1: ", pca_res$pct_var[1], "% variance")) +
    ylab(paste0("PC2: ", pca_res$pct_var[2], "% variance")) +
    labs(title = title,
         subtitle = sprintf("%s peptides × %s samples",
                            format(pca_res$npepts, big.mark = ","),
                            nrow(df))) +
    theme_classic(base_size = 11)
  if ("batch" %in% names(df) && "group" %in% names(df)) {
    grps   <- levels(df$group)
    shapes <- setNames(c(4, 8, 19, 15, 17, 3)[seq_along(grps)], grps)
    szs    <- setNames(rep(2, length(grps)), grps)
    szs[seq_len(min(2, length(grps)))] <- 4
    p <- p + geom_point(aes(color = batch, shape = group, size = group)) +
      scale_shape_manual(values = shapes) +
      scale_size_manual(values = szs)
  } else if ("batch" %in% names(df)) {
    p <- p + geom_point(aes(color = batch))
  } else {
    p <- p + geom_point()
  }
  p
}

# Kruskal-Wallis p-value heatmap (-log10 scale), ggplotly-ready.
# pct_var: named/indexed numeric vector of % variance per PC (from run_pca_kw).
# tech_attrs: character vector of technical attribute names (shown in tooltip).
kw_heatmap_gg <- function(pval_mat, title,
                           pct_var    = NULL,
                           tech_attrs = character(0)) {
  if (is.null(pval_mat) || nrow(pval_mat) == 0)
    return(ggplot() + labs(title = title,
                           subtitle = "No attributes selected") + theme_void())
  pc_ord  <- colnames(pval_mat)
  n_pcs   <- length(pc_ord)

  # x-axis labels with variance percentage
  x_labs <- if (!is.null(pct_var) && length(pct_var) >= n_pcs)
    setNames(sprintf("%s (%.1f%%)", pc_ord, pct_var[seq_len(n_pcs)]), pc_ord)
  else
    setNames(pc_ord, pc_ord)

  # row order: biological rows first, technical rows last
  row_ord <- c(setdiff(rownames(pval_mat), tech_attrs),
               intersect(rownames(pval_mat), tech_attrs))

  df <- as.data.frame(pval_mat) |>
    tibble::rownames_to_column("Attribute") |>
    tidyr::pivot_longer(-Attribute, names_to = "PC", values_to = "pval") |>
    dplyr::mutate(
      nlp  = -log10(pmax(pval, 1e-10)),
      sig  = dplyr::case_when(
        pval < 0.001 ~ "***", pval < 0.01 ~ "**",
        pval < 0.05  ~ "*",  TRUE         ~ ""),
      type = ifelse(Attribute %in% tech_attrs, "Technical", "Biological"),
      PC   = factor(PC, levels = pc_ord),
      Attribute = factor(Attribute, levels = rev(row_ord)),
      hover = dplyr::case_when(
        is.na(pval) ~ sprintf("%s | %s\np = NA", Attribute, x_labs[as.character(PC)]),
        TRUE ~ sprintf(
          "%s | %s\np = %s%s\n−log₁₀(p) = %.2f\n[%s]",
          Attribute, x_labs[as.character(PC)],
          ifelse(pval < 0.001,
                 formatC(pval, format = "e", digits = 2),
                 sprintf("%.4f", pval)),
          ifelse(nchar(sig) > 0, paste0(" ", sig), ""),
          nlp, type
        )
      )
    )

  ggplot(df, aes(x = PC, y = Attribute)) +
    geom_tile(aes(fill = nlp, text = hover), color = "white", linewidth = 0.4) +
    geom_text(aes(label = sig), size = 2.8, vjust = 0.75, color = "white",
              show.legend = FALSE) +
    scale_x_discrete(labels = x_labs) +
    scale_fill_gradient(low = "#f7fbff", high = "#08306b",
                        name = "-log₁₀(p)", na.value = "grey90") +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1),
          panel.grid  = element_blank())
}

# ComplexHeatmap of Kruskal-Wallis -log10(p) values.
# tech_attrs rows get an orange annotation; biological rows get green.
make_kw_heatmap <- function(pval_mat, tech_attrs = character(0), title = "",
                            pct_var = NULL) {
  if (is.null(pval_mat) || nrow(pval_mat) == 0 || ncol(pval_mat) == 0) {
    grid.newpage()
    grid.text("No attributes selected",
              gp = gpar(fontsize = 12, col = "grey60"))
    return(invisible(NULL))
  }
  nlp_mat <- -log10(pmax(pval_mat, 1e-10))
  if (!is.null(pct_var) && length(pct_var) >= ncol(nlp_mat))
    colnames(nlp_mat) <- sprintf("%s (%.1f%%)", colnames(nlp_mat),
                                 pct_var[seq_len(ncol(nlp_mat))])
  top_val <- max(nlp_mat, na.rm = TRUE)
  thresh  <- -log10(0.05)
  col_fun <- circlize::colorRamp2(
    c(0, thresh, max(top_val, thresh + 0.1)),
    c("white", "#74add1", "#313695")
  )
  is_tech <- rownames(pval_mat) %in% tech_attrs
  row_ann <- ComplexHeatmap::rowAnnotation(
    Type = ifelse(is_tech, "Technical", "Biological"),
    col  = list(Type = c(Technical = "#d95f02", Biological = "#1b9e77")),
    annotation_label = "Type",
    width = unit(0.5, "cm"),
    annotation_name_gp = gpar(fontsize = 8)
  )
  cell_fn <- function(j, i, x, y, width, height, fill) {
    p <- pval_mat[i, j]
    if (is.na(p)) return()
    lbl <- if (p < 0.001) "***" else if (p < 0.01) "**" else
           if (p < 0.05) "*" else ""
    if (nchar(lbl))
      grid::grid.text(lbl, x, y, gp = gpar(fontsize = 7, col = "white"))
  }
  ComplexHeatmap::Heatmap(
    nlp_mat,
    name              = "-log10(p)",
    col               = col_fun,
    cell_fun          = cell_fn,
    left_annotation   = row_ann,
    column_title      = title,
    column_title_gp   = gpar(fontsize = 10, fontface = "bold"),
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    na_col            = "grey90",
    rect_gp           = gpar(col = "white", lwd = 0.8),
    row_names_side    = "left",
    column_names_rot  = 45,
    column_names_gp   = gpar(fontsize = 9),
    row_names_gp      = gpar(fontsize = 9),
    heatmap_legend_param = list(
      title_gp  = gpar(fontsize = 9),
      labels_gp = gpar(fontsize = 8)
    )
  )
}

# PCA scatter with user-chosen color and shape columns; subtitle shows n.
# Shape palette: circle(16), asterisk(8), cross(4), triangle(17), plus(3),
# square(15), diamond(18), open-circle(1), open-triangle(2)
.SHAPE_PAL <- c(16, 8, 4, 17, 3, 15, 18, 1, 2)

pca_scatter_flex <- function(pca_res, metadata, color_col, shape_col, title) {
  df       <- data.frame(pca_res$pca_table[, 1:2, drop = FALSE])
  has_col  <- !is.null(color_col) && nchar(color_col) && color_col %in% names(metadata)
  has_shp  <- !is.null(shape_col) && nchar(shape_col) && shape_col %in% names(metadata)
  if (has_col) df$color_var <- as.factor(metadata[rownames(df), color_col])
  if (has_shp) df$shape_var <- as.factor(metadata[rownames(df), shape_col])
  p <- ggplot(df, aes(x = PC1, y = PC2)) +
    xlab(paste0("PC1: ", pca_res$pct_var[1], "% variance")) +
    ylab(paste0("PC2: ", pca_res$pct_var[2], "% variance")) +
    labs(title    = title,
         subtitle = sprintf("n = %d samples  ·  %s peptides",
                            nrow(df), format(pca_res$npepts, big.mark = ","))) +
    theme_classic(base_size = 11)
  if (has_col && has_shp) {
    n_shp <- nlevels(df$shape_var)
    p <- p +
      geom_point(aes(color = color_var, shape = shape_var), size = 2.5) +
      scale_shape_manual(values = .SHAPE_PAL[seq_len(n_shp)]) +
      labs(color = color_col, shape = shape_col)
  } else if (has_col) {
    p <- p + geom_point(aes(color = color_var), size = 2.5) +
      labs(color = color_col)
  } else if (has_shp) {
    n_shp <- nlevels(df$shape_var)
    p <- p +
      geom_point(aes(shape = shape_var), size = 2.5) +
      scale_shape_manual(values = .SHAPE_PAL[seq_len(n_shp)]) +
      labs(shape = shape_col)
  } else {
    p <- p + geom_point(size = 2.5)
  }
  p
}

# ── Shared qualitative palette ────────────────────────────────────────────────
# 40 perceptually distinct colours. Colors are assigned alphabetically by
# category name so the same category always maps to the same colour across plots.
# 48-color palette: 12 warm + 12 cold + 12 primary + 12 pastel,
# interleaved so every run of 4 consecutive entries has one from each group.
# Within each row the order is: warm / cold / primary / pastel.
.QUAL_PAL <- c(
  "#E41A1C","#191970","#4DAF4A","#DDA0DD",  # red      / midnight-blue / vivid-green    / plum
  "#FF7F00","#006064","#AA0DFE","#F0E68C",  # orange   / dark-teal     / vivid-violet   / khaki
  "#E6AB02","#2E7D32","#E7298A","#87CEEB",  # amber    / forest-green  / vivid-pink     / sky-blue
  "#FF4500","#283593","#1B9E77","#90EE90",  # vermill. / dark-indigo   / vivid-teal     / pale-green
  "#8B0000","#004D40","#FE00FA","#FFB6C1",  # maroon   / dark-teal2    / vivid-fuchsia  / light-pink
  "#A65628","#4682B4","#AAF400","#ADD8E6",  # brown    / steel-blue    / vivid-chartrs. / light-blue
  "#B8860B","#1B5E20","#3B00FB","#FFDAB9",  # dk-gold  / dark-forest   / electric-blue  / peach
  "#FFD700","#1565C0","#16FF32","#E6E6FA",  # gold     / medium-blue   / vivid-lime     / lavender
  "#FF6347","#00838F","#B10DA1","#98FB98",  # tomato   / med-cyan      / vivid-magenta  / pale-mint
  "#8B4513","#37474F","#2ED9FF","#FA8072",  # s-brown  / blue-gray     / vivid-cyan     / salmon
  "#D2691E","#7B1FA2","#66A61E","#B0E0E6",  # choc.    / dark-violet   / vivid-olive    / powder-blue
  "#C71585","#0D47A1","#984EA3","#F4A261"   # vlt-red  / dark-blue     / medium-purple  / sandy-org
)
.assign_cat_colors <- function(cats) {
  if (length(cats) == 0) return(setNames(character(0), character(0)))
  sorted <- sort(cats)
  cols   <- if (length(sorted) <= length(.QUAL_PAL))
    .QUAL_PAL[seq_along(sorted)]
  else
    grDevices::colorRampPalette(.QUAL_PAL)(length(sorted))
  setNames(cols, sorted)
}

# Like .assign_cat_colors but uses a golden-ratio stride so alphabetically
# adjacent names jump to palette slots that are maximally far apart visually.
# Use this when the category set is a filtered subset (e.g. targeted heatmap),
# so the full palette is distributed only over the present categories.
.assign_cat_colors_distinct <- function(cats) {
  if (length(cats) == 0) return(setNames(character(0), character(0)))
  sorted <- sort(cats)
  n      <- length(sorted)
  pal    <- if (n <= length(.QUAL_PAL))
    .QUAL_PAL
  else
    grDevices::colorRampPalette(.QUAL_PAL)(n)
  phi    <- ceiling(length(pal) * (sqrt(5) - 1) / 2)   # golden-ratio step
  idx    <- ((seq_len(n) - 1L) * phi) %% length(pal) + 1L
  chosen <- pal[idx]
  # Soften to pastel by blending 45% towards white
  m      <- col2rgb(chosen) / 255
  pastel <- grDevices::rgb(m[1L,] + (1 - m[1L,]) * 0.45,
                           m[2L,] + (1 - m[2L,]) * 0.45,
                           m[3L,] + (1 - m[3L,]) * 0.45)
  setNames(pastel, sorted)
}

# ── DA helpers ────────────────────────────────────────────────────────────────

# Parse a contrast CSV/TSV data frame into the rv$da_contrasts list format.
# Required columns: name, attribute, class1, class2
# Optional column : filters  (semicolon-separated expressions)
#   Categorical : COLUMN:val1,val2,val3
#   Numeric range: COLUMN:[min,max]
# Returns list(contrasts = named list, errors = character vector).
parse_contrast_csv <- function(df, sm) {
  req_cols   <- c("name", "attribute", "class1", "class2")
  # Strip ALL non-alphanumeric/underscore characters (BOM, invisible, whitespace)
  lnames     <- gsub("[^a-z0-9_]", "", tolower(names(df)))
  missing_c  <- setdiff(req_cols, lnames)
  if (length(missing_c) > 0)
    stop(sprintf("Missing required columns: %s\nDetected columns: %s",
                 paste(missing_c, collapse = ", "),
                 paste(lnames, collapse = ", ")))
  names(df) <- lnames

  results <- list(); errors <- character(0)

  for (i in seq_len(nrow(df))) {
    nm   <- trimws(as.character(df$name[i]))
    attr <- trimws(as.character(df$attribute[i]))
    c1   <- trimws(as.character(df$class1[i]))
    c2   <- trimws(as.character(df$class2[i]))

    if (!nchar(nm)) {
      errors <- c(errors, sprintf("Row %d: empty name — skipped.", i)); next }
    if (c1 == c2) {
      errors <- c(errors, sprintf("Row %d ('%s'): class1 == class2.", i, nm)); next }
    if (!attr %in% names(sm)) {
      errors <- c(errors, sprintf(
        "Row %d ('%s'): column '%s' not found in sample metadata.", i, nm, attr)); next }

    # Parse filters
    filters <- list()
    if ("filters" %in% names(df)) {
      raw <- trimws(as.character(df$filters[i]))
      if (!is.na(raw) && nchar(raw) > 0) {
        for (fs in trimws(strsplit(raw, ";")[[1]])) {
          if (!nchar(fs)) next
          cp <- regexpr(":", fs, fixed = TRUE)[1]
          if (cp < 0) {
            errors <- c(errors, sprintf(
              "Row %d ('%s'): filter missing colon: '%s'", i, nm, fs)); next }
          col_f    <- trimws(substr(fs, 1, cp - 1))
          vals_str <- trimws(substr(fs, cp + 1, nchar(fs)))
          if (grepl("^\\[", vals_str)) {
            nums <- suppressWarnings(
              as.numeric(strsplit(gsub("[\\[\\]\\s]", "", vals_str, perl = TRUE),
                                  ",")[[1]]))
            if (length(nums) == 2 && all(is.finite(nums)))
              filters <- c(filters, list(list(col=col_f, type="numeric",
                                              min=nums[1], max=nums[2])))
            else
              errors <- c(errors, sprintf(
                "Row %d ('%s'): invalid numeric filter '%s'", i, nm, fs))
          } else {
            vals <- trimws(strsplit(vals_str, ",")[[1]])
            filters <- c(filters, list(list(col=col_f, type="categorical",
                                            vals=vals)))
          }
        }
      }
    }

    df_f <- apply_stored_filters(sm, filters)
    if (nrow(df_f) == 0) {
      errors <- c(errors, sprintf(
        "Row %d ('%s'): no samples remain after filters.", i, nm)); next }
    vv <- as.character(df_f[[attr]])
    n1 <- sum(vv == c1, na.rm = TRUE)
    n2 <- sum(vv == c2, na.rm = TRUE)
    msg <- character(0)
    if (n1 < 2) msg <- c(msg, sprintf("%s: %d sample(s)", c1, n1))
    if (n2 < 2) msg <- c(msg, sprintf("%s: %d sample(s)", c2, n2))
    if (length(msg)) {
      errors <- c(errors, sprintf("Row %d ('%s'): need ≥ 2 per group — %s.",
                                  i, nm, paste(msg, collapse = "; "))); next }
    results[[nm]] <- list(name=nm, attribute=attr, class1=c1, class2=c2,
                          filters=filters, n_class1=n1, n_class2=n2)
  }
  list(contrasts = results, errors = errors)
}

# Aggregate a (peptides × samples) matrix to (groups × samples).
# mode="prior"  : binarize z >= z_thres first, then aggregate
# mode="posterior": aggregate raw values
# Returns all unique groups; caller handles threshold filtering.
aggregate_by_level <- function(mat, groups, mode, method, z_thres) {
  ugrps <- unique(groups[!is.na(groups)])
  if (length(ugrps) == 0 || ncol(mat) == 0)
    return(matrix(numeric(0), nrow = 0, ncol = ncol(mat),
                  dimnames = list(NULL, colnames(mat))))
  rows <- lapply(ugrps, function(grp) {
    idx <- which(groups == grp)
    sub <- mat[idx, , drop = FALSE]
    if (mode == "prior") {
      bin <- sub >= z_thres
      switch(method,
        fraction = colMeans(bin, na.rm = TRUE),
        count    = colSums(bin,  na.rm = TRUE),
        sum      = colSums(bin,  na.rm = TRUE),
        mean     = colMeans(bin, na.rm = TRUE),
        stop("Unknown prior method: ", method)
      )
    } else {
      switch(method,
        sum  = colSums(sub, na.rm = TRUE),
        mean = colMeans(sub, na.rm = TRUE),
        stouffer = {
          n <- colSums(!is.na(sub))
          s <- colSums(sub, na.rm = TRUE)
          ifelse(n > 0, s / sqrt(n), NA_real_)
        },
        stop("Unknown posterior method: ", method)
      )
    }
  })
  agg <- do.call(rbind, rows)
  if (!is.matrix(agg)) agg <- matrix(agg, nrow = length(ugrps))
  rownames(agg) <- as.character(ugrps)
  colnames(agg) <- colnames(mat)
  agg
}

# Apply a stored list of filter conditions to a metadata data frame.
apply_stored_filters <- function(meta, filters) {
  df <- meta
  for (f in filters) {
    if (f$type == "numeric") {
      v  <- suppressWarnings(as.numeric(df[[f$col]]))
      df <- df[!is.na(v) & v >= f$min & v <= f$max, , drop = FALSE]
    } else {
      df <- df[as.character(df[[f$col]]) %in% f$vals, , drop = FALSE]
    }
  }
  df
}

# ── Processing report ─────────────────────────────────────────────────────────

build_report_html <- function(snap) {
  now <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  s1  <- snap$s1_cfg;  s1r <- snap$s1_res
  s2  <- snap$s2_cfg;  s3  <- snap$s3_cfg;  s3r <- snap$s3_res
  combat_applied <- !is.null(snap$lcpms_for_zs)

  kv <- function(k, v)
    paste0('<tr><td class="k">', k, '</td><td>', v, '</td></tr>')
  tbl <- function(...) paste0('<table>', paste0(..., collapse = ""), '</table>')

  # ── Step 0 ──────────────────────────────────────────────────────────────────
  s0_tbl <- tbl(
    kv("Raw peptides",          format(nrow(snap$raw_counts), big.mark = ",")),
    kv("Raw samples",           format(ncol(snap$raw_counts), big.mark = ",")),
    kv("Peptide metadata cols", if (!is.null(snap$peptide_metadata))
                                  ncol(snap$peptide_metadata) else "none"),
    kv("Sample metadata cols",  if (!is.null(snap$sample_metadata))
                                  ncol(snap$sample_metadata) else "none")
  )

  # ── Step 1 ──────────────────────────────────────────────────────────────────
  coll_str <- if (isTRUE(s1$collapse))
    paste0("Yes — ", s1$collapse_method, " (column: ", s1$rep_col, ")")
  else "No"
  beads_str <- if (!isTRUE(s1$beads_test)) "No"
  else if (is.null(s1r$pval_stats)) "Yes (stats unavailable)"
  else if (s1r$pval_stats$mode == "mask")
    paste0("Poisson mask — p ≤ ", s1$pval_thresh,
           if (isTRUE(s1$use_padj)) " (+ BH mask)" else "",
           "; enriched pval: ", s1r$pval_stats$pval_pct, "%",
           if (!is.na(s1r$pval_stats$padj_pct))
             paste0("; padj: ", s1r$pval_stats$padj_pct, "%") else "")
  else
    paste0("Poisson zero-replace (", s1r$pval_stats$zero_which,
           ") — p ≤ ", s1$pval_thresh,
           "; ", s1r$pval_stats$zeroed_pct, "% cells zeroed")
  grp_cnt_str <- if (!is.null(s1r$group_counts)) {
    gc <- s1r$group_counts
    paste(names(gc), gc, sep = ": ", collapse = "  &middot;  ")
  } else "n/a"
  s1_tbl <- tbl(
    kv("Group column",        s1$group_col),
    kv("Samples per group",   grp_cnt_str),
    kv("Treatment value",     s1$trt_val),
    kv("Control value",       s1$ctrl_val),
    kv("Beads value",         s1$beads_val),
    kv("Collapse replicates", coll_str),
    kv("CTRL filter (min CPM)", s1$ctrl_thresh),
    kv("Peptides retained",
       paste0(format(s1r$n_kept, big.mark = ","), " / ",
              format(s1r$n_raw,  big.mark = ","),
              " (", s1r$n_rm, " removed)")),
    kv("TRT samples (after collapse)", s1r$n_trt),
    kv("Beads Poisson test",  beads_str)
  )

  # ── Step 2 ──────────────────────────────────────────────────────────────────
  attr_str <- paste(s2$attr_cols  %||% character(0), collapse = ", ")
  tech_str <- paste(s2$tech_attrs %||% character(0), collapse = ", ")
  cb_str   <- if (combat_applied) {
    cr <- snap$s2_combat_res
    paste0("Yes — batch column: '", cr$batch_col, "' (", cr$n_batch, " levels)")
  } else "No"
  s2_tbl <- tbl(
    kv("Number of PCs",       s2$n_pcs),
    kv("Color by",            if (nchar(s2$color_col %||% "")) s2$color_col else "(none)"),
    kv("Shape by",            if (nchar(s2$shape_col %||% "")) s2$shape_col else "(none)"),
    kv("KW attributes",       if (nchar(attr_str)) attr_str else "(none)"),
    kv("Technical attributes",if (nchar(tech_str)) tech_str else "(none)"),
    kv("ComBat applied",      cb_str),
    kv("Matrix to z-score",   if (combat_applied)
                                "ComBat-corrected (TRT only)"
                              else "Original logCPM (TRT only)")
  )

  # ── Step 3 ──────────────────────────────────────────────────────────────────
  pct2 <- round(s3r$n_pos2 / (s3r$n_pepts * s3r$n_samps) * 100, 1)
  pct3 <- round(s3r$n_pos3 / (s3r$n_pepts * s3r$n_samps) * 100, 1)
  s3_tbl <- tbl(
    kv("Input matrix",   if (combat_applied)
                           "ComBat-corrected logCPM (TRT only)"
                         else "Original logCPM (TRT only)"),
    kv("SD floor",       s3$sd_floor),
    kv("Z-score min",    s3r$zs_min),
    kv("Z-score median", s3r$zs_median),
    kv("Z-score max",    s3r$zs_max),
    kv("z > 2",          paste0(format(s3r$n_pos2, big.mark = ","),
                                " entries (", pct2, "%)")),
    kv("z > 3",          paste0(format(s3r$n_pos3, big.mark = ","),
                                " entries (", pct3, "%)"))
  )

  # ── Export contents ──────────────────────────────────────────────────────────
  trt_mat  <- snap$lcpms_f_trt
  cb_mat   <- snap$lcpms_for_zs
  zm       <- snap$zscore_mat
  sm_trt   <- snap$sm_collapsed[colnames(trt_mat), , drop = FALSE]
  dim_str  <- function(m) sprintf("%s peptides × %s samples",
                                  format(nrow(m), big.mark = ","), ncol(m))
  s4_tbl <- tbl(
    kv("lcpm (TRT)",       dim_str(trt_mat)),
    kv("combat (TRT)",     if (!is.null(cb_mat)) dim_str(cb_mat) else "not applied"),
    kv("zscore (TRT)",     dim_str(zm)),
    kv("pval_mask",        if (!is.null(snap$pval_mask)) dim_str(snap$pval_mask)
                           else "not computed"),
    kv("padj_mask",        if (!is.null(snap$padj_mask)) dim_str(snap$padj_mask)
                           else "not computed"),
    kv("peptide metadata", sprintf("%s peptides × %s columns",
                                   format(nrow(snap$pept_meta_f), big.mark = ","),
                                   ncol(snap$pept_meta_f))),
    kv("sample metadata",  sprintf("%s samples × %s columns",
                                   nrow(sm_trt), ncol(sm_trt)))
  )

  css <- "
body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
     max-width:860px;margin:40px auto;padding:0 24px;color:#333;line-height:1.5}
h1{color:#2c7bb6;border-bottom:3px solid #2c7bb6;padding-bottom:8px;margin-bottom:4px}
h2{color:#1a5276;margin-top:2.2em;border-bottom:1px solid #d5d8dc;padding-bottom:4px}
p.meta{color:#888;font-size:.9em;margin:0 0 1.5em}
table{border-collapse:collapse;width:100%;margin:.8em 0 1.5em}
td{padding:7px 12px;border-bottom:1px solid #eaecee;vertical-align:top}
td.k{font-weight:600;color:#555;width:38%;background:#f8f9fa}
"
  paste0(
    "<!DOCTYPE html><html lang='en'><head>",
    "<meta charset='UTF-8'>",
    "<title>PhIP-seq QC Report</title>",
    "<style>", css, "</style></head><body>",
    "<h1>PhIP-seq QC Processing Report</h1>",
    "<p class='meta'>Generated: ", now, "</p>",
    "<h2>Step 0 — Input Data</h2>",       s0_tbl,
    "<h2>Step 1 — Normalization</h2>",    s1_tbl,
    "<h2>Step 2 — PCA &amp; Batch Correction</h2>", s2_tbl,
    "<h2>Step 3 — Z-score Transformation</h2>", s3_tbl,
    "<h2>Step 4 — Exported Data (RDS contents)</h2>", s4_tbl,
    "</body></html>"
  )
}

# ── DA Section 2 plot helpers ─────────────────────────────────────────────────
# Pure helper functions — take a da_s2_res list, return ggplot / ComplexHeatmap.
# Group color palette (class1=purple, class2=green) matching functions.R
.grp_cols <- function(ct) setNames(c("#ad22cf", "#23cf1d"), c(ct$class1, ct$class2))

.make_volcano_gg <- function(res) {
  wt  <- res$wilcox_tbl
  ct  <- res$contrast
  de_colors <- c("DOWN" = "#ce8416", "NS" = "#d3d3d3", "UP" = "#4812ac")
  de_counts <- table(factor(wt$DE, levels = c("DOWN", "NS", "UP")))
  feat_name <- if (res$level == "species") "Species" else "Peptides"
  wt$log_pval <- -log2(pmax(wt$pval, 1e-10))
  p <- ggplot(wt, aes(x = delta_log, y = log_pval, color = DE)) +
    geom_point(size = 2, alpha = 0.65, stroke = 0) +
    geom_vline(xintercept = c(-res$fdelta, res$fdelta),
               color = "#888888", linetype = "dashed", linewidth = 0.5, alpha = 0.6) +
    geom_hline(yintercept = -log2(res$fpval),
               color = "#888888", linetype = "dashed", linewidth = 0.5, alpha = 0.6) +
    scale_color_manual(
      name   = sprintf("%s\n(%d)", feat_name, nrow(wt)),
      values = de_colors,
      labels = c(
        sprintf("Higher in %s\n(%d)", ct$class1, de_counts["DOWN"]),
        sprintf("Not significant\n(%d)", de_counts["NS"]),
        sprintf("Higher in %s\n(%d)", ct$class2, de_counts["UP"])
      ),
      drop = FALSE
    ) +
    labs(x = expression(log[10] * "(Δ Z-score)"),
         y = expression(-log[2] * "(p-value)"),
         title    = "Volcano Plot",
         subtitle = sprintf("%s: |FC| > %.2f AND p ≤ %.3f", ct$name, res$fdelta, res$fpval)) +
    theme_classic() +
    theme(plot.title = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 9, color = "#666666"),
          legend.position = "bottom", legend.title = element_text(size = 8, face = "bold"),
          legend.text = element_text(size = 8), axis.title = element_text(size = 9),
          axis.text = element_text(size = 8),
          panel.border = element_rect(color = "#cccccc", fill = NA, linewidth = 0.5))
  # Labels only at species level (too crowded at peptide level)
  if (res$level == "species") {
    down_d <- wt[wt$DE == "DOWN", ]; up_d <- wt[wt$DE == "UP", ]
    if (nrow(down_d) > 0)
      p <- p + ggrepel::geom_label_repel(
        data = down_d, aes(label = feature, x = delta_log, y = log_pval),
        color = de_colors["DOWN"], alpha = 0.8, size = 2.5,
        max.overlaps = Inf, force = 5, force_pull = 3, box.padding = 0.6,
        point.padding = 0.4, min.segment.length = 0, max.time = 3, max.iter = 1e5,
        seed = 42, show.legend = FALSE, direction = "y", nudge_x = -Inf,
        segment.color = "#999999", segment.size = 0.3, inherit.aes = FALSE)
    if (nrow(up_d) > 0)
      p <- p + ggrepel::geom_label_repel(
        data = up_d, aes(label = feature, x = delta_log, y = log_pval),
        color = de_colors["UP"], alpha = 0.8, size = 2.5,
        max.overlaps = Inf, force = 5, force_pull = 3, box.padding = 0.5,
        point.padding = 0.3, min.segment.length = 0, max.time = 3, max.iter = 1e5,
        seed = 42, show.legend = FALSE, direction = "y", nudge_x = Inf,
        segment.color = "#999999", segment.size = 0.3, inherit.aes = FALSE)
  }
  p
}

# Sample-level boxplot: one point per sample, y = mean z-score across all features
.make_sample_boxplot_gg <- function(res, show_legend = TRUE) {
  ct         <- res$contrast
  combined   <- cbind(res$g1_mat, res$g2_mat)
  samp_means <- colMeans(combined, na.rm = TRUE)
  oq         <- res$outlier_q %||% 0.01
  lo         <- quantile(samp_means, oq,     na.rm = TRUE)
  hi         <- quantile(samp_means, 1 - oq, na.rm = TRUE)
  all_samps  <- colnames(combined)
  group_labels <- factor(c(rep(ct$class1, ncol(res$g1_mat)),
                           rep(ct$class2, ncol(res$g2_mat))),
                         levels = c(ct$class1, ct$class2))
  sm_sub     <- res$sm_subset
  color_col  <- res$color_col
  color_var  <- if (!is.null(sm_sub) && !is.null(color_col) && color_col %in% names(sm_sub))
    factor(as.character(sm_sub[[color_col]][match(all_samps, rownames(sm_sub))]))
  else group_labels
  color_name <- color_col %||% ct$attribute %||% "Group"
  df <- data.frame(
    sample_id = all_samps,
    mean_z    = samp_means,
    group     = group_labels,
    color_var = color_var,
    stringsAsFactors = FALSE)
  ggplot(df, aes(x = group, y = mean_z)) +
    geom_boxplot(width = 0.4, outlier.shape = NA, fill = NA,
                 color = "#333333", linewidth = 0.7) +
    geom_point(aes(color = color_var), size = 3, alpha = 0.7,
               position = position_jitter(width = 0.05, seed = 42)) +
    geom_hline(aes(yintercept = lo,
                   linetype = sprintf("Non-reactive\nq(%.2f)", oq)),
               color = "#645858", linewidth = 0.5) +
    geom_hline(aes(yintercept = hi,
                   linetype = sprintf("Reactive\nq(%.2f)", 1 - oq)),
               color = "#a6d44f", linewidth = 0.5) +
    ggrepel::geom_label_repel(
      data = ~ dplyr::filter(.x, mean_z < lo | mean_z > hi),
      aes(label = sample_id), size = 2.5, max.overlaps = Inf,
      force = 8, force_pull = 0.5, box.padding = 0.8, point.padding = 0.3,
      min.segment.length = 0.2, seed = 42, direction = "both",
      segment.color = "#999999", segment.size = 0.3) +
    scale_color_discrete(name = color_name) +
    scale_linetype_manual(name = "Outlier thresholds", values = c(2, 2)) +
    coord_cartesian(clip = "off") +
    labs(x = ct$attribute %||% "Group", y = "Mean Z-score",
         title    = "Sample Means by Group",
         subtitle = sprintf("%s (n=%d) | %s (n=%d)",
                            ct$class1, ncol(res$g1_mat), ct$class2, ncol(res$g2_mat))) +
    theme_classic() +
    theme(plot.title = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 9, color = "#666666"),
          legend.position = if (show_legend) "bottom" else "none",
          legend.title = element_text(size = 8, face = "bold"),
          legend.text = element_text(size = 8), axis.title = element_text(size = 9),
          axis.text = element_text(size = 8),
          panel.border = element_rect(color = "#cccccc", fill = NA, linewidth = 0.5))
}

# PCA of top-N variable features, color by batch/user col, shape by user col
.make_pca_gg <- function(res) {
  ct       <- res$contrast
  n_pca    <- res$n_pca %||% 1000L
  combined <- cbind(res$g1_mat, res$g2_mat)
  samp_means <- colMeans(combined, na.rm = TRUE)
  oq <- res$outlier_q %||% 0.01
  lo <- quantile(samp_means, oq,     na.rm = TRUE)
  hi <- quantile(samp_means, 1 - oq, na.rm = TRUE)
  pc_data <- t(combined)
  pc_data <- pc_data[rowSums(!is.na(pc_data)) > 0, , drop = FALSE]
  pc_data <- pc_data[, colSums(!is.na(pc_data)) > 0, drop = FALSE]
  if (nrow(pc_data) < 2 || ncol(pc_data) < 2)
    return(ggplot() + labs(title = "Not enough data for PCA") + theme_void())
  col_vars <- matrixStats::colVars(pc_data, na.rm = TRUE)
  top_idx  <- order(col_vars, decreasing = TRUE)[seq_len(min(n_pca, ncol(pc_data)))]
  pc_data  <- pc_data[, top_idx, drop = FALSE]
  col_means <- colMeans(pc_data, na.rm = TRUE)
  na_idx    <- which(is.na(pc_data), arr.ind = TRUE)
  if (nrow(na_idx) > 0) pc_data[na_idx] <- col_means[na_idx[, 2]]
  pc         <- prcomp(pc_data, center = TRUE, scale. = FALSE)
  percentvar <- round(pc$sdev^2 / sum(pc$sdev^2) * 100, 1)
  all_samps  <- rownames(pc$x)
  group_labels <- factor(c(rep(ct$class1, ncol(res$g1_mat)),
                           rep(ct$class2, ncol(res$g2_mat))),
                         levels = c(ct$class1, ct$class2))
  sm_sub     <- res$sm_subset
  color_col  <- res$color_col
  shape_col  <- res$shape_col
  get_col <- function(col) {
    v <- if (!is.null(sm_sub) && !is.null(col) && col %in% names(sm_sub))
      factor(as.character(sm_sub[[col]][match(all_samps, rownames(sm_sub))]))
    else group_labels
    if (nlevels(v) == 0) group_labels else v   # guard: all-NA factor → fallback
  }
  color_var  <- get_col(color_col)
  shape_var  <- get_col(shape_col)
  color_name <- color_col %||% ct$attribute %||% "Group"
  shape_name <- shape_col %||% ct$attribute %||% "Group"
  pc_df <- as.data.frame(pc$x[, 1:min(2L, ncol(pc$x)), drop = FALSE]) %>%
    dplyr::mutate(sample_id = all_samps, group = group_labels,
                  color_var = color_var,
                  shape_var = shape_var,
                  mean_z = samp_means[all_samps])
  n_colors   <- nlevels(pc_df$color_var)
  n_shapes   <- nlevels(pc_df$shape_var)
  shape_vals <- setNames((seq_len(max(n_shapes, 1L)) - 1L) %% 25L,
                         levels(pc_df$shape_var))
  # Move legend to right when there are many color levels to avoid height overflow
  leg_pos  <- if (n_colors > 6L) "right" else "bottom"
  leg_nrow <- if (leg_pos == "bottom") 2L else NULL
  ggplot(pc_df, aes(x = PC1, y = PC2)) +
    geom_point(aes(color = color_var, shape = shape_var), size = 3.5, alpha = 0.75, stroke = 0.5) +
    ggrepel::geom_label_repel(
      data = ~ dplyr::filter(.x, mean_z < lo | mean_z > hi),
      aes(label = sample_id), size = 2.5, max.overlaps = Inf,
      force = 8, force_pull = 0.5, box.padding = 0.8, point.padding = 0.3,
      min.segment.length = 0.2, seed = 42, direction = "both",
      segment.color = "#999999", segment.size = 0.3) +
    scale_color_discrete(name = color_name) +
    scale_shape_manual(name = shape_name, values = shape_vals) +
    guides(color = guide_legend(nrow = leg_nrow, override.aes = list(size = 3)),
           shape = guide_legend(nrow = leg_nrow, override.aes = list(size = 3))) +
    xlab(sprintf("PC1: %.1f%% variance", percentvar[1])) +
    ylab(sprintf("PC2: %.1f%% variance", percentvar[2])) +
    labs(title = "Principal Component Analysis",
         subtitle = sprintf("Top %d variable %s | contrast: %s\ncolor: %s",
                            ncol(pc_data),
                            if (res$level == "species") "species" else "peptides",
                            ct$name, color_name)) +
    coord_cartesian(clip = "off") +
    theme_classic() +
    theme(plot.title    = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 7, color = "#666666"),
          legend.position     = leg_pos,
          legend.title        = element_text(size = 8, face = "bold"),
          legend.text         = element_text(size = 7),
          legend.key.size     = unit(0.35, "cm"),
          axis.title = element_text(size = 9),
          axis.text  = element_text(size = 8),
          panel.border = element_rect(color = "#cccccc", fill = NA, linewidth = 0.5))
}

# ComplexHeatmap with species row annotation (peptide level) and row_split=2
.make_heatmap_obj <- function(res, show_row_names = NULL) {
  ct        <- res$contrast
  sig_feats <- names(res$fisher_pvals)[!is.na(res$fisher_pvals) & res$fisher_pvals <= res$fpval]
  if (length(sig_feats) == 0) return(NULL)
  g1_sub <- res$g1_mat[sig_feats, , drop = FALSE]
  g2_sub <- res$g2_mat[sig_feats, , drop = FALSE]
  hm_mat <- cbind(g1_sub, g2_sub)
  bin_thres <- res$hm_thres %||% res$z_thres
  nm        <- is.na(hm_mat)

  # 4-level encoding: 0=absent, 1=reactive, 2=untrusted(lightyellow), 3=genuine NA
  hm_mat[!nm & hm_mat <  bin_thres] <- 0
  hm_mat[!nm & hm_mat >= bin_thres] <- 1
  hm_mat[nm] <- 3

  # Overlay untrusted cells (masked by beads filter / no trusted peptides)
  ut <- res$hm_untrusted
  has_untrusted <- FALSE
  if (!is.null(ut) && length(sig_feats) > 0) {
    ut_aligned <- ut[sig_feats, colnames(hm_mat), drop = FALSE]
    if (any(ut_aligned, na.rm = TRUE)) {
      hm_mat[ut_aligned] <- 2
      has_untrusted <- TRUE
    }
  }

  storage.mode(hm_mat) <- "double"
  # Clustering
  rc <- res$row_clust
  row_split <- if (!isFALSE(rc)) res$n_subclusters %||% 2L else NULL
  clust_clean <- hm_mat; clust_clean[clust_clean %in% c(2, 3)] <- NA
  col_clust <- if (ncol(clust_clean) >= 2) {
    cc <- cor(clust_clean, use = "pairwise.complete.obs"); cc[is.na(cc)] <- 0
    hclust(as.dist(1 - cc), method = "complete")
  } else FALSE
  # Top annotation: group
  n1 <- ncol(res$g1_mat); n2 <- ncol(res$g2_mat)
  grp_vec <- factor(c(rep(ct$class1, n1), rep(ct$class2, n2)), levels = c(ct$class1, ct$class2))
  top_ha  <- ComplexHeatmap::HeatmapAnnotation(
    Group = grp_vec, col = list(Group = .grp_cols(ct)),
    annotation_name_gp = gpar(fontsize = 8),
    annotation_legend_param = list(title_gp = gpar(fontsize = 9), labels_gp = gpar(fontsize = 8)),
    simple_anno_size = unit(0.3, "cm"))
  # Right row annotation: species (peptide level, pre-computed in observer)
  row_ha <- NULL
  if (res$level == "peptide" && !is.null(res$hm_pept_species_f) && !is.null(res$hm_sp_colors)) {
    pf <- res$hm_pept_species_f[sig_feats]
    row_ha <- ComplexHeatmap::rowAnnotation(
      Species = pf, col = list(Species = res$hm_sp_colors),
      annotation_name_gp = gpar(fontsize = 9),
      show_legend = FALSE)
  }
  # Color + legend (threshold shown in title)
  hm_name <- "Reactivity"
  if (has_untrusted) {
    hm_col  <- c("0" = "white", "1" = "black", "2" = "#ffffcc", "3" = "#a5a5a5")
    leg_at  <- c(0, 1, 2, 3)
    leg_lab <- c("Absent", "Reactive", "Untrusted", "NA")
  } else {
    hm_col  <- c("0" = "white", "1" = "black", "3" = "#a5a5a5")
    leg_at  <- c(0, 1, 3)
    leg_lab <- c("Absent", "Reactive", "NA")
  }
  ComplexHeatmap::Heatmap(
    hm_mat, name = hm_name, col = hm_col,
    cluster_rows    = if (!isFALSE(rc)) rc else FALSE,
    cluster_columns = col_clust,
    row_split       = row_split,
    show_row_names  = if (!is.null(show_row_names)) show_row_names else (length(sig_feats) <= 60),
    row_names_gp = gpar(fontsize = 7),
    show_column_names = FALSE,
    top_annotation  = top_ha, right_annotation = row_ha,
    column_title    = sprintf("%s (n=%d) vs %s (n=%d) | %d significant features | threshold %.2g",
                              ct$class1, n1, ct$class2, n2, length(sig_feats), bin_thres),
    column_title_gp = gpar(fontsize = 13, fontface = "bold"),
    na_col = "#a5a5a5", rect_gp = gpar(col = "white", lwd = 0.5),
    heatmap_legend_param = list(title = hm_name, at = leg_at, labels = leg_lab,
                                title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 9)))
}

# Horizontal barplot: species count for one heatmap cluster (peptide level only)
.make_cluster_bar_gg <- function(res, k, max_count = NULL) {
  if (res$level != "peptide" || is.null(res$clust_assign) ||
      is.null(res$hm_pept_species_f) || is.null(res$hm_sp_colors))
    return(ggplot() + theme_void())
  feats_k <- names(res$clust_assign)[res$clust_assign == k]
  n_feats  <- length(feats_k)
  if (n_feats == 0)
    return(ggplot() + labs(title = sprintf("Cluster %d — 0 peptides", k)) + theme_void())
  ps  <- as.character(res$hm_pept_species_f[feats_k])
  ps  <- ps[!is.na(ps) & ps != "Other"]
  top_sp   <- levels(res$hm_pept_species_f)
  top_sp   <- top_sp[top_sp != "Other"]
  ps_tbl   <- table(factor(ps, levels = top_sp))
  present  <- names(ps_tbl)[ps_tbl > 0]
  present  <- present[order(ps_tbl[present], decreasing = TRUE)]
  counts   <- as.integer(ps_tbl[present])
  sdf <- data.frame(Species = factor(present, levels = rev(present)), Count = counts)
  # Cap to top 20 categories so labels stay readable
  if (nrow(sdf) > 20L) sdf <- head(sdf[order(sdf$Count, decreasing = TRUE), ], 20L)
  sdf$Species <- droplevels(sdf$Species)
  y_max  <- max(sdf$Count, 1L)
  y_brks <- sort(unique(c(0L, as.integer(pretty(c(0L, y_max), n = 3L)), y_max)))
  y_brks <- y_brks[y_brks >= 0L & y_brks <= y_max]
  ggplot(sdf, aes(x = Species, y = Count, fill = Species)) +
    geom_col(width = 0.75, alpha = 0.85) +
    coord_flip(ylim = c(0, y_max)) +
    scale_fill_manual(values = res$hm_sp_colors[as.character(sdf$Species)]) +
    scale_y_continuous(expand = c(0, 0), breaks = y_brks) +
    labs(x = NULL, y = "# peptides",
         title = sprintf("Cluster %d: %d peptides", k, n_feats)) +
    theme_classic(base_size = 12) +
    theme(legend.position  = "none",
          axis.text.x      = element_text(size = 11),
          axis.text.y      = element_text(size = 10),
          axis.ticks.y     = element_blank(),
          plot.title       = element_text(size = 13, face = "bold"),
          axis.title       = element_text(size = 11),
          plot.margin      = margin(4, 6, 4, 2))
}

# ── Section 4 targeted helpers ─────────────────────────────────────────────────

.s4_hover_text <- function(sm_sub, all_samps, label_cols, extra_lines = NULL) {
  lines <- lapply(label_cols %||% character(0), function(col) {
    if (!is.null(sm_sub) && col %in% names(sm_sub))
      paste0(col, ": ", as.character(sm_sub[[col]][match(all_samps, rownames(sm_sub))]))
    else NULL
  })
  lines <- Filter(Negate(is.null), lines)
  if (!is.null(extra_lines)) lines <- c(lines, list(extra_lines))
  if (length(lines) == 0) return(all_samps)
  do.call(function(...) paste(..., sep = "<br>"), lines)
}

.make_targeted_pca_plotly <- function(res) {
  ct         <- res$contrast
  n_pca      <- res$n_pca %||% 1000L
  feat_mat   <- res$feat_mat
  color_col  <- res$color_col
  shape_col  <- ct$attribute
  label_cols <- res$label_cols %||% character(0)
  sm_sub     <- res$sm_subset
  pc_data    <- t(feat_mat)
  pc_data    <- pc_data[rowSums(!is.na(pc_data)) > 0, , drop = FALSE]
  pc_data    <- pc_data[, colSums(!is.na(pc_data)) > 0, drop = FALSE]
  if (nrow(pc_data) < 2 || ncol(pc_data) < 2)
    return(plotly::plot_ly() %>% plotly::layout(title = "Not enough data for PCA"))
  col_vars  <- matrixStats::colVars(pc_data, na.rm = TRUE)
  top_idx   <- order(col_vars, decreasing = TRUE)[seq_len(min(n_pca, ncol(pc_data)))]
  pc_data   <- pc_data[, top_idx, drop = FALSE]
  col_means <- colMeans(pc_data, na.rm = TRUE)
  na_idx    <- which(is.na(pc_data), arr.ind = TRUE)
  if (nrow(na_idx) > 0) pc_data[na_idx] <- col_means[na_idx[, 2]]
  pc         <- prcomp(pc_data, center = TRUE, scale. = FALSE)
  percentvar <- round(pc$sdev^2 / sum(pc$sdev^2) * 100, 1)
  all_samps  <- rownames(pc$x)
  group_labels <- factor(c(rep(ct$class1, res$n_class1), rep(ct$class2, res$n_class2)),
                         levels = c(ct$class1, ct$class2))
  get_meta <- function(col) {
    if (!is.null(sm_sub) && !is.null(col) && col %in% names(sm_sub))
      as.character(sm_sub[[col]][match(all_samps, rownames(sm_sub))])
    else as.character(group_labels)
  }
  color_var <- get_meta(color_col)
  shape_var <- get_meta(shape_col)
  hover_text <- .s4_hover_text(sm_sub, all_samps, label_cols,
    paste0("PC1: ", round(pc$x[, 1], 2),
           "<br>PC2: ", round(if (ncol(pc$x) >= 2L) pc$x[, 2] else 0, 2)))

  # Discrete palettes
  color_levs  <- sort(unique(color_var))
  shape_levs  <- sort(unique(shape_var))
  pal_colors  <- setNames(scales::hue_pal()(length(color_levs)), color_levs)
  ply_symbols <- c("circle","triangle-up","square","diamond","cross",
                   "x","circle-open","triangle-down","pentagon","star")
  sym_map     <- setNames(ply_symbols[seq_along(shape_levs)], shape_levs)

  plt <- plotly::plot_ly()
  seen_color <- character(0)
  seen_shape <- character(0)
  for (cv in color_levs) {
    for (sv in shape_levs) {
      idx <- which(color_var == cv & shape_var == sv)
      if (length(idx) == 0) next
      plt <- plotly::add_trace(plt,
        type = "scatter", mode = "markers",
        x = pc$x[idx, 1], y = if (ncol(pc$x) >= 2L) pc$x[idx, 2] else rep(0, length(idx)),
        text = hover_text[idx], hoverinfo = "text",
        marker = list(color = pal_colors[[cv]], symbol = sym_map[[sv]],
                      size = 10, opacity = 0.8, line = list(width = 0)),
        name = cv, legendgroup = paste0("col_", cv),
        legendgrouptitle = if (!cv %in% seen_color)
          list(text = color_col %||% "Color", font = list(size = 10)) else list(text = ""),
        showlegend = !cv %in% seen_color
      )
      seen_color <- union(seen_color, cv)
    }
  }
  # Dummy traces for shape legend — use visible="legendonly" (more reliable
  # than NA coordinates, which some plotly versions silently drop).
  for (sv in shape_levs) {
    has_shp_title <- !sv %in% seen_shape
    plt <- plotly::add_trace(plt,
      type = "scatter", mode = "markers",
      x = 0, y = 0,
      visible = "legendonly",
      marker = list(color = "#555555", symbol = sym_map[[sv]], size = 10),
      name = sv, legendgroup = paste0("shp_", sv),
      legendgrouptitle = if (has_shp_title)
        list(text = shape_col %||% "Shape", font = list(size = 10)) else list(text = ""),
      showlegend = TRUE
    )
    seen_shape <- union(seen_shape, sv)
  }
  plt %>% plotly::layout(
    title  = list(text = sprintf("PCA — %s: /%s/", res$attr_name, res$pattern),
                  x = 0, font = list(size = 12)),
    xaxis  = list(title = sprintf("PC1: %.1f%%", percentvar[1])),
    yaxis  = list(title = sprintf("PC2: %.1f%%",
                                   if (ncol(pc$x) >= 2L) percentvar[2] else 0)),
    legend = list(tracegroupgap = 20, font = list(size = 10))
  )
}

.make_targeted_pca_gg <- function(res) {
  ct         <- res$contrast
  n_pca      <- res$n_pca %||% 1000L
  feat_mat   <- res$feat_mat
  color_col  <- res$color_col
  shape_col  <- ct$attribute
  sm_sub     <- res$sm_subset
  pc_data    <- t(feat_mat)
  pc_data    <- pc_data[rowSums(!is.na(pc_data)) > 0, , drop = FALSE]
  pc_data    <- pc_data[, colSums(!is.na(pc_data)) > 0, drop = FALSE]
  if (nrow(pc_data) < 2 || ncol(pc_data) < 2)
    return(ggplot() + labs(title = "Not enough data for PCA") + theme_void())
  col_vars  <- matrixStats::colVars(pc_data, na.rm = TRUE)
  top_idx   <- order(col_vars, decreasing = TRUE)[seq_len(min(n_pca, ncol(pc_data)))]
  pc_data   <- pc_data[, top_idx, drop = FALSE]
  col_means <- colMeans(pc_data, na.rm = TRUE)
  na_idx    <- which(is.na(pc_data), arr.ind = TRUE)
  if (nrow(na_idx) > 0) pc_data[na_idx] <- col_means[na_idx[, 2]]
  pc         <- prcomp(pc_data, center = TRUE, scale. = FALSE)
  percentvar <- round(pc$sdev^2 / sum(pc$sdev^2) * 100, 1)
  all_samps  <- rownames(pc$x)
  group_labels <- factor(c(rep(ct$class1, res$n_class1), rep(ct$class2, res$n_class2)),
                         levels = c(ct$class1, ct$class2))
  get_meta <- function(col) {
    if (!is.null(sm_sub) && !is.null(col) && col %in% names(sm_sub))
      as.character(sm_sub[[col]][match(all_samps, rownames(sm_sub))])
    else as.character(group_labels)
  }
  pca_df <- data.frame(
    PC1   = pc$x[, 1],
    PC2   = if (ncol(pc$x) >= 2L) pc$x[, 2] else rep(0, nrow(pc$x)),
    color = get_meta(color_col),
    shape = get_meta(shape_col),
    label = all_samps,
    stringsAsFactors = FALSE
  )
  ggplot(pca_df, aes(x = PC1, y = PC2, color = color, shape = shape, label = label)) +
    geom_point(size = 3, alpha = 0.8) +
    ggrepel::geom_text_repel(size = 2.5, max.overlaps = 20, show.legend = FALSE) +
    labs(
      title = sprintf("PCA — %s: /%s/", res$attr_name, res$pattern),
      x     = sprintf("PC1: %.1f%%", percentvar[1]),
      y     = sprintf("PC2: %.1f%%", if (ncol(pc$x) >= 2L) percentvar[2] else 0),
      color = color_col %||% "Color",
      shape = shape_col %||% "Shape"
    ) +
    theme_classic(base_size = 12)
}

.make_targeted_boxplot_plotly <- function(res) {
  ct         <- res$contrast
  feat_mat   <- res$feat_mat
  color_col  <- res$color_col
  label_cols <- res$label_cols %||% character(0)
  sm_sub     <- res$sm_subset
  samp_means <- colMeans(feat_mat, na.rm = TRUE)
  all_samps  <- colnames(feat_mat)
  group_labels <- factor(c(rep(ct$class1, res$n_class1), rep(ct$class2, res$n_class2)),
                         levels = c(ct$class1, ct$class2))
  color_var <- if (!is.null(sm_sub) && !is.null(color_col) && color_col %in% names(sm_sub))
    as.character(sm_sub[[color_col]][match(all_samps, rownames(sm_sub))])
  else as.character(group_labels)
  hover_text <- .s4_hover_text(sm_sub, all_samps, label_cols,
    paste0("Group: ", as.character(group_labels),
           "<br>Mean Z: ", round(samp_means, 2)))
  df <- data.frame(sample_id = all_samps, mean_z = samp_means,
                   group = as.character(group_labels),
                   color_var = color_var, hover = hover_text,
                   stringsAsFactors = FALSE)
  p <- ggplot(df, aes(x = group, y = mean_z)) +
    geom_boxplot(width = 0.4, outlier.shape = NA, fill = NA,
                 color = "#333333", linewidth = 0.7) +
    geom_point(aes(color = color_var, text = hover),
               size = 3, alpha = 0.75,
               position = position_jitter(width = 0.05, seed = 42)) +
    scale_color_discrete(name = color_col %||% "Color") +
    labs(x = ct$attribute %||% "Group", y = "Mean Z-score",
         title = sprintf("Sample Means — %s: /%s/", res$attr_name, res$pattern)) +
    theme_classic() +
    theme(legend.position = "bottom", plot.title = element_text(size = 10, face = "bold"))
  plotly::ggplotly(p, tooltip = "text")
}

.make_targeted_heatmap_obj <- function(res, annot_col = NULL, show_row_names = NULL) {
  ct            <- res$contrast
  feat_mat      <- res$feat_mat
  pept_m        <- res$pept_m
  row_label_col <- res$row_label_col
  n_subclusters <- res$n_subclusters %||% 2L
  if (nrow(feat_mat) == 0 || ncol(feat_mat) == 0) return(NULL)
  n_feats <- nrow(feat_mat)

  # Cluster on the raw z-scores (correlation is scale-invariant so row-scaling
  # below won't change the dendrogram).
  row_clust <- if (n_feats >= 2L) {
    rc <- cor(t(feat_mat), use = "pairwise.complete.obs"); rc[is.na(rc)] <- 0
    hclust(as.dist(1 - rc), method = "complete")
  } else FALSE

  col_clust <- if (ncol(feat_mat) >= 2L) {
    cc <- cor(feat_mat, use = "pairwise.complete.obs"); cc[is.na(cc)] <- 0
    hclust(as.dist(1 - cc), method = "complete")
  } else FALSE

  # Row-scale for color: PhIP-seq z-scores are right-skewed (most cells near 0
  # on a beads-normalised scale), so a symmetric scale on raw values looks white.
  # Scaling each peptide to its own mean/sd across the displayed samples converts
  # the color to "relative enrichment" — which sample is high/low for this peptide.
  mat_vis <- t(scale(t(feat_mat)))
  mat_vis[!is.finite(mat_vis)] <- 0  # zero-variance rows become all-white
  cap <- max(min(quantile(abs(mat_vis), 0.99, na.rm = TRUE), 4), 1)
  col_fun <- circlize::colorRamp2(c(-cap, 0, cap), c("#2166ac", "white", "#d73027"))

  n1 <- res$n_class1; n2 <- res$n_class2
  grp_vec <- factor(c(rep(ct$class1, n1), rep(ct$class2, n2)),
                    levels = c(ct$class1, ct$class2))
  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    Group = grp_vec, col = list(Group = .grp_cols(ct)),
    annotation_name_gp = gpar(fontsize = 9),
    annotation_legend_param = list(title_gp = gpar(fontsize = 10),
                                   labels_gp = gpar(fontsize = 9)),
    simple_anno_size = unit(0.4, "cm"))

  # Row labels from peptide metadata attribute
  row_labs <- if (!is.null(pept_m) && !is.null(row_label_col) &&
                  row_label_col %in% names(pept_m))
    as.character(pept_m[[row_label_col]][match(rownames(feat_mat), rownames(pept_m))])
  else rownames(feat_mat)
  row_labs[is.na(row_labs)] <- rownames(feat_mat)[is.na(row_labs)]

  row_split <- if (!isFALSE(row_clust)) n_subclusters else NULL

  # Right-side annotation bar based on annot_col (e.g. "Reactivity: color by")
  use_annot <- !is.null(annot_col) && nchar(annot_col) > 0 &&
               !is.null(pept_m) && annot_col %in% names(pept_m)
  right_ha <- if (use_annot) {
    ann_vals     <- as.character(pept_m[[annot_col]][match(rownames(feat_mat), rownames(pept_m))])
    ann_vals[is.na(ann_vals)] <- "NA"
    # Use only categories present in this filtered set so the full palette
    # is distributed over just these organisms; golden-ratio stride ensures
    # alphabetically-adjacent names get maximally different colours.
    present_vals <- sort(unique(ann_vals[ann_vals != "NA"]))
    ann_pal      <- .assign_cat_colors_distinct(present_vals)
    ann_pal["NA"] <- "#cccccc"
    ann_f <- factor(ann_vals, levels = c(present_vals, if ("NA" %in% ann_vals) "NA"))
    do.call(ComplexHeatmap::rowAnnotation, c(
      setNames(list(ann_f), annot_col),
      list(
        col                     = setNames(list(ann_pal), annot_col),
        annotation_name_gp      = gpar(fontsize = 9),
        annotation_legend_param = list(title_gp  = gpar(fontsize = 10),
                                       labels_gp = gpar(fontsize = 9)),
        simple_anno_size        = unit(0.4, "cm"),
        show_legend             = FALSE
      )
    ))
  } else NULL

  hm <- ComplexHeatmap::Heatmap(
    mat_vis, name = "Row Z-score", col = col_fun,
    cluster_rows      = row_clust,
    cluster_columns   = col_clust,
    row_split         = row_split,
    show_row_names    = if (!is.null(show_row_names)) show_row_names else (n_feats <= 80),
    row_labels        = if (if (!is.null(show_row_names)) show_row_names else (n_feats <= 80)) row_labs else NULL,
    row_names_gp      = gpar(fontsize = 8),
    show_column_names = FALSE,
    top_annotation    = top_ha,
    na_col            = "#a5a5a5",
    rect_gp           = gpar(col = "white", lwd = 0.3),
    column_title      = sprintf("%s: /%s/ | %s vs %s | %d peptides",
                                res$attr_name, res$pattern,
                                ct$class1, ct$class2, n_feats),
    column_title_gp   = gpar(fontsize = 11, fontface = "bold"),
    heatmap_legend_param = list(title_gp = gpar(fontsize = 10),
                                labels_gp = gpar(fontsize = 9))
  )
  if (!is.null(right_ha)) hm + right_ha else hm
}

.prep_scatter_ratio <- function(res, pept_m, sr_z_thres, sr_color_col,
                                sr_top_pct, max_cats = 20L) {
  ct    <- res$contrast
  g1    <- res$g1_mat;  g2 <- res$g2_mat
  both  <- intersect(rownames(g1), rownames(g2))
  frac1 <- rowMeans(g1[both, , drop = FALSE] > sr_z_thres, na.rm = TRUE) * 100
  frac2 <- rowMeans(g2[both, , drop = FALSE] > sr_z_thres, na.rm = TRUE) * 100
  df    <- data.frame(peptide = both, x = frac2, y = frac1, stringsAsFactors = FALSE)

  has_color <- nchar(sr_color_col) > 0 && !is.null(pept_m) &&
               sr_color_col %in% names(pept_m)

  if (has_color) {
    attr_vals  <- as.character(pept_m[[sr_color_col]][match(df$peptide, rownames(pept_m))])
    # Palette over ALL values in the full column — identical input as the
    # heatmap annotation — so the same organism always gets the same colour.
    all_vals  <- sort(unique(na.omit(as.character(pept_m[[sr_color_col]]))))
    local_pal <- .assign_cat_colors_distinct(all_vals)
    top_cats   <- names(sort(table(attr_vals), decreasing = TRUE))[
                   seq_len(min(max_cats, length(unique(na.omit(attr_vals)))))]
    # Cohen's h: arcsin-sqrt variance-stabilising transform for proportions.
    # Scale-free — a jump from 0%→12.5% is weighted the same as 87.5%→100%,
    # eliminating the cone artefact produced by raw absolute differences.
    dev_score <- abs(2 * asin(sqrt(df$y / 100)) - 2 * asin(sqrt(df$x / 100)))
    n_top     <- max(1L, ceiling(nrow(df) * min(100, max(0, sr_top_pct)) / 100))
    in_top    <- rank(-dev_score, ties.method = "average") <= n_top
    # Decouple deviation ranking from category frequency:
    # top-% points always get coloured; rare/unknown categories get a neutral
    # filled colour ("top — other") rather than being silently made hollow.
    col_label <- ifelse(
      !in_top,
      "other",
      ifelse(is.na(attr_vals) | !(attr_vals %in% top_cats), "top — other", attr_vals)
    )
    df$col_label <- col_label
    df$alpha     <- ifelse(col_label == "other", 0.15,
                    ifelse(col_label == "top — other", 0.35, 0.75))
    df$shape     <- ifelse(col_label == "other", 1L, 16L)
  } else {
    df$col_label <- "all"
    df$alpha     <- 0.4
    df$shape     <- 16L
  }

  reserved <- c("other", "top — other", "all")
  cats     <- setdiff(sort(unique(df$col_label)), reserved)
  has_ot   <- "other"      %in% df$col_label
  has_top  <- "top — other" %in% df$col_label
  lvls     <- c(if ("all"       %in% df$col_label) "all",
                if (has_ot)                          "other",
                if (has_top)                         "top — other",
                cats)
  df$col_label <- factor(df$col_label, levels = lvls)
  df <- df[order(df$col_label, decreasing = TRUE), ]

  cat_pal <- local_pal[cats]
  pal     <- c(if ("all"  %in% df$col_label) c("all"        = "#2171b5"),
               if (has_ot)                    c("other"      = "grey85"),
               if (has_top)                   c("top — other" = "#888888"),
               cat_pal)
  pal     <- pal[lvls]

  list(df = df, cats = cats, cat_pal = cat_pal, pal = pal, lvls = lvls,
       has_color = has_color, ct = ct, res = res,
       sr_z_thres = sr_z_thres, sr_top_pct = sr_top_pct,
       sr_color_col = sr_color_col)
}

.make_scatter_ratio_scatter_gg <- function(prep) {
  df <- prep$df; pal <- prep$pal; ct <- prep$ct; res <- prep$res
  # Simplified 3-entry legend: Other / Top (unclassified) / attribute name
  if (prep$has_color && length(prep$cats) > 0) {
    leg_breaks <- c("other",
                    if ("top — other" %in% prep$lvls) "top — other",
                    prep$cats[1])
    leg_labels <- c("Other",
                    if ("top — other" %in% prep$lvls) "Top (unclassified)",
                    prep$sr_color_col)
  } else {
    leg_breaks <- waiver()
    leg_labels <- waiver()
  }
  ggplot(df, aes(x = x, y = y, color = col_label, alpha = alpha, shape = shape)) +
    geom_point(size = 3.6,
               position = position_jitter(width = 1.5, height = 1.5, seed = 42)) +
    scale_alpha_identity() +
    scale_shape_identity() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.7) +
    scale_color_manual(values = pal, breaks = leg_breaks, labels = leg_labels,
                       name = NULL) +
    scale_x_continuous(labels = function(x) paste0(x, "%"),
                       breaks = c(0, 25, 50, 75, 100),
                       limits = c(-2, 102),
                       expand = expansion(0)) +
    scale_y_continuous(labels = function(x) paste0(x, "%"),
                       breaks = c(0, 25, 50, 75, 100),
                       limits = c(-2, 102),
                       expand = expansion(0)) +
    labs(title = sprintf("Reactivity — %s (n=%d) vs %s (n=%d)  (z > %g)",
                         ct$class1, res$n_class1, ct$class2, res$n_class2,
                         prep$sr_z_thres),
         x = sprintf("%% reactive in %s", ct$class2),
         y = sprintf("%% reactive in %s", ct$class1)) +
    theme_classic(base_size = 14) +
    theme(axis.title        = element_text(size = 13),
          axis.text         = element_text(size = 11),
          legend.position   = "right",
          legend.text       = element_text(size = 10),
          legend.key.size   = unit(0.85, "lines"),
          legend.spacing.y  = unit(0.15, "cm"),
          plot.margin       = margin(6, 6, 6, 6))
}

.make_scatter_ratio_bar_gg <- function(prep) {
  cats <- prep$cats; cat_pal <- prep$cat_pal; ct <- prep$ct
  if (!prep$has_color || length(cats) == 0) return(NULL)

  .lighten <- function(col, amount = 0.45) {
    m <- col2rgb(col) / 255
    rgb(m[1L, ] + (1 - m[1L, ]) * amount,
        m[2L, ] + (1 - m[2L, ]) * amount,
        m[3L, ] + (1 - m[3L, ]) * amount)
  }

  colored_df <- prep$df[as.character(prep$df$col_label) %in% cats, , drop = FALSE]
  colored_df$direction <- ifelse(colored_df$y >= colored_df$x, "class1", "class2")

  bar_raw <- do.call(rbind, lapply(cats, function(cat) {
    sub <- colored_df[as.character(colored_df$col_label) == cat, ]
    data.frame(cat       = cat,
               direction = c("class1", "class2"),
               count     = c(sum(sub$direction == "class1"),
                             -sum(sub$direction == "class2")),
               stringsAsFactors = FALSE)
  }))

  totals    <- tapply(abs(bar_raw$count), bar_raw$cat, sum)
  cat_order <- names(sort(totals))
  bar_raw$cat <- factor(bar_raw$cat, levels = cat_order)

  fill_pal <- unlist(lapply(cats, function(cat) {
    setNames(c(cat_pal[[cat]], .lighten(cat_pal[[cat]])),
             c(paste0(cat, "_class1"), paste0(cat, "_class2")))
  }))
  bar_raw$fill_key <- paste0(as.character(bar_raw$cat), "_", bar_raw$direction)

  # Symmetric breaks: mirror positive pretty breaks to negative side
  max_abs    <- max(abs(bar_raw$count), 1L)
  pos_breaks <- pretty(c(0, max_abs), n = 4)
  pos_breaks <- pos_breaks[pos_breaks > 0]
  bar_breaks <- c(-rev(pos_breaks), 0L, pos_breaks)
  bar_lim    <- c(-max(pos_breaks), max(pos_breaks))

  bar_raw$hover_text <- sprintf(
    "<b>%s</b><br>%s: %d peptides",
    as.character(bar_raw$cat),
    ifelse(bar_raw$direction == "class1", ct$class1, ct$class2),
    abs(bar_raw$count)
  )

  ggplot(bar_raw, aes(x = cat, y = count, fill = fill_key, text = hover_text)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.3) +
    geom_hline(yintercept = 0, color = "grey30", linewidth = 0.6) +
    scale_fill_manual(values = fill_pal, guide = "none") +
    scale_y_continuous(breaks = bar_breaks,
                       labels = function(x) as.character(abs(x)),
                       limits = bar_lim) +
    scale_x_discrete(labels = function(x)
      sapply(x, function(s) paste(strwrap(s, width = 20L), collapse = "\n"))) +
    coord_flip() +
    labs(x = NULL,
         y = sprintf("# peptides  (← %s  |  %s →)", ct$class2, ct$class1),
         title = sprintf("Top %g%% by diagonal deviation", prep$sr_top_pct)) +
    theme_classic(base_size = 14) +
    theme(axis.text.y  = element_text(size = 11),
          axis.text.x  = element_text(size = 12),
          axis.title.x = element_text(size = 13),
          plot.title   = element_text(size = 13, face = "bold"),
          plot.margin  = margin(6, 12, 6, 2))
}

# Combined version used for file downloads
.make_scatter_ratio_gg <- function(res, pept_m = NULL,
                                   sr_z_thres = 3, sr_color_col = "",
                                   sr_top_pct = 5, max_cats = 20L) {
  prep      <- .prep_scatter_ratio(res, pept_m, sr_z_thres, sr_color_col,
                                   sr_top_pct, max_cats)
  p_scatter <- .make_scatter_ratio_scatter_gg(prep)
  p_bar     <- .make_scatter_ratio_bar_gg(prep)
  n_cats    <- length(prep$cats)
  # Height computed from bar count so bars fill their panel in saved output.
  # scatter is ~square (7 in); bar scales with number of categories.
  h_save    <- max(6, min(14, n_cats * 0.45 + 2.5))
  if (is.null(p_bar)) {
    p <- p_scatter
    attr(p, "save_dims") <- list(width = 14, height = 6)
    return(p)
  }
  p <- cowplot::plot_grid(p_scatter, p_bar, ncol = 2, rel_widths = c(1, 1),
                          align = "h", axis = "tb")
  attr(p, "save_dims") <- list(width = 24, height = h_save)
  p
}

# Grid drawing functions — draw directly to the active device (used in renderPlot + png())
# Peptide level: volcano | PCA | boxplot  (1 row × 3 cols)
# Species level: volcano only
.draw_volcano_grid <- function(res) {
  vp <- .make_volcano_gg(res)
  if (res$level == "peptide") {
    pp <- .make_pca_gg(res)
    bp <- .make_sample_boxplot_gg(res, show_legend = FALSE)
    p  <- tryCatch(
      cowplot::plot_grid(vp, pp, bp, ncol = 3L,
                         rel_widths = c(1.1, 1, 1),
                         labels = c("A", "B", "C"),
                         label_size = 11, label_fontface = "bold"),
      error = function(e) {
        n_col_lev <- if (!is.null(res$sm_subset) && !is.null(res$color_col) &&
                         res$color_col %in% names(res$sm_subset))
          length(unique(na.omit(res$sm_subset[[res$color_col]]))) else "?"
        msg <- sprintf(
          "Plot layout failed — too many legend entries.\nColor attribute '%s' has %s unique values.\nTry a column with fewer categories, or select a different color attribute.",
          res$color_col %||% "(none)", n_col_lev)
        cowplot::plot_grid(
          vp,
          ggplot() + annotate("text", x=.5, y=.5, label=msg,
                              size=3.5, hjust=.5, vjust=.5, color="#cc3300") +
            theme_void(),
          bp,
          ncol = 3L, rel_widths = c(1.1, 1, 1),
          labels = c("A", "B", "C"), label_size = 11, label_fontface = "bold")
      }
    )
    print(p)
  } else {
    print(vp)
  }
  invisible(NULL)
}

# Heatmap (left 3/4) + cluster barplots stacked (right 1/4) at peptide level
.draw_heatmap_grid <- function(res, show_row_names = NULL) {
  hm <- .make_heatmap_obj(res, show_row_names = show_row_names)
  if (is.null(hm)) {
    grid::grid.newpage()
    grid::grid.text(sprintf("No features with Fisher p ≤ %.3f", res$fpval),
                    gp = gpar(fontsize = 12, col = "grey50"))
    return(invisible(NULL))
  }
  has_bars <- res$level == "peptide" && !is.null(res$clust_assign) &&
              !is.null(res$hm_pept_species_f)
  if (has_bars) {
    hm_grob <- grid::grid.grabExpr(
      ComplexHeatmap::draw(hm, heatmap_legend_side  = "right",
                           annotation_legend_side = "right",
                           merge_legends = TRUE))
    b1 <- ggplotGrob(.make_cluster_bar_gg(res, 1L))
    b2 <- ggplotGrob(.make_cluster_bar_gg(res, 2L))
    # Force identical panel widths so both x-axes span the same physical length
    shared_widths <- grid::unit.pmax(b1$widths, b2$widths)
    b1$widths <- shared_widths
    b2$widths <- shared_widths
    gridExtra::grid.arrange(
      hm_grob, b1, b2,
      layout_matrix = rbind(c(1L, 2L),
                            c(1L, 3L)))
  } else {
    ComplexHeatmap::draw(hm, heatmap_legend_side  = "right",
                         annotation_legend_side = "right",
                         merge_legends = TRUE)
  }
}

# ── Vectorized stat helpers ───────────────────────────────────────────────────

# Vectorized Wilcoxon rank-sum test (normal approximation, no exact).
# Fast path: full rowRanks when no NAs; row-by-row fallback otherwise.
.wilcoxon_rows <- function(mat1, mat2) {
  n1 <- ncol(mat1); n2 <- ncol(mat2)
  nr <- nrow(mat1)
  if (n1 < 2L || n2 < 2L) return(rep(NA_real_, nr))
  if (all(is.finite(mat1)) && all(is.finite(mat2))) {
    rnks  <- matrixStats::rowRanks(cbind(mat1, mat2), ties.method = "average")
    W     <- rowSums(rnks[, seq_len(n1), drop = FALSE]) - n1 * (n1 + 1L) / 2
    sigma <- sqrt(n1 * n2 * (n1 + n2 + 1L) / 12)
    return(2 * pnorm(-abs((W - n1 * n2 / 2) / sigma)))
  }
  vapply(seq_len(nr), function(i) {
    x1 <- mat1[i, ][is.finite(mat1[i, ])]
    x2 <- mat2[i, ][is.finite(mat2[i, ])]
    if (length(x1) < 2L || length(x2) < 2L) return(NA_real_)
    tryCatch(wilcox.test(x1, x2, exact = FALSE)$p.value,
             error   = function(e) NA_real_,
             warning = function(w) wilcox.test(x1, x2, exact = FALSE)$p.value)
  }, FUN.VALUE = numeric(1))
}

# Vectorized two-sided Fisher exact test via hypergeometric distribution.
# Uses min-of-tails × 2 which matches fisher.test() for 2×2 tables.
.fisher_rows <- function(mat1, mat2, threshold) {
  g1_pos <- rowSums(mat1 >= threshold, na.rm = TRUE)
  g2_pos <- rowSums(mat2 >= threshold, na.rm = TRUE)
  g1_neg <- rowSums(mat1  < threshold, na.rm = TRUE)
  g2_neg <- rowSums(mat2  < threshold, na.rm = TRUE)
  m   <- g1_pos + g2_pos          # total positives across both groups
  ntot <- m + g1_neg + g2_neg     # grand total
  n1  <- g1_pos + g1_neg          # group-1 total
  valid <- (m > 0L) & ((ntot - m) > 0L) & (n1 > 0L) & ((ntot - n1) > 0L)
  pvals <- rep(NA_real_, length(g1_pos))
  if (any(valid)) {
    p_lo <- phyper(g1_pos[valid],       m[valid], ntot[valid] - m[valid], n1[valid])
    p_hi <- phyper(g1_pos[valid] - 1L,  m[valid], ntot[valid] - m[valid], n1[valid],
                   lower.tail = FALSE)
    pvals[valid] <- pmin(1, 2 * pmin(p_lo, p_hi))
  }
  pvals
}

# ── DA analysis core (reused by Section 2 and Section 3 batch export) ──────────

.run_da_analysis <- function(
  ct, zscore, pept_m, sm,
  mask_choice   = "none",
  bb            = TRUE,
  level         = "peptide",
  z_thres       = 3,
  fpval         = 0.05,
  wilcox_pval   = 0.05,
  fdelta        = 1,
  n_subclusters = 2L,
  n_pca         = 1000L,
  shape_col     = NULL,
  color_col     = NULL,
  mode          = "prior",
  method_prior  = "fraction",
  method_post   = "stouffer",
  min_frac      = 0.3,
  min_pepts     = 2L,
  annot_col     = NULL,
  n_sp_legend   = 50L,
  pval_mask     = NULL,
  padj_mask     = NULL,
  progress_fn   = NULL
) {
  pset <- function(v, d = "") if (!is.null(progress_fn)) progress_fn(v, d)

  # ── Apply beads mask ──────────────────────────────────────────────────────
  mask <- switch(mask_choice, pval = pval_mask, padj = padj_mask, NULL)
  m    <- zscore
  if (!is.null(mask)) m <- ifelse(mask, m, if (bb) 0 else NA_real_)

  # ── Filter samples by contrast ────────────────────────────────────────────
  pset(0.1, "Filtering samples…")
  meta_filt <- apply_stored_filters(sm, ct$filters)
  g1_ids    <- rownames(meta_filt[
    as.character(meta_filt[[ct$attribute]]) == ct$class1, , drop = FALSE])
  g2_ids    <- rownames(meta_filt[
    as.character(meta_filt[[ct$attribute]]) == ct$class2, , drop = FALSE])
  if (length(g1_ids) < 2 || length(g2_ids) < 2)
    stop(sprintf("Need ≥ 2 samples per group. Found %d ('%s') and %d ('%s').",
                 length(g1_ids), ct$class1, length(g2_ids), ct$class2))

  g1_mat <- m[, g1_ids, drop = FALSE]
  g2_mat <- m[, g2_ids, drop = FALSE]

  # ── Species-level aggregation ─────────────────────────────────────────────
  hm_thres <- z_thres
  trust_sp  <- NULL   # species × samples count of unmasked peptides (filled below)
  if (level == "species") {
    pset(0.2, "Aggregating by species…")
    if (is.null(annot_col) || !annot_col %in% names(pept_m))
      stop("Annotation column '", annot_col %||% "<unset>", "' not found in peptide metadata.")
    method <- if (mode == "prior") method_prior else method_post
    grps   <- pept_m[[annot_col]][match(rownames(zscore), rownames(pept_m))]
    valid  <- !is.na(grps)

    g1_agg <- aggregate_by_level(g1_mat[valid, , drop = FALSE], grps[valid], mode, method, z_thres)
    g2_agg <- aggregate_by_level(g2_mat[valid, , drop = FALSE], grps[valid], mode, method, z_thres)

    all_rows <- union(rownames(g1_agg), rownames(g2_agg))
    g1_full  <- matrix(0, nrow = length(all_rows), ncol = length(g1_ids),
                       dimnames = list(all_rows, g1_ids))
    g2_full  <- matrix(0, nrow = length(all_rows), ncol = length(g2_ids),
                       dimnames = list(all_rows, g2_ids))
    if (nrow(g1_agg) > 0) g1_full[rownames(g1_agg), ] <- g1_agg
    if (nrow(g2_agg) > 0) g2_full[rownames(g2_agg), ] <- g2_agg

    hm_thres <- if (mode == "prior") {
      if (method %in% c("fraction", "mean")) min_frac else min_pepts
    } else z_thres

    keep <- if (mode == "prior" && method == "fraction") {
      matrixStats::rowMaxs(cbind(g1_full, g2_full), na.rm = TRUE) >= min_frac
    } else if (mode == "prior" && method %in% c("count", "sum", "mean")) {
      matrixStats::rowMaxs(cbind(g1_full, g2_full), na.rm = TRUE) >= min_pepts
    } else rep(TRUE, nrow(g1_full))
    g1_mat <- g1_full[keep, , drop = FALSE]
    g2_mat <- g2_full[keep, , drop = FALSE]

    # Per species-sample: count unmasked peptides (used later for untrusted overlay)
    if (!is.null(mask)) {
      mask_valid <- mask[rownames(zscore)[valid], c(g1_ids, g2_ids), drop = FALSE] * 1L
      trust_sp   <- rowsum(mask_valid, grps[valid])
    }
  }

  if (nrow(g1_mat) == 0) stop("No features remaining after aggregation / filtering.")

  # ── Wilcoxon rank-sum test (vectorized) ──────────────────────────────────
  pset(0.4, "Wilcoxon tests…")
  nr    <- nrow(g1_mat)
  pvals <- .wilcoxon_rows(g1_mat, g2_mat)

  mean_g1   <- rowMeans(g1_mat, na.rm = TRUE)
  mean_g2   <- rowMeans(g2_mat, na.rm = TRUE)
  delta     <- mean_g2 - mean_g1
  delta_log <- log10(pmax(abs(delta), 1e-10)) * sign(delta)

  DE <- dplyr::case_when(
    delta_log >  fdelta & !is.na(pvals) & pvals <= wilcox_pval ~ "UP",
    delta_log < -fdelta & !is.na(pvals) & pvals <= wilcox_pval ~ "DOWN",
    .default = "NS"
  )

  wilcox_tbl <- data.frame(
    feature   = rownames(g1_mat),
    mean_g1   = mean_g1, mean_g2  = mean_g2,
    delta     = delta,   delta_log = delta_log,
    pval      = pvals,   DE        = DE,
    row.names = NULL, stringsAsFactors = FALSE
  )

  # ── Fisher exact test per feature (vectorized) ───────────────────────────
  pset(0.7, "Fisher tests…")
  fisher_pvals <- .fisher_rows(g1_mat, g2_mat, hm_thres)
  names(fisher_pvals) <- rownames(g1_mat)

  # ── Pre-compute heatmap clustering ────────────────────────────────────────
  pset(0.85, "Pre-computing heatmap clustering…")
  sig_feats_hm <- names(fisher_pvals)[!is.na(fisher_pvals) & fisher_pvals <= fpval]
  row_clust    <- FALSE
  clust_assign <- NULL
  if (length(sig_feats_hm) >= 2) {
    hm_tmp <- cbind(g1_mat[sig_feats_hm, , drop = FALSE],
                    g2_mat[sig_feats_hm, , drop = FALSE])
    nm <- is.na(hm_tmp)
    hm_tmp[!nm & hm_tmp <  hm_thres] <- 0
    hm_tmp[!nm & hm_tmp >= hm_thres] <- 1
    hm_tmp[nm] <- NA
    if (nrow(hm_tmp) >= 2) {
      row_cor      <- cor(t(hm_tmp), use = "pairwise.complete.obs")
      row_cor[is.na(row_cor)] <- 0
      row_clust    <- hclust(as.dist(1 - row_cor), method = "complete")
      k_cut        <- min(n_subclusters, nrow(hm_tmp))
      clust_assign <- cutree(row_clust, k = k_cut)
      names(clust_assign) <- sig_feats_hm
    }
  }

  # ── Pre-compute untrusted mask for heatmap ───────────────────────────────
  hm_untrusted <- NULL
  if (!is.null(mask) && length(sig_feats_hm) > 0) {
    all_ids_hm <- c(g1_ids, g2_ids)
    hm_untrusted <- if (level == "peptide") {
      # Peptide level: untrusted = cell was masked by the beads filter
      !mask[sig_feats_hm, all_ids_hm, drop = FALSE]
    } else {
      # Species level: untrusted = no unmasked peptides contributed to this species-sample
      trust_sp[sig_feats_hm, all_ids_hm, drop = FALSE] == 0L
    }
  }

  # ── Pre-compute species annotation for heatmap ────────────────────────────
  hm_pept_species_f <- NULL
  hm_sp_colors      <- NULL
  if (!is.null(pept_m) && length(sig_feats_hm) > 0 &&
      !is.null(annot_col) && annot_col %in% names(pept_m)) {
    sp_raw <- pept_m[[annot_col]][match(sig_feats_hm, rownames(pept_m))]
    sp_raw[is.na(sp_raw)] <- "Other"
    top_n_sp  <- as.integer(n_sp_legend)
    sp_counts <- sort(table(sp_raw), decreasing = TRUE)
    top_sp    <- names(sp_counts)[seq_len(min(top_n_sp, length(unique(sp_raw))))]
    top_sp    <- top_sp[top_sp != "Other"]
    sp_cat    <- ifelse(sp_raw %in% top_sp, sp_raw, "Other")
    sp_lvls   <- c(top_sp, "Other")
    # Distinct pastel palette — same function as reactivity for cross-plot consistency
    all_sp_vals  <- sort(unique(na.omit(as.character(pept_m[[annot_col]]))))
    global_pal   <- .assign_cat_colors_distinct(all_sp_vals)
    hm_sp_colors <- c(global_pal[top_sp], "Other" = "white")
    hm_pept_species_f <- factor(sp_cat, levels = sp_lvls)
    names(hm_pept_species_f) <- sig_feats_hm
  }

  all_ids   <- c(g1_ids, g2_ids)
  sm_subset <- if (!is.null(meta_filt))
    meta_filt[intersect(all_ids, rownames(meta_filt)), , drop = FALSE]
  else NULL

  pset(1, "Done.")
  list(ok                = TRUE,
       wilcox_tbl        = wilcox_tbl,
       fisher_pvals      = fisher_pvals,
       g1_mat            = g1_mat,
       g2_mat            = g2_mat,
       contrast          = ct,
       fpval             = fpval,
       fdelta            = fdelta,
       z_thres           = z_thres,
       hm_thres          = hm_thres,
       level             = level,
       n_class1          = length(g1_ids),
       n_class2          = length(g2_ids),
       n_pca             = as.integer(n_pca),
       outlier_q         = 0.01,
       n_subclusters     = n_subclusters,
       shape_col         = shape_col,
       color_col         = color_col,
       sm_subset         = sm_subset,
       row_clust         = row_clust,
       clust_assign      = clust_assign,
       hm_pept_species_f = hm_pept_species_f,
       hm_sp_colors      = hm_sp_colors,
       hm_untrusted      = hm_untrusted)
}

# ── UI ─────────────────────────────────────────────────────────────────────────

addResourcePath("images", "images")

ui <- page_sidebar(
  title = tags$div(
    style = "position: relative; width: 100%; color: #ffffff;",
    tags$span(icon("flask"), " Phage Immunoprecipitation (PhIP-seq) pipeline"),
    tags$img(
      src     = "images/logo.png",
      style   = "position: absolute; right: 0; top: 50%; transform: translateY(-50%); height: 60px; object-fit: contain;",
      onerror = "this.style.display='none'"
    )
  ),
  theme        = bs_theme(bootswatch = "flatly", primary = "#2c7bb6"),
  window_title = "PhIP-seq Pipeline",
  includeCSS("www/styles.css"),
  sidebar = sidebar(
    width = 210,
    tags$div(class = "section-label", "Quality Control"),
    uiOutput("step_nav_ui"),
    tags$div(class = "step-divider"),
    tags$div(class = "section-label", "Data Analysis"),
    uiOutput("da_nav_ui")
  ),
  uiOutput("main_content")
)

# ── Server ─────────────────────────────────────────────────────────────────────

server <- function(input, output, session) {

  rv <- reactiveValues(
    current_step     = 0L,
    step0_done       = FALSE,
    step1_done       = FALSE,
    step2_done       = FALSE,
    step3_done       = FALSE,
    step4_done       = FALSE,
    # step 0
    raw_counts       = NULL,
    peptide_metadata = NULL,
    sample_metadata  = NULL,
    # step 0 UI state
    preview_expanded = FALSE,
    # step 1 — outputs
    sm_collapsed     = NULL,
    lcpms_ctrl       = NULL,
    cpms_f_trt       = NULL,
    lcpms_f_trt      = NULL,
    lcpms_f_beads    = NULL,
    pept_meta_f      = NULL,
    pval_mask        = NULL,
    padj_mask        = NULL,
    # step 1 — cached result + saved settings for navigation
    s1_res           = NULL,
    s1_cfg           = NULL,
    # step 2 — outputs
    lcpms_combat     = NULL,
    # step 2 — cached results + saved settings
    s2_explore_res   = NULL,
    s2_combat_res    = NULL,
    s2_cfg           = NULL,
    # matrix forwarded to step 3 (NULL = use original lcpms_f_trt)
    lcpms_for_zs     = NULL,
    # step 3 — outputs
    zscore_mat       = NULL,
    # step 3 — cached result + saved settings
    s3_res           = NULL,
    s3_cfg           = NULL,
    # step 4 — saved settings
    s4_cfg           = list(),
    # data analysis workflow
    current_workflow     = "qc",  # "qc" | "da"
    da_initialized       = FALSE,
    sm_trt               = NULL,  # TRT sample metadata preserved after QC cleanup
    da_step              = 1L,    # current DA section
    da_contrasts         = list(),# named list of defined contrasts
    da_filter_ids        = character(0), # IDs of active filter rows
    da_next_filter_id    = 1L,    # monotonic ID counter for filter rows
    # resume-from-QC
    da_resume_loaded     = FALSE,
    da_resume_error      = NULL,
    # contrast import
    da_import_parsed     = NULL,
    # DA Section 2 result cache
    da_s2_res            = NULL,
    da_s2_plot1_expanded = FALSE,
    da_s2_plot2_expanded = FALSE,
    da_s3_zip_path       = NULL,
    da_s3_zip_ready      = FALSE,
    da_s3_last_errors    = list(),
    da_s3_n_ok           = 0L,
    da_s4_res            = NULL,
    da_s4_expanded       = FALSE
  )

  # ── Navigation ──────────────────────────────────────────────────────────────

  output$step_nav_ui <- renderUI({
    steps <- list(list(0L,"Load Data"), list(1L,"Normalize"),
                  list(2L,"Batch Correct"), list(3L,"Z-score"),
                  list(4L,"PCA Overview"), list(5L,"Export"))
    done  <- c(if (rv$step0_done) 0L, if (rv$step1_done) 1L,
               if (rv$step2_done) 2L, if (rv$step3_done) 3L,
               if (rv$step4_done) 4L)
    tags$div(class = "step-nav", lapply(steps, function(s) {
      num <- s[[1]]; lbl <- s[[2]]
      state <- if (num == rv$current_step) "current"
               else if (num %in% done) "done" else "locked"
      step_nav_item(num, lbl, state)
    }))
  })

  observeEvent(input$go_step, { rv$current_step <- as.integer(input$go_step) })

  output$da_nav_ui <- renderUI({
    if (rv$current_workflow == "da") {
      da_steps <- list(list(1L, "Define Contrasts"), list(2L, "Plot Results"),
                       list(3L, "Targeted Analysis"), list(4L, "Save Analysis"))
      da_done  <- if (length(rv$da_contrasts) > 0) c(1L, 2L, 3L, 4L) else integer(0)
      tags$div(class = "step-nav", lapply(da_steps, function(s) {
        num   <- s[[1]]; lbl <- s[[2]]
        state <- if (num == rv$da_step) "current"
                 else if (num %in% da_done) "done" else "locked"
        item  <- step_nav_item(num, lbl, state)
        if (state == "done")
          tags$div(onclick = sprintf(
            "Shiny.setInputValue('go_da_step',%d,{priority:'event'})", num), item)
        else item
      }))
    } else if (rv$step3_done) {
      tags$div(class = "step-nav",
        tags$div(
          onclick = "Shiny.setInputValue('init_da', Date.now(), {priority:'event'})",
          tags$div(class = "step-item step-done",
            icon("circle-play", class = "step-icon"),
            tags$span(class = "step-label", "DA: Initialize →"))
        )
      )
    } else {
      tags$div(class = "step-nav",
        step_nav_item("DA", "Data Analysis", "locked"))
    }
  })

  observeEvent(input$go_da_step, {
    rv$da_step <- as.integer(input$go_da_step)
  })

  observeEvent(input$init_da, {
    req(rv$step3_done, rv$current_workflow == "qc")
    # Preserve TRT sample metadata before wiping sm_collapsed (skip if resume already set it)
    if (is.null(rv$sm_trt))
      rv$sm_trt <- rv$sm_collapsed[colnames(rv$lcpms_f_trt), , drop = FALSE]
    # Release all QC-only heavy objects
    rv$raw_counts      <- NULL
    rv$peptide_metadata <- NULL
    rv$sample_metadata  <- NULL
    rv$sm_collapsed    <- NULL
    rv$lcpms_ctrl      <- NULL
    rv$lcpms_f_trt     <- NULL
    rv$lcpms_f_beads   <- NULL
    rv$lcpms_for_zs    <- NULL
    rv$lcpms_combat    <- NULL
    rv$s1_res          <- NULL
    rv$s2_explore_res  <- NULL
    rv$da_batch_col    <- if (!is.null(rv$s2_combat_res)) rv$s2_combat_res$batch_col else rv$s2_cfg$batch_col
    rv$s2_combat_res   <- NULL
    rv$s3_res          <- NULL
    gc()
    rv$da_initialized   <- TRUE
    rv$da_step          <- 1L
    rv$current_workflow <- "da"
  })

  # ── Content router ──────────────────────────────────────────────────────────

  locked_ui <- function(needed) {
    card(fill = FALSE, card_body(tags$div(class = "step-placeholder",
      icon("lock", class = "fa"), tags$h5("Step locked"),
      tags$p(paste("Complete", needed, "first.")))))
  }

  placeholder_ui <- function(step_num, ico, title) {
    card(fill = FALSE,
      card_header(tags$span(icon(ico), " ", title), class = "bg-primary text-white"),
      card_body(tags$div(class = "step-placeholder",
        icon("hammer", class = "fa"), tags$h5("Coming next"),
        tags$p(sprintf("Step %d will be built here.", step_num)))))
  }

  da_router <- function() {
    switch(as.character(rv$da_step),
      "1" = da_step1_ui(),
      "2" = da_step2_ui(),
      "3" = da_step4_ui(),   # Targeted Analysis
      "4" = da_step3_ui()    # Save Analysis
    )
  }

  da_step2_ui <- function() {
    pept_m   <- rv$pept_meta_f
    pm_cols  <- if (!is.null(pept_m)) names(pept_m) else character(0)
    sm       <- rv$sm_trt
    sm_cols  <- if (!is.null(sm)) names(sm) else character(0)
    ct_names <- names(rv$da_contrasts)
    sp_def   <- detect_col_name(pm_cols, c("Species","Organism","species","organism"))
    has_pval <- !is.null(rv$pval_mask)
    has_padj <- !is.null(rv$padj_mask)
    mask_choices <- c("None" = "none")
    if (has_pval) mask_choices <- c(mask_choices, "p-val mask" = "pval")
    if (has_padj) mask_choices <- c(mask_choices, "padj mask"  = "padj")
    batch_def <- rv$da_batch_col %||% sm_cols[1]
    ct_sel   <- isolate(input$da_s2_contrast) %||% ct_names[1]
    ct_def   <- rv$da_contrasts[[ct_sel]]
    shape_def <- if (!is.null(ct_def) && ct_def$attribute %in% sm_cols)
                   ct_def$attribute else sm_cols[1]

    cfg_section <- function(title, ...)
      tags$div(class = "border rounded p-2 mb-2",
        tags$div(class = "small fw-semibold text-muted mb-2", title), ...)

    card(fill = FALSE,
      card_header(tags$span(icon("chart-bar"), " DA — Section 2: Plot Results"),
                  class = "bg-success text-white"),
      card_body(
        # ── Top: Configuration ──────────────────────────────────────────────────
        tags$div(style = "position: relative; z-index: 10;",
          tags$h6("Configuration", class = "fw-semibold mb-2"),
          # Row 1: contrast, mask, BB, run button
          layout_columns(col_widths = c(4, 3, 3, 2),
            selectInput("da_s2_contrast", "Contrast",
                        choices = ct_names, selected = ct_names[1]),
            if (has_pval || has_padj)
              radioButtons("da_s2_mask", "Beads mask", choices = mask_choices,
                           selected = if (has_pval) "pval" else "none", inline = TRUE)
            else
              tags$fieldset(disabled = NA,
                radioButtons("da_s2_mask", "Beads mask", choices = mask_choices,
                             selected = "none", inline = TRUE),
                tags$p(class = "text-muted small mb-0",
                       icon("circle-info"), " No masks — zero-replace mode.")
              ),
            if (has_pval || has_padj)
              div(class = "d-flex align-items-center pt-4",
                  checkboxInput("da_s2_bb", "Below-beads → 0", value = TRUE))
            else
              tags$fieldset(disabled = NA,
                div(class = "d-flex align-items-center pt-4",
                    checkboxInput("da_s2_bb", "Below-beads → 0", value = FALSE))
              ),
            div(class = "d-flex align-items-end pb-1",
                actionButton("da_s2_run", list(icon("play"), " Run"),
                             class = "btn-success w-100"))
          ),
          # ── Presence/Absence (heatmap) ────────────────────────────────────
          cfg_section("Presence/Absence analysis (Heatmap)",
            layout_columns(col_widths = c(3, 3, 3, 3),
              numericInput("da_s2_z_thres", "Reactivity threshold (z >)",
                           value = 3, min = 0, max = 20, step = 0.5),
              numericInput("da_s2_n_subclusters", "Number of subclusters",
                           value = 2L, min = 1L, max = 10L, step = 1L),
              numericInput("da_s2_fpval", "Fisher p-val cutoff",
                           value = 0.05, min = 0.001, max = 0.5, step = 0.005),
              numericInput("da_s2_n_sp_legend", "Max species in legend",
                           value = 50L, min = 5L, max = 200L, step = 5L)
            )
          ),
          # ── Difference in response strength ─────────────────────────────
          cfg_section("Difference in response strength (Volcano)",
            layout_columns(col_widths = c(2, 2, 2, 3, 3),
              numericInput("da_s2_wilcox_pval", "p-val cutoff",
                           value = 0.05, min = 0.001, max = 0.5, step = 0.005),
              numericInput("da_s2_fdelta", "logFoldChange (b = 10)",
                           value = 1, min = 0, max = 3, step = 0.05),
              numericInput("da_s2_n_pca", "Top N peptides (PCA)",
                           value = 1000L, min = 50L, max = 5000L, step = 50L),
              selectInput("da_s2_shape_col", "PCA shape attribute",
                          choices = sm_cols, selected = shape_def),
              selectInput("da_s2_color_col", "PCA color attribute",
                          choices = sm_cols, selected = batch_def)
            )
          ),
          # ── Reactivity ───────────────────────────────────────────────────
          cfg_section("Reactivity",
            layout_columns(col_widths = c(4, 4, 4),
              selectInput("da_s2_annot_col", "Peptide color label",
                          choices  = c("(none)" = "", pm_cols),
                          selected = sp_def %||% ""),
              numericInput("da_s2_sr_z_thres", "Reactivity threshold (z >)",
                           value = 3, min = 0, max = 20, step = 0.5),
              numericInput("da_s2_sr_top_pct", "Color top % by diagonal deviation",
                           value = 5, min = 1, max = 100, step = 1),
              numericInput("da_s2_sr_max_cats", "Max categories in legend",
                           value = 20, min = 1, max = 50, step = 1)
            )
          ),
          # ── Analysis level ───────────────────────────────────────────────
          cfg_section("Analysis level",
            radioButtons("da_s2_level", NULL,
                         choices = c("By peptide" = "peptide",
                                     "Collapsed"  = "species"),
                         selected = "peptide", inline = TRUE),
            conditionalPanel("input.da_s2_level === 'species'",
              layout_columns(col_widths = c(4, 4, 4),
                tags$div(
                  tags$p(class = "small text-muted mb-1",
                         "Collapse by: uses Peptide color label attribute above"),
                  uiOutput("da_s2_annot_info")
                ),
                radioButtons("da_s2_mode", "Aggregation mode",
                             choices = c("Prior — binarize then aggregate" = "prior",
                                         "Posterior — aggregate then threshold" = "posterior"),
                             selected = "prior"),
                tags$div(
                  conditionalPanel("input.da_s2_mode === 'prior'",
                    selectInput("da_s2_method_prior", "Method",
                                choices = c("Fraction reactive" = "fraction",
                                            "Count reactive"   = "count",
                                            "Sum reactive"     = "sum",
                                            "Mean reactive"    = "mean"),
                                selected = "fraction"),
                    conditionalPanel("input.da_s2_method_prior === 'fraction'",
                      numericInput("da_s2_min_frac", "Min reactive fraction",
                                   value = 0.3, min = 0, max = 1, step = 0.05)),
                    conditionalPanel("input.da_s2_method_prior === 'count'",
                      numericInput("da_s2_min_pepts", "Min reactive peptides",
                                   value = 2, min = 1, step = 1))
                  ),
                  conditionalPanel("input.da_s2_mode === 'posterior'",
                    selectInput("da_s2_method_post", "Method",
                                choices = c("Stouffer (sum/√n)" = "stouffer",
                                            "Sum"               = "sum",
                                            "Mean"              = "mean"),
                                selected = "stouffer")
                  )
                )
              )
            )
          )
        ),
        # ── Bottom: Results ─────────────────────────────────────────────────────
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("da_s2_results_ui")
        )
      )
    )
  }

  da_step3_ui <- function() {
    pept_m   <- rv$pept_meta_f
    sm       <- rv$sm_trt
    sm_cols  <- if (!is.null(sm))     names(sm)     else character(0)
    pm_cols  <- if (!is.null(pept_m)) names(pept_m) else character(0)
    ct_names <- names(rv$da_contrasts)
    sp_def   <- detect_col_name(pm_cols, c("Species","Organism","species","organism")) %||% pm_cols[1]
    batch_def <- rv$da_batch_col %||% sm_cols[1]

    has_pval <- !is.null(rv$pval_mask)
    has_padj <- !is.null(rv$padj_mask)
    mask_choices <- c("None" = "none")
    if (has_pval) mask_choices <- c(mask_choices, "p-val mask" = "pval")
    if (has_padj) mask_choices <- c(mask_choices, "padj mask"  = "padj")

    cfg_sec <- function(title, ...)
      tags$div(class = "border rounded p-2 mb-2",
        tags$div(class = "small fw-semibold text-muted mb-2", title), ...)

    card(fill = FALSE,
      card_header(tags$span(icon("images"), " DA — Section 3: Save Analysis"),
                  class = "bg-info text-white"),
      card_body(
        layout_columns(col_widths = c(7, 5),

          # ── Left: Settings ────────────────────────────────────────────────
          tags$div(
            cfg_sec("Presence/Absence analysis (Heatmap)",
              layout_columns(col_widths = c(3, 3, 3, 3),
                numericInput("da_s3_z_thres",       "Reactivity threshold (z >)", 3,    min = 0, step = 0.5),
                numericInput("da_s3_n_subclusters", "Subclusters",                2L,   min = 1, step = 1),
                numericInput("da_s3_fpval",         "Fisher p-val",               0.05, min = 0, max = 1, step = 0.01),
                numericInput("da_s3_n_sp_legend",   "Max species legend",         50L,  min = 1, step = 1)
              )
            ),
            cfg_sec("Difference in response strength (Volcano)",
              layout_columns(col_widths = c(3, 3, 3, 3),
                numericInput("da_s3_wilcox_pval", "p-val cutoff",         0.05,  min = 0, max = 1, step = 0.01),
                numericInput("da_s3_fdelta",      "logFoldChange (b=10)", 1,     min = 0, step = 0.1),
                numericInput("da_s3_n_pca",       "Top N (PCA)",          1000L, min = 10, step = 100),
                selectInput("da_s3_color_col",    "Color attr",  sm_cols, selected = batch_def)
              )
            ),
            cfg_sec("Reactivity",
              layout_columns(col_widths = c(4, 4, 4),
                selectInput("da_s3_annot_col", "Peptide color label",
                            choices = c("(none)" = "", pm_cols), selected = sp_def %||% ""),
                numericInput("da_s3_sr_z_thres",  "Reactivity threshold (z >)", 3,   min = 0, max = 20, step = 0.5),
                numericInput("da_s3_sr_top_pct", "Color top % by diagonal deviation",
                             value = 5, min = 1, max = 100, step = 1),
                numericInput("da_s3_sr_max_cats", "Max categories in legend",
                             value = 20, min = 1, max = 50, step = 1)
              )
            ),
            cfg_sec("Targeted Analysis (optional — one subfolder per contrast)",
              checkboxInput("da_s3_ta_enabled",
                            "Include targeted analysis in export", FALSE),
              conditionalPanel(
                "input.da_s3_ta_enabled",
                layout_columns(col_widths = c(6, 6),
                  selectInput("da_s3_ta_pept_attr",   "Peptide attribute (filter)",
                              choices = pm_cols),
                  textInput("da_s3_ta_pattern",        "Category pattern (regex)",
                            placeholder = "e.g. influenza")
                ),
                layout_columns(col_widths = c(4, 4, 4),
                  selectInput("da_s3_ta_sr_color_col",
                              "Peptide color label",
                              choices = c("(none)" = "", pm_cols),
                              selected = sp_def %||% ""),
                  selectInput("da_s3_ta_color_col",    "PCA color attribute",
                              choices = sm_cols, selected = batch_def),
                  numericInput("da_s3_ta_n_pca",        "Top N peptides (PCA)",
                               1000L, min = 10, step = 100)
                ),
                layout_columns(col_widths = c(3, 3, 3, 3),
                  numericInput("da_s3_ta_n_subclusters","Heatmap row subclusters",
                               2L, min = 1, step = 1),
                  numericInput("da_s3_ta_sr_z_thres",  "Reactivity threshold (z >)",
                               3, min = 0, max = 20, step = 0.5),
                  numericInput("da_s3_ta_sr_top_pct",  "Color top % by deviation",
                               5, min = 1, max = 100, step = 1),
                  numericInput("da_s3_ta_sr_max_cats", "Max categories in legend",
                               20, min = 1, max = 50, step = 1)
                )
              )
            ),
            cfg_sec("Analysis levels (one subfolder per selection)",
              checkboxGroupInput("da_s3_levels", NULL,
                                 choices  = c("By peptide" = "peptide", "Collapsed" = "species"),
                                 selected = c("peptide", "species"), inline = TRUE),
              conditionalPanel(
                "input.da_s3_levels && input.da_s3_levels.indexOf('species') > -1",
                layout_columns(col_widths = c(4, 8),
                  tags$p(class = "small text-muted mb-1",
                         "Collapse by: uses Peptide color label from Reactivity above"),
                  tags$div(
                    tags$div(class = "small fw-semibold text-muted mb-1",
                             "Collapse methods (one subfolder each)"),
                    checkboxGroupInput("da_s3_collapse_methods", NULL,
                      choices = c(
                        "Prior / Fraction reactive" = "prior|fraction",
                        "Prior / Count reactive"    = "prior|count",
                        "Prior / Sum reactive"      = "prior|sum",
                        "Prior / Mean reactive"     = "prior|mean",
                        "Posterior / Stouffer"      = "posterior|stouffer",
                        "Posterior / Sum"           = "posterior|sum",
                        "Posterior / Mean"          = "posterior|mean"
                      ),
                      selected = c("prior|fraction", "posterior|stouffer"),
                      inline   = TRUE
                    )
                  )
                ),
                layout_columns(col_widths = c(6, 6),
                  numericInput("da_s3_min_frac",  "Min reactive fraction", 0.3, min = 0, max = 1, step = 0.05),
                  numericInput("da_s3_min_pepts", "Min reactive peptides", 2L,  min = 1, step = 1)
                )
              )
            ),
            cfg_sec("Beads masks (one subfolder per selection)",
              if (has_pval || has_padj)
                layout_columns(col_widths = c(8, 4),
                  checkboxGroupInput("da_s3_masks", NULL,
                                     choices  = mask_choices,
                                     selected = names(mask_choices), inline = TRUE),
                  checkboxInput("da_s3_bb", "Below-beads → 0", TRUE)
                )
              else
                tags$fieldset(disabled = NA,
                  layout_columns(col_widths = c(8, 4),
                    checkboxGroupInput("da_s3_masks", NULL,
                                       choices  = mask_choices,
                                       selected = character(0), inline = TRUE),
                    checkboxInput("da_s3_bb", "Below-beads → 0", FALSE)
                  ),
                  tags$p(class = "text-muted small mb-0",
                         icon("circle-info"), " No masks — zero-replace mode was used during normalization.")
                )
            )
          ),

          # ── Right: Contrast selection + Run + Download ────────────────────
          card(fill = FALSE,
            card_header(tagList(icon("list-check"), " Run & Export"),
                        class = "bg-secondary text-white"),
            card_body(
              tags$strong("Select contrasts:"),
              tags$div(class = "mt-1 mb-2",
                checkboxGroupInput("da_s3_contrasts", NULL,
                                   choices  = ct_names,
                                   selected = ct_names)
              ),
              tags$hr(class = "my-2"),
              radioButtons("da_s3_fmt", "Output format",
                           choices  = c("PNG" = "png", "PDF" = "pdf"),
                           inline   = TRUE),
              tags$hr(class = "my-2"),
              layout_columns(col_widths = c(6, 6),
                actionButton("da_s3_run", tagList(icon("play"), " Generate"),
                             class = "btn-primary w-100"),
                uiOutput("da_s3_dl_ui")
              ),
              uiOutput("da_s3_status_ui")
            )
          )
        )
      )
    )
  }

  da_step4_ui <- function() {
    pept_m   <- rv$pept_meta_f
    pm_cols  <- if (!is.null(pept_m)) names(pept_m) else character(0)
    sm       <- rv$sm_trt
    sm_cols  <- if (!is.null(sm)) names(sm) else character(0)
    ct_names <- names(rv$da_contrasts)
    batch_def <- rv$da_batch_col %||% sm_cols[1]

    cfg_sec <- function(title, ...)
      tags$div(class = "border rounded p-2 mb-2",
        tags$div(class = "small fw-semibold text-muted mb-2", title), ...)

    card(fill = FALSE,
      card_header(tags$span(icon("crosshairs"), " DA — Section 4: Targeted Analysis"),
                  class = "bg-warning text-dark"),
      card_body(
        cfg_sec("Target selection",
          layout_columns(col_widths = c(3, 3, 3, 3),
            selectInput("da_s4_pept_attr", "Peptide attribute", choices = pm_cols),
            textInput("da_s4_pattern", "Category pattern (regex)",
                      placeholder = "e.g. herpesvirus"),
            selectInput("da_s4_contrast",  "Contrast", choices = ct_names),
            div(class = "d-flex align-items-end pb-1",
                actionButton("da_s4_run", tagList(icon("play"), " Run"),
                             class = "btn-warning w-100"))
          ),
          uiOutput("da_s4_matches_ui")
        ),
        cfg_sec("PCA / Boxplot configuration",
          layout_columns(col_widths = c(4, 4, 4),
            selectInput("da_s4_color_col",  "Color attribute",         sm_cols, selected = batch_def),
            selectizeInput("da_s4_label_cols", "Hover labels (multi)",
                           choices = sm_cols, selected = sm_cols[1], multiple = TRUE),
            numericInput("da_s4_n_pca",    "Top N peptides (PCA)", 1000L, min = 10, step = 100)
          )
        ),
        cfg_sec("Heatmap configuration",
          layout_columns(col_widths = c(6, 6),
            selectInput("da_s4_sr_color_col",
                        "Peptide color label",
                        choices = c("(none)" = "", pm_cols)),
            numericInput("da_s4_n_subclusters", "Number of row subclusters",
                         2L, min = 1, step = 1)
          )
        ),
        cfg_sec("Reactivity",
          layout_columns(col_widths = c(4, 4, 4),
            numericInput("da_s4_sr_z_thres",  "Reactivity threshold (z >)", 3, min = 0, max = 20, step = 0.5),
            numericInput("da_s4_sr_top_pct",  "Color top % by diagonal deviation",
                         value = 5, min = 1, max = 100, step = 1),
            numericInput("da_s4_sr_max_cats", "Max categories in legend",
                         value = 20, min = 1, max = 50, step = 1)
          )
        ),
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("da_s4_results_ui")
        )
      )
    )
  }

  da_step1_ui <- function() {
    meta    <- rv$sm_trt
    sm_cols <- if (!is.null(meta)) names(meta) else character(0)
    def_attr <- rv$s1_cfg$group_col %||% sm_cols[1]
    panel   <- function(...) tags$div(class = "border rounded p-3", ...)

    card(fill = FALSE,
      card_header(
        tags$span(icon("sliders"), " DA — Section 1: Define Contrasts"),
        class = "bg-success text-white"),
      card_body(
        layout_columns(col_widths = c(5, 7),
          # ── Left: builder ───────────────────────────────────────────────
          tags$div(style = "position: relative; z-index: 10;",
            tags$h6("Contrast definition", class = "fw-semibold mb-2"),
            selectInput("da_attr_col", "Attribute column",
                        choices = sm_cols, selected = def_attr),
            uiOutput("da_class_selectors"),
            tags$hr(class = "my-2"),
            tags$h6("Additional Filters", class = "fw-semibold mb-1"),
            tags$p(class = "text-muted small mb-2",
                   "Restrict the sample pool before splitting by class."),
            uiOutput("da_filter_rows_ui"),
            actionButton("da_add_filter", list(icon("plus"), " Add filter"),
                         class = "btn-sm btn-outline-secondary mt-1"),
            tags$hr(class = "my-2"),
            uiOutput("da_preview_ui"),
            uiOutput("da_contrast_name_ui"),
            div(class = "d-flex justify-content-end mt-2",
                uiOutput("da_add_contrast_btn"))
          ),
          # ── Right: import + contrast list ───────────────────────────────
          tags$div(style = "position: relative; z-index: 1;",
            # ── Import from TSV ─────────────────────────────────────────────
            tags$div(class = "border rounded p-2 mb-3",
              tags$h6(tagList(icon("file-lines"), " Import from TSV"),
                      class = "fw-semibold mb-1"),
              tags$p(class = "text-muted small mb-1",
                     "Tab-separated file. Columns: ",
                     tags$code("name"), "  ",
                     tags$code("attribute"), "  ", tags$code("class1"), "  ",
                     tags$code("class2"), "  ",
                     tags$code("filters"), " (optional)."),
              tags$p(class = "text-muted small mb-1",
                     "Filters — categorical: ",
                     tags$code("COL:v1,v2,v3"),
                     "  numeric: ",
                     tags$code("COL:[min,max]"),
                     "  multiple filters: separated by ", tags$code(";")),
              tags$p(class = "text-muted small mb-2",
                     "Example filter cell: ",
                     tags$code("SampleTYPE:S,C;AgeOYAprox:[20,60]")),
              tags$p(class = "text-muted small mb-2",
                     "TSV (tab-separated) recommended — allows commas inside filter values. ",
                     "CSV also accepted but commas in filter values must be avoided."),
              fileInput("da_import_file", NULL,
                        accept = c(".tsv", ".txt", ".tab", ".csv"),
                        placeholder = "No file selected",
                        buttonLabel = list(icon("table"), " Browse")),
              uiOutput("da_import_result_ui")
            ),
            # ── Defined contrasts ────────────────────────────────────────────
            tags$h6("Defined Contrasts", class = "fw-semibold mb-2"),
            tags$p(class = "text-muted small mb-2",
                   "Each contrast defines two groups to compare in Section 2."),
            uiOutput("da_contrast_list_ui"),
            uiOutput("da_step1_next_btn")
          )
        )
      )
    )
  }

  output$main_content <- renderUI({
    if (rv$current_workflow == "da")
      return(da_router())
    switch(as.character(rv$current_step),
      "0" = step0_ui(),
      "1" = if (rv$step0_done) step1_ui() else locked_ui("Step 0"),
      "2" = if (rv$step1_done) step2_ui() else locked_ui("Step 1"),
      "3" = if (rv$step2_done) step3_ui()     else locked_ui("Step 2"),
      "4" = if (rv$step3_done) step4_pca_ui() else locked_ui("Step 3"),
      "5" = if (rv$step4_done) step5_ui()     else locked_ui("Step 4")
    )
  })

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 0 — LOAD DATA
  # ════════════════════════════════════════════════════════════════════════════

  step0_ui <- function() {
    panel <- function(...) tags$div(class = "border rounded p-3 h-100", ...)

    navset_card_tab(
      title = NULL,

      # ── Tab 1: New QC Workflow ──────────────────────────────────────────────
      nav_panel(
        title = tagList(icon("flask"), " New QC Workflow"),
        # z-index: 10 pins the upload row above the preview tables so DT
        # stacking contexts never bleed over the file-picker widgets.
        tags$div(
          style = "position: relative; z-index: 10;",
          layout_columns(
            col_widths = c(6, 6),
            panel(
              tags$h6("RDS File", class = "fw-semibold mb-2"),
              fileInput("rds_file", NULL, accept = c(".rds",".RDS"),
                        placeholder = "No file selected",
                        buttonLabel = list(icon("folder-open"), " Browse")),
              tags$p(class = "upload-hint", "PhIPData / SummarizedExperiment expected."),
              uiOutput("load_error_ui")
            ),
            panel(
              tags$h6("Override Metadata", class = "fw-semibold mb-2"),
              tags$p(class = "upload-hint mb-3",
                     "Upload a CSV/TSV to replace the RDS metadata.
                      Uploaded files always take precedence."),
              tags$strong(class = "small d-block mb-1", "Sample Metadata"),
              fileInput("samp_meta_file", NULL, accept = c(".csv",".tsv",".txt"),
                        placeholder = "No file — using RDS colData",
                        buttonLabel = list(icon("table"), " Browse")),
              tags$p(class = "upload-hint mb-3",
                     "Row names or first column must match count matrix column names."),
              tags$strong(class = "small d-block mb-1", "Peptide Metadata"),
              fileInput("pept_meta_file", NULL, accept = c(".csv",".tsv",".txt"),
                        placeholder = "No file — using RDS rowData",
                        buttonLabel = list(icon("table"), " Browse")),
              tags$p(class = "upload-hint",
                     "Row names or first column must match count matrix row names.")
            )
          )
        ),
        tags$h6("Validation", class = "mt-3 mb-2 fw-semibold"),
        uiOutput("validation_cards"),
        uiOutput("preview_tables"),
        tags$div(class = "d-flex justify-content-end mt-3",
                 uiOutput("step0_next_btn"))
      ),

      # ── Tab 2: Resume from QC RDS ───────────────────────────────────────────
      nav_panel(
        title = tagList(icon("rotate"), " Resume from QC RDS"),
        tags$p(class = "text-muted small mb-3 mt-1",
               "Load a previously exported QC RDS to skip directly to Data Analysis."),
        tags$div(
          style = "position: relative; z-index: 10;",
          layout_columns(
            col_widths = c(5, 7),
            panel(
              tags$h6("QC RDS File", class = "fw-semibold mb-2"),
              fileInput("da_resume_file", NULL, accept = c(".rds",".RDS"),
                        placeholder = "No file selected",
                        buttonLabel = list(icon("folder-open"), " Browse")),
              tags$p(class = "upload-hint",
                     "Expected: list with matrices, masks, and metadata fields.")
            ),
            panel(
              tags$h6("Status", class = "fw-semibold mb-2"),
              uiOutput("da_resume_status_ui")
            )
          )
        ),
        tags$div(class = "d-flex justify-content-end mt-3",
                 uiOutput("da_resume_btn_ui"))
      )
    )
  }

  phip_obj <- eventReactive(input$rds_file, {
    req(input$rds_file)
    withProgress(message = "Reading RDS…", value = 0.3, {
      tryCatch({
        obj <- readRDS(input$rds_file$datapath)
        setProgress(0.9); obj
      }, error = function(e) list(error = conditionMessage(e)))
    })
  })

  read_tabular <- function(f) {
    ext <- tolower(tools::file_ext(f$name))
    tryCatch(
      if (ext %in% c("tsv","txt")) read.delim(f$datapath, stringsAsFactors = FALSE)
      else                          read.csv(f$datapath,   stringsAsFactors = FALSE),
      error = function(e) list(error = conditionMessage(e))
    )
  }

  phip_parts <- reactive({
    obj <- tryCatch(phip_obj(), error = function(e) NULL)
    if (is.null(obj)) return(list(error=NULL, counts=NULL, peptide_meta=NULL, sample_meta=NULL))
    if (is.list(obj) && !is.null(obj$error))
      return(list(error=obj$error, counts=NULL, peptide_meta=NULL, sample_meta=NULL))
    if (!is(obj, "SummarizedExperiment"))
      return(list(error=paste0("Object is '",class(obj)[1],"', not SummarizedExperiment."),
                  counts=NULL, peptide_meta=NULL, sample_meta=NULL))
    a_key  <- if ("counts" %in% assayNames(obj)) "counts" else assayNames(obj)[1]
    counts <- tryCatch(as.matrix(assay(obj, a_key)), error = function(e) NULL)
    pept   <- tryCatch({ d <- as.data.frame(rowData(obj)); if (ncol(d)==0) NULL else d },
                       error = function(e) NULL)
    samp   <- tryCatch({ d <- as.data.frame(colData(obj)); if (ncol(d)==0) NULL else d },
                       error = function(e) NULL)
    list(error=NULL, counts=counts, peptide_meta=pept, sample_meta=samp)
  })

  # Read input$*_file directly so the reactive dependency is always registered.
  # Upload always wins over RDS. Use is.data.frame() — NOT $error — to detect
  # a successful read, because $error does partial matching and would match any
  # column whose name starts with "error" (e.g. "error_rate").
  final_samp <- reactive({
    f <- input$samp_meta_file
    if (!is.null(f)) {
      up <- read_tabular(f)
      if (is.data.frame(up)) {
        src <- if (!is.null(phip_parts()$sample_meta)) "override" else "upload"
        return(list(df = up, src = src))
      }
    }
    parts <- phip_parts()
    if (!is.null(parts$sample_meta)) return(list(df = parts$sample_meta, src = "rds"))
    list(df = NULL, src = "none")
  })

  final_pept <- reactive({
    f <- input$pept_meta_file
    if (!is.null(f)) {
      up <- read_tabular(f)
      if (is.data.frame(up)) {
        src <- if (!is.null(phip_parts()$peptide_meta)) "override" else "upload"
        return(list(df = up, src = src))
      }
    }
    parts <- phip_parts()
    if (!is.null(parts$peptide_meta)) return(list(df = parts$peptide_meta, src = "rds"))
    list(df = NULL, src = "none")
  })

  output$load_error_ui <- renderUI({
    p <- phip_parts()
    if (!is.null(p$error))
      div(class="alert alert-danger mt-2 small py-2",
          icon("triangle-exclamation"), " ", p$error)
  })

  meta_detail <- function(label, obj) {
    n_rows <- if (label == "samples") ncol(phip_parts()$counts) else nrow(phip_parts()$counts)
    switch(obj$src,
      rds      = sprintf("%s %s, %s columns — from RDS",
                         format(nrow(obj$df), big.mark=","), label, ncol(obj$df)),
      upload   = sprintf("%s %s, %s columns — uploaded",
                         format(nrow(obj$df), big.mark=","), label, ncol(obj$df)),
      override = sprintf("%s %s, %s columns — overriding RDS",
                         format(nrow(obj$df), big.mark=","), label, ncol(obj$df)),
      "none"   = NULL
    )
  }

  output$validation_cards <- renderUI({
    p <- phip_parts(); s <- final_samp(); fp <- final_pept()

    counts_card <- if (!is.null(p$error) && is.null(p$counts))
      val_card("miss","Counts Matrix", p$error)
    else if (is.null(p$counts))
      val_card("miss","Counts Matrix","No file loaded yet")
    else
      val_card("ok","Counts Matrix",
        sprintf("%s peptides × %s samples",
                format(nrow(p$counts),big.mark=","),
                format(ncol(p$counts),big.mark=",")))

    pept_card <- if (is.null(fp$df))
      val_card("miss","Peptide Metadata",
               if (!is.null(p$error)) "Not found in object" else "No file loaded yet")
    else
      val_card(if (fp$src=="override") "warn" else "ok", "Peptide Metadata",
               meta_detail("peptides", fp))

    samp_card <- if (s$src %in% c("rds","upload","override"))
      val_card(if (s$src=="override") "warn" else "ok", "Sample Metadata",
               meta_detail("samples", s))
    else if (!is.null(p$counts))
      val_card("warn","Sample Metadata","Not in RDS — upload a CSV/TSV above (optional).")
    else
      val_card("miss","Sample Metadata","No file loaded yet")

    layout_columns(col_widths=c(4,4,4), counts_card, pept_card, samp_card)
  })

  observeEvent(input$s0_expand_preview, {
    rv$preview_expanded <- !isTRUE(rv$preview_expanded)
  })

  output$preview_tables <- renderUI({
    p  <- phip_parts(); s <- final_samp(); fp <- final_pept()
    if (is.null(p$counts)) return(NULL)

    expanded   <- isTRUE(rv$preview_expanded)
    box_height <- if (expanded) "560px" else "270px"
    btn_label  <- if (expanded)
      tagList(icon("compress"), " Collapse preview")
    else
      tagList(icon("expand"),   " Expand preview")

    tags$div(
      class = "mt-3",
      # header row: title + toggle button
      tags$div(
        class = "d-flex justify-content-between align-items-center mb-2",
        tags$h6("Data Preview", class = "fw-semibold mb-0"),
        actionButton("s0_expand_preview", btn_label,
                     class = "btn-sm btn-outline-secondary")
      ),
      # fixed-height scrollable box keeps preview from bleeding over upload row
      tags$div(
        style = paste0(
          "position: relative; z-index: 1; ",
          "height: ", box_height, "; ",
          "overflow-y: auto; ",
          "transition: height 0.25s ease;"
        ),
        navset_card_tab(
          nav_panel("Counts",           DTOutput("s0_counts_dt")),
          nav_panel("Peptide Metadata",
            if (!is.null(fp$df)) DTOutput("s0_pept_dt")
            else tags$p(class = "text-muted p-3", "No peptide metadata available.")),
          nav_panel("Sample Metadata",
            if (!is.null(s$df)) DTOutput("s0_samp_dt")
            else tags$p(class = "text-muted p-3", "No sample metadata available."))
        )
      )
    )
  })

  output$s0_counts_dt <- renderDT({
    p <- phip_parts(); req(!is.null(p$counts))
    compact_dt(as.data.frame(p$counts[, seq_len(min(ncol(p$counts),10)), drop=FALSE]))
  })
  output$s0_pept_dt <- renderDT({
    fp <- final_pept(); req(!is.null(fp$df))
    compact_dt(head(fp$df, 200))
  })
  output$s0_samp_dt <- renderDT({
    s <- final_samp(); req(!is.null(s$df))
    compact_dt(s$df)
  })

  step0_valid <- reactive({
    p  <- phip_parts()
    fp <- final_pept()
    !is.null(p$counts) && !is.null(fp$df)
  })

  output$step0_next_btn <- renderUI({
    if (step0_valid())
      actionButton("step0_next","Next: Normalize →", class="btn-primary")
    else
      tags$button("Next: Normalize →", class="btn btn-secondary", disabled=NA)
  })

  observeEvent(input$step0_next, {
    req(step0_valid())
    p  <- phip_parts()
    fs <- final_samp()
    fp <- final_pept()

    # For uploaded/override files the rownames may not match counts colnames
    # (e.g. read.delim assigns 1-based row indices while counts uses 0-based IDs).
    # align_sample_meta finds the right ID column and reindexes to counts order.
    sdf <- fs$df
    if (!is.null(sdf) && fs$src %in% c("upload", "override")) {
      aligned <- align_sample_meta(sdf, colnames(p$counts))
      if (!is.null(aligned)) {
        sdf <- aligned
      }
      # If alignment failed sdf is kept as-is; s1_result will report a clear error.
    }

    rv$raw_counts       <- p$counts
    rv$peptide_metadata <- fp$df
    rv$sample_metadata  <- sdf
    rv$step0_done       <- TRUE
    rv$current_step     <- 1L
  })

  # ── Resume from QC RDS ───────────────────────────────────────────────────────

  observeEvent(input$da_resume_file, {
    req(input$da_resume_file)
    rv$da_resume_loaded <- FALSE
    rv$da_resume_error  <- NULL
    withProgress(message = "Loading QC RDS…", {
      tryCatch({
        obj <- readRDS(input$da_resume_file$datapath)
        for (f in c("matrices", "masks", "metadata"))
          if (!f %in% names(obj)) stop(sprintf("Missing field: '%s'", f))
        if (!"zscore"   %in% names(obj$matrices)) stop("Missing obj$matrices$zscore")
        if (!"samples"  %in% names(obj$metadata)) stop("Missing obj$metadata$samples")
        if (!"peptides" %in% names(obj$metadata)) stop("Missing obj$metadata$peptides")

        zm    <- obj$matrices$zscore
        sm    <- obj$metadata$samples
        pm    <- obj$metadata$peptides
        pmask <- obj$masks$pval
        amask <- obj$masks$padj

        # Align mask dimensions to zscore if needed
        if (!is.null(pmask) &&
            !(nrow(pmask) == nrow(zm) && ncol(pmask) == ncol(zm)))
          pmask <- NULL
        if (!is.null(amask) &&
            !(nrow(amask) == nrow(zm) && ncol(amask) == ncol(zm)))
          amask <- NULL

        rv$zscore_mat     <- zm
        rv$pval_mask      <- pmask
        rv$padj_mask      <- amask
        rv$pept_meta_f    <- pm
        rv$sm_trt         <- sm
        rv$step0_done     <- TRUE
        rv$step1_done     <- TRUE
        rv$step2_done     <- TRUE
        rv$step3_done     <- TRUE
        rv$da_resume_loaded <- TRUE
      }, error = function(e) {
        rv$da_resume_error <- conditionMessage(e)
      })
    })
  })

  output$da_resume_status_ui <- renderUI({
    err <- rv$da_resume_error
    if (!is.null(err))
      return(div(class = "alert alert-danger small py-2",
                 icon("triangle-exclamation"), " ", err))
    if (isTRUE(rv$da_resume_loaded)) {
      zm <- rv$zscore_mat
      tagList(
        val_card("ok", "QC RDS loaded",
                 sprintf("%s peptides × %s samples",
                         format(nrow(zm), big.mark = ","), ncol(zm))),
        tags$div(class = "mt-2",
          val_card(if (!is.null(rv$pval_mask)) "ok" else "warn",
                   "Masks",
                   if (!is.null(rv$pval_mask)) "pval and padj masks available"
                   else "No masks found — Fisher test will use raw z-scores"))
      )
    } else {
      tags$p(class = "text-muted small", "No file loaded yet.")
    }
  })

  output$da_resume_btn_ui <- renderUI({
    if (isTRUE(rv$da_resume_loaded))
      actionButton("da_resume_go",
                   list(icon("circle-play"), " Go to Data Analysis"),
                   class = "btn-success")
  })

  observeEvent(input$da_resume_go, {
    req(isTRUE(rv$da_resume_loaded))
    rv$da_initialized   <- TRUE
    rv$da_step          <- 1L
    rv$current_workflow <- "da"
  })

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 1 — NORMALIZATION
  # ════════════════════════════════════════════════════════════════════════════

  step1_ui <- function() {
    sm      <- rv$sample_metadata
    cols    <- if (!is.null(sm)) names(sm) else character(0)
    cfg     <- rv$s1_cfg
    det_grp <- cfg$group_col %||% detect_group_col(sm)
    det_rep <- cfg$rep_col   %||% detect_rep_col(sm, det_grp, "trt")
    panel   <- function(...) tags$div(class = "border rounded p-3 h-100", ...)

    card(fill = FALSE,
      card_header(tags$span(icon("filter"), " Step 1: Count Normalization"),
                  class = "bg-primary text-white"),
      card_body(
        tags$h6("Configuration", class = "fw-semibold mb-3"),
        # z-index: 10 pins configuration above the results rendered below it
        tags$div(
          style = "position: relative; z-index: 10;",
          layout_columns(
            col_widths = c(6, 6),
            panel(
              tags$h6("Sample Groups", class = "fw-semibold mb-2"),
              selectInput("s1_group_col", "Group column", choices = cols, selected = det_grp),
              uiOutput("s1_group_vals_ui")
            ),
            panel(
              tags$h6("Processing Options", class = "fw-semibold mb-2"),
              checkboxInput("s1_collapse", "Collapse technical replicates",
                            value = cfg$collapse %||% TRUE),
              conditionalPanel("input.s1_collapse === true",
                selectInput("s1_rep_col", "Replicate ID column",
                            choices = cols, selected = det_rep),
                radioButtons("s1_collapse_method", "Collapse method",
                             choices = c("Sum" = "sum", "Mean" = "mean"),
                             selected = cfg$collapse_method %||% "sum",
                             inline = TRUE)
              ),
              tags$hr(class = "my-2"),
              numericInput("s1_ctrl_thresh", "CTRL filter — min CPM",
                           value = cfg$ctrl_thresh %||% 1, min = 0, step = 0.5),
              tags$hr(class = "my-2"),
              checkboxInput("s1_beads_test", "Beads null-distribution test",
                            value = cfg$beads_test %||% TRUE),
              conditionalPanel("input.s1_beads_test === true",
                numericInput("s1_pval_thresh", "p-val threshold",
                             value = cfg$pval_thresh %||% 0.05,
                             min = 0.001, max = 0.5, step = 0.005),
                tags$div(class = "small fw-semibold text-muted mt-2 mb-1",
                         "Handling mode"),
                radioButtons("s1_beads_mode", NULL,
                  choices = c(
                    "Mask — retain original values; apply mask during DA" = "mask",
                    "Zero-replace — set non-significant cells to 0 now (no masks)" = "zero"
                  ),
                  selected = cfg$beads_mode %||% "mask"
                ),
                conditionalPanel("input.s1_beads_mode === 'mask'",
                  checkboxInput("s1_use_padj", "Also compute BH-adjusted mask",
                                value = cfg$use_padj %||% TRUE)
                ),
                conditionalPanel("input.s1_beads_mode === 'zero'",
                  radioButtons("s1_zero_which", "Use for zeroing",
                    choices = c("Raw p-val" = "pval",
                                "BH-adjusted p-val (per sample)" = "padj"),
                    selected = cfg$zero_which %||% "pval",
                    inline = TRUE
                  )
                )
              )
            )
          )
        ),
        div(class = "mt-3",
            actionButton("step1_run", list(icon("play"), " Run Normalization"),
                         class = "btn-primary")),
        # Results sit below configuration in the stacking order
        tags$div(
          style = "position: relative; z-index: 1;",
          uiOutput("step1_results_ui")
        )
      )
    )
  }

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 2 — BATCH CORRECTION
  # ════════════════════════════════════════════════════════════════════════════

  step2_ui <- function() {
    panel   <- function(...) tags$div(class = "border rounded p-3 h-100", ...)
    sm      <- rv$sm_collapsed
    sm_cols <- if (!is.null(sm)) names(sm) else character(0)
    cfg     <- rv$s2_cfg

    b_def <- cfg$batch_col %||%
      detect_col_name(sm_cols, c("platenum","plate","batch","Batch"))
    c_def <- cfg$color_col %||% b_def
    s_def <- cfg$shape_col %||%
      detect_col_name(sm_cols, c("group","Group","SampleTYPE"))
    a_def <- cfg$attr_cols %||%
      intersect(c("platenum","PTID","Group","SampleTYPE","CATEGSAMPLE","DXF"), sm_cols)
    t_def <- cfg$tech_attrs %||%
      intersect(c("platenum","PTID"), sm_cols)
    n_def <- cfg$n_pcs %||% 15L

    card(fill = FALSE,
      card_header(
        tags$span(icon("layer-group"), " Step 2: PCA Exploration & Batch Correction"),
        class = "bg-primary text-white"),
      card_body(
        # ── Configuration ────────────────────────────────────────────────────
        tags$div(style = "position: relative; z-index: 10;",
          layout_columns(col_widths = c(5, 7),
            panel(
              tags$h6("Scatter Plot Settings", class = "fw-semibold mb-2"),
              layout_columns(col_widths = c(6, 6),
                selectInput("s2_color_col", "Color by",
                            choices = c("(none)" = "", sm_cols), selected = c_def),
                selectInput("s2_shape_col", "Shape by",
                            choices = c("(none)" = "", sm_cols), selected = s_def)
              ),
              tags$hr(class = "my-2"),
              tags$h6("PCA / KW Settings", class = "fw-semibold mb-2"),
              numericInput("s2_n_pcs", "Number of PCs",
                           value = n_def, min = 2, max = 30, step = 1),
              tags$hr(class = "my-2"),
              tags$h6("ComBat Settings", class = "fw-semibold mb-2"),
              selectInput("s2_batch_col", "Batch column",
                          choices = sm_cols, selected = b_def),
              tags$hr(class = "my-2"),
              actionButton("s2_explore_run",
                           list(icon("magnifying-glass-chart"), " Run PCA Exploration"),
                           class = "btn-primary w-100")
            ),
            panel(
              tags$h6("KW Analysis Attributes", class = "fw-semibold mb-1"),
              tags$p(class = "text-muted small mb-1",
                     "Select columns to test against each PC."),
              checkboxGroupInput("s2_attr_cols", NULL,
                                 choices = sm_cols, selected = a_def),
              tags$hr(class = "my-2"),
              tags$h6("Technical Attributes", class = "fw-semibold mb-1"),
              tags$p(class = "text-muted small mb-1",
                     "Highlighted in orange in the heatmap annotation."),
              selectizeInput("s2_tech_attrs", NULL,
                             choices = sm_cols, selected = t_def, multiple = TRUE),
              tags$hr(class = "my-2"),
              if (!is.null(rv$lcpms_ctrl)) tagList(
                val_card("ok", "CTRL-filtered matrix",
                  sprintf("%s peptides × %s samples",
                          format(nrow(rv$lcpms_ctrl), big.mark = ","),
                          ncol(rv$lcpms_ctrl))),
                tags$div(class = "mt-2",
                  val_card(
                    if (!is.null(rv$pval_mask)) "ok" else "warn",
                    "Beads masks",
                    if (!is.null(rv$pval_mask))
                      "p-val and padj masks available" else
                      "Not computed — enable Beads test in Step 1"))
              ) else val_card("miss", "No matrix found", "Return to Step 1.")
            )
          )
        ),
        # ── PCA Exploration results ──────────────────────────────────────────
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("step2_explore_ui")
        ),
        # ── ComBat section ───────────────────────────────────────────────────
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("step2_combat_section_ui")
        )
      )
    )
  }

  output$s1_group_vals_ui <- renderUI({
    req(input$s1_group_col, rv$sample_metadata)
    sm   <- rv$sample_metadata
    vals <- sort(unique(as.character(sm[[input$s1_group_col]])))
    det  <- detect_group_vals(sm, input$s1_group_col)
    cfg  <- rv$s1_cfg
    tagList(
      selectInput("s1_trt_val",   "Treatment value", choices = vals,
                  selected = cfg$trt_val   %||% det$trt),
      selectInput("s1_ctrl_val",  "Control value",   choices = vals,
                  selected = cfg$ctrl_val  %||% det$ctrl),
      selectInput("s1_beads_val", "Beads value",     choices = vals,
                  selected = cfg$beads_val %||% det$beads)
    )
  })

  observeEvent(input$step1_run, {
    req(rv$step0_done, input$s1_group_col, input$s1_trt_val, input$s1_ctrl_val)
    rv$s1_res <- withProgress(message = "Running normalization…", {
      tryCatch({
        sm        <- rv$sample_metadata
        raw       <- rv$raw_counts

        # Pre-flight: sample metadata rows must align to count matrix columns
        if (!is.null(sm) && !all(rownames(sm) %in% colnames(raw))) {
          bad <- head(setdiff(rownames(sm), colnames(raw)), 5)
          stop(sprintf(
            "Sample metadata row names do not match count matrix column names. ",
            "Example mismatches: %s. ",
            "Check the uploaded metadata file or return to Step 0.",
            paste(bad, collapse = ", ")
          ))
        }
        grp_col   <- input$s1_group_col
        trt_val   <- input$s1_trt_val
        ctrl_val  <- input$s1_ctrl_val
        beads_val <- input$s1_beads_val
        rep_col   <- input$s1_rep_col
        ctrl_thr  <- input$s1_ctrl_thresh
        do_beads  <- isTRUE(input$s1_beads_test)
        pval_thr  <- input$s1_pval_thresh

        # 1. Collapse
        setProgress(0.1, detail = "Collapsing replicates…")
        if (isTRUE(input$s1_collapse) && !is.null(rep_col) && rep_col %in% names(sm)) {
          meth <- input$s1_collapse_method %||% "sum"
          coll <- collapse_trt_replicates(raw, sm, grp_col, trt_val,
                                          rep_col, method = meth)
          raw  <- coll$counts
          sm   <- coll$sample_meta
        }
        n_trt_coll <- sum(as.character(sm[[grp_col]]) == trt_val)

        # 2. CPM
        setProgress(0.25, detail = "Computing CPMs…")
        cpms  <- edgeR::cpm(raw)
        lcpms <- edgeR::cpm(raw, log = TRUE)

        # 3. CTRL filter
        setProgress(0.40, detail = "Filtering by CTRL…")
        ctrl_idx <- which(as.character(sm[[grp_col]]) == ctrl_val)
        if (length(ctrl_idx) == 0)
          stop("No CTRL samples found. Check the group column and control value.")
        pept_keep <- rowSums(cpms[, ctrl_idx, drop=FALSE] > ctrl_thr) > 0
        cpms_f    <- cpms[pept_keep, , drop=FALSE]
        lcpms_f   <- lcpms[pept_keep, , drop=FALSE]
        pept_f    <- rv$peptide_metadata[pept_keep, , drop=FALSE]

        # 4. Split by group
        trt_idx   <- as.character(sm[[grp_col]]) == trt_val
        beads_idx <- as.character(sm[[grp_col]]) == beads_val
        lcpms_trt   <- lcpms_f[, trt_idx,   drop=FALSE]
        lcpms_beads <- lcpms_f[, beads_idx,  drop=FALSE]
        cpms_trt    <- cpms_f[,  trt_idx,   drop=FALSE]
        cpms_beads  <- cpms_f[,  beads_idx,  drop=FALSE]

        # 5. Beads null-distribution test
        setProgress(0.60, detail = "Beads test…")
        beads_mode <- input$s1_beads_mode %||% "mask"
        pval_mask <- padj_mask <- pval_stats <- NULL
        if (do_beads && ncol(cpms_beads) > 0) {
          if (beads_mode == "mask") {
            # ── Poisson test → boolean masks (applied during DA) ──────────────
            lambda <- rowMeans(cpms_beads)
            pvals_pos <- matrix(NA_real_, nrow(cpms_trt), ncol(cpms_trt),
                                dimnames = list(rownames(cpms_trt), colnames(cpms_trt)))
            for (j in seq_len(ncol(cpms_trt)))
              pvals_pos[, j] <- ppois(cpms_trt[, j] - 1, lambda = lambda,
                                      lower.tail = FALSE)
            padj_pos  <- apply(pvals_pos, 2, p.adjust, method = "BH")
            pval_mask <- pvals_pos <= pval_thr
            if (isTRUE(input$s1_use_padj))
              padj_mask <- padj_pos <= pval_thr
            pval_stats <- list(
              mode     = "mask",
              pval_pct = round(mean(pval_mask, na.rm = TRUE) * 100, 1),
              padj_pct = if (!is.null(padj_mask))
                round(mean(padj_mask, na.rm = TRUE) * 100, 1) else NA_real_
            )
          } else {
            # ── Poisson test → zero-replace (same test as mask, but applied now) ─
            setProgress(0.65, detail = "Poisson zero-replace…")
            zero_which <- input$s1_zero_which %||% "pval"
            lambda     <- rowMeans(cpms_beads)
            pvals_pos  <- matrix(NA_real_, nrow(cpms_trt), ncol(cpms_trt),
                                 dimnames = list(rownames(cpms_trt), colnames(cpms_trt)))
            for (j in seq_len(ncol(cpms_trt)))
              pvals_pos[, j] <- ppois(cpms_trt[, j] - 1, lambda = lambda,
                                      lower.tail = FALSE)
            if (zero_which == "padj")
              pvals_use <- apply(pvals_pos, 2, p.adjust, method = "BH")
            else
              pvals_use <- pvals_pos
            zero_mask  <- pvals_use > pval_thr   # TRUE = not significant → set to 0
            lcpms_trt[zero_mask] <- 0
            n_zeroed   <- sum(zero_mask, na.rm = TRUE)
            n_total    <- sum(!is.na(zero_mask))
            pval_stats <- list(
              mode       = "zero",
              zero_which = zero_which,
              zeroed_pct = round(n_zeroed / n_total * 100, 1)
            )
          }
        }

        setProgress(1, detail = "Done.")
        group_counts <- sort(table(as.character(sm[[grp_col]])), decreasing = TRUE)
        list(ok=TRUE, sm=sm, lcpms_ctrl=lcpms_f,
             lcpms_trt=lcpms_trt, lcpms_beads=lcpms_beads,
             cpms_trt=cpms_trt, pept_f=pept_f,
             pval_mask=pval_mask, padj_mask=padj_mask,
             n_raw=nrow(rv$raw_counts), n_kept=sum(pept_keep), n_rm=sum(!pept_keep),
             n_trt=n_trt_coll, n_beads=sum(beads_idx), pval_stats=pval_stats,
             group_counts=group_counts)
      }, error = function(e) list(ok=FALSE, error=conditionMessage(e)))
    })
  })

  output$step1_results_ui <- renderUI({
    res <- rv$s1_res
    if (is.null(res)) return(NULL)
    if (!res$ok)
      return(div(class="alert alert-danger mt-3",
                 icon("triangle-exclamation"), " ", res$error))

    beads_card <- if (is.null(res$pval_stats)) {
      val_card("warn", "Beads null-distribution test", "Not performed")
    } else if (res$pval_stats$mode == "mask") {
      padj_str <- if (!is.na(res$pval_stats$padj_pct))
        sprintf("  |  padj: %.1f%%", res$pval_stats$padj_pct) else ""
      val_card("ok", "Beads Poisson mask",
               sprintf("p-val enriched: %.1f%%%s", res$pval_stats$pval_pct, padj_str))
    } else {
      val_card("ok",
               sprintf("Beads Poisson zero-replace (%s)", res$pval_stats$zero_which),
               sprintf("%.1f%% of cells zeroed", res$pval_stats$zeroed_pct))
    }

    tagList(
      tags$hr(),
      tags$h6("Results", class="fw-semibold mt-3 mb-2"),
      layout_columns(col_widths=c(4,4,4),
        val_card("ok","Peptides in library",
          sprintf("%s peptides × %s TRT samples",
                  format(res$n_raw,big.mark=","), res$n_trt)),
        val_card("ok","After CTRL filter",
          sprintf("%s retained  •  %s removed",
                  format(res$n_kept,big.mark=","), format(res$n_rm,big.mark=","))),
        beads_card
      ),
      tags$h6("Heteroscedasticity — logCPM, TRT samples",
              class="fw-semibold mt-4 mb-1"),
      tags$p(class="text-muted small mb-2",
             "Each point is one peptide; color encodes local density."),
      plotOutput("s1_hetero_plot", height="520px"),
      div(class="d-flex justify-content-end mt-3", uiOutput("step1_next_btn"))
    )
  })

  output$s1_hetero_plot <- renderPlot({
    res <- rv$s1_res; req(isTRUE(res$ok))
    lm  <- res$lcpms_trt
    df  <- tibble(means = rowMeans(lm), sd = rowSds(lm))
    ggplot(df, aes(x=means, y=sd)) +
      geom_pointdensity(adjust=5) +
      scale_color_viridis_c(trans="sqrt", name="Density") +
      guides(color=guide_colorbar(barheight=unit(80,"pt"), barwidth=unit(8,"pt"))) +
      labs(x="Mean log CPM", y="SD log CPM",
           title="Mean–SD relationship across TRT samples") +
      theme_classic(base_size=13)
  }, res=150)

  output$step1_next_btn <- renderUI({
    if (isTRUE(rv$s1_res$ok))
      actionButton("step1_next","Next: Batch Correct →", class="btn-primary")
    else
      tags$button("Next: Batch Correct →", class="btn btn-secondary", disabled=NA)
  })

  observeEvent(input$step1_next, {
    req(isTRUE(rv$s1_res$ok))
    rv$s1_cfg <- list(
      group_col        = input$s1_group_col,
      trt_val          = input$s1_trt_val,
      ctrl_val         = input$s1_ctrl_val,
      beads_val        = input$s1_beads_val,
      rep_col          = input$s1_rep_col,
      collapse         = input$s1_collapse,
      collapse_method  = input$s1_collapse_method,
      ctrl_thresh      = input$s1_ctrl_thresh,
      beads_test       = input$s1_beads_test,
      pval_thresh      = input$s1_pval_thresh,
      use_padj         = input$s1_use_padj,
      beads_mode       = input$s1_beads_mode %||% "mask",
      zero_which       = input$s1_zero_which %||% "pval"
    )
    res              <- rv$s1_res
    rv$sm_collapsed  <- res$sm
    rv$lcpms_ctrl    <- res$lcpms_ctrl
    rv$cpms_f_trt    <- res$cpms_trt
    rv$lcpms_f_trt   <- res$lcpms_trt
    rv$lcpms_f_beads <- res$lcpms_beads
    rv$pept_meta_f   <- res$pept_f
    rv$pval_mask     <- res$pval_mask
    rv$padj_mask     <- res$padj_mask
    rv$step1_done    <- TRUE
    rv$current_step  <- 2L
  })

  # ── Step 2 server ────────────────────────────────────────────────────────────

  # Helper: render a tab panel with scatter + ComplexHeatmap side by side
  pca_tab_ui <- function(scatter_id, kw_id, h = "420px") {
    tags$div(class = "mt-3",
      layout_columns(col_widths = c(6, 6),
        tags$div(plotOutput(scatter_id, height = h)),
        tags$div(plotOutput(kw_id,      height = h))
      )
    )
  }

  # ── PCA Exploration ──────────────────────────────────────────────────────────

  observeEvent(input$s2_explore_run, {
    req(rv$step1_done)
    rv$s2_explore_res <- withProgress(message = "Running PCA exploration…", {
      tryCatch({
        mat_all  <- rv$lcpms_ctrl
        mat_trt  <- rv$lcpms_f_trt
        sm       <- rv$sm_collapsed
        attrs    <- input$s2_attr_cols
        tech     <- input$s2_tech_attrs
        n_pcs    <- as.integer(input$s2_n_pcs)
        col_col  <- input$s2_color_col
        shp_col  <- input$s2_shape_col

        meta_all <- sm[colnames(mat_all), , drop = FALSE]
        meta_trt <- sm[colnames(mat_trt), , drop = FALSE]

        # 1. All samples — lcpms_ctrl
        setProgress(0.15, detail = "PCA: all samples…")
        pca_all <- run_pca_kw(mat_all, meta_all, attrs, n_pcs)

        # 2. TRT pval-masked
        pca_pval <- NULL
        pval_pct <- NULL
        if (!is.null(rv$pval_mask)) {
          setProgress(0.40, detail = "PCA: p-val masked…")
          lm_pval  <- ifelse(rv$pval_mask, mat_trt, 0)
          lm_pval  <- lm_pval[rowSums(lm_pval != 0) > 0, , drop = FALSE]
          pval_pct <- round(mean(rv$pval_mask, na.rm = TRUE) * 100, 1)
          pca_pval <- run_pca_kw(lm_pval, meta_trt, attrs, n_pcs)
        }

        # 3. TRT padj-masked
        pca_padj <- NULL
        padj_pct <- NULL
        if (!is.null(rv$padj_mask)) {
          setProgress(0.65, detail = "PCA: padj masked…")
          lm_padj  <- ifelse(rv$padj_mask, mat_trt, 0)
          lm_padj  <- lm_padj[rowSums(lm_padj != 0) > 0, , drop = FALSE]
          padj_pct <- round(mean(rv$padj_mask, na.rm = TRUE) * 100, 1)
          pca_padj <- run_pca_kw(lm_padj, meta_trt, attrs, n_pcs)
        }

        setProgress(1, detail = "Done.")
        list(ok = TRUE,
             pca_all  = pca_all,  pca_pval = pca_pval,  pca_padj = pca_padj,
             meta_all = meta_all, meta_trt = meta_trt,
             tech_attrs = tech, color_col = col_col, shape_col = shp_col,
             pval_pct = pval_pct, padj_pct = padj_pct)
      }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    })
  })

  output$step2_explore_ui <- renderUI({
    res <- rv$s2_explore_res
    if (is.null(res)) return(NULL)
    if (!isTRUE(res$ok))
      return(div(class = "alert alert-danger mt-3",
                 icon("triangle-exclamation"), " ", res$error))

    # Build tab list dynamically — only show masked tabs if masks exist
    tabs <- list(
      tabPanel("All samples (logCPM)",
               tags$p(class = "text-muted small mt-2 mb-0",
                      "All samples after CTRL filter."),
               pca_tab_ui("s2_e_scatter_all", "s2_e_kw_all"))
    )
    if (!is.null(res$pca_pval))
      tabs[[length(tabs) + 1]] <- tabPanel(
        sprintf("TRT — p-val mask (%.1f%%)", res$pval_pct),
        tags$p(class = "text-muted small mt-2 mb-0",
               sprintf("TRT samples; %.1f%% of counts above beads background (p < 0.05).",
                       res$pval_pct)),
        pca_tab_ui("s2_e_scatter_pval", "s2_e_kw_pval"))
    if (!is.null(res$pca_padj))
      tabs[[length(tabs) + 1]] <- tabPanel(
        sprintf("TRT — padj mask (%.1f%%)", res$padj_pct),
        tags$p(class = "text-muted small mt-2 mb-0",
               sprintf("TRT samples; %.1f%% of counts above beads background (BH-adj. p < 0.05).",
                       res$padj_pct)),
        pca_tab_ui("s2_e_scatter_padj", "s2_e_kw_padj"))

    tagList(
      tags$hr(),
      tags$h6("PCA Exploration Results", class = "fw-semibold mt-3 mb-2"),
      tags$p(class = "text-muted small mb-2",
             "Left: scatter (PC1 vs PC2). Right: Kruskal-Wallis -log10(p) per PC."),
      do.call(tabsetPanel, tabs),
      div(class = "d-flex justify-content-end mt-3", uiOutput("step2_next_btn"))
    )
  })

  # Scatter renderers — all samples
  output$s2_e_scatter_all <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok))
    pca_scatter_flex(res$pca_all, res$meta_all,
                     res$color_col, res$shape_col, "PCA — All samples")
  }, res = 130)

  output$s2_e_kw_all <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok))
    ComplexHeatmap::draw(
      make_kw_heatmap(res$pca_all$pval_mat, res$tech_attrs,
                      "KW — All samples", pct_var = res$pca_all$pct_var))
  }, res = 130)

  # Scatter renderers — pval masked
  output$s2_e_scatter_pval <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_pval))
    pca_scatter_flex(res$pca_pval, res$meta_trt,
                     res$color_col, res$shape_col, "PCA — TRT (p-val mask)")
  }, res = 130)

  output$s2_e_kw_pval <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_pval))
    ComplexHeatmap::draw(
      make_kw_heatmap(res$pca_pval$pval_mat, res$tech_attrs,
                      "KW — TRT (p-val mask)", pct_var = res$pca_pval$pct_var))
  }, res = 130)

  # Scatter renderers — padj masked
  output$s2_e_scatter_padj <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_padj))
    pca_scatter_flex(res$pca_padj, res$meta_trt,
                     res$color_col, res$shape_col, "PCA — TRT (padj mask)")
  }, res = 130)

  output$s2_e_kw_padj <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_padj))
    ComplexHeatmap::draw(
      make_kw_heatmap(res$pca_padj$pval_mat, res$tech_attrs,
                      "KW — TRT (padj mask)", pct_var = res$pca_padj$pct_var))
  }, res = 130)

  # ── ComBat section UI ────────────────────────────────────────────────────────

  output$step2_combat_section_ui <- renderUI({
    req(isTRUE(rv$s2_explore_res$ok))
    tagList(
      tags$hr(),
      tags$h6("Batch Correction (optional)", class = "fw-semibold mt-3 mb-1"),
      tags$p(class = "text-muted small mb-2",
             "Run ComBat to remove the batch effect identified above, then verify with PCA."),
      actionButton("s2_run", list(icon("wand-magic-sparkles"), " Run ComBat"),
                   class = "btn-outline-primary"),
      uiOutput("step2_combat_ui")
    )
  })

  observeEvent(input$s2_run, {
    req(rv$step1_done)
    rv$s2_combat_res <- withProgress(message = "Running ComBat…", {
      tryCatch({
        mat_all   <- rv$lcpms_ctrl
        mat_trt   <- rv$lcpms_f_trt
        sm        <- rv$sm_collapsed
        batch_col <- input$s2_batch_col
        attrs     <- input$s2_attr_cols
        tech      <- input$s2_tech_attrs
        n_pcs     <- as.integer(input$s2_n_pcs)
        col_col   <- input$s2_color_col
        shp_col   <- input$s2_shape_col

        # ── All samples (lcpms_ctrl) ─────────────────────────────────────────
        meta_all  <- sm[colnames(mat_all), , drop = FALSE]
        batch_all <- as.character(meta_all[[batch_col]])
        if (any(is.na(batch_all))) {
          keep      <- !is.na(batch_all)
          mat_all   <- mat_all[,  keep, drop = FALSE]
          meta_all  <- meta_all[keep, , drop = FALSE]
          batch_all <- batch_all[keep]
        }
        n_batch <- length(unique(batch_all))
        if (n_batch < 2)
          stop(sprintf(
            "Batch column '%s' has only %d level. ComBat requires ≥ 2.",
            batch_col, n_batch))

        setProgress(0.1, detail = "PCA all — before…")
        pca_all_pre  <- run_pca_kw(mat_all, meta_all, attrs, n_pcs)
        setProgress(0.25, detail = "ComBat — all samples…")
        cb_all       <- sva::ComBat(dat = mat_all, batch = batch_all)
        setProgress(0.35, detail = "PCA all — after…")
        pca_all_post <- run_pca_kw(cb_all, meta_all, attrs, n_pcs)

        # ── p-val masked TRT ─────────────────────────────────────────────────
        pval <- NULL
        if (!is.null(rv$pval_mask)) {
          setProgress(0.45, detail = "PCA pval — before…")
          lm_pv     <- ifelse(rv$pval_mask, mat_trt, 0)
          lm_pv     <- lm_pv[rowSums(lm_pv != 0) > 0, , drop = FALSE]
          meta_trt  <- sm[colnames(lm_pv), , drop = FALSE]
          b_trt     <- as.character(meta_trt[[batch_col]])
          if (any(is.na(b_trt))) {
            keep     <- !is.na(b_trt)
            lm_pv    <- lm_pv[, keep, drop = FALSE]
            meta_trt <- meta_trt[keep, , drop = FALSE]
            b_trt    <- b_trt[keep]
          }
          if (length(unique(b_trt)) >= 2) {
            pre_pv   <- run_pca_kw(lm_pv, meta_trt, attrs, n_pcs)
            setProgress(0.55, detail = "ComBat — pval…")
            cb_pv    <- sva::ComBat(dat = lm_pv, batch = b_trt)
            post_pv  <- run_pca_kw(cb_pv, meta_trt, attrs, n_pcs)
            pval     <- list(pre = pre_pv, post = post_pv,
                             mat = cb_pv, meta = meta_trt)
          }
        }

        # ── padj masked TRT ──────────────────────────────────────────────────
        padj <- NULL
        if (!is.null(rv$padj_mask)) {
          setProgress(0.65, detail = "PCA padj — before…")
          lm_pa    <- ifelse(rv$padj_mask, mat_trt, 0)
          lm_pa    <- lm_pa[rowSums(lm_pa != 0) > 0, , drop = FALSE]
          meta_trt <- sm[colnames(lm_pa), , drop = FALSE]
          b_trt    <- as.character(meta_trt[[batch_col]])
          if (any(is.na(b_trt))) {
            keep     <- !is.na(b_trt)
            lm_pa    <- lm_pa[, keep, drop = FALSE]
            meta_trt <- meta_trt[keep, , drop = FALSE]
            b_trt    <- b_trt[keep]
          }
          if (length(unique(b_trt)) >= 2) {
            pre_pa   <- run_pca_kw(lm_pa, meta_trt, attrs, n_pcs)
            setProgress(0.80, detail = "ComBat — padj…")
            cb_pa    <- sva::ComBat(dat = lm_pa, batch = b_trt)
            post_pa  <- run_pca_kw(cb_pa, meta_trt, attrs, n_pcs)
            padj     <- list(pre = pre_pa, post = post_pa,
                             mat = cb_pa, meta = meta_trt)
          }
        }

        setProgress(1, detail = "Done.")
        list(ok        = TRUE,
             all_pre   = pca_all_pre,  all_post  = pca_all_post,
             cb_all    = cb_all,       meta_all  = meta_all,
             pval      = pval,         padj      = padj,
             tech_attrs = tech, color_col = col_col, shape_col = shp_col,
             batch_col = batch_col, n_batch = n_batch,
             n_samples = ncol(mat_all))
      }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    })
  })

  output$step2_combat_ui <- renderUI({
    res <- rv$s2_combat_res
    if (is.null(res)) return(NULL)
    if (!isTRUE(res$ok))
      return(div(class = "alert alert-danger mt-3",
                 icon("triangle-exclamation"), " ", res$error))

    make_nested <- function(pre_id, kw_pre_id, post_id, kw_post_id) {
      tabsetPanel(
        tabPanel("Before ComBat", pca_tab_ui(pre_id,  kw_pre_id)),
        tabPanel("After ComBat",  pca_tab_ui(post_id, kw_post_id))
      )
    }
    tabs <- Filter(Negate(is.null), list(
      tabPanel("All samples",
               make_nested("s2_c_sp_all_pre",  "s2_c_kw_all_pre",
                           "s2_c_sp_all_post", "s2_c_kw_all_post")),
      if (!is.null(res$pval))
        tabPanel("p-val masked TRT",
                 make_nested("s2_c_sp_pval_pre",  "s2_c_kw_pval_pre",
                             "s2_c_sp_pval_post", "s2_c_kw_pval_post")),
      if (!is.null(res$padj))
        tabPanel("padj masked TRT",
                 make_nested("s2_c_sp_padj_pre",  "s2_c_kw_padj_pre",
                             "s2_c_sp_padj_post", "s2_c_kw_padj_post"))
    ))
    tagList(
      tags$div(class = "mt-3",
        layout_columns(col_widths = c(6, 6),
          val_card("ok", "ComBat complete",
            sprintf("%d batch levels in '%s'", res$n_batch, res$batch_col)),
          val_card("ok", "All-samples matrix",
            sprintf("%s peptides × %s samples",
                    format(nrow(rv$lcpms_ctrl), big.mark = ","),
                    res$n_samples))
        )
      ),
      div(class = "d-flex justify-content-end mt-3 mb-1",
          downloadButton("s2_c_dl_grid", label = NULL,
                         class = "btn-sm btn-outline-secondary")),
      do.call(tabsetPanel, tabs),
      tags$hr(class = "mt-4 mb-2"),
      tags$p(class = "text-muted small mb-1",
             "ComBat was applied to all samples. ",
             "Clicking the button below passes the batch-corrected TRT counts ",
             "(patient samples only) to Step 3 for z-scoring."),
      div(class = "d-flex justify-content-end",
          actionButton("step2_next_combat",
                       list(icon("circle-check"),
                            " Next: Z-score with ComBat →"),
                       class = "btn-success"))
    )
  })

  # ── ComBat plot renders ───────────────────────────────────────────────────────

  local({
    make_sp <- function(id, get_pca, get_meta)
      output[[id]] <- renderPlot({
        res <- rv$s2_combat_res; req(isTRUE(res$ok))
        pca_scatter_flex(get_pca(res), get_meta(res),
                         res$color_col, res$shape_col,
                         sub("s2_c_sp_", "", id))
      }, res = 130)

    make_kw <- function(id, get_pca, get_meta, title)
      output[[id]] <- renderPlot({
        res <- rv$s2_combat_res; req(isTRUE(res$ok))
        pca_res <- get_pca(res)
        ComplexHeatmap::draw(
          make_kw_heatmap(pca_res$pval_mat, res$tech_attrs, title,
                          pct_var = pca_res$pct_var))
      }, res = 130)

    make_sp("s2_c_sp_all_pre",   function(r) r$all_pre,       function(r) r$meta_all)
    make_sp("s2_c_sp_all_post",  function(r) r$all_post,      function(r) r$meta_all)
    make_sp("s2_c_sp_pval_pre",  function(r) { req(!is.null(r$pval)); r$pval$pre  }, function(r) r$pval$meta)
    make_sp("s2_c_sp_pval_post", function(r) { req(!is.null(r$pval)); r$pval$post }, function(r) r$pval$meta)
    make_sp("s2_c_sp_padj_pre",  function(r) { req(!is.null(r$padj)); r$padj$pre  }, function(r) r$padj$meta)
    make_sp("s2_c_sp_padj_post", function(r) { req(!is.null(r$padj)); r$padj$post }, function(r) r$padj$meta)

    make_kw("s2_c_kw_all_pre",   function(r) r$all_pre,                              NULL, "KW — All (before)")
    make_kw("s2_c_kw_all_post",  function(r) r$all_post,                             NULL, "KW — All (after)")
    make_kw("s2_c_kw_pval_pre",  function(r) { req(!is.null(r$pval)); r$pval$pre  }, NULL, "KW — pval (before)")
    make_kw("s2_c_kw_pval_post", function(r) { req(!is.null(r$pval)); r$pval$post }, NULL, "KW — pval (after)")
    make_kw("s2_c_kw_padj_pre",  function(r) { req(!is.null(r$padj)); r$padj$pre  }, NULL, "KW — padj (before)")
    make_kw("s2_c_kw_padj_post", function(r) { req(!is.null(r$padj)); r$padj$post }, NULL, "KW — padj (after)")
  })

  # ── ComBat 2×2 grid download ─────────────────────────────────────────────────
  output$s2_c_dl_grid <- downloadHandler(
    filename = function()
      paste0("combat_pca_grid_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      res <- isolate(rv$s2_combat_res); req(isTRUE(res$ok))
      sp_pre  <- pca_scatter_flex(res$all_pre,  res$meta_all,
                                  res$color_col, res$shape_col, "All samples — Before ComBat")
      sp_post <- pca_scatter_flex(res$all_post, res$meta_all,
                                  res$color_col, res$shape_col, "All samples — After ComBat")
      hm_pre  <- make_kw_heatmap(res$all_pre$pval_mat,  res$tech_attrs,
                                  "KW — Before ComBat", pct_var = res$all_pre$pct_var)
      hm_post <- make_kw_heatmap(res$all_post$pval_mat, res$tech_attrs,
                                  "KW — After ComBat",  pct_var = res$all_post$pct_var)
      png(file, width = 12, height = 10, units = "in", res = 180)
      on.exit(dev.off())
      grid::grid.newpage()
      grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
      print(sp_pre,
            vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
      grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
      ComplexHeatmap::draw(hm_pre,  newpage = FALSE)
      grid::popViewport()
      print(sp_post,
            vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
      grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
      ComplexHeatmap::draw(hm_post, newpage = FALSE)
      grid::popViewport()
    }
  )

  # ── Step 2 Next buttons ───────────────────────────────────────────────────────

  # Shown in exploration results — proceeds WITHOUT ComBat
  output$step2_next_btn <- renderUI({
    if (isTRUE(rv$s2_explore_res$ok))
      actionButton("step2_next", "Next: Z-score →", class = "btn-primary")
    else
      tags$button("Next: Z-score →", class = "btn btn-secondary", disabled = NA)
  })

  advance_step2 <- function(use_combat) {
    rv$s2_cfg <- list(
      batch_col  = input$s2_batch_col,
      color_col  = input$s2_color_col,
      shape_col  = input$s2_shape_col,
      n_pcs      = input$s2_n_pcs,
      attr_cols  = input$s2_attr_cols,
      tech_attrs = input$s2_tech_attrs
    )
    cr <- rv$s2_combat_res
    if (use_combat && !is.null(cr) && isTRUE(cr$ok)) {
      # TRT columns of the all-samples ComBat matrix
      trt_cols         <- colnames(rv$lcpms_f_trt)
      rv$lcpms_for_zs  <- cr$cb_all[, trt_cols, drop = FALSE]
      rv$lcpms_combat  <- cr$cb_all
    } else {
      rv$lcpms_for_zs  <- NULL   # Step 3 uses original lcpms_f_trt
    }
    rv$step2_done   <- TRUE
    rv$current_step <- 3L
  }

  # "Next" from exploration — no ComBat applied to z-score input
  observeEvent(input$step2_next, {
    req(isTRUE(rv$s2_explore_res$ok))
    advance_step2(use_combat = FALSE)
  })

  # "Next with ComBat" from combat section — ComBat TRT matrix forwarded
  observeEvent(input$step2_next_combat, {
    req(isTRUE(rv$s2_explore_res$ok), isTRUE(rv$s2_combat_res$ok))
    advance_step2(use_combat = TRUE)
  })

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 3 — Z-SCORE TRANSFORMATION
  # ════════════════════════════════════════════════════════════════════════════

  step3_ui <- function() {
    panel   <- function(...) tags$div(class = "border rounded p-3 h-100", ...)
    cfg     <- rv$s3_cfg
    pm_cols <- if (!is.null(rv$pept_meta_f)) names(rv$pept_meta_f) else character(0)

    # Determine matrix source label for the info card
    use_combat  <- !is.null(rv$lcpms_for_zs)
    trt_mat     <- rv$lcpms_for_zs %||% rv$lcpms_f_trt
    n_pepts     <- if (!is.null(trt_mat)) nrow(trt_mat) else "?"
    n_samps     <- if (!is.null(trt_mat)) ncol(trt_mat) else "?"
    beads_mat   <- rv$lcpms_f_beads
    n_beads     <- if (!is.null(beads_mat)) ncol(beads_mat) else "?"
    source_card <- if (use_combat)
      val_card("ok", "TRT matrix: ComBat-corrected",
               sprintf("%s peptides × %s samples (batch correction applied)",
                       format(n_pepts, big.mark = ","), n_samps))
    else
      val_card("warn", "TRT matrix: original logCPM",
               sprintf("%s peptides × %s samples (no batch correction)",
                       format(n_pepts, big.mark = ","), n_samps))

    card(fill = FALSE,
      card_header(tags$span(icon("chart-line"), " Step 3: Z-score Transformation"),
                  class = "bg-primary text-white"),
      card_body(
        tags$h6("Matrix Source", class = "fw-semibold mb-2"),
        tags$div(style = "position: relative; z-index: 10;",
          layout_columns(col_widths = c(6, 6),
            source_card,
            val_card("ok", "Background (beads)",
                     sprintf("%s peptides × %s beads samples — always original",
                             format(n_pepts, big.mark = ","), n_beads))
          ),
          tags$hr(class = "my-3"),
          tags$h6("Configuration", class = "fw-semibold mb-2"),
          layout_columns(col_widths = c(5, 7),
            panel(
              tags$h6("SD Floor", class = "fw-semibold mb-2"),
              numericInput("s3_sd_floor", "Minimum beads SD",
                           value = cfg$sd_floor %||% 0.5,
                           min = 0, max = 5, step = 0.1),
              tags$p(class = "text-muted small mb-0",
                     "Beads SDs below this value are set to the floor to avoid ",
                     "inflating z-scores for near-zero-variance peptides.")
            ),
            div(class = "d-flex align-items-end h-100 pb-1",
                actionButton("step3_run", list(icon("play"), " Compute Z-scores"),
                             class = "btn-primary"))
          )
        ),
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("step3_results_ui")
        )
      )
    )
  }

  observeEvent(input$step3_run, {
    req(rv$step2_done)
    rv$s3_res <- withProgress(message = "Computing z-scores…", {
      tryCatch({
        lcpms_trt   <- rv$lcpms_for_zs %||% rv$lcpms_f_trt
        lcpms_beads <- rv$lcpms_f_beads
        sd_floor    <- input$s3_sd_floor

        setProgress(0.2, detail = "Computing beads statistics…")
        beads_means <- rowMeans(lcpms_beads)
        beads_sd    <- apply(lcpms_beads, 1, sd)
        beads_sd[beads_sd < sd_floor] <- sd_floor

        setProgress(0.5, detail = "Computing z-scores…")
        zscore <- apply(lcpms_trt, 2,
                        function(x) (x - beads_means) / beads_sd)

        setProgress(0.8, detail = "Computing summary…")
        zs_vec <- as.vector(zscore)
        list(
          ok          = TRUE,
          zscore      = zscore,
          n_pepts     = nrow(zscore),
          n_samps     = ncol(zscore),
          zs_mean     = round(mean(zs_vec, na.rm = TRUE), 3),
          zs_median   = round(median(zs_vec, na.rm = TRUE), 3),
          zs_sd       = round(sd(zs_vec, na.rm = TRUE), 3),
          zs_min      = round(min(zs_vec, na.rm = TRUE), 2),
          zs_max      = round(max(zs_vec, na.rm = TRUE), 2),
          n_pos2      = sum(zs_vec > 2,  na.rm = TRUE),
          n_pos3      = sum(zs_vec > 3,  na.rm = TRUE),
          sd_floor    = sd_floor,
          used_combat = !is.null(rv$lcpms_for_zs)
        )
      }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    })
  })

  output$step3_results_ui <- renderUI({
    res <- rv$s3_res
    if (is.null(res)) return(NULL)
    if (!isTRUE(res$ok))
      return(div(class = "alert alert-danger mt-3",
                 icon("triangle-exclamation"), " ", res$error))

    pct_pos2 <- round(res$n_pos2 / (res$n_pepts * res$n_samps) * 100, 1)
    pct_pos3 <- round(res$n_pos3 / (res$n_pepts * res$n_samps) * 100, 1)
    cfg      <- rv$s3_cfg
    pm_cols  <- if (!is.null(rv$pept_meta_f)) names(rv$pept_meta_f) else character(0)
    panel    <- function(...) tags$div(class = "border rounded p-3", ...)

    tagList(
      tags$hr(),
      tags$h6("Z-score Summary", class = "fw-semibold mt-3 mb-2"),
      layout_columns(col_widths = c(4, 4, 4),
        val_card("ok", "Matrix dimensions",
          sprintf("%s peptides × %s samples",
                  format(res$n_pepts, big.mark = ","), res$n_samps)),
        val_card("ok", "Z-score range",
          sprintf("min %.2f  ·  median %.3f  ·  max %.2f",
                  res$zs_min, res$zs_median, res$zs_max)),
        val_card("ok", "Enriched entries",
          sprintf("z > 2: %.1f%%  ·  z > 3: %.1f%%", pct_pos2, pct_pos3))
      ),
      tags$h6("Z-score Distribution", class = "fw-semibold mt-4 mb-1"),
      tags$p(class = "text-muted small mb-2",
             "Density of all z-score values across all peptides and samples."),
      plotOutput("s3_dist_plot", height = "300px"),
      div(class = "d-flex justify-content-end mt-3",
          uiOutput("step3_next_btn"))
    )
  })

  output$s3_dist_plot <- renderPlot({
    res <- rv$s3_res; req(isTRUE(res$ok))
    zs  <- as.vector(res$zscore)
    df  <- data.frame(z = zs[is.finite(zs)])
    ggplot(df, aes(x = z)) +
      geom_density(fill = "#2c7bb6", alpha = 0.35, color = "#2c7bb6") +
      geom_vline(xintercept = c(2, 3), linetype = "dashed",
                 color = c("#e65100", "#c62828"), linewidth = 0.7) +
      annotate("text", x = 2.1, y = Inf, label = "z=2", vjust = 1.5,
               hjust = 0, size = 3, color = "#e65100") +
      annotate("text", x = 3.1, y = Inf, label = "z=3", vjust = 1.5,
               hjust = 0, size = 3, color = "#c62828") +
      labs(x = "Z-score", y = "Density",
           title = "Distribution of z-scores",
           subtitle = sprintf("SD floor = %.1f  ·  %s values",
                              res$sd_floor, format(nrow(df), big.mark = ","))) +
      theme_classic(base_size = 12)
  }, res = 130)

  # Subset filter: regex textInput for character columns, min/max for numeric
  output$s3_subset_filter_ui <- renderUI({
    col    <- input$s3_subset_col
    pept_m <- rv$pept_meta_f
    if (is.null(col) || nchar(col) == 0 || is.null(pept_m) || !col %in% names(pept_m))
      return(NULL)
    col_vals <- pept_m[[col]]
    if (is.numeric(col_vals)) {
      rng  <- range(col_vals, na.rm = TRUE)
      step <- signif(diff(rng) / 100, 2)
      layout_columns(col_widths = c(6, 6),
        numericInput("s3_subset_min", sprintf("Min %s", col), rng[1], step = step),
        numericInput("s3_subset_max", sprintf("Max %s", col), rng[2], step = step)
      )
    } else {
      textInput("s3_subset_regex", "Value pattern (regex)",
                placeholder = "e.g. herpesvirus")
    }
  })

  # Match badges: show categories or peptide count matching the current filter
  output$s3_subset_matches_ui <- renderUI({
    col    <- input$s3_subset_col
    pept_m <- rv$pept_meta_f
    if (is.null(col) || nchar(col) == 0 || is.null(pept_m) || !col %in% names(pept_m))
      return(tags$p(class = "text-muted small mb-0", "Select an attribute above."))
    col_vals <- pept_m[[col]]
    if (is.numeric(col_vals)) {
      min_v <- input$s3_subset_min; max_v <- input$s3_subset_max
      if (is.null(min_v) || is.null(max_v))
        return(tags$p(class = "text-muted small mb-0", "Set range above."))
      n_match <- sum(!is.na(col_vals) & col_vals >= min_v & col_vals <= max_v)
      tags$p(class = "text-muted small mb-0",
             sprintf("%d peptides in [%g, %g]", n_match, min_v, max_v))
    } else {
      regex    <- trimws(input$s3_subset_regex %||% "")
      all_cats <- sort(unique(na.omit(as.character(col_vals))))
      if (nchar(regex) == 0)
        return(tags$p(class = "text-muted small mb-0",
                      sprintf("%d categories — type regex to filter", length(all_cats))))
      matched <- tryCatch(
        all_cats[grepl(regex, all_cats, ignore.case = TRUE, perl = TRUE)],
        error = function(e) NULL
      )
      if (is.null(matched))
        return(tags$p(class = "text-danger small mb-0",
                      icon("triangle-exclamation"), " Invalid regex"))
      if (length(matched) == 0)
        return(tags$p(class = "text-warning small mb-0", "No categories match."))
      MAX_SHOW <- 40L
      shown    <- head(matched, MAX_SHOW)
      tagList(
        tags$p(class = "text-muted small mb-1",
               sprintf("%d categor%s matched:", length(matched),
                       if (length(matched) == 1L) "y" else "ies")),
        tags$div(class = "d-flex flex-wrap gap-1",
          lapply(shown, function(cat)
            tags$span(class = "badge bg-secondary", style = "font-size: 0.7em;", cat)),
          if (length(matched) > MAX_SHOW)
            tags$span(class = "badge bg-light text-dark border",
                      style = "font-size: 0.7em;",
                      sprintf("+ %d more", length(matched) - MAX_SHOW))
        )
      )
    }
  })

  output$s3_pca_plot <- renderPlotly({
    res <- rv$s3_res; req(isTRUE(res$ok))
    zmat   <- res$zscore
    thresh <- input$s3_enrich_thresh %||% 0
    metric <- input$s3_enrich_metric %||% "count"

    # Optional peptide subset
    subset_col <- input$s3_subset_col %||% ""
    pept_m     <- rv$pept_meta_f
    subset_note <- sprintf(" [%d peptides]", nrow(zmat))
    if (nchar(subset_col) > 0 && !is.null(pept_m) && subset_col %in% names(pept_m)) {
      col_vals <- pept_m[[subset_col]][match(rownames(zmat), rownames(pept_m))]
      if (is.numeric(col_vals)) {
        min_v <- input$s3_subset_min; max_v <- input$s3_subset_max
        if (!is.null(min_v) && !is.null(max_v)) {
          keep_rows <- !is.na(col_vals) & col_vals >= min_v & col_vals <= max_v
          zmat      <- zmat[keep_rows, , drop = FALSE]
          subset_note <- sprintf(" [%s ∈ [%g, %g], %d peptides]",
                                 subset_col, min_v, max_v, nrow(zmat))
        }
      } else {
        regex <- trimws(input$s3_subset_regex %||% "")
        if (nchar(regex) > 0) {
          matched_cats <- tryCatch(
            grepl(regex, as.character(col_vals), ignore.case = TRUE, perl = TRUE),
            error = function(e) rep(FALSE, length(col_vals))
          )
          keep_rows <- !is.na(matched_cats) & matched_cats
          zmat      <- zmat[keep_rows, , drop = FALSE]
          subset_note <- sprintf(" [%s ~ /%s/, %d peptides]",
                                 subset_col, regex, nrow(zmat))
        }
      }
    }
    validate(need(nrow(zmat) >= 2, "Need ≥ 2 peptides for PCA."),
             need(ncol(zmat) >= 2, "Need ≥ 2 samples for PCA."))

    # Enrichment colour value per sample
    enrich_cnt <- colSums(zmat > thresh, na.rm = TRUE)
    enrich_col <- if (metric == "fraction") enrich_cnt / nrow(zmat) else enrich_cnt
    col_title  <- if (metric == "fraction") "Fraction enriched" else "N enriched"

    # PCA
    pca_res <- prcomp(t(zmat), scale. = FALSE, center = TRUE)
    var_exp <- summary(pca_res)$importance[2, ] * 100
    pca_df  <- data.frame(
      PC1    = pca_res$x[, 1],
      PC2    = pca_res$x[, 2],
      sample = rownames(pca_res$x),
      enrich = enrich_col,
      stringsAsFactors = FALSE
    )

    plotly::plot_ly(
      pca_df,
      x         = ~PC1,
      y         = ~PC2,
      type      = "scatter",
      mode      = "markers",
      text      = ~paste0(sample, "<br>", col_title, ": ", round(enrich, 3)),
      hoverinfo = "text",
      marker    = list(
        color     = ~enrich,
        colorscale = list(c(0, "#f7fbff"), c(0.5, "#6baed6"), c(1, "#08306b")),
        showscale  = TRUE,
        colorbar   = list(title = col_title, thickness = 15),
        size       = 10,
        line       = list(color = "white", width = 0.5)
      )
    ) %>%
      plotly::layout(
        title  = list(text = paste0("Z-score PCA", subset_note), font = list(size = 13)),
        xaxis  = list(title = sprintf("PC1 (%.1f%%)", var_exp[1]), zeroline = FALSE),
        yaxis  = list(title = sprintf("PC2 (%.1f%%)", var_exp[2]), zeroline = FALSE),
        margin = list(t = 50)
      )
  })

  output$step3_next_btn <- renderUI({
    if (isTRUE(rv$s3_res$ok))
      actionButton("step3_next", "Next: PCA Overview →", class = "btn-primary")
    else
      tags$button("Next: PCA Overview →", class = "btn btn-secondary", disabled = NA)
  })

  observeEvent(input$step3_next, {
    req(isTRUE(rv$s3_res$ok))
    rv$s3_cfg <- list(sd_floor = input$s3_sd_floor)
    rv$zscore_mat   <- rv$s3_res$zscore
    rv$step3_done   <- TRUE
    rv$current_step <- 4L
  })
  output$s3_pca_dl <- downloadHandler(
    filename = function()
      paste0("zscore_pca_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      res <- rv$s3_res; req(isTRUE(res$ok))
      zmat       <- res$zscore
      thresh     <- isolate(input$s3_enrich_thresh) %||% 0
      metric     <- isolate(input$s3_enrich_metric) %||% "count"
      subset_col <- isolate(input$s3_subset_col) %||% ""
      pept_m     <- rv$pept_meta_f
      title_str  <- sprintf("Z-score PCA [%d peptides]", nrow(zmat))
      if (nchar(subset_col) > 0 && !is.null(pept_m) && subset_col %in% names(pept_m)) {
        col_vals <- pept_m[[subset_col]][match(rownames(zmat), rownames(pept_m))]
        if (is.numeric(col_vals)) {
          min_v <- isolate(input$s3_subset_min); max_v <- isolate(input$s3_subset_max)
          if (!is.null(min_v) && !is.null(max_v)) {
            keep <- !is.na(col_vals) & col_vals >= min_v & col_vals <= max_v
            zmat <- zmat[keep, , drop = FALSE]
            title_str <- sprintf("Z-score PCA [%s ∈ [%g, %g], %d peptides]",
                                 subset_col, min_v, max_v, nrow(zmat))
          }
        } else {
          regex <- trimws(isolate(input$s3_subset_regex) %||% "")
          if (nchar(regex) > 0) {
            m    <- tryCatch(grepl(regex, as.character(col_vals), ignore.case = TRUE, perl = TRUE),
                             error = function(e) rep(FALSE, length(col_vals)))
            zmat <- zmat[!is.na(m) & m, , drop = FALSE]
            title_str <- sprintf("Z-score PCA [%s ~ /%s/, %d peptides]",
                                 subset_col, regex, nrow(zmat))
          }
        }
      }
      req(nrow(zmat) >= 2, ncol(zmat) >= 2)
      enrich_cnt <- colSums(zmat > thresh, na.rm = TRUE)
      enrich_col <- if (metric == "fraction") enrich_cnt / nrow(zmat) else enrich_cnt
      col_title  <- if (metric == "fraction") "Fraction enriched" else "N enriched"
      pca_res    <- prcomp(t(zmat), scale. = FALSE, center = TRUE)
      var_exp    <- summary(pca_res)$importance[2, ] * 100
      pca_df     <- data.frame(
        PC1    = pca_res$x[, 1],
        PC2    = pca_res$x[, 2],
        sample = rownames(pca_res$x),
        enrich = enrich_col,
        stringsAsFactors = FALSE
      )
      p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = enrich, label = sample)) +
        geom_point(size = 3) +
        ggrepel::geom_text_repel(size = 3, max.overlaps = 20, show.legend = FALSE) +
        scale_color_gradient(low = "#f7fbff", high = "#08306b", name = col_title) +
        labs(title = title_str,
             x = sprintf("PC1 (%.1f%%)", var_exp[1]),
             y = sprintf("PC2 (%.1f%%)", var_exp[2])) +
        theme_classic(base_size = 12)
      ggsave(file, p, width = 10, height = 7, dpi = 180)
    }
  )

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 4 — EXPORT
  # ════════════════════════════════════════════════════════════════════════════

  step4_pca_ui <- function() {
    cfg     <- rv$s4_cfg %||% list()
    pm_cols <- if (!is.null(rv$pept_meta_f)) names(rv$pept_meta_f) else character(0)

    card(fill = FALSE,
      card_header(tags$span(icon("chart-scatter"), " Step 4: PCA Enrichment Overview"),
                  class = "bg-primary text-white"),
      card_body(
        layout_columns(col_widths = c(4, 4, 4),
          div(
            tags$div(class = "fw-semibold small text-muted mb-2", "Enrichment options"),
            numericInput("s4_enrich_thresh", "Count threshold",
                         value = cfg$enrich_thresh %||% 0, min = -10, max = 20, step = 0.5),
            radioButtons("s4_enrich_metric", "Color metric",
                         choices  = c("total counts" = "count",
                                      "fraction of counts"    = "fraction"),
                         selected = cfg$enrich_metric %||% "count")
          ),
          div(
            tags$div(class = "fw-semibold small text-muted mb-2", "Peptide subset"),
            selectInput("s4_subset_col", "Filter by attribute",
                        choices  = c("(all peptides)" = "", pm_cols),
                        selected = cfg$subset_col %||% ""),
            uiOutput("s4_subset_filter_ui")
          ),
          div(
            tags$div(class = "fw-semibold small text-muted mb-2", "Matching categories"),
            uiOutput("s4_subset_matches_ui")
          )
        ),
        div(class = "d-flex justify-content-center mt-3 mb-1",
            actionButton("s4_run_pca", label = tagList(icon("play"), " Run PCA"),
                         class = "btn-primary px-4")),
        tags$hr(class = "my-3"),
        div(class = "d-flex justify-content-between align-items-center mb-2",
            tags$p(class = "text-muted small mb-0",
                   "Each panel uses a different normalisation matrix. ",
                   "Colour = enrichment from z-scores with threshold above."),
            downloadButton("s4_pca_dl", label = NULL,
                           class = "btn-sm btn-outline-secondary")),
        plotOutput("s4_pca_plot", height = "380px"),
        div(class = "d-flex justify-content-end mt-3",
            actionButton("step4_next", "Next: Export →", class = "btn-primary"))
      )
    )
  }

  step5_ui <- function() {
    trt_mat  <- rv$lcpms_f_trt
    cb_mat   <- rv$lcpms_for_zs
    zm       <- rv$zscore_mat
    sm_trt   <- rv$sm_collapsed[colnames(trt_mat), , drop = FALSE]
    dim_card <- function(label, mat, state = "ok")
      val_card(state, label,
               if (!is.null(mat))
                 sprintf("%s peptides × %s samples",
                         format(nrow(mat), big.mark = ","), ncol(mat))
               else "not available")

    card(fill = FALSE,
      card_header(tags$span(icon("download"), " Step 5: Export"),
                  class = "bg-primary text-white"),
      card_body(
        tags$h6("Export Contents", class = "fw-semibold mb-2"),
        layout_columns(col_widths = c(4, 4, 4),
          dim_card("lcpm (TRT samples)", trt_mat),
          dim_card("combat (TRT samples)", cb_mat,
                   if (!is.null(cb_mat)) "ok" else "warn"),
          dim_card("zscore (TRT samples)", zm)
        ),
        tags$div(class = "mt-2",
          layout_columns(col_widths = c(4, 4, 4),
            val_card(if (!is.null(rv$pval_mask)) "ok" else "warn",
                     "pval mask",
                     if (!is.null(rv$pval_mask)) "included" else "not computed"),
            val_card(if (!is.null(rv$padj_mask)) "ok" else "warn",
                     "padj mask",
                     if (!is.null(rv$padj_mask)) "included" else "not computed"),
            val_card("ok", "Metadata",
                     sprintf("Peptides: %s cols  ·  Samples: %s cols",
                             ncol(rv$pept_meta_f), ncol(sm_trt)))
          )
        ),
        tags$hr(class = "my-3"),
        tags$h6("Download", class = "fw-semibold mb-3"),
        tags$p(class = "text-muted small mb-3",
               "Downloads a ZIP containing the RDS (matrices, masks, metadata, config) ",
               "and an HTML processing report."),
        layout_columns(col_widths = c(4, 4, 4),
          downloadButton("export_zip", list(icon("file-zipper"), " Download ZIP"),
                         class = "btn-primary w-100"),
          tags$div(),
          tags$div()
        )
      )
    )
  }

  # ── Step 4 PCA — grid builder (shared by renderPlot + downloadHandler) ────────
  # on_progress(i, n, label): optional callback fired before each prcomp
  .s4_build_grid <- function(mat_list, zmat_full, enrich_col, col_title,
                             label_fmt = waiver(), breaks_fn = waiver(),
                             filter_label = "", on_progress = NULL) {
    .panel <- function(raw_mat, label) {
      na_panel <- function() {
        ggplot() +
          annotate("text", x = 0.5, y = 0.5, label = paste0(label, "\n(not available)"),
                   size = 3.2, hjust = 0.5, color = "grey55") +
          lims(x = c(0, 1), y = c(0, 1)) +
          labs(title = label, subtitle = filter_label) +
          theme_void(base_size = 9) +
          theme(
            plot.title      = element_text(size = 9.5, face = "bold", hjust = 0.5,
                                           margin = margin(b = 3)),
            plot.subtitle   = element_text(size = 7, hjust = 0.5, color = "grey55",
                                           margin = margin(b = 3)),
            plot.background = element_rect(fill = "grey97", color = "grey80"),
            plot.margin     = margin(5, 5, 5, 5)
          )
      }
      if (is.null(raw_mat) || nrow(raw_mat) < 2) return(na_panel())

      pept_ids <- intersect(rownames(raw_mat), rownames(zmat_full))
      samp_ids <- intersect(colnames(raw_mat), names(enrich_col))
      if (length(pept_ids) < 2 || length(samp_ids) < 2) return(na_panel())

      pca_m   <- raw_mat[pept_ids, samp_ids, drop = FALSE]
      pca_res <- prcomp(t(pca_m), scale. = FALSE, center = TRUE)
      var_exp <- summary(pca_res)$importance[2, ] * 100
      df <- data.frame(
        PC1    = pca_res$x[, 1],
        PC2    = pca_res$x[, 2],
        sample = rownames(pca_res$x),
        enrich = enrich_col[rownames(pca_res$x)],
        stringsAsFactors = FALSE
      )

      ggplot(df, aes(x = PC1, y = PC2, color = enrich)) +
        geom_point(size = 2.2, alpha = 0.9) +
        scale_color_gradient(
          low  = "#f7fbff", high = "#08306b", name = col_title,
          breaks = breaks_fn, labels = label_fmt,
          guide = guide_colorbar(
            direction      = "horizontal",
            title.position = "top",
            barwidth       = unit(4.05, "cm"),
            barheight      = unit(0.50, "cm"),
            title.theme    = element_text(size = 10,  face = "plain"),
            label.theme    = element_text(size = 7.5)
          )
        ) +
        labs(title = label, subtitle = filter_label,
             x = sprintf("PC1 (%.1f%%)", var_exp[1]),
             y = sprintf("PC2 (%.1f%%)", var_exp[2])) +
        theme_classic(base_size = 9) +
        theme(
          plot.title       = element_text(size = 9.5, face = "bold", hjust = 0.5,
                                          margin = margin(b = 3)),
          plot.subtitle    = element_text(size = 7, hjust = 0.5, color = "grey55",
                                          margin = margin(b = 3)),
          axis.title       = element_text(size = 7.5),
          axis.text        = element_text(size = 6.5),
          legend.position  = "bottom",
          legend.direction = "horizontal",
          legend.margin    = margin(t = 2),
          legend.title     = element_text(size = 10),
          legend.text      = element_text(size = 7),
          plot.margin      = margin(4, 3, 2, 3)
        )
    }

    # Drop NULL matrices so a missing ComBat gives a 1×3 grid
    mat_list  <- Filter(Negate(is.null), mat_list)
    mat_names <- names(mat_list)
    n         <- length(mat_list)
    plots <- lapply(seq_along(mat_list), function(i) {
      if (!is.null(on_progress)) on_progress(i, n, mat_names[i])
      .panel(mat_list[[i]], mat_names[i])
    })
    cowplot::plot_grid(plotlist = plots, nrow = 1, ncol = n, align = "hv")
  }

  # ── Step 4 PCA — subset filter UI ────────────────────────────────────────────
  output$s4_subset_filter_ui <- renderUI({
    col    <- input$s4_subset_col
    pept_m <- rv$pept_meta_f
    if (is.null(col) || nchar(col) == 0 || is.null(pept_m) || !col %in% names(pept_m))
      return(NULL)
    col_vals <- pept_m[[col]]
    if (is.numeric(col_vals)) {
      rng  <- range(col_vals, na.rm = TRUE)
      step <- signif(diff(rng) / 100, 2)
      layout_columns(col_widths = c(6, 6),
        numericInput("s4_subset_min", sprintf("Min %s", col), rng[1], step = step),
        numericInput("s4_subset_max", sprintf("Max %s", col), rng[2], step = step)
      )
    } else {
      textInput("s4_subset_regex", "Value pattern (regex)", placeholder = "e.g. herpesvirus")
    }
  })

  output$s4_subset_matches_ui <- renderUI({
    col    <- input$s4_subset_col
    pept_m <- rv$pept_meta_f
    if (is.null(col) || nchar(col) == 0 || is.null(pept_m) || !col %in% names(pept_m))
      return(tags$p(class = "text-muted small mb-0", "Select an attribute above."))
    col_vals <- pept_m[[col]]
    if (is.numeric(col_vals)) {
      min_v <- input$s4_subset_min; max_v <- input$s4_subset_max
      if (is.null(min_v) || is.null(max_v))
        return(tags$p(class = "text-muted small mb-0", "Set range above."))
      n_match <- sum(!is.na(col_vals) & col_vals >= min_v & col_vals <= max_v)
      tags$p(class = "text-muted small mb-0",
             sprintf("%d peptides in [%g, %g]", n_match, min_v, max_v))
    } else {
      regex    <- trimws(input$s4_subset_regex %||% "")
      all_cats <- sort(unique(na.omit(as.character(col_vals))))
      if (nchar(regex) == 0)
        return(tags$p(class = "text-muted small mb-0",
                      sprintf("%d categories — type regex to filter", length(all_cats))))
      matched <- tryCatch(
        all_cats[grepl(regex, all_cats, ignore.case = TRUE, perl = TRUE)],
        error = function(e) NULL
      )
      if (is.null(matched))
        return(tags$p(class = "text-danger small mb-0",
                      icon("triangle-exclamation"), " Invalid regex"))
      if (length(matched) == 0)
        return(tags$p(class = "text-warning small mb-0", "No categories match."))
      MAX_SHOW <- 40L
      shown    <- head(matched, MAX_SHOW)
      tagList(
        tags$p(class = "text-muted small mb-1",
               sprintf("%d categor%s matched:", length(matched),
                       if (length(matched) == 1L) "y" else "ies")),
        tags$div(class = "d-flex flex-wrap gap-1",
          lapply(shown, function(cat)
            tags$span(class = "badge bg-secondary", style = "font-size: 0.7em;", cat)),
          if (length(matched) > MAX_SHOW)
            tags$span(class = "badge bg-light text-dark border",
                      style = "font-size: 0.7em;",
                      sprintf("+ %d more", length(matched) - MAX_SHOW))
        )
      )
    }
  })

  # Shared: subset z-score matrix and compute enrichment per sample
  .s4_prep_enrich <- function(zmat_full, thresh, metric,
                               subset_col, pept_m,
                               get_min = NULL, get_max = NULL, get_regex = NULL) {
    keep_rows <- rep(TRUE, nrow(zmat_full))
    if (nchar(subset_col) > 0 && !is.null(pept_m) && subset_col %in% names(pept_m)) {
      col_vals <- pept_m[[subset_col]][match(rownames(zmat_full), rownames(pept_m))]
      if (is.numeric(col_vals)) {
        min_v <- get_min(); max_v <- get_max()
        if (!is.null(min_v) && !is.null(max_v))
          keep_rows <- !is.na(col_vals) & col_vals >= min_v & col_vals <= max_v
      } else {
        regex <- trimws(get_regex() %||% "")
        if (nchar(regex) > 0)
          keep_rows <- tryCatch(
            grepl(regex, as.character(col_vals), ignore.case = TRUE, perl = TRUE),
            error = function(e) rep(FALSE, length(col_vals))
          )
      }
    }
    zmat_sub   <- zmat_full[keep_rows, , drop = FALSE]
    enrich_cnt <- colSums(zmat_sub > thresh, na.rm = TRUE)
    if (metric == "fraction") {
      enrich_col <- enrich_cnt / nrow(zmat_sub) * 100
      col_title  <- "Fraction enriched (%)"
      label_fmt  <- scales::label_number(accuracy = 1)
      breaks_fn  <- waiver()
    } else {
      enrich_col <- round(enrich_cnt / 1000, 0)
      col_title  <- "N enriched (×10³)"
      label_fmt  <- scales::label_number(accuracy = 1)
      breaks_fn  <- waiver()
    }
    # Build human-readable filter label for plot subtitles
    filter_parts <- sprintf("count > %g", thresh)
    if (nchar(subset_col) > 0 && !is.null(pept_m) && subset_col %in% names(pept_m)) {
      col_vals <- pept_m[[subset_col]][match(rownames(zmat_full), rownames(pept_m))]
      if (is.numeric(col_vals)) {
        min_v <- if (!is.null(get_min)) get_min() else NULL
        max_v <- if (!is.null(get_max)) get_max() else NULL
        if (!is.null(min_v) && !is.null(max_v))
          filter_parts <- c(filter_parts,
                            sprintf("%s ∈ [%g, %g]", subset_col, min_v, max_v))
      } else {
        regex <- trimws(get_regex() %||% "")
        if (nchar(regex) > 0)
          filter_parts <- c(filter_parts,
                            sprintf("%s ~ \"%s\"", subset_col, regex))
      }
    }
    filter_label <- paste(filter_parts, collapse = "  ·  ")
    list(zmat_sub = zmat_sub, enrich_col = enrich_col, col_title = col_title,
         label_fmt = label_fmt, breaks_fn = breaks_fn, filter_label = filter_label)
  }

  output$s4_pca_plot <- renderPlot({
    req(rv$step3_done)
    zmat_full <- rv$zscore_mat; req(!is.null(zmat_full))
    # Triggered only by Run PCA button (bindEvent below)

    withProgress(message = "PCA Overview", value = 0, {
      setProgress(0.05, detail = "Applying subset filter…")
      ep <- .s4_prep_enrich(
        zmat_full  = zmat_full,
        thresh     = input$s4_enrich_thresh %||% 0,
        metric     = input$s4_enrich_metric %||% "count",
        subset_col = input$s4_subset_col %||% "",
        pept_m     = rv$pept_meta_f,
        get_min    = function() input$s4_subset_min,
        get_max    = function() input$s4_subset_max,
        get_regex  = function() input$s4_subset_regex
      )
      validate(need(nrow(ep$zmat_sub) >= 1, "No peptides match the current subset filter."))

      setProgress(0.15, detail = "Enrichment computed — starting PCAs…")
      mat_list <- list(
        "Raw CPM"       = rv$cpms_f_trt,
        "logCPM"        = rv$lcpms_f_trt,
        "ComBat logCPM" = rv$lcpms_for_zs,
        "Z-score"       = rv$zscore_mat
      )
      .s4_build_grid(
        mat_list     = mat_list,
        zmat_full    = zmat_full,
        enrich_col   = ep$enrich_col,
        col_title    = ep$col_title,
        label_fmt    = ep$label_fmt,
        breaks_fn    = ep$breaks_fn,
        filter_label = ep$filter_label,
        on_progress = function(i, n, label) {
          setProgress(0.15 + 0.8 * (i - 1) / n,
                      detail = sprintf("PCA: %s (%d/%d)…", label, i, n))
        }
      )
    })
  }, res = 110) |> bindEvent(input$s4_run_pca, ignoreInit = TRUE, ignoreNULL = TRUE)

  output$s4_pca_dl <- downloadHandler(
    filename = function()
      paste0("pca_overview_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      req(rv$step3_done)
      zmat_full <- rv$zscore_mat; req(!is.null(zmat_full))
      ep <- .s4_prep_enrich(
        zmat_full  = zmat_full,
        thresh     = isolate(input$s4_enrich_thresh) %||% 0,
        metric     = isolate(input$s4_enrich_metric) %||% "count",
        subset_col = isolate(input$s4_subset_col) %||% "",
        pept_m     = rv$pept_meta_f,
        get_min    = function() isolate(input$s4_subset_min),
        get_max    = function() isolate(input$s4_subset_max),
        get_regex  = function() isolate(input$s4_subset_regex)
      )
      req(nrow(ep$zmat_sub) >= 2)
      mat_list <- list(
        "Raw CPM"       = rv$cpms_f_trt,
        "logCPM"        = rv$lcpms_f_trt,
        "ComBat logCPM" = rv$lcpms_for_zs,
        "Z-score"       = rv$zscore_mat
      )
      n_panels <- sum(!vapply(mat_list, is.null, logical(1)))
      g <- .s4_build_grid(mat_list, zmat_full, ep$enrich_col, ep$col_title,
                          label_fmt    = ep$label_fmt,
                          breaks_fn    = ep$breaks_fn,
                          filter_label = ep$filter_label)
      ggsave(file, g, width = 3.5 * n_panels, height = 4.8, dpi = 180)
    }
  )

  observeEvent(input$step4_next, {
    req(rv$step3_done)
    rv$s4_cfg <- list(
      enrich_thresh = isolate(input$s4_enrich_thresh),
      enrich_metric = isolate(input$s4_enrich_metric),
      subset_col    = isolate(input$s4_subset_col),
      subset_min    = isolate(input$s4_subset_min),
      subset_max    = isolate(input$s4_subset_max),
      subset_regex  = isolate(input$s4_subset_regex)
    )
    rv$step4_done   <- TRUE
    rv$current_step <- 5L
  })

  output$export_zip <- downloadHandler(
    filename = function()
      paste0("phipseq_qc_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"),
    content  = function(file) {
      ts      <- format(Sys.time(), "%Y%m%d_%H%M%S")
      tmp     <- tempdir()
      rds_path  <- file.path(tmp, paste0("phipseq_qc_",        ts, ".rds"))
      html_path <- file.path(tmp, paste0("phipseq_qc_report_", ts, ".html"))

      # ── Build RDS ──────────────────────────────────────────────────────────
      trt_mat <- rv$lcpms_f_trt
      sm_trt  <- rv$sm_collapsed[colnames(trt_mat), , drop = FALSE]
      saveRDS(list(
        matrices = list(lcpm=trt_mat, combat=rv$lcpms_for_zs, zscore=rv$zscore_mat),
        masks    = list(pval=rv$pval_mask, padj=rv$padj_mask),
        metadata = list(peptides=rv$pept_meta_f, samples=sm_trt),
        config   = list(processed_at=Sys.time(),
                        combat_applied=!is.null(rv$lcpms_for_zs),
                        step1=rv$s1_cfg, step2=rv$s2_cfg, step3=rv$s3_cfg)
      ), rds_path)

      # ── Build HTML report ──────────────────────────────────────────────────
      snap <- list(
        raw_counts=rv$raw_counts, peptide_metadata=rv$peptide_metadata,
        sample_metadata=rv$sample_metadata, sm_collapsed=rv$sm_collapsed,
        lcpms_f_trt=rv$lcpms_f_trt, lcpms_for_zs=rv$lcpms_for_zs,
        pval_mask=rv$pval_mask, padj_mask=rv$padj_mask,
        pept_meta_f=rv$pept_meta_f, zscore_mat=rv$zscore_mat,
        s2_combat_res=rv$s2_combat_res,
        s1_cfg=rv$s1_cfg, s1_res=rv$s1_res, s2_cfg=rv$s2_cfg,
        s3_cfg=rv$s3_cfg, s3_res=rv$s3_res
      )
      writeLines(build_report_html(snap), html_path)

      # ── Zip both (no directory prefix: -j) ────────────────────────────────
      utils::zip(zipfile = file, files = c(rds_path, html_path), flags = "-j")
    }
  )
  # ════════════════════════════════════════════════════════════════════════════
  # DATA ANALYSIS — SECTION 1: DEFINE CONTRASTS
  # ════════════════════════════════════════════════════════════════════════════

  # ── Class selectors ──────────────────────────────────────────────────────────
  output$da_class_selectors <- renderUI({
    req(rv$current_workflow == "da")
    meta <- rv$sm_trt; req(!is.null(meta))
    attr <- input$da_attr_col; req(!is.null(attr), attr %in% names(meta))
    vals <- sort(unique(as.character(meta[[attr]])))
    c1   <- if (!is.null(input$da_class1) && input$da_class1 %in% vals)
              input$da_class1 else vals[1]
    c2   <- if (!is.null(input$da_class2) && input$da_class2 %in% vals)
              input$da_class2 else vals[min(2L, length(vals))]
    layout_columns(col_widths = c(6, 6),
      selectInput("da_class1", "Class 1", choices = vals, selected = c1),
      selectInput("da_class2", "Class 2", choices = vals, selected = c2)
    )
  })

  # ── Filter rows ──────────────────────────────────────────────────────────────
  output$da_filter_rows_ui <- renderUI({
    req(rv$current_workflow == "da")
    ids  <- rv$da_filter_ids
    meta <- rv$sm_trt
    if (length(ids) == 0)
      return(tags$p(class = "text-muted small mb-1", "No extra filters."))
    tagList(lapply(ids, function(fid) {
      col_id  <- paste0("da_f_col_",  fid)
      vals_id <- paste0("da_f_vals_", fid)
      min_id  <- paste0("da_f_min_",  fid)
      max_id  <- paste0("da_f_max_",  fid)
      sel_col <- input[[col_id]] %||% names(meta)[1]
      if (!sel_col %in% names(meta)) sel_col <- names(meta)[1]
      cd      <- meta[[sel_col]]
      is_num  <- is.numeric(cd)
      val_ui  <- if (is_num) {
        mn <- min(cd, na.rm = TRUE); mx <- max(cd, na.rm = TRUE)
        layout_columns(col_widths = c(6, 6),
          numericInput(min_id, "Min",
                       value = input[[min_id]] %||% mn, step = 1),
          numericInput(max_id, "Max",
                       value = input[[max_id]] %||% mx, step = 1))
      } else {
        uv  <- sort(unique(as.character(cd)))
        cur <- input[[vals_id]]
        cur <- if (!is.null(cur)) cur[cur %in% uv] else NULL
        selectizeInput(vals_id, "Values (include)", choices = uv,
                       selected = cur, multiple = TRUE,
                       options = list(placeholder = "all values included…"))
      }
      tags$div(class = "border rounded p-2 mb-2",
        tags$div(class = "d-flex justify-content-between align-items-center mb-1",
          tags$small(class = "fw-semibold text-muted",
                     sprintf("Filter %s", fid)),
          tags$button(class = "btn btn-sm btn-outline-danger py-0 px-1 lh-1",
            onclick = sprintf(
              "Shiny.setInputValue('da_rm_filter_id','%s',{priority:'event'})",
              fid),
            icon("xmark"))
        ),
        selectInput(col_id, NULL, choices = names(meta), selected = sel_col),
        val_ui
      )
    }))
  })

  observeEvent(input$da_add_filter, {
    req(rv$current_workflow == "da")
    id                    <- as.character(rv$da_next_filter_id)
    rv$da_filter_ids      <- c(rv$da_filter_ids, id)
    rv$da_next_filter_id  <- rv$da_next_filter_id + 1L
  })

  observeEvent(input$da_rm_filter_id, {
    rv$da_filter_ids <- setdiff(rv$da_filter_ids, input$da_rm_filter_id)
  })

  # ── Read active filter inputs into a list (call only in reactive context) ────
  read_current_filters <- function() {
    meta <- rv$sm_trt
    Filter(Negate(is.null), lapply(rv$da_filter_ids, function(fid) {
      col <- input[[paste0("da_f_col_", fid)]]
      if (is.null(col) || !col %in% names(meta)) return(NULL)
      cd <- meta[[col]]
      if (is.numeric(cd)) {
        mn <- input[[paste0("da_f_min_", fid)]]
        mx <- input[[paste0("da_f_max_", fid)]]
        if (!is.null(mn) && !is.null(mx))
          list(col = col, type = "numeric", min = mn, max = mx)
        else NULL
      } else {
        vals <- input[[paste0("da_f_vals_", fid)]]
        if (!is.null(vals) && length(vals) > 0)
          list(col = col, type = "categorical", vals = vals)
        else NULL
      }
    }))
  }

  # ── Sample preview ───────────────────────────────────────────────────────────
  output$da_preview_ui <- renderUI({
    req(rv$current_workflow == "da")
    meta <- rv$sm_trt
    attr <- input$da_attr_col
    c1   <- input$da_class1;  c2 <- input$da_class2
    req(!is.null(meta), !is.null(attr), attr %in% names(meta),
        !is.null(c1), !is.null(c2))
    df   <- apply_stored_filters(meta, read_current_filters())
    vals <- as.character(df[[attr]])
    n1   <- sum(vals == c1, na.rm = TRUE)
    n2   <- sum(vals == c2, na.rm = TRUE)
    st   <- if (n1 >= 2 && n2 >= 2 && c1 != c2) "ok" else "warn"
    tags$div(class = "mb-2",
      val_card(st, "Sample preview",
               sprintf("After filters: %d total  |  %s: %d  ·  %s: %d",
                       nrow(df), c1, n1, c2, n2)))
  })

  # ── Contrast name (resets when classes change) ───────────────────────────────
  output$da_contrast_name_ui <- renderUI({
    req(rv$current_workflow == "da")
    c1   <- input$da_class1 %||% ""
    c2   <- input$da_class2 %||% ""
    auto <- if (nchar(c1) && nchar(c2)) paste0(c1, "_vs_", c2) else ""
    textInput("da_contrast_name", "Contrast name",
              value = auto, placeholder = "e.g. HE_vs_recHSV")
  })

  # ── Add contrast button ──────────────────────────────────────────────────────
  output$da_add_contrast_btn <- renderUI({
    req(rv$current_workflow == "da")
    c1 <- input$da_class1;  c2 <- input$da_class2
    nm <- trimws(input$da_contrast_name %||% "")
    ok <- !is.null(c1) && !is.null(c2) && c1 != c2 &&
          nchar(nm) > 0 && !nm %in% names(rv$da_contrasts)
    if (ok)
      actionButton("da_add_contrast",
                   list(icon("plus-circle"), " Add Contrast"),
                   class = "btn-success")
    else
      tags$button(list(icon("plus-circle"), " Add Contrast"),
                  class = "btn btn-secondary", disabled = NA)
  })

  observeEvent(input$da_add_contrast, {
    req(rv$current_workflow == "da")
    meta <- rv$sm_trt
    attr <- input$da_attr_col
    c1   <- input$da_class1;  c2 <- input$da_class2
    nm   <- trimws(input$da_contrast_name)
    req(!is.null(attr), !is.null(c1), !is.null(c2))
    req(c1 != c2, nchar(nm) > 0, !nm %in% names(rv$da_contrasts))
    filters <- read_current_filters()
    df      <- apply_stored_filters(meta, filters)
    vals    <- as.character(df[[attr]])
    n1      <- sum(vals == c1, na.rm = TRUE)
    n2      <- sum(vals == c2, na.rm = TRUE)
    req(n1 >= 2, n2 >= 2)
    rv$da_contrasts[[nm]] <- list(
      name     = nm,   attribute = attr,
      class1   = c1,   class2    = c2,
      filters  = filters,
      n_class1 = n1,   n_class2  = n2
    )
  })

  # ── Contrast list ────────────────────────────────────────────────────────────
  output$da_contrast_list_ui <- renderUI({
    req(rv$current_workflow == "da")
    cts <- rv$da_contrasts
    if (length(cts) == 0)
      return(tags$p(class = "text-muted small", "No contrasts defined yet."))
    tagList(lapply(names(cts), function(nm) {
      ct  <- cts[[nm]]
      flt <- if (length(ct$filters) > 0)
        paste(sapply(ct$filters, function(f) {
          if (f$type == "categorical")
            paste0(f$col, " ∈ {",
                   paste(f$vals, collapse = ", "), "}")
          else
            paste0(f$min, " ≤ ", f$col, " ≤ ", f$max)
        }), collapse = "  ·  ")
      else NULL
      tags$div(class = "border rounded p-2 mb-2",
        tags$div(class = "d-flex justify-content-between align-items-start",
          tags$div(
            tags$strong(nm),
            tags$div(class = "text-muted small mt-1",
              sprintf("%s: \"%s\" (n=%d)  vs  \"%s\" (n=%d)",
                      ct$attribute, ct$class1, ct$n_class1,
                      ct$class2, ct$n_class2)),
            if (!is.null(flt))
              tags$div(class = "text-muted small", tags$em(flt))
          ),
          tags$button(class = "btn btn-sm btn-outline-danger py-0 px-1 lh-1",
            onclick = sprintf(
              "Shiny.setInputValue('da_rm_contrast','%s',{priority:'event'})",
              nm),
            icon("trash"))
        )
      )
    }))
  })

  observeEvent(input$da_rm_contrast, {
    nm <- input$da_rm_contrast
    req(!is.null(nm), nm %in% names(rv$da_contrasts))
    rv$da_contrasts[[nm]] <- NULL
  })

  # ── Contrast CSV import ───────────────────────────────────────────────────────

  observeEvent(input$da_import_file, {
    req(input$da_import_file, rv$current_workflow == "da")
    rv$da_import_parsed <- NULL
    withProgress(message = "Parsing contrast file…", {
      tryCatch({
        path <- input$da_import_file$datapath
        # Try explicit separators first, then any-whitespace fallback
        df <- NULL
        for (sep_try in c("\t", ",", ";")) {
          candidate <- tryCatch(
            read.table(path, sep = sep_try, header = TRUE,
                       stringsAsFactors = FALSE, check.names = FALSE,
                       quote = '"', fill = TRUE, comment.char = ""),
            error   = function(e) NULL,
            warning = function(w) suppressWarnings(
              read.table(path, sep = sep_try, header = TRUE,
                         stringsAsFactors = FALSE, check.names = FALSE,
                         quote = '"', fill = TRUE, comment.char = "")))
          if (!is.null(candidate) && ncol(candidate) >= 4) {
            df <- candidate; break
          }
        }
        # Fallback: any-whitespace separation (handles space-aligned / fixed-width files)
        if (is.null(df)) {
          candidate <- tryCatch(
            read.table(path, sep = "", header = TRUE,
                       stringsAsFactors = FALSE, check.names = FALSE,
                       quote = '"', fill = TRUE, comment.char = ""),
            error   = function(e) NULL,
            warning = function(w) suppressWarnings(
              read.table(path, sep = "", header = TRUE,
                         stringsAsFactors = FALSE, check.names = FALSE,
                         quote = '"', fill = TRUE, comment.char = "")))
          if (!is.null(candidate) && ncol(candidate) >= 4) df <- candidate
        }
        if (is.null(df)) stop("Could not parse file — expected ≥ 4 columns (tried tab, comma, semicolon, whitespace).")
        rv$da_import_parsed <- parse_contrast_csv(df, rv$sm_trt)
      }, error = function(e) {
        rv$da_import_parsed <- list(contrasts = list(),
                                    errors = conditionMessage(e))
      })
    })
  })

  output$da_import_result_ui <- renderUI({
    req(rv$current_workflow == "da")
    p <- rv$da_import_parsed
    if (is.null(p)) return(NULL)
    n_ok  <- length(p$contrasts)
    n_err <- length(p$errors)
    tagList(
      if (n_err > 0)
        div(class = "alert alert-warning small py-1 mb-1",
            tags$ul(class = "mb-0 ps-3",
                    lapply(p$errors, tags$li))),
      if (n_ok > 0)
        tagList(
          tags$p(class = "small text-success mb-1",
                 sprintf("%d contrast(s) ready to import.", n_ok)),
          tags$ul(class = "small mb-2 ps-3",
                  lapply(names(p$contrasts), function(nm) {
                    ct <- p$contrasts[[nm]]
                    tags$li(sprintf("%s: %s (n=%d) vs %s (n=%d)",
                                    nm, ct$class1, ct$n_class1,
                                    ct$class2, ct$n_class2))
                  })),
          actionButton("da_import_add",
                       list(icon("file-import"),
                            sprintf(" Add %d contrast(s)", n_ok)),
                       class = "btn-sm btn-success")
        )
      else if (n_err == 0)
        tags$p(class = "text-muted small", "No valid contrasts found in file.")
    )
  })

  observeEvent(input$da_import_add, {
    req(!is.null(rv$da_import_parsed),
        length(rv$da_import_parsed$contrasts) > 0)
    for (nm in names(rv$da_import_parsed$contrasts))
      rv$da_contrasts[[nm]] <- rv$da_import_parsed$contrasts[[nm]]
    rv$da_import_parsed <- NULL
  })

  # ── Next: Section 2 button ───────────────────────────────────────────────────
  output$da_step1_next_btn <- renderUI({
    req(rv$current_workflow == "da")
    if (length(rv$da_contrasts) > 0)
      div(class = "d-flex justify-content-end mt-3",
          actionButton("da_step1_next", "Next: Plot Results →",
                       class = "btn-primary"))
  })

  observeEvent(input$da_step1_next, {
    req(length(rv$da_contrasts) > 0)
    rv$da_step <- 2L
  })

  # ════════════════════════════════════════════════════════════════════════════
  # DATA ANALYSIS — SECTION 2: PLOT RESULTS
  # ════════════════════════════════════════════════════════════════════════════

  observeEvent(input$da_s2_run, {
    req(rv$current_workflow == "da",
        !is.null(input$da_s2_contrast),
        input$da_s2_contrast %in% names(rv$da_contrasts))

    rv$da_s2_res <- withProgress(message = "Running DA analysis…", {
      ct <- rv$da_contrasts[[input$da_s2_contrast]]
      tryCatch(
        .run_da_analysis(
          ct            = ct,
          zscore        = rv$zscore_mat,
          pept_m        = rv$pept_meta_f,
          sm            = rv$sm_trt,
          mask_choice   = input$da_s2_mask        %||% "none",
          bb            = isTRUE(input$da_s2_bb),
          level         = input$da_s2_level        %||% "peptide",
          z_thres       = input$da_s2_z_thres      %||% 3,
          fpval         = input$da_s2_fpval        %||% 0.05,
          wilcox_pval   = input$da_s2_wilcox_pval  %||% 0.05,
          fdelta        = input$da_s2_fdelta        %||% 1,
          n_subclusters = as.integer(input$da_s2_n_subclusters %||% 2L),
          n_pca         = as.integer(input$da_s2_n_pca         %||% 1000L),
          shape_col     = input$da_s2_shape_col    %||% ct$attribute,
          color_col     = input$da_s2_color_col,
          mode          = input$da_s2_mode         %||% "prior",
          method_prior  = input$da_s2_method_prior %||% "fraction",
          method_post   = input$da_s2_method_post  %||% "stouffer",
          min_frac      = input$da_s2_min_frac     %||% 0.3,
          min_pepts     = as.integer(input$da_s2_min_pepts %||% 2L),
          annot_col     = input$da_s2_annot_col    %||%
                          detect_col_name(names(rv$pept_meta_f),
                                          c("Species","Organism","species","organism")),
          n_sp_legend   = as.integer(input$da_s2_n_sp_legend %||% 50L),
          pval_mask     = rv$pval_mask,
          padj_mask     = rv$padj_mask,
          progress_fn   = function(v, d) setProgress(v, detail = d)
        ),
        error = function(e) list(ok = FALSE, error = conditionMessage(e))
      )
    })
  })

  # ── DA s2 results UI ─────────────────────────────────────────────────────────

  output$da_s2_results_ui <- renderUI({
    if (is.null(rv$da_s2_res))
      return(tags$div(class = "step-placeholder mt-4",
                      icon("chart-bar", class = "fa"),
                      tags$h5("Configure and run analysis"),
                      tags$p("Select a contrast and click Run Analysis.")))
    res <- rv$da_s2_res
    if (!isTRUE(res$ok))
      return(div(class = "alert alert-danger mt-2",
                 icon("triangle-exclamation"), " ", res$error))

    n_up   <- sum(res$wilcox_tbl$DE == "UP",   na.rm = TRUE)
    n_down <- sum(res$wilcox_tbl$DE == "DOWN",  na.rm = TRUE)
    n_ns   <- nrow(res$wilcox_tbl) - n_up - n_down
    n_sig_fisher <- sum(!is.na(res$fisher_pvals) & res$fisher_pvals <= res$fpval)
    ct <- res$contrast

    is_pept <- res$level == "peptide"
    dl_btn  <- function(id)
      div(class = "text-end mt-1",
          downloadButton(id, label = NULL,
                         class = "btn-sm btn-outline-secondary"))

    tagList(
      layout_columns(col_widths = c(4, 4, 4),
        val_card("ok", "Contrast",
                 sprintf("%s (n=%d)  vs  %s (n=%d)",
                         ct$class1, res$n_class1, ct$class2, res$n_class2)),
        val_card(if (n_up + n_down > 0) "ok" else "warn", "Wilcoxon DE",
                 sprintf("UP: %d  ·  DOWN: %d  ·  NS: %d", n_up, n_down, n_ns)),
        val_card(if (n_sig_fisher > 0) "ok" else "warn", "Fisher significant",
                 sprintf("%d features (p ≤ %.3f)", n_sig_fisher, res$fpval))
      ),
      tags$hr(class = "my-3"),
      navset_tab(
        # ── Tab 1: Volcano | PCA | Boxplot combined grid ──────────────────────
        nav_panel(if (is_pept) "Volcano + PCA + Boxplot" else "Volcano",
          tags$div(
            class = "d-flex justify-content-end align-items-center mt-2 mb-1",
            actionButton("da_s2_expand1",
                         if (isTRUE(rv$da_s2_plot1_expanded))
                           tagList(icon("compress"), " Collapse")
                         else tagList(icon("expand"), " Expand"),
                         class = "btn-sm btn-outline-secondary")
          ),
          tags$div(
            style = paste0(
              "height: ", if (isTRUE(rv$da_s2_plot1_expanded)) "760px" else "460px", ";",
              "transition: height 0.25s ease;"),
            plotOutput("da_s2_volcano_grid", height = "100%")
          ),
          dl_btn("dl_volcano_grid")
        ),
        # ── Tab 2: Reactivity ────────────────────────────────────────────────
        nav_panel("Reactivity",
          dl_btn("dl_scatter_ratio"),
          layout_columns(col_widths = c(6, 6),
            tags$div(style = "height: 620px;",
              plotOutput("da_s2_scatter_ratio", width = "100%", height = "100%")
            ),
            tags$div(style = "height: 620px;",
              plotlyOutput("da_s2_scatter_ratio_bar", width = "100%", height = "100%")
            )
          )
        ),
        # ── Tab 3: Heatmap + barplots grid ────────────────────────────────────
        nav_panel("Heatmap",
          tags$div(
            class = "d-flex justify-content-end align-items-center mt-2 mb-1",
            actionButton("da_s2_expand2",
                         if (isTRUE(rv$da_s2_plot2_expanded))
                           tagList(icon("compress"), " Collapse")
                         else tagList(icon("expand"), " Expand"),
                         class = "btn-sm btn-outline-secondary")
          ),
          tags$div(
            style = paste0(
              "height: ", if (isTRUE(rv$da_s2_plot2_expanded)) "900px" else "580px", ";",
              "transition: height 0.25s ease;"),
            plotOutput("da_s2_heatmap_grid", height = "100%")
          ),
          dl_btn("dl_heatmap_grid")
        )
      )
    )
  })

  observeEvent(input$da_s2_expand1, rv$da_s2_plot1_expanded <- !isTRUE(rv$da_s2_plot1_expanded))
  observeEvent(input$da_s2_expand2, rv$da_s2_plot2_expanded <- !isTRUE(rv$da_s2_plot2_expanded))

  output$da_s2_annot_info <- renderUI({
    req(rv$current_workflow == "da", !is.null(rv$pept_meta_f))
    col <- input$da_s2_annot_col
    if (is.null(col) || !col %in% names(rv$pept_meta_f)) return(NULL)
    vals      <- rv$pept_meta_f[[col]]
    n_total   <- length(vals)
    n_unique  <- length(unique(vals[!is.na(vals)]))
    ratio     <- if (n_unique > 0) round(n_total / n_unique, 1) else NA
    tags$div(
      class = "small text-muted mt-1",
      sprintf("%d unique categories · %.1f peptides / category avg",
              n_unique, ratio)
    )
  })

  # ── Plot renderers ────────────────────────────────────────────────────────────

  output$da_s2_volcano_grid <- renderPlot({
    res <- rv$da_s2_res; req(isTRUE(res$ok))
    h <- session$clientData$output_da_s2_volcano_grid_height
    req(is.numeric(h) && h > 50)
    tryCatch(
      .draw_volcano_grid(res),
      error = function(e) {
        msg <- if (grepl("zero dimension", conditionMessage(e), ignore.case = TRUE))
          sprintf("Layout overflow — the legend for '%s' is too large.\nSelect a color/shape attribute with fewer unique values.",
                  res$color_col %||% "color")
        else conditionMessage(e)
        grid::grid.newpage()
        grid::grid.text(msg, gp = gpar(fontsize = 11, col = "#cc3300"),
                        x = 0.5, y = 0.5)
      }
    )
  }, res = 130)

  output$da_s2_heatmap_grid <- renderPlot({
    res <- rv$da_s2_res; req(isTRUE(res$ok))
    h <- session$clientData$output_da_s2_heatmap_grid_height
    req(is.numeric(h) && h > 50)
    .draw_heatmap_grid(res)
  }, res = 130)

  # ── Download handlers ─────────────────────────────────────────────────────────

  da_s2_sr_prep <- reactive({
    res <- rv$da_s2_res; req(isTRUE(res$ok))
    .prep_scatter_ratio(
      res, rv$pept_meta_f,
      sr_z_thres   = input$da_s2_sr_z_thres   %||% res$z_thres %||% 3,
      sr_color_col = input$da_s2_annot_col  %||% "",
      sr_top_pct   = input$da_s2_sr_top_pct   %||% 5,
      max_cats     = as.integer(input$da_s2_sr_max_cats %||% 20L)
    )
  })

  output$da_s2_scatter_ratio <- renderPlot({
    print(.make_scatter_ratio_scatter_gg(da_s2_sr_prep()))
  }, res = 72)

  output$da_s2_scatter_ratio_bar <- renderPlotly({
    p_bar <- .make_scatter_ratio_bar_gg(da_s2_sr_prep())
    req(!is.null(p_bar))
    plotly::ggplotly(p_bar, tooltip = "text") %>%
      plotly::layout(showlegend = FALSE)
  })

  # Grid downloads (draw functions, not ggplot objects — use png() directly)
  output$dl_volcano_grid <- downloadHandler(
    filename = function() paste0("volcano_grid_", Sys.Date(), ".png"),
    content  = function(file) {
      res <- isolate(rv$da_s2_res); req(isTRUE(res$ok))
      png(file, width = 14, height = 7, units = "in", res = 180)
      .draw_volcano_grid(res)
      dev.off()
    }
  )

  output$dl_heatmap_grid <- downloadHandler(
    filename = function() paste0("heatmap_grid_", Sys.Date(), ".png"),
    content  = function(file) {
      res <- isolate(rv$da_s2_res); req(isTRUE(res$ok))
      n_r  <- sum(!is.na(res$fisher_pvals) & res$fisher_pvals <= res$fpval)
      h_in <- max(6, min(14, n_r * 0.10 + 4))
      png(file, width = max(18, h_in * 1.8), height = h_in, units = "in", res = 180)
      .draw_heatmap_grid(res, show_row_names = FALSE)
      dev.off()
    }
  )

  output$dl_scatter_ratio <- downloadHandler(
    filename = function() {
      attr_tag <- gsub("[^A-Za-z0-9_-]", "_", isolate(input$da_s2_annot_col) %||% "")
      paste0("reactivity_", attr_tag, "_", Sys.Date(), ".png")
    },
    content  = function(file) {
      res <- isolate(rv$da_s2_res); req(isTRUE(res$ok))
      p <- .make_scatter_ratio_gg(
        res,
        pept_m       = rv$pept_meta_f,
        sr_z_thres   = isolate(input$da_s2_sr_z_thres)   %||% res$z_thres %||% 3,
        sr_color_col = isolate(input$da_s2_annot_col) %||% "",
        sr_top_pct   = isolate(input$da_s2_sr_top_pct)  %||% 5,
        max_cats     = as.integer(isolate(input$da_s2_sr_max_cats) %||% 20L)
      )
      dims <- attr(p, "save_dims") %||% list(width = 24, height = 7)
      ggsave(file, p, width = dims$width, height = dims$height, dpi = 180)
    }
  )

  # ════════════════════════════════════════════════════════════════════════════
  # DATA ANALYSIS — SECTION 3: SAVE ANALYSIS
  # ════════════════════════════════════════════════════════════════════════════

  observeEvent(input$da_s3_run, {
    selected_cts      <- input$da_s3_contrasts
    selected_levels   <- input$da_s3_levels           %||% "peptide"
    selected_masks    <- input$da_s3_masks             %||% "none"
    selected_collapses <- input$da_s3_collapse_methods %||% "prior|fraction"
    req(rv$current_workflow == "da",
        length(selected_cts) > 0,
        length(selected_levels) > 0,
        length(selected_masks) > 0)

    fmt         <- input$da_s3_fmt %||% "png"
    mask_labels <- c(none = "no_mask", pval = "pval_mask", padj = "padj_mask")

    # Build flat job list so progress denominator is known upfront
    jobs <- list()
    for (ct_name in selected_cts) {
      for (msk in selected_masks) {
        if ("peptide" %in% selected_levels)
          jobs <- c(jobs, list(list(ct_name=ct_name, lvl="peptide", msk=msk,
                                   mode=NULL, method=NULL)))
        if ("species" %in% selected_levels) {
          for (cm in selected_collapses) {
            parts <- strsplit(cm, "|", fixed = TRUE)[[1]]
            jobs <- c(jobs, list(list(ct_name=ct_name, lvl="species", msk=msk,
                                     mode=parts[1], method=parts[2])))
          }
        }
      }
    }
    n_total <- length(jobs)
    req(n_total > 0)

    rv$da_s3_zip_ready   <- FALSE
    rv$da_s3_zip_path    <- NULL
    rv$da_s3_last_errors <- list()
    rv$da_s3_n_ok        <- 0L

    tmp_dir <- tempfile(pattern = "da_export_")
    dir.create(tmp_dir)

    prog <- shiny::Progress$new(session, min = 0, max = n_total)
    on.exit(prog$close(), add = TRUE)

    errors <- list()
    n_ok   <- 0L

    for (j in seq_along(jobs)) {
      job     <- jobs[[j]]
      ct_name <- job$ct_name
      lvl     <- job$lvl
      msk     <- job$msk
      mode    <- job$mode
      method  <- job$method

      sub_label <- if (lvl == "peptide") {
        paste0("peptide_", mask_labels[[msk]] %||% msk)
      } else {
        paste0("species_", mode, "_", method, "_", mask_labels[[msk]] %||% msk)
      }
      err_key <- paste(ct_name, sub_label, sep = " | ")

      pct <- round(100 * (j - 1L) / n_total)
      prog$set(value   = j - 1L,
               message = sprintf("Save Analysis — %.0f%%", pct),
               detail  = sprintf("[%d/%d] %s — running analysis…", j, n_total, ct_name))

      ct  <- rv$da_contrasts[[ct_name]]
      res <- tryCatch(
        .run_da_analysis(
          ct            = ct,
          zscore        = rv$zscore_mat,
          pept_m        = rv$pept_meta_f,
          sm            = rv$sm_trt,
          mask_choice   = msk,
          bb            = isTRUE(input$da_s3_bb),
          level         = lvl,
          z_thres       = input$da_s3_z_thres       %||% 3,
          fpval         = input$da_s3_fpval         %||% 0.05,
          wilcox_pval   = input$da_s3_wilcox_pval   %||% 0.05,
          fdelta        = input$da_s3_fdelta         %||% 1,
          n_subclusters = as.integer(input$da_s3_n_subclusters %||% 2L),
          n_pca         = as.integer(input$da_s3_n_pca         %||% 1000L),
          shape_col     = ct$attribute,
          color_col     = input$da_s3_color_col,
          mode          = mode   %||% "prior",
          method_prior  = if (lvl == "species" && mode == "prior")  method %||% "fraction" else "fraction",
          method_post   = if (lvl == "species" && mode == "posterior") method %||% "stouffer" else "stouffer",
          min_frac      = input$da_s3_min_frac  %||% 0.3,
          min_pepts     = as.integer(input$da_s3_min_pepts %||% 2L),
          annot_col     = input$da_s3_annot_col %||%
                          detect_col_name(names(rv$pept_meta_f),
                                          c("Species","Organism","species","organism")),
          n_sp_legend   = as.integer(input$da_s3_n_sp_legend %||% 50L),
          pval_mask     = rv$pval_mask,
          padj_mask     = rv$padj_mask
        ),
        error = function(e) list(ok = FALSE, error = conditionMessage(e))
      )

      if (!isTRUE(res$ok)) {
        errors[[err_key]] <- res$error %||% "Unknown error"
        next
      }

      safe_ct <- gsub("[^A-Za-z0-9._-]", "_", ct_name)
      ct_dir  <- file.path(tmp_dir, safe_ct)
      dir.create(ct_dir, showWarnings = FALSE)
      # Skip sub-folder when it would just be "peptide_no_mask" — save directly in ct_dir.
      sub_dir <- if (lvl == "peptide" && msk == "none") {
        ct_dir
      } else {
        d <- file.path(ct_dir, sub_label)
        dir.create(d, showWarnings = FALSE)
        d
      }
      n_r  <- sum(!is.na(res$fisher_pvals) & res$fisher_pvals <= res$fpval)
      h_hm <- max(6,  min(14, n_r * 0.10 + 4))
      w_hm <- max(18, h_hm * 1.8)

      tryCatch({
        attr_tag <- gsub("[^A-Za-z0-9_-]", "_", input$da_s3_annot_col %||% "")
        hm_fname <- paste0("heatmap_",    attr_tag)
        sr_fname <- paste0("reactivity_", attr_tag)

        prog$set(detail = sprintf("[%d/%d] %s — volcano", j, n_total, ct_name))
        if (fmt == "pdf") {
          grDevices::pdf(file.path(sub_dir, "volcano.pdf"), width = 14, height = 7)
          .draw_volcano_grid(res); dev.off()
        } else {
          png(file.path(sub_dir, "volcano.png"), width = 14, height = 7, units = "in", res = 180)
          .draw_volcano_grid(res); dev.off()
        }

        prog$set(detail = sprintf("[%d/%d] %s — heatmap", j, n_total, ct_name))
        if (fmt == "pdf") {
          grDevices::pdf(file.path(sub_dir, paste0(hm_fname, ".pdf")), width = w_hm, height = h_hm)
          .draw_heatmap_grid(res, show_row_names = FALSE); dev.off()
        } else {
          png(file.path(sub_dir, paste0(hm_fname, ".png")), width = w_hm, height = h_hm, units = "in", res = 180)
          .draw_heatmap_grid(res, show_row_names = FALSE); dev.off()
        }

        prog$set(detail = sprintf("[%d/%d] %s — reactivity", j, n_total, ct_name))
        sr_gg <- .make_scatter_ratio_gg(
          res, rv$pept_meta_f,
          sr_z_thres   = input$da_s3_sr_z_thres   %||% 3,
          sr_color_col = input$da_s3_annot_col     %||% "",
          sr_top_pct   = input$da_s3_sr_top_pct    %||% 5,
          max_cats     = as.integer(input$da_s3_sr_max_cats %||% 20L)
        )
        sr_dims <- attr(sr_gg, "save_dims") %||% list(width = 24, height = 7)
        if (fmt == "pdf") {
          grDevices::pdf(file.path(sub_dir, paste0(sr_fname, ".pdf")),
                         width = sr_dims$width, height = sr_dims$height)
          print(sr_gg); dev.off()
        } else {
          ggsave(file.path(sub_dir, paste0(sr_fname, ".png")), sr_gg,
                 width = sr_dims$width, height = sr_dims$height, dpi = 180)
        }
        n_ok <- n_ok + 1L
      }, error = function(e) {
        errors[[err_key]] <<- paste("Plot error:", conditionMessage(e))
      })

      # ── Targeted analysis (optional, non-fatal) ───────────────────────────
      ta_pattern <- trimws(input$da_s3_ta_pattern %||% "")
      if (isTRUE(input$da_s3_ta_enabled) && nchar(ta_pattern) > 0) {
        tryCatch({
          ta_attr   <- input$da_s3_ta_pept_attr     %||% names(rv$pept_meta_f)[1]
          pept_m_ta <- rv$pept_meta_f
          zscore_ta <- rv$zscore_mat
          sm_ta     <- rv$sm_trt

          cats_vals <- as.character(pept_m_ta[[ta_attr]])
          feat_ids  <- rownames(pept_m_ta)[
            !is.na(cats_vals) &
            grepl(ta_pattern, cats_vals, ignore.case = TRUE, perl = TRUE)]
          feat_ids  <- intersect(feat_ids, rownames(zscore_ta))

          meta_filt_ta <- apply_stored_filters(sm_ta, ct$filters)
          g1_ta <- intersect(
            rownames(meta_filt_ta[
              as.character(meta_filt_ta[[ct$attribute]]) == ct$class1, , drop = FALSE]),
            colnames(zscore_ta))
          g2_ta <- intersect(
            rownames(meta_filt_ta[
              as.character(meta_filt_ta[[ct$attribute]]) == ct$class2, , drop = FALSE]),
            colnames(zscore_ta))

          if (length(feat_ids) >= 1 && length(g1_ta) >= 2 && length(g2_ta) >= 2) {
            fm_ta  <- zscore_ta[feat_ids, c(g1_ta, g2_ta), drop = FALSE]
            sm_sub <- sm_ta[intersect(c(g1_ta, g2_ta), rownames(sm_ta)), , drop = FALSE]

            ta_res <- list(
              ok            = TRUE,
              contrast      = ct,
              attr_name     = ta_attr,
              pattern       = ta_pattern,
              feat_mat      = fm_ta,
              g1_mat        = fm_ta[, g1_ta, drop = FALSE],
              g2_mat        = fm_ta[, g2_ta, drop = FALSE],
              n_class1      = length(g1_ta),
              n_class2      = length(g2_ta),
              color_col     = input$da_s3_ta_color_col      %||% "",
              label_cols    = character(0),
              sm_subset     = sm_sub,
              n_pca         = as.integer(input$da_s3_ta_n_pca         %||% 1000L),
              pept_m        = pept_m_ta,
              row_label_col = input$da_s3_ta_sr_color_col %||% names(pept_m_ta)[1],
              n_subclusters = as.integer(input$da_s3_ta_n_subclusters %||% 2L)
            )

            n_t <- nrow(fm_ta)
            h_t <- max(5,  min(14, n_t * 0.05 + 4))
            w_t <- max(10, h_t * 1.5)

            prog$set(detail = sprintf("[%d/%d] %s — targeted heatmap", j, n_total, ct_name))
            hm_ta <- tryCatch(.make_targeted_heatmap_obj(ta_res,
                       annot_col      = input$da_s3_ta_sr_color_col %||% "",
                       show_row_names = FALSE),
                     error = function(e) NULL)
            if (!is.null(hm_ta)) {
              if (fmt == "pdf") {
                grDevices::pdf(file.path(sub_dir, "targeted_heatmap.pdf"), width = w_t, height = h_t)
                ComplexHeatmap::draw(hm_ta); dev.off()
              } else {
                png(file.path(sub_dir, "targeted_heatmap.png"),
                    width = w_t, height = h_t, units = "in", res = 180)
                ComplexHeatmap::draw(hm_ta); dev.off()
              }
            }

            prog$set(detail = sprintf("[%d/%d] %s — targeted PCA", j, n_total, ct_name))
            pca_ta <- tryCatch(.make_targeted_pca_gg(ta_res), error = function(e) NULL)
            if (!is.null(pca_ta)) {
              if (fmt == "pdf") {
                grDevices::pdf(file.path(sub_dir, "targeted_pca.pdf"), width = 10, height = 7)
                print(pca_ta); dev.off()
              } else {
                ggsave(file.path(sub_dir, "targeted_pca.png"), pca_ta,
                       width = 10, height = 7, dpi = 180)
              }
            }

            prog$set(detail = sprintf("[%d/%d] %s — targeted reactivity", j, n_total, ct_name))
            sr_ta <- tryCatch(
              .make_scatter_ratio_gg(
                ta_res, pept_m_ta,
                sr_z_thres   = input$da_s3_ta_sr_z_thres   %||% 3,
                sr_color_col = input$da_s3_ta_sr_color_col  %||% "",
                sr_top_pct   = input$da_s3_ta_sr_top_pct   %||% 5,
                max_cats     = as.integer(input$da_s3_ta_sr_max_cats %||% 20L)
              ),
              error = function(e) NULL
            )
            if (!is.null(sr_ta)) {
              ta_dims        <- attr(sr_ta, "save_dims") %||% list(width = 24, height = 7)
              ta_dims$height <- ta_dims$width / 2
              if (fmt == "pdf") {
                grDevices::pdf(file.path(sub_dir, "targeted_reactivity.pdf"),
                               width = ta_dims$width, height = ta_dims$height)
                print(sr_ta); dev.off()
              } else {
                ggsave(file.path(sub_dir, "targeted_reactivity.png"), sr_ta,
                       width = ta_dims$width, height = ta_dims$height, dpi = 180)
              }
            }
          }
        }, error = function(e) {
          warning(paste("Targeted export skipped for", ct_name, ":", conditionMessage(e)))
        })
      }
    }

    prog$set(value = n_total, message = "100% — Done!", detail = "Packaging ZIP…")

    # Build zip from temp directory
    zip_file  <- tempfile(pattern = "da_batch_", fileext = ".zip")
    all_files <- list.files(tmp_dir, recursive = TRUE)
    if (length(all_files) > 0) {
      owd <- setwd(tmp_dir)
      on.exit(setwd(owd), add = TRUE)
      utils::zip(zipfile = zip_file, files = all_files)
    }

    rv$da_s3_last_errors <- errors
    rv$da_s3_n_ok        <- n_ok
    rv$da_s3_zip_path    <- if (file.exists(zip_file)) zip_file else NULL
    rv$da_s3_zip_ready   <- n_ok > 0L
  })

  output$da_s3_dl_ui <- renderUI({
    if (isTRUE(rv$da_s3_zip_ready))
      downloadButton("da_s3_dl", tagList(icon("file-zipper"), " Download ZIP"),
                     class = "btn-success w-100")
    else
      tags$button(tagList(icon("file-zipper"), " Download ZIP"),
                  class = "btn btn-outline-secondary w-100",
                  disabled = NA)
  })

  output$da_s3_status_ui <- renderUI({
    n_ok  <- rv$da_s3_n_ok
    errs  <- rv$da_s3_last_errors
    if (n_ok == 0L && length(errs) == 0) return(NULL)

    pct   <- if ((n_ok + length(errs)) > 0)
      round(100 * n_ok / (n_ok + length(errs))) else 0L
    bar_col <- if (length(errs) == 0) "success" else "warning"

    tagList(
      tags$div(class = "mt-3",
        tags$div(class = "d-flex justify-content-between small text-muted mb-1",
          span(sprintf("%d / %d exported", n_ok, n_ok + length(errs))),
          span(sprintf("%d%%", pct))
        ),
        tags$div(class = "progress",
          tags$div(
            class = paste0("progress-bar bg-", bar_col),
            role = "progressbar",
            style = sprintf("width: %d%%", pct),
            `aria-valuenow` = pct,
            `aria-valuemin` = "0",
            `aria-valuemax` = "100"
          )
        )
      ),
      if (length(errs) > 0)
        tags$div(class = "alert alert-warning mt-2 py-2 small",
          icon("triangle-exclamation"),
          sprintf(" %d contrast(s) failed:", length(errs)),
          tags$ul(class = "mb-0 mt-1",
            lapply(names(errs), function(nm)
              tags$li(tags$strong(nm), ": ", errs[[nm]])))
        )
    )
  })

  output$da_s3_dl <- downloadHandler(
    filename = function()
      paste0("PhageIP_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"),
    content  = function(file) {
      req(!is.null(rv$da_s3_zip_path), file.exists(rv$da_s3_zip_path))
      file.copy(rv$da_s3_zip_path, file)
    }
  )

  # ── DA Section 4: Targeted Analysis ─────────────────────────────────────────

  output$da_s4_matches_ui <- renderUI({
    req(rv$current_workflow == "da", !is.null(rv$pept_meta_f))
    col     <- input$da_s4_pept_attr
    pattern <- trimws(input$da_s4_pattern %||% "")
    if (is.null(col) || !col %in% names(rv$pept_meta_f)) return(NULL)
    all_cats <- sort(unique(na.omit(as.character(rv$pept_meta_f[[col]]))))
    if (nchar(pattern) == 0)
      return(tags$div(class = "small text-muted mt-1",
        sprintf("%d categories available — type a regex to filter", length(all_cats))))
    matched <- tryCatch(
      all_cats[grepl(pattern, all_cats, ignore.case = TRUE, perl = TRUE)],
      error = function(e)
        return(tags$div(class = "small text-danger mt-1",
               icon("triangle-exclamation"), " Invalid regex: ", conditionMessage(e)))
    )
    if (!is.character(matched))  # renderUI returned early on error
      return(matched)
    if (length(matched) == 0)
      return(tags$div(class = "small text-warning mt-1",
             icon("triangle-exclamation"), " No categories match."))
    MAX_SHOW <- 40L
    shown <- head(matched, MAX_SHOW)
    tagList(
      tags$div(class = "small text-muted mt-1 mb-1",
        sprintf("%d categor%s matched:",
                length(matched), if (length(matched) == 1L) "y" else "ies")),
      tags$div(class = "d-flex flex-wrap gap-1",
        lapply(shown, function(cat)
          tags$span(class = "badge bg-secondary", style = "font-size: 0.7em;", cat)),
        if (length(matched) > MAX_SHOW)
          tags$span(class = "badge bg-light text-dark border",
                    style = "font-size: 0.7em;",
                    sprintf("+ %d more", length(matched) - MAX_SHOW))
      )
    )
  })

  observeEvent(input$da_s4_run, {
    req(rv$current_workflow == "da", !is.null(rv$zscore_mat))
    pept_m        <- rv$pept_meta_f
    sm            <- rv$sm_trt
    zscore        <- rv$zscore_mat
    attr_col      <- input$da_s4_pept_attr
    pattern       <- trimws(input$da_s4_pattern %||% "")
    ct_name       <- input$da_s4_contrast
    color_col     <- input$da_s4_color_col
    label_cols    <- input$da_s4_label_cols %||% character(0)
    row_label_col <- input$da_s4_sr_color_col %||% names(pept_m)[1]
    n_pca         <- as.integer(input$da_s4_n_pca)
    n_subclusters <- as.integer(input$da_s4_n_subclusters)
    ct            <- rv$da_contrasts[[ct_name]]
    req(!is.null(ct), !is.null(pept_m), !is.null(attr_col), nchar(pattern) > 0)
    tryCatch({
      cats_vals    <- as.character(pept_m[[attr_col]])
      matched_cats <- sort(unique(na.omit(
        cats_vals[grepl(pattern, cats_vals, ignore.case = TRUE, perl = TRUE)])))
      if (length(matched_cats) == 0)
        stop(sprintf("No categories in '%s' match pattern '%s'.", attr_col, pattern))
      feat_ids <- rownames(pept_m)[
        !is.na(cats_vals) & grepl(pattern, cats_vals, ignore.case = TRUE, perl = TRUE)]
      feat_ids <- intersect(feat_ids, rownames(zscore))
      if (length(feat_ids) == 0)
        stop(sprintf("No peptides found matching pattern '%s' in %s.", pattern, attr_col))
      meta_filt <- apply_stored_filters(sm, ct$filters)
      g1_ids <- rownames(meta_filt[
        as.character(meta_filt[[ct$attribute]]) == ct$class1, , drop = FALSE])
      g2_ids <- rownames(meta_filt[
        as.character(meta_filt[[ct$attribute]]) == ct$class2, , drop = FALSE])
      if (length(g1_ids) < 2 || length(g2_ids) < 2)
        stop(sprintf("Need ≥ 2 samples per group. Found %d and %d.",
                     length(g1_ids), length(g2_ids)))
      g1_ids   <- intersect(g1_ids, colnames(zscore))
      g2_ids   <- intersect(g2_ids, colnames(zscore))
      feat_mat <- zscore[feat_ids, c(g1_ids, g2_ids), drop = FALSE]
      sm_sub   <- sm[intersect(c(g1_ids, g2_ids), rownames(sm)), , drop = FALSE]
      rv$da_s4_res <- list(
        ok            = TRUE,
        contrast      = ct,
        attr_name     = attr_col,
        pattern       = pattern,
        matched_cats  = matched_cats,
        feat_mat      = feat_mat,
        g1_mat        = feat_mat[, g1_ids, drop = FALSE],
        g2_mat        = feat_mat[, g2_ids, drop = FALSE],
        n_class1      = length(g1_ids),
        n_class2      = length(g2_ids),
        color_col     = color_col,
        label_cols    = label_cols,
        sm_subset     = sm_sub,
        n_pca         = n_pca,
        pept_m        = pept_m,
        row_label_col = row_label_col,
        n_subclusters = n_subclusters
      )
    }, error = function(e) {
      rv$da_s4_res <- list(ok = FALSE, error = conditionMessage(e))
    })
  })

  observeEvent(input$da_s4_expand,
    rv$da_s4_expanded <- !isTRUE(rv$da_s4_expanded))

  output$da_s4_results_ui <- renderUI({
    if (is.null(rv$da_s4_res))
      return(tags$div(class = "step-placeholder mt-4",
        icon("crosshairs"), tags$h5("Configure and run Targeted Analysis"),
        tags$p("Select an attribute, category, and contrast, then click Run.")))
    res <- rv$da_s4_res
    if (!isTRUE(res$ok))
      return(div(class = "alert alert-danger mt-2",
                 icon("triangle-exclamation"), " ", res$error))
    ct      <- res$contrast
    h_px    <- if (isTRUE(rv$da_s4_expanded)) "760px" else "440px"
    tagList(
      layout_columns(col_widths = c(6, 6),
        val_card("ok", "Pattern",
                 sprintf("%s ~ /%s/ | %d categor%s | %d peptides",
                         res$attr_name, res$pattern,
                         length(res$matched_cats),
                         if (length(res$matched_cats) == 1L) "y" else "ies",
                         nrow(res$feat_mat))),
        val_card("ok", "Contrast",
                 sprintf("%s (n=%d) vs %s (n=%d)",
                         ct$class1, res$n_class1, ct$class2, res$n_class2))
      ),
      tags$div(
        class = "d-flex justify-content-end align-items-center gap-2 mt-2 mb-1",
        downloadButton("da_s4_pca_dl", list(icon("download"), " PCA"),
                       class = "btn-sm btn-outline-secondary"),
        actionButton("da_s4_expand",
                     if (isTRUE(rv$da_s4_expanded))
                       tagList(icon("compress"), " Collapse")
                     else tagList(icon("expand"), " Expand"),
                     class = "btn-sm btn-outline-secondary")
      ),
      tags$div(
        style = paste0("transition: height 0.25s ease;"),
        layout_columns(col_widths = c(4, 4, 4),
          tags$div(style = paste0("height: ", h_px, ";"),
                   plotlyOutput("da_s4_pca",     height = "100%")),
          tags$div(style = paste0("height: ", h_px, ";"),
                   plotlyOutput("da_s4_boxplot",  height = "100%")),
          tags$div(style = paste0("height: ", h_px, ";"),
                   plotOutput("da_s4_heatmap",    height = "100%"))
        )
      ),
      tags$hr(class = "my-3"),
      div(class = "d-flex justify-content-end mb-1",
          downloadButton("da_s4_dl_scatter", label = NULL,
                         class = "btn-sm btn-outline-secondary")),
      layout_columns(col_widths = c(6, 6),
        tags$div(style = "height: 620px;",
          plotOutput("da_s4_scatter_ratio",     width = "100%", height = "100%")),
        tags$div(style = "height: 620px;",
          plotlyOutput("da_s4_scatter_ratio_bar", width = "100%", height = "100%"))
      )
    )
  })

  output$da_s4_pca <- renderPlotly({
    res <- rv$da_s4_res; req(isTRUE(res$ok))
    .make_targeted_pca_plotly(res)
  })

  output$da_s4_boxplot <- renderPlotly({
    res <- rv$da_s4_res; req(isTRUE(res$ok))
    .make_targeted_boxplot_plotly(res)
  })

  output$da_s4_heatmap <- renderPlot({
    res <- rv$da_s4_res; req(isTRUE(res$ok))
    hm <- .make_targeted_heatmap_obj(res, annot_col = input$da_s4_sr_color_col %||% "")
    req(!is.null(hm))
    ComplexHeatmap::draw(hm, merge_legend = TRUE, heatmap_legend_side = "right")
  }, res = 130)

  output$da_s4_pca_dl <- downloadHandler(
    filename = function()
      paste0("targeted_pca_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      res <- rv$da_s4_res; req(isTRUE(res$ok))
      p <- .make_targeted_pca_gg(res)
      ggsave(file, p, width = 10, height = 7, dpi = 180)
    }
  )

  da_s4_sr_prep <- reactive({
    res <- rv$da_s4_res; req(isTRUE(res$ok))
    .prep_scatter_ratio(
      res,
      pept_m       = res$pept_m,
      sr_z_thres   = input$da_s4_sr_z_thres   %||% 3,
      sr_color_col = input$da_s4_sr_color_col  %||% "",
      sr_top_pct   = input$da_s4_sr_top_pct   %||% 5,
      max_cats     = as.integer(input$da_s4_sr_max_cats %||% 20L)
    )
  })

  output$da_s4_scatter_ratio <- renderPlot({
    print(.make_scatter_ratio_scatter_gg(da_s4_sr_prep()))
  }, res = 72)

  output$da_s4_scatter_ratio_bar <- renderPlotly({
    p_bar <- .make_scatter_ratio_bar_gg(da_s4_sr_prep())
    req(!is.null(p_bar))
    plotly::ggplotly(p_bar, tooltip = "text") %>%
      plotly::layout(showlegend = FALSE)
  })

  output$da_s4_dl_scatter <- downloadHandler(
    filename = function() paste0("targeted_scatter_ratio_", Sys.Date(), ".png"),
    content  = function(file) {
      p <- .make_scatter_ratio_gg(
        isolate(rv$da_s4_res),
        pept_m       = isolate(rv$da_s4_res)$pept_m,
        sr_z_thres   = isolate(input$da_s4_sr_z_thres)  %||% 3,
        sr_color_col = isolate(input$da_s4_sr_color_col) %||% "",
        sr_top_pct   = isolate(input$da_s4_sr_top_pct)  %||% 5
      )
      dims <- attr(p, "save_dims") %||% list(width = 24, height = 7)
      ggsave(file, p, width = dims$width, height = dims$height, dpi = 180)
    }
  )

}

shinyApp(ui, server)
