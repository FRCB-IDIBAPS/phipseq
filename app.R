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
  pats   <- c("ID$", "^id$", "technical_replicate_id","replicate_id","rep_id","ptid")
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

pca_scatter_flex <- function(pca_res, metadata, color_col, shape_col, title,
                             pastel = FALSE, label_col = NULL) {
  df       <- data.frame(pca_res$pca_table[, 1:2, drop = FALSE])
  has_col  <- !is.null(color_col) && nchar(color_col) && color_col %in% names(metadata)
  has_shp  <- !is.null(shape_col) && nchar(shape_col) && shape_col %in% names(metadata)
  has_lbl  <- !is.null(label_col) && nchar(label_col) && label_col %in% names(metadata)
  if (has_lbl) df$label_var <- as.character(metadata[rownames(df), label_col])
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
  if (pastel && has_col) {
    lvls  <- levels(df$color_var)
    n_col <- length(lvls)
    hues  <- seq(15, 375, length.out = n_col + 1L)[seq_len(n_col)]
    pal   <- setNames(grDevices::hcl(h = hues, c = 65, l = 82), lvls)
    p <- p + scale_color_manual(values = pal, name = color_col)
  }
  if (has_lbl)
    p <- p + ggrepel::geom_text_repel(aes(label = label_var),
                                      size = 3, max.overlaps = 20,
                                      show.legend = FALSE)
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

# Greedy deduplication: replace any color that is perceptually too close to an
# earlier one in the named palette vector. Uses Euclidean RGB distance as a
# fast proxy (max possible ≈ 441; threshold 80 removes the most egregious pairs).
# Semantic colour assignment: categories that share significant tokens
# (Jaccard >= 0.40 after tokenisation) receive the same hue but different
# tones; unrelated categories get maximally-spaced distinct hues.
#
# Algorithm:
#   1. Tokenise each name — split on non-alphanumeric, lowercase, drop
#      single-char tokens and bare numbers (leaving genus/species words).
#   2. Compute pairwise Jaccard similarity on token sets.
#   3. Greedy single-linkage clustering (threshold 0.40).
#   4. Sort group representatives alphabetically → stable hue order.
#   5. Assign a hue to each group (evenly spaced 0–360°).
#   6. Within a group, step through predefined (saturation, value) pairs
#      that are spaced far enough apart to be clearly distinguishable.
#
# General-purpose: use for any plot where biological / categorical labels
# should share colour families when they share naming structure.
.assign_semantic_colors <- function(cats) {
  if (length(cats) == 0L) return(setNames(character(0L), character(0L)))

  u_cats <- sort(unique(cats))
  n      <- length(u_cats)

  if (n == 1L)
    return(setNames(grDevices::hsv(0.02, 0.82, 0.72), u_cats)[cats])

  # ── 1. Tokenise ─────────────────────────────────────────────────────────────
  .tok <- function(s) {
    toks <- unlist(strsplit(tolower(trimws(s)), "[^a-z0-9]+"))
    unique(toks[nchar(toks) > 1L & !grepl("^\\d+$", toks)])
  }
  tok_list <- lapply(u_cats, .tok)

  # ── 2. Jaccard similarity ───────────────────────────────────────────────────
  .jaccard <- function(i, j) {
    a <- tok_list[[i]]; b <- tok_list[[j]]
    if (!length(a) || !length(b)) return(0)
    length(intersect(a, b)) / length(union(a, b))
  }

  # ── 3. Greedy single-linkage clustering ─────────────────────────────────────
  SIM_THR  <- 0.40
  group_id <- integer(n)
  n_grp    <- 0L
  for (i in seq_len(n)) {
    g_found <- 0L
    for (g in seq_len(n_grp)) {
      prev <- which(group_id[seq_len(i - 1L)] == g)
      if (length(prev) &&
          any(vapply(prev, function(m) .jaccard(i, m), numeric(1L)) >= SIM_THR)) {
        g_found <- g; break
      }
    }
    if (g_found == 0L) { n_grp <- n_grp + 1L; g_found <- n_grp }
    group_id[i] <- g_found
  }

  # ── 4. Golden-ratio hue stride by alphabetically-first group member ──────────
  # Linear hue spacing (k/n) causes all alphabetically-adjacent groups to land
  # in the same spectral band (green for H* organisms).  Golden-ratio stride
  # ensures consecutive ranks jump ~222° apart, giving a well-mixed spectrum
  # regardless of how many groups exist or where they fall alphabetically.
  reps     <- vapply(seq_len(n_grp), function(g)
                u_cats[min(which(group_id == g))], character(1L))
  hue_rank <- rank(reps, ties.method = "first")
  PHI      <- (sqrt(5) - 1) / 2           # ≈ 0.618 — golden ratio
  grp_hue  <- (hue_rank * PHI) %% 1.0    # stride jumps ~222° each step

  # ── 5–6. Within-group tones: vary H offset + S + V for large perceptual gap ─
  # Column order: (hue_offset_fraction, saturation, value).
  # Hue offset keeps tones within ±20° of the family centre while adding a
  # third axis of variation — especially useful when a group has many members.
  TONES <- matrix(c(
     0.000, 0.85, 0.72,   # vivid medium           ← first member
    -0.033, 0.32, 0.90,   # soft light, slightly cooler
     0.033, 0.92, 0.37,   # vivid dark, slightly warmer
    -0.020, 0.62, 0.83,   # medium
     0.025, 0.90, 0.57,   # medium vivid
    -0.045, 0.28, 0.78    # very soft
  ), ncol = 3L, byrow = TRUE)

  result <- character(n)
  for (g in seq_len(n_grp)) {
    members <- which(group_id == g)   # sorted because u_cats is sorted
    hue     <- grp_hue[g]
    for (j in seq_along(members)) {
      t <- TONES[(j - 1L) %% nrow(TONES) + 1L, ]
      result[members[j]] <- grDevices::hsv(
        h = (hue + t[1L]) %% 1.0,
        s = t[2L],
        v = t[3L])
    }
  }
  names(result) <- u_cats

  # Return in caller's original order (handles duplicate cat names too)
  result[match(cats, u_cats)]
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
  s1  <- snap$s1_cfg  %||% list()
  s1r <- snap$s1_res  %||% list()
  s2  <- snap$s2_cfg  %||% list()
  s3  <- snap$s3_cfg  %||% list()
  s3r <- snap$s3_res  %||% list()
  flt <- snap$s3b_filter_res
  combat_applied <- !is.null(snap$lcpms_for_zs)

  kv  <- function(k, v) paste0('<tr><td class="k">', k, '</td><td>', v, '</td></tr>')
  tbl <- function(...) paste0('<table>', paste0(..., collapse = ""), '</table>')
  dim_str <- function(m) if (is.null(m)) "not available"
    else sprintf("%s peptides &times; %s samples",
                 format(nrow(m), big.mark = ","), ncol(m))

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
  grp_cnt_str <- if (!is.null(s1r$group_counts)) {
    gc <- s1r$group_counts
    paste(names(gc), gc, sep = ": ", collapse = "  &middot;  ")
  } else "n/a"
  var_str <- switch(s1$var_method %||% "none",
    none     = "None",
    interval = sprintf("Interval [%.0f%%, %.0f%%]", s1$sd_lo %||% 5, s1$sd_hi %||% 95),
    sd_min   = sprintf("Min SD &ge; %.2f", s1$sd_min %||% 0.5),
    "None"
  )
  kept_str <- if (!is.null(s1r$n_kept) && !is.null(s1r$n_raw))
    paste0(format(s1r$n_kept, big.mark = ","), " / ",
           format(s1r$n_raw,  big.mark = ","),
           " (", s1r$n_rm, " removed)")
  else dim_str(snap$lcpms_f_trt)

  s1_tbl <- tbl(
    kv("PhIPSeq attribute", s1$group_col %||% "n/a"),
    kv("Samples per group", grp_cnt_str),
    kv("Treatment",         paste(s1$trt_val %||% "", collapse = ", ")),
    kv("Beads",             if (nzchar(s1$beads_val %||% "")) s1$beads_val else "(none)"),
    kv("Normalization",     toupper(s1$norm_method %||% "cpm")),
    kv("Variance filter",   var_str),
    kv("Peptides retained", kept_str),
    kv("TRT samples",       if (!is.null(s1r$n_trt)) s1r$n_trt else "n/a")
  )

  # ── Step 2 ──────────────────────────────────────────────────────────────────
  attr_str <- paste(s2$attr_cols  %||% character(0), collapse = ", ")
  tech_str <- paste(s2$tech_attrs %||% character(0), collapse = ", ")
  cb_str <- if (combat_applied) {
    cr <- snap$s2_combat_res
    if (!is.null(cr))
      paste0("Yes &mdash; batch: &ldquo;", cr$batch_col, "&rdquo; (", cr$n_batch, " level(s))")
    else "Yes"
  } else "No"
  s2_tbl <- tbl(
    kv("Number of PCs",        s2$n_pcs %||% "n/a"),
    kv("Color by",             if (nchar(s2$color_col %||% "")) s2$color_col else "(none)"),
    kv("Shape by",             if (nchar(s2$shape_col %||% "")) s2$shape_col else "(none)"),
    kv("KW attributes",        if (nchar(attr_str)) attr_str else "(none)"),
    kv("Technical attributes", if (nchar(tech_str)) tech_str else "(none)"),
    kv("ComBat applied",       cb_str),
    kv("Matrix for Z-score",   if (combat_applied)
                                 "ComBat-corrected logCPM (TRT)"
                               else "Normalized logCPM (TRT)")
  )

  # ── Step 3 — Z-score & Filtering ────────────────────────────────────────────
  tot_cells <- tryCatch((s3r$n_pepts %||% 0L) * (s3r$n_samps %||% 0L), error = function(e) 0L)
  pct2_str  <- if (tot_cells > 0 && !is.null(s3r$n_pos2))
    paste0(format(s3r$n_pos2, big.mark = ","), "  (",
           round(s3r$n_pos2 / tot_cells * 100, 1), "%)")
  else "n/a"
  pct3_str  <- if (tot_cells > 0 && !is.null(s3r$n_pos3))
    paste0(format(s3r$n_pos3, big.mark = ","), "  (",
           round(s3r$n_pos3 / tot_cells * 100, 1), "%)")
  else "n/a"
  flt_str <- if (!is.null(flt) && !is.null(flt$n_keep)) {
    pct_k <- round(100 * flt$n_keep / max(flt$n_total, 1), 1)
    sprintf("%s / %s  (%.1f%%)  [F1 removes %s, F2 removes %s]",
            format(flt$n_keep,  big.mark = ","),
            format(flt$n_total, big.mark = ","),
            pct_k,
            format(flt$n_f1_rm, big.mark = ","),
            format(flt$n_f2_rm, big.mark = ","))
  } else "not applied"

  s3_tbl <- tbl(
    kv("Input matrix",        if (combat_applied)
                                "ComBat-corrected logCPM (TRT)"
                              else "Normalized logCPM (TRT)"),
    kv("SD floor",            s3$sd_floor %||% "n/a"),
    kv("Z-score min",         s3r$zs_min    %||% "n/a"),
    kv("Z-score median",      s3r$zs_median %||% "n/a"),
    kv("Z-score max",         s3r$zs_max    %||% "n/a"),
    kv("z &gt; 2",            pct2_str),
    kv("z &gt; 3",            pct3_str),
    kv("Peptide filter",      flt_str),
    kv("Final Z-score matrix",dim_str(snap$zscore_mat)),
    kv("edgeR_hits",          if (!is.null(snap$pval_mask)) dim_str(snap$pval_mask) else "not available"),
    kv("beer_hits",           if (!is.null(snap$padj_mask)) dim_str(snap$padj_mask) else "not available")
  )

  css <- "
body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;
     max-width:860px;margin:40px auto;padding:0 24px;color:#333;line-height:1.5}
h1{color:#607B38;border-bottom:3px solid #607B38;padding-bottom:8px;margin-bottom:4px}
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
    "<h1>PhIP-seq QC Report</h1>",
    "<p class='meta'>Generated: ", now, "</p>",
    "<h2>Step 0 &mdash; Input Data</h2>",                 s0_tbl,
    "<h2>Step 1 &mdash; Normalization</h2>",              s1_tbl,
    "<h2>Step 2 &mdash; PCA &amp; Batch Correction</h2>", s2_tbl,
    "<h2>Step 3 &mdash; Z-score &amp; Filtering</h2>",    s3_tbl,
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

# Return list(g1, g2): sample IDs for each contrast class, filtered and intersected with mat cols.
.split_groups <- function(mat, sm, ct) {
  m   <- apply_stored_filters(sm, ct$filters)
  grp <- as.character(m[[ct$attribute]])
  list(g1 = intersect(rownames(m)[grp == ct$class1], colnames(mat)),
       g2 = intersect(rownames(m)[grp == ct$class2], colnames(mat)))
}

# BEER volcano: edgeR logFC (x) vs -log2(Wilcoxon p) comparing logFC between groups (y).
.make_beer_volcano_gg <- function(lfc_mat, ct, sm, fpval = 0.05, fdelta = 1,
                                  x_label = expression(Delta * " edgeR " * log[2] * "(FC)")) {
  grps   <- .split_groups(lfc_mat, sm, ct)
  g1_ids <- grps$g1; g2_ids <- grps$g2
  if (length(g1_ids) < 2 || length(g2_ids) < 2)
    stop(sprintf("BEER volcano: need ≥ 2 samples per group in edgeR_logfc. Found %d and %d.",
                 length(g1_ids), length(g2_ids)))
  g1_fc <- lfc_mat[, g1_ids, drop=FALSE]
  g2_fc <- lfc_mat[, g2_ids, drop=FALSE]
  delta  <- rowMeans(g2_fc, na.rm=TRUE) - rowMeans(g1_fc, na.rm=TRUE)
  pvals  <- .wilcoxon_rows(g1_fc, g2_fc)
  DE <- dplyr::case_when(
    delta >  fdelta & !is.na(pvals) & pvals <= fpval ~ "UP",
    delta < -fdelta & !is.na(pvals) & pvals <= fpval ~ "DOWN",
    TRUE ~ "NS"
  )
  de_colors <- c("DOWN" = "#ce8416", "NS" = "#d3d3d3", "UP" = "#4812ac")
  de_counts <- table(factor(DE, levels = c("DOWN", "NS", "UP")))
  wt <- data.frame(feature=rownames(lfc_mat), delta=delta,
                   log_pval=-log2(pmax(pvals, 1e-10)), DE=DE,
                   stringsAsFactors=FALSE)
  ggplot(wt, aes(x=delta, y=log_pval, color=DE)) +
    geom_point(size=2, alpha=0.65, stroke=0) +
    geom_vline(xintercept=c(-fdelta, fdelta),
               color="#888888", linetype="dashed", linewidth=0.5, alpha=0.6) +
    geom_hline(yintercept=-log2(fpval),
               color="#888888", linetype="dashed", linewidth=0.5, alpha=0.6) +
    scale_color_manual(
      name   = sprintf("Peptides\n(%d)", nrow(wt)),
      values = de_colors,
      labels = c(
        sprintf("Higher in %s\n(%d)", ct$class1, de_counts["DOWN"]),
        sprintf("Not significant\n(%d)", de_counts["NS"]),
        sprintf("Higher in %s\n(%d)", ct$class2, de_counts["UP"])
      ),
      drop = FALSE
    ) +
    labs(x = x_label,
         y = expression(-log[2] * "(p-value)"),
         title    = "BEER Volcano Plot",
         subtitle = sprintf("%s: |Δlog₂FC| > %.2f AND p ≤ %.3f", ct$name, fdelta, fpval)) +
    theme_classic() +
    theme(plot.title    = element_text(size=11, face="bold"),
          plot.subtitle = element_text(size=9,  color="#666666"),
          legend.position = "bottom",
          legend.title  = element_text(size=8, face="bold"),
          legend.text   = element_text(size=8),
          axis.title    = element_text(size=9),
          axis.text     = element_text(size=8),
          panel.border  = element_rect(color="#cccccc", fill=NA, linewidth=0.5))
}

# BEER MCMC volcano: beer_fc_cond (x) vs Wilcoxon p on beer_prob between groups (y).
# Thresholds mirror the edgeR version: fdelta on x, fpval on y.
.make_mcmc_volcano_gg <- function(fc_cond_mat, prob_mat, ct, sm,
                                   fpval = 0.05, fdelta = 1) {
  grps   <- .split_groups(fc_cond_mat, sm, ct)
  g1_ids <- grps$g1; g2_ids <- grps$g2
  if (length(g1_ids) < 2 || length(g2_ids) < 2)
    stop(sprintf("MCMC volcano: need ≥ 2 samples per group. Found %d and %d.",
                 length(g1_ids), length(g2_ids)))

  g1_fc   <- fc_cond_mat[, g1_ids, drop = FALSE]
  g2_fc   <- fc_cond_mat[, g2_ids, drop = FALSE]
  delta   <- rowMeans(g2_fc, na.rm = TRUE) - rowMeans(g1_fc, na.rm = TRUE)

  g1_prob <- prob_mat[, g1_ids, drop = FALSE]
  g2_prob <- prob_mat[, g2_ids, drop = FALSE]
  pvals   <- .wilcoxon_rows(g1_prob, g2_prob)

  DE <- dplyr::case_when(
    delta >  fdelta & !is.na(pvals) & pvals <= fpval ~ "UP",
    delta < -fdelta & !is.na(pvals) & pvals <= fpval ~ "DOWN",
    TRUE ~ "NS"
  )
  de_colors <- c("DOWN" = "#ce8416", "NS" = "#d3d3d3", "UP" = "#4812ac")
  de_counts <- table(factor(DE, levels = c("DOWN", "NS", "UP")))
  wt <- data.frame(feature  = rownames(fc_cond_mat),
                   delta    = delta,
                   log_pval = -log2(pmax(pvals, 1e-10)),
                   DE       = DE,
                   stringsAsFactors = FALSE)

  ggplot(wt, aes(x = delta, y = log_pval, color = DE)) +
    geom_point(size = 2, alpha = 0.65, stroke = 0) +
    geom_vline(xintercept = c(-fdelta, fdelta),
               color = "#888888", linetype = "dashed", linewidth = 0.5, alpha = 0.6) +
    geom_hline(yintercept = -log2(fpval),
               color = "#888888", linetype = "dashed", linewidth = 0.5, alpha = 0.6) +
    scale_color_manual(
      name   = sprintf("Peptides\n(%d)", nrow(wt)),
      values = de_colors,
      labels = c(
        sprintf("Higher in %s\n(%d)", ct$class1, de_counts["DOWN"]),
        sprintf("Not significant\n(%d)", de_counts["NS"]),
        sprintf("Higher in %s\n(%d)", ct$class2, de_counts["UP"])
      ),
      drop = FALSE
    ) +
    labs(x        = expression(Delta * " beer_fc_cond"),
         y        = expression(-log[2] * "(Wilcoxon p, beer_prob)"),
         title    = "BEER MCMC Volcano",
         subtitle = sprintf("%s: |Δfc_cond| > %.2f AND p ≤ %.3f", ct$name, fdelta, fpval)) +
    theme_classic() +
    theme(plot.title    = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 9,  color = "#666666"),
          legend.position = "bottom",
          legend.title  = element_text(size = 8, face = "bold"),
          legend.text   = element_text(size = 8),
          axis.title    = element_text(size = 9),
          axis.text     = element_text(size = 8),
          panel.border  = element_rect(color = "#cccccc", fill = NA, linewidth = 0.5))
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

# Shared PCA computation: filter NA rows/cols, keep top-N by variance, impute, run prcomp.
# Returns list(pc, n_feat, pct) or NULL when data are too sparse.
.run_pca <- function(mat, n_pca) {
  pd <- t(mat)
  pd <- pd[rowSums(!is.na(pd)) > 0L, , drop = FALSE]
  pd <- pd[, colSums(!is.na(pd)) > 0L, drop = FALSE]
  if (nrow(pd) < 2L || ncol(pd) < 2L) return(NULL)
  top <- order(matrixStats::colVars(pd, na.rm = TRUE),
               decreasing = TRUE)[seq_len(min(n_pca, ncol(pd)))]
  pd  <- pd[, top, drop = FALSE]
  bad <- which(is.na(pd), arr.ind = TRUE)
  if (nrow(bad)) pd[bad] <- colMeans(pd, na.rm = TRUE)[bad[, 2L]]
  pc <- prcomp(pd, center = TRUE, scale. = FALSE)
  list(pc = pc, n_feat = ncol(pd),
       pct = round(pc$sdev^2 / sum(pc$sdev^2) * 100, 1))
}

# PCA of top-N variable features, color by batch/user col, shape by user col
.make_pca_gg <- function(res) {
  ct         <- res$contrast
  combined   <- cbind(res$g1_mat, res$g2_mat)
  samp_means <- colMeans(combined, na.rm = TRUE)
  oq <- res$outlier_q %||% 0.01
  lo <- quantile(samp_means, oq,     na.rm = TRUE)
  hi <- quantile(samp_means, 1 - oq, na.rm = TRUE)

  pca <- .run_pca(combined, res$n_pca %||% 1000L)
  if (is.null(pca))
    return(ggplot() + labs(title = "Not enough data for PCA") + theme_void())
  all_samps <- rownames(pca$pc$x)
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
  pc_df <- as.data.frame(pca$pc$x[, seq_len(min(2L, ncol(pca$pc$x))), drop = FALSE]) %>%
    dplyr::mutate(sample_id = all_samps, group = group_labels,
                  color_var = color_var, shape_var = shape_var,
                  mean_z = samp_means[all_samps])
  n_colors   <- nlevels(pc_df$color_var)
  n_shapes   <- nlevels(pc_df$shape_var)
  shape_vals <- setNames((seq_len(max(n_shapes, 1L)) - 1L) %% 25L, levels(pc_df$shape_var))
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
    xlab(sprintf("PC1: %.1f%% variance", pca$pct[1])) +
    ylab(sprintf("PC2: %.1f%% variance", pca$pct[2])) +
    labs(title = "Principal Component Analysis",
         subtitle = sprintf("Top %d variable %s | contrast: %s\ncolor: %s",
                            pca$n_feat,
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

  pca <- .run_pca(feat_mat, res$n_pca %||% 1000L)
  if (is.null(pca))
    return(plotly::plot_ly() %>% plotly::layout(title = "Not enough data for PCA"))

  pc        <- pca$pc
  all_samps <- rownames(pc$x)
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
    xaxis  = list(title = sprintf("PC1: %.1f%%", pca$pct[1])),
    yaxis  = list(title = sprintf("PC2: %.1f%%",
                                   if (ncol(pc$x) >= 2L) pca$pct[2] else 0)),
    legend = list(tracegroupgap = 20, font = list(size = 10))
  )
}

.make_targeted_pca_gg <- function(res) {
  ct        <- res$contrast
  color_col <- res$color_col
  shape_col <- ct$attribute
  sm_sub    <- res$sm_subset

  pca <- .run_pca(res$feat_mat, res$n_pca %||% 1000L)
  if (is.null(pca))
    return(ggplot() + labs(title = "Not enough data for PCA") + theme_void())

  pc        <- pca$pc
  all_samps <- rownames(pc$x)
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
      x     = sprintf("PC1: %.1f%%", pca$pct[1]),
      y     = sprintf("PC2: %.1f%%", if (ncol(pc$x) >= 2L) pca$pct[2] else 0),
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
    # Reclassify categories with fewer than 2 peptides in the top-% set
    top_counts <- table(col_label[!col_label %in% c("other", "top — other")])
    solo_cats  <- names(top_counts[top_counts < 2L])
    if (length(solo_cats) > 0)
      col_label[col_label %in% solo_cats] <- "top — other"
    df$col_label <- col_label
    df$alpha     <- ifelse(col_label == "other", 0.15,
                    ifelse(col_label == "top — other", 0.35, 0.75))
    df$shape     <- ifelse(col_label == "other", 4L, 16L)  # 4 = X for "other"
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

  cat_pal <- .assign_semantic_colors(cats)
  pal     <- c(if ("all"  %in% df$col_label) c("all"        = "#2171b5"),
               if (has_ot)                    c("other"      = "grey85"),
               if (has_top)                   c("top — other" = "grey85"),
               cat_pal)
  pal     <- pal[lvls]

  list(df = df, cats = cats, cat_pal = cat_pal, pal = pal, lvls = lvls,
       has_color = has_color, ct = ct, res = res,
       sr_z_thres = sr_z_thres, sr_top_pct = sr_top_pct,
       sr_color_col = sr_color_col)
}

.make_scatter_ratio_scatter_gg <- function(prep) {
  df <- prep$df; pal <- prep$pal; ct <- prep$ct; res <- prep$res

  # ── Fix 1: dynamic axis cap — zoom to actual data range, symmetric ─────────
  max_val   <- max(c(df$x, df$y), 0, na.rm = TRUE)
  ax_cap    <- if (max_val > 90) 100 else max(ceiling(max_val / 5) * 5, 5)
  ax_pad    <- ax_cap * 0.035
  ax_breaks <- pretty(c(0, ax_cap), n = 4L)
  ax_breaks <- ax_breaks[ax_breaks >= 0 & ax_breaks <= ax_cap]

  # ── Fix 2: split layers so the species entry gets a multicolor pie key ──────
  # "other" / "top — other" / "all" stay in df_bg and use the default point key.
  # Named species rows go in df_cat and get a custom grid-drawn segmented circle.
  reserved <- c("other", "top — other", "all")
  df_bg    <- df[ df$col_label %in% reserved,  , drop = FALSE]
  df_cat   <- df[!df$col_label %in% reserved,  , drop = FALSE]

  if (prep$has_color && length(prep$cats) > 0) {
    pie_colors <- head(unname(prep$cat_pal), 4L)
    draw_key_pie <- local({
      cols <- pie_colors; n <- length(pie_colors)
      function(data, params, size) {
        if (n == 0L) return(draw_key_point(data, params, size))
        angles <- seq(0, 2 * pi, length.out = n + 1L)
        wedges <- lapply(seq_len(n), function(i) {
          pts <- seq(angles[i], angles[i + 1L], length.out = 12L)
          grid::polygonGrob(
            x  = unit(c(0.5, 0.5 + 0.38 * cos(pts)), "npc"),
            y  = unit(c(0.5, 0.5 + 0.38 * sin(pts)), "npc"),
            gp = grid::gpar(fill = cols[i], col = "white", lwd = 0.5))
        })
        grid::gTree(children = do.call(grid::gList, wedges))
      }
    })
    has_top_other <- "top — other" %in% prep$lvls
    leg_breaks <- c("other",
                    if (has_top_other) "top — other",
                    prep$cats[1])
    leg_labels <- c("Other",
                    if (has_top_other) "Top (Unclassified)",
                    prep$sr_color_col)
    # shape per entry: X (4) for "Other", circle (16) for the rest
    leg_shapes <- c(4L, if (has_top_other) 16L, 16L)
  } else {
    draw_key_pie  <- "point"
    leg_breaks    <- waiver()
    leg_labels    <- waiver()
    leg_shapes    <- 16L
    has_top_other <- FALSE
  }

  jitter_pos <- position_jitter(width = 1.5, height = 1.5, seed = 42L)

  ggplot(mapping = aes(x = x, y = y, color = col_label, alpha = alpha, shape = shape)) +
    geom_point(data = df_bg,  size = 3.6, position = jitter_pos) +
    geom_point(data = df_cat, size = 3.6, position = jitter_pos,
               key_glyph = draw_key_pie) +
    scale_alpha_identity() +
    scale_shape_identity() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                color = "black", linewidth = 0.7) +
    scale_color_manual(
      values = pal,
      breaks = leg_breaks,
      labels = leg_labels,
      name   = NULL,
      guide  = guide_legend(override.aes = list(alpha = 1, shape = leg_shapes))
    ) +
    scale_x_continuous(labels = function(x) paste0(x, "%"),
                       breaks = ax_breaks,
                       limits = c(-ax_pad, ax_cap + ax_pad),
                       expand = expansion(0)) +
    scale_y_continuous(labels = function(x) paste0(x, "%"),
                       breaks = ax_breaks,
                       limits = c(-ax_pad, ax_cap + ax_pad),
                       expand = expansion(0)) +
    labs(title = sprintf("Reactivity — %s (n=%d) vs %s (n=%d)  (z > %g)",
                         ct$class1, res$n_class1, ct$class2, res$n_class2,
                         prep$sr_z_thres),
         x = sprintf("%% reactive in %s", ct$class2),
         y = sprintf("%% reactive in %s", ct$class1)) +
    theme_classic(base_size = 14) +
    theme(axis.title       = element_text(size = 13),
          axis.text        = element_text(size = 11),
          legend.position  = "right",
          legend.text      = element_text(size = 10),
          legend.key.size  = unit(0.85, "lines"),
          legend.spacing.y = unit(0.15, "cm"),
          plot.margin      = margin(6, 6, 6, 6))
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
      sapply(x, function(s) paste(strwrap(s, width = 32L), collapse = "\n"))) +
    coord_flip() +
    labs(x = NULL,
         y = sprintf("# peptides  (← %s  |  %s →)", ct$class2, ct$class1),
         title = sprintf("Top %g%% by diagonal deviation", prep$sr_top_pct)) +
    theme_classic(base_size = 14) +
    theme(axis.text.y  = element_text(size = 8),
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
  # Height scales with bar category count; width kept moderate so the plot
  # is closer to square than the original 24×7 landscape.
  h_save    <- max(7, min(18, n_cats * 0.65 + 3)) * 0.9
  if (is.null(p_bar)) {
    p <- p_scatter
    attr(p, "save_dims") <- list(width = 8, height = 7)
    return(p)
  }
  p <- cowplot::plot_grid(p_scatter, p_bar, ncol = 2, rel_widths = c(1, 1),
                          align = "h", axis = "tb")
  attr(p, "save_dims") <- list(width = 19, height = h_save)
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

# Horizontal barplot: count of significant BEER peptides per annotation category
.make_beer_hit_barplot_gg <- function(lfc_mat, ct, sm, pept_meta, annot_col,
                                      fpval = 0.05, fdelta = 1) {
  grps   <- .split_groups(lfc_mat, sm, ct)
  g1_ids <- grps$g1; g2_ids <- grps$g2
  if (length(g1_ids) < 2 || length(g2_ids) < 2)
    return(ggplot() + annotate("text", x=.5, y=.5, label="Need ≥2 samples per group",
                               size=3.5, hjust=.5, color="grey50") + theme_void())

  delta <- rowMeans(lfc_mat[, g2_ids, drop=FALSE], na.rm=TRUE) -
           rowMeans(lfc_mat[, g1_ids, drop=FALSE], na.rm=TRUE)
  pvals <- .wilcoxon_rows(lfc_mat[, g1_ids, drop=FALSE], lfc_mat[, g2_ids, drop=FALSE])
  DE    <- dplyr::case_when(
    delta >  fdelta & !is.na(pvals) & pvals <= fpval ~ "UP",
    delta < -fdelta & !is.na(pvals) & pvals <= fpval ~ "DOWN",
    TRUE ~ "NS"
  )
  names(DE) <- rownames(lfc_mat)

  sig_mask <- DE != "NS"
  if (sum(sig_mask) == 0)
    return(ggplot() + annotate("text", x=.5, y=.5, label="No significant peptides detected",
                               size=3.5, hjust=.5, color="grey50") + theme_void())

  df <- data.frame(pept_id = names(DE)[sig_mask], DE = DE[sig_mask],
                   stringsAsFactors = FALSE)

  if (!is.null(pept_meta) && nzchar(annot_col) && annot_col %in% colnames(pept_meta)) {
    common <- intersect(df$pept_id, rownames(pept_meta))
    if (length(common) > 0) {
      df        <- df[df$pept_id %in% common, , drop = FALSE]
      df$categ  <- as.character(pept_meta[df$pept_id, annot_col])
    } else {
      df$categ  <- "(No match)"
    }
  } else {
    df$categ <- "(Peptide)"
  }
  df$categ[is.na(df$categ) | df$categ == ""] <- "(Unknown)"

  counts <- df %>%
    dplyr::group_by(categ, DE) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(categ) %>%
    dplyr::mutate(total = sum(n)) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(dplyr::desc(total))

  lbl_up   <- sprintf("Higher in %s", ct$class2)
  lbl_down <- sprintf("Higher in %s", ct$class1)

  top_cats      <- unique(counts$categ)[seq_len(min(25L, dplyr::n_distinct(counts$categ)))]
  counts        <- counts[counts$categ %in% top_cats, , drop = FALSE]
  counts$categ  <- factor(counts$categ, levels = rev(top_cats))
  counts$DE     <- factor(
    ifelse(as.character(counts$DE) == "UP", lbl_up, lbl_down),
    levels = c(lbl_down, lbl_up)
  )

  int_breaks <- function(lim) {
    b <- pretty(lim, n = 5)
    unique(as.integer(b[b >= 0 & b == floor(b)]))
  }

  ggplot(counts, aes(x = n, y = categ, fill = DE)) +
    geom_col(position = "stack", width = 0.7) +
    scale_fill_manual(values = setNames(c("#ce8416", "#4812ac"), c(lbl_down, lbl_up)),
                      drop = FALSE) +
    scale_x_continuous(breaks = int_breaks) +
    labs(x = "Peptide count", y = NULL, fill = NULL,
         title    = sprintf("Sig. peptides by %s", annot_col),
         subtitle = sprintf("%d higher in %s · %d higher in %s",
                            sum(DE=="UP"), ct$class2, sum(DE=="DOWN"), ct$class1)) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom",
          axis.text.y     = element_text(size = 8),
          plot.title      = element_text(size = 11, face = "bold"),
          plot.subtitle   = element_text(size = 9, color = "#666"))
}

# Top-10 DE peptide table: two colour-coded blocks (DOWN = orange, UP = purple).
# attr_cols: character vector of 0–2 peptide metadata column names.
.make_top10_combined_gg <- function(lfc_tbl, pept_meta, attr_cols, ct, n_top = 10L) {
  attr_cols <- head(attr_cols[nzchar(attr_cols) & !is.na(attr_cols)], 2L)

  prep <- function(direction, fill) {
    sub <- lfc_tbl[lfc_tbl$DE == direction, , drop = FALSE]
    if (!nrow(sub)) return(NULL)
    sub$score <- -log2(pmax(sub$pval, .Machine$double.eps)) * abs(sub$delta_log)
    sub  <- head(sub[order(-sub$score), ], n_top)
    meta <- if (length(attr_cols))
      setNames(lapply(attr_cols, function(ac) {
        v <- if (!is.null(pept_meta) && ac %in% names(pept_meta))
               pept_meta[[ac]][match(sub$feature, rownames(pept_meta))]
             else NA_character_
        substr(as.character(ifelse(is.na(v), "—", v)), 1L, 14L)
      }), attr_cols)
    else list(Peptide = sub$feature)
    as.data.frame(c(meta, list(logFC = sprintf("%.2f", sub$delta_log),
                               p     = formatC(sub$pval, format = "e", digits = 1),
                               score = sprintf("%.1f", sub$score),
                               .fill = rep(fill, nrow(sub)))),
                  stringsAsFactors = FALSE)
  }

  rows <- rbind(prep("DOWN", "#fae8c5"), prep("UP", "#ddd0f2"))
  if (is.null(rows) || !nrow(rows))
    return(ggplot() + annotate("text", x = .5, y = .5, label = "No significant peptides",
                               size = 2.8, hjust = .5, color = "grey55") + theme_void())

  data_cols <- setdiff(names(rows), ".fill")
  w  <- ifelse(data_cols %in% c("logFC", "score"), 0.8, 1.0)
  lx <- cumsum(c(0, w[-length(w)])) + 0.06
  cx <- cumsum(c(0, w[-length(w)])) + w / 2

  mk_row <- function(i, labels, fill, bold)
    data.frame(y = -i, label = labels, cx = cx, lx = lx, w = w,
               fill = fill, bold = bold, stringsAsFactors = FALSE)

  pd <- rbind(
    mk_row(0L, data_cols, "#e8e8e8", TRUE),
    do.call(rbind, lapply(seq_len(nrow(rows)), function(i)
      mk_row(i, as.character(unlist(rows[i, data_cols])), rows$.fill[i], FALSE)))
  )

  ggplot(pd) +
    geom_tile(aes(x = cx, y = y, width = w, fill = I(fill)),
              height = 0.88, color = "white", linewidth = 0.4) +
    geom_text(aes(x = lx, y = y, label = label,
                  fontface = ifelse(bold, "bold", "plain")),
              size = 2.1, hjust = 0, color = "#111111") +
    scale_x_continuous(limits = c(0, sum(w)), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-nrow(rows) - 0.45, 0.45), expand = c(0, 0)) +
    theme_void() +
    theme(plot.background = element_rect(fill = "white", color = "#cccccc", linewidth = 0.4),
          plot.margin = margin(3, 3, 3, 3))
}

# 1×2 grid: A = PCA scatter, B = sample-level boxplot.
.draw_pca_boxplot_grid <- function(res) {
  pp <- .make_pca_gg(res)
  bp <- .make_sample_boxplot_gg(res, show_legend = TRUE)
  print(cowplot::plot_grid(pp, bp, ncol = 2L,
                           labels = c("A", "B"),
                           label_size = 11, label_fontface = "bold"))
  invisible(NULL)
}

# Volcano section: volcano (left, full height) | barplot (top right) | top-10 table (bottom right).
# Pass prob_mat to use the MCMC volcano (beer_fc_cond x, beer_prob Wilcoxon y).
.draw_beer_volcano_section <- function(lfc_mat, sm_trt, res,
                                       pept_meta   = NULL,
                                       annot_col   = NULL,
                                       top10_attrs = character(0),
                                       prob_mat    = NULL) {
  ct     <- res$contrast
  fpval  <- res$fpval  %||% 0.05
  fdelta <- res$fdelta %||% 1
  is_mcmc <- !is.null(prob_mat)

  gg_err <- function(msg)
    ggplot() + annotate("text", x = .5, y = .5, label = msg,
                        size = 3.5, hjust = .5, color = "#cc3300") + theme_void()

  vol <- tryCatch(
    if (is_mcmc)
      .make_mcmc_volcano_gg(lfc_mat, prob_mat, ct, sm_trt, fpval = fpval, fdelta = fdelta)
    else
      .make_beer_volcano_gg(lfc_mat, ct, sm_trt, fpval = fpval, fdelta = fdelta),
    error = function(e) gg_err(conditionMessage(e))
  )

  bar <- if (!is.null(pept_meta) && !is.null(annot_col) && nzchar(annot_col))
    tryCatch(
      .make_beer_hit_barplot_gg(lfc_mat, ct, sm_trt, pept_meta, annot_col,
                                fpval = fpval, fdelta = fdelta),
      error = function(e) gg_err(conditionMessage(e))
    )
  else
    ggplot() + annotate("text", x = .5, y = .5,
                        label = "Select annotation column\n(Volcano config → BEER barplot)",
                        size = 3.5, hjust = .5, color = "grey60") + theme_void()

  # Build hit table: use beer_prob Wilcoxon for MCMC, lfc Wilcoxon for edgeR
  grps <- .split_groups(lfc_mat, sm_trt, ct)
  g1   <- grps$g1; g2 <- grps$g2
  lfc_tbl <- if (length(g1) >= 2L && length(g2) >= 2L) {
    delta <- rowMeans(lfc_mat[, g2, drop = FALSE], na.rm = TRUE) -
             rowMeans(lfc_mat[, g1, drop = FALSE], na.rm = TRUE)
    pvals <- if (is_mcmc)
      .wilcoxon_rows(prob_mat[, g1, drop = FALSE], prob_mat[, g2, drop = FALSE])
    else
      .wilcoxon_rows(lfc_mat[, g1, drop = FALSE], lfc_mat[, g2, drop = FALSE])
    data.frame(feature   = rownames(lfc_mat),
               delta_log = delta, pval = pvals,
               DE        = dplyr::case_when(
                 delta >  fdelta & !is.na(pvals) & pvals <= fpval ~ "UP",
                 delta < -fdelta & !is.na(pvals) & pvals <= fpval ~ "DOWN",
                 .default = "NS"),
               stringsAsFactors = FALSE)
  } else NULL

  gridExtra::grid.arrange(
    ggplotGrob(vol), ggplotGrob(bar),
    ggplotGrob(.make_top10_combined_gg(lfc_tbl %||% res$wilcox_tbl, pept_meta, top10_attrs, ct)),
    layout_matrix = rbind(c(1L, 2L), c(1L, 3L)),
    widths  = grid::unit(c(2.2, 1), "null"),
    padding = grid::unit(20, "mm")
  )
}

# BEER variant: 2×2 grid — A=BEER volcano, B=PCA, C=species barplot, D=boxplot
# Pass prob_mat to use the MCMC volcano (beer_fc_cond x, beer_prob Wilcoxon y).
.draw_beer_volcano_grid <- function(lfc_mat, sm_trt, res,
                                    pept_meta = NULL, annot_col = NULL,
                                    prob_mat  = NULL) {
  bvp <- tryCatch(
    if (!is.null(prob_mat))
      .make_mcmc_volcano_gg(lfc_mat, prob_mat, res$contrast, sm_trt,
                            fpval  = res$fpval  %||% 0.05,
                            fdelta = res$fdelta %||% 1)
    else
      .make_beer_volcano_gg(lfc_mat, res$contrast, sm_trt,
                            fpval  = res$fpval  %||% 0.05,
                            fdelta = res$fdelta %||% 1),
    error = function(e)
      ggplot() + annotate("text", x = .5, y = .5, label = conditionMessage(e),
                          size = 3.5, hjust = .5, color = "#cc3300") + theme_void()
  )
  if (res$level == "peptide") {
    pp  <- .make_pca_gg(res)
    bp  <- .make_sample_boxplot_gg(res, show_legend = FALSE)
    bar <- if (!is.null(pept_meta) && !is.null(annot_col) && nzchar(annot_col)) {
      tryCatch(
        .make_beer_hit_barplot_gg(lfc_mat, res$contrast, sm_trt, pept_meta, annot_col,
                                  fpval  = res$fpval  %||% 0.05,
                                  fdelta = res$fdelta %||% 1),
        error = function(e)
          ggplot() + annotate("text", x=.5, y=.5, label=conditionMessage(e),
                              size=3.5, hjust=.5, color="#cc3300") + theme_void()
      )
    } else {
      ggplot() + annotate("text", x=.5, y=.5,
        label="Select an annotation column\n(Volcano config → BEER barplot)",
        size = 3.5, hjust = .5, color = "grey60") + theme_void()
    }
    # 2×2 grid: A=BEER volcano  B=PCA
    #           C=species barplot  D=sample means
    p <- tryCatch(
      cowplot::plot_grid(bvp, pp, bar, bp, ncol = 2L, nrow = 2L,
                         labels = c("A", "B", "C", "D"),
                         label_size = 11, label_fontface = "bold"),
      error = function(e)
        cowplot::plot_grid(bvp, bp, ncol = 2L,
                           labels = c("A", "D"),
                           label_size = 11, label_fontface = "bold")
    )
    print(p)
  } else {
    print(bvp)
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

# Small muted help text used below form controls in QC step UIs.
.help_p <- function(...) tags$p(class = "text-muted small mb-2", ...)

# Error text rendered directly on a blank grid (used inside renderPlot tryCatch).
.grid_err <- function(msg) {
  grid::grid.newpage()
  grid::grid.text(msg, gp = gpar(fontsize = 11, col = "#cc3300"), x = 0.5, y = 0.5)
}

# Error alert banner from a res$error string.
.err_alert <- function(msg, mt = "mt-3")
  div(class = paste("alert alert-danger small py-2", mt),
      icon("triangle-exclamation"), " ", msg)

# Bordered rounded panel used in Step 0 and DA-landing card layouts.
.panel_div <- function(...) tags$div(class = "border rounded p-3 h-100", ...)

# Bordered config section widget (used in all DA step UIs).
# With toggle_id: renders a green switch in the header; body hidden when off.
.cfg_sec <- function(title, ..., toggle_id = NULL, default_on = TRUE) {
  if (is.null(toggle_id)) {
    tags$div(class = "border rounded p-2 mb-2",
      tags$div(class = "small fw-semibold text-muted mb-2", title), ...)
  } else {
    sw <- tags$input(type = "checkbox", class = "form-check-input da-s3-toggle",
                     id = toggle_id, role = "switch")
    if (default_on) sw <- tagAppendAttributes(sw, checked = NA)
    tags$div(class = "border rounded p-2 mb-2",
      tags$div(class = "d-flex justify-content-between align-items-center mb-2",
        tags$span(class = "small fw-semibold text-muted", title),
        tags$div(class = "form-check form-switch mb-0", sw)),
      conditionalPanel(condition = sprintf("input['%s']", toggle_id), ...))
  }
}

# Returns the human-readable hits-mask label for Step 2 plots.
.hits_mask_lbl <- function(rds_model_type, edger_hits_mat) {
  if (!is.null(edger_hits_mat))
    if (identical(rds_model_type, "mcmc")) "beer_hits mask" else "edgeR_hits mask"
  else "p-val mask"
}

# Picks the right FC matrix for the volcano x-axis:
# MCMC → beer_fc_cond (conditional fold change); edgeR / unknown → edgeR_logfc.
.choose_lfc_mat <- function(model_type, beer_fc_cond, edger_logfc)
  if (identical(model_type, "mcmc") && !is.null(beer_fc_cond)) beer_fc_cond else edger_logfc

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
    open  = FALSE,
    width = 210,
    uiOutput("sidebar_nav_ui")
  ),
  tags$script(HTML('
    Shiny.addCustomMessageHandler("set_workflow_active", function(active) {
      if (active) {
        document.body.classList.add("wf-active");
      } else {
        document.body.classList.remove("wf-active");
        var btn = document.querySelector(".bslib-sidebar-layout .collapse-toggle") ||
                  document.querySelector(".bslib-sidebar-toggle");
        var layout = document.querySelector(".bslib-sidebar-layout");
        if (btn && layout && !layout.classList.contains("sidebar-collapsed")) btn.click();
      }
    });
    Shiny.addCustomMessageHandler("scrollToSection", function(id) {
      setTimeout(function() {
        var el = document.getElementById(id);
        if (el) el.scrollIntoView({ behavior: "smooth", block: "start" });
      }, 120);
    });
  ')),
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
    # step 1 — outputs
    sm_collapsed     = NULL,
    lcpms_ctrl       = NULL,
    cpms_f_trt       = NULL,
    lcpms_f_trt      = NULL,
    lcpms_f_beads    = NULL,
    pept_meta_f      = NULL,
    pval_mask        = NULL,
    padj_mask        = NULL,
    bb_zero_mask        = NULL,
    zscore_mask_applied = "none",  # "none" | "pval" | "padj"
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
    s3_show_coverage = FALSE,
    s3b_filter_cfg   = list(),
    # step 4 — saved settings
    s4_cfg           = list(),
    # step 0 — edgeR hits mask (if present in loaded RDS)
    edger_hits_mat       = NULL,
    beer_hits_mat        = NULL,
    edger_logfc_mat      = NULL,
    edger_logpval_mat    = NULL,
    beer_fc_marg_mat     = NULL,
    beer_fc_cond_mat     = NULL,
    beer_prob_mat        = NULL,
    rds_model_type       = "mcmc",  # merged RDS is always mcmc+edgeR
    # data analysis workflow
    current_workflow     = "none",  # "none" | "qc" | "da"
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
    da_s2_pca_expanded   = FALSE,
    da_s2_vol_expanded   = FALSE,
    da_s2_plot2_expanded = FALSE,
    da_s3_zip_path       = NULL,
    da_s3_zip_ready      = FALSE,
    da_s3_last_errors    = list(),
    da_s3_n_ok           = 0L,
    da_s4_res            = NULL,
    da_s4_expanded       = FALSE,
    da_s5_res            = NULL,
    da_s5_interval_ids   = character(0),
    da_s5_interval_next_id = 1L,
    # ── NDA (Result Analysis) workflow ──────────────────────────────────────────
    nda_s0_done          = FALSE,
    nda_s1_done          = FALSE,
    nda_loaded           = FALSE,
    nda_load_error       = NULL,
    nda_sm               = NULL,
    nda_pept_m           = NULL,
    nda_zscore           = NULL,
    nda_logfc            = NULL,
    nda_logpval          = NULL,
    nda_edger_hits       = NULL,
    nda_beer_hits        = NULL,
    nda_contrasts        = list(),
    nda_filter_ids       = character(0),
    nda_filter_next      = 1L,
    nda_s1_res           = NULL,
    nda_import_parsed    = NULL,
    nda_s1_exp_pca       = FALSE,
    nda_s1_exp_vol       = FALSE,
    nda_s3_res           = NULL,
    nda_s3_interval_ids  = character(0),
    nda_s3_interval_next = 1L
  )

  # ── Navigation ──────────────────────────────────────────────────────────────

  output$step_nav_ui <- renderUI({
    # Scroll-to-section items: (section_id, label, visible_condition, done_condition)
    steps <- list(
      list("qc-step0", 0L, "Load Data",        TRUE,              isTRUE(rv$step0_done)),
      list("qc-step1", 1L, "Normalize",        isTRUE(rv$step0_done), isTRUE(rv$step1_done)),
      list("qc-step2", 2L, "Batch Correct",    isTRUE(rv$step1_done), isTRUE(rv$step2_done)),
      list("qc-step3", 3L, "Z-score",          isTRUE(rv$step2_done), isTRUE(rv$step3_done)),
      list("qc-step4", 4L, "Export",           isTRUE(rv$step3_done), FALSE)
    )
    tags$div(class = "step-nav", Filter(Negate(is.null), lapply(steps, function(s) {
      sec_id <- s[[1]]; num <- s[[2]]; lbl <- s[[3]]
      visible <- s[[4]]; done <- s[[5]]
      if (!visible) return(NULL)
      state <- if (done) "done" else "current"
      onclick_js <- sprintf(
        "document.getElementById('%s').scrollIntoView({behavior:'smooth',block:'start'})", sec_id)
      tags$div(onclick = onclick_js, style = "cursor:pointer;",
               step_nav_item(num, lbl, state))
    })))
  })

  observeEvent(input$go_step, { invisible(NULL) })  # kept for compatibility

  output$da_nav_ui <- renderUI({
    if (isTRUE(rv$da_initialized)) {
      da_steps <- list(list(1L, "Define Contrasts"), list(2L, "Plot Results"),
                       list(3L, "Targeted Analysis"), list(4L, "Time-series Analysis"),
                       list(5L, "Save Analysis"))
      da_done  <- if (length(rv$da_contrasts) > 0) c(1L, 2L, 3L, 4L, 5L) else integer(0)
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
    } else if (rv$current_workflow == "qc" && rv$step3_done) {
      # Cross-over button: launch DA from completed QC
      tags$div(class = "step-nav",
        tags$div(
          onclick = "Shiny.setInputValue('init_da', Date.now(), {priority:'event'})",
          tags$div(class = "step-item step-done",
            icon("circle-play", class = "step-icon"),
            tags$span(class = "step-label", "DA: Initialize →"))
        )
      )
    } else if (rv$current_workflow == "da") {
      # DA workflow not yet initialized (loading RDS) — no nav items yet
      tags$div(class = "step-nav",
        step_nav_item("–", "Load QC RDS first", "locked"))
    } else {
      tags$div(class = "step-nav",
        step_nav_item("DA", "Data Analysis", "locked"))
    }
  })

  observeEvent(input$go_da_step, {
    rv$da_step <- as.integer(input$go_da_step)
  })

  # ── Sidebar navigation (workflow-aware) ──────────────────────────────────────

  .back_to_landing_item <- tags$div(
    onclick = "Shiny.setInputValue('go_landing', Date.now(), {priority:'event'})",
    style   = "cursor:pointer; margin-bottom:8px;",
    tags$div(class = "step-item step-done",
      icon("arrow-left", class = "step-icon"),
      tags$span(class = "step-label", "← Change workflow"))
  )

  output$sidebar_nav_ui <- renderUI({
    wf <- rv$current_workflow
    if (wf == "none") return(NULL)
    if (wf == "qc") return(tagList(
      .back_to_landing_item,
      tags$div(class = "section-label", "Quality Control"),
      uiOutput("step_nav_ui"),
      tags$div(class = "step-divider"),
      tags$div(class = "section-label", "Data Analysis"),
      uiOutput("da_nav_ui")
    ))
    if (wf == "da") return(tagList(
      .back_to_landing_item,
      tags$div(class = "section-label", "Data Analysis"),
      uiOutput("da_nav_ui")
    ))
    if (wf == "nda") return(tagList(
      .back_to_landing_item,
      tags$div(class = "section-label", "Result Analysis"),
      uiOutput("nda_nav_ui")
    ))
  })

  observe({
    session$sendCustomMessage("set_workflow_active", rv$current_workflow != "none")
  })

  observeEvent(input$go_landing, {
    rv$current_workflow <- "none"
  })

  observeEvent(input$select_qc, {
    rv$current_workflow <- "qc"
    rv$current_step     <- 0L
  })
  observeEvent(input$select_da, {
    rv$current_workflow <- "da"
  })
  observeEvent(input$select_nda, {
    rv$current_workflow <- "nda"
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
    if (!isTRUE(rv$da_initialized)) return(da_landing_ui())
    switch(as.character(rv$da_step),
      "1" = da_step1_ui(),
      "2" = da_step2_ui(),
      "3" = da_step4_ui(),   # Targeted Analysis
      "4" = da_step5_ui(),   # Time-series Analysis
      "5" = da_step3_ui()    # Save Analysis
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
    pval_lbl <- if (!is.null(rv$edger_hits_mat)) "BEER mask" else "p-val mask"
    mask_choices <- c("None" = "none")
    if (has_pval) mask_choices <- c(mask_choices, setNames("pval", pval_lbl))
    if (has_padj) mask_choices <- c(mask_choices, "padj mask"  = "padj")
    batch_def <- rv$da_batch_col %||% sm_cols[1]
    ct_sel   <- isolate(input$da_s2_contrast) %||% ct_names[1]
    ct_def   <- rv$da_contrasts[[ct_sel]]
    shape_def <- if (!is.null(ct_def) && ct_def$attribute %in% sm_cols)
                   ct_def$attribute else sm_cols[1]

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
          .cfg_sec("Presence/Absence analysis (Heatmap)",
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
          .cfg_sec("Difference in response strength (Volcano)",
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
            ),
            if (!is.null(.choose_lfc_mat(rv$rds_model_type, rv$beer_fc_cond_mat, rv$edger_logfc_mat)))
              layout_columns(col_widths = c(4, 4, 4),
                selectInput("da_s2_beer_annot_col",
                            "Barplot annotation column",
                            choices  = c("(none)" = "", pm_cols),
                            selected = sp_def %||% ""),
                selectizeInput("da_s2_top10_attr",
                               "Top-10 table attributes (max 2)",
                               choices  = c("(feature ID only)" = "", pm_cols),
                               selected = sp_def %||% "",
                               multiple = TRUE,
                               options  = list(maxItems = 2L)),
                tags$div()
              )
          ),
          # ── Reactivity ───────────────────────────────────────────────────
          .cfg_sec("Reactivity",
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
          .cfg_sec("Analysis level",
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
    pval_lbl <- if (!is.null(rv$edger_hits_mat)) "BEER mask" else "p-val mask"
    mask_choices <- c("None" = "none")
    if (has_pval) mask_choices <- c(mask_choices, setNames("pval", pval_lbl))
    if (has_padj) mask_choices <- c(mask_choices, "padj mask"  = "padj")

    card(fill = FALSE,
      card_header(tags$span(icon("images"), " DA — Section 3: Save Analysis"),
                  class = "bg-info text-white"),
      card_body(
        layout_columns(col_widths = c(7, 5),

          # ── Left: Settings ────────────────────────────────────────────────
          tags$div(
            .cfg_sec("Presence/Absence analysis (Heatmap)",
              toggle_id = "da_s3_hm_on",
              layout_columns(col_widths = c(3, 3, 3, 3),
                numericInput("da_s3_z_thres",       "Reactivity threshold (z >)", 3,    min = 0, step = 0.5),
                numericInput("da_s3_n_subclusters", "Subclusters",                2L,   min = 1, step = 1),
                numericInput("da_s3_fpval",         "Fisher p-val",               0.05, min = 0, max = 1, step = 0.01),
                numericInput("da_s3_n_sp_legend",   "Max species legend",         50L,  min = 1, step = 1)
              )
            ),
            .cfg_sec("Difference in response strength (Volcano)",
              toggle_id = "da_s3_vol_on",
              layout_columns(col_widths = c(3, 3, 3, 3),
                numericInput("da_s3_wilcox_pval", "p-val cutoff",         0.05,  min = 0, max = 1, step = 0.01),
                numericInput("da_s3_fdelta",      "logFoldChange (b=10)", 1,     min = 0, step = 0.1),
                numericInput("da_s3_n_pca",       "Top N (PCA)",          1000L, min = 10, step = 100),
                selectInput("da_s3_color_col",    "Color attr",  sm_cols, selected = batch_def)
              ),
              if (!is.null(.choose_lfc_mat(rv$rds_model_type, rv$beer_fc_cond_mat, rv$edger_logfc_mat)))
                layout_columns(col_widths = c(4, 8),
                  tags$div(class = "text-muted small fw-semibold pt-2 text-end pe-2",
                           icon("chart-bar"), " BEER barplot"),
                  selectInput("da_s3_beer_annot_col",
                              "Annotation column (panel C)",
                              choices  = c("(none)" = "", pm_cols),
                              selected = sp_def %||% "")
                )
            ),
            .cfg_sec("Reactivity",
              toggle_id = "da_s3_sr_on",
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
            .cfg_sec("Targeted Analysis (optional — one subfolder per contrast)",
              toggle_id  = "da_s3_ta_enabled",
              default_on = FALSE,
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
            ),
            .cfg_sec("Analysis levels (one subfolder per selection)",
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
            .cfg_sec("Beads masks (one subfolder per selection)",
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

    card(fill = FALSE,
      card_header(tags$span(icon("crosshairs"), " DA — Section 4: Targeted Analysis"),
                  class = "bg-warning text-dark"),
      card_body(
        .cfg_sec("Target selection",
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
        .cfg_sec("PCA / Boxplot configuration",
          layout_columns(col_widths = c(4, 4, 4),
            selectInput("da_s4_color_col",  "Color attribute",         sm_cols, selected = batch_def),
            selectizeInput("da_s4_label_cols", "Hover labels (multi)",
                           choices = sm_cols, selected = sm_cols[1], multiple = TRUE),
            numericInput("da_s4_n_pca",    "Top N peptides (PCA)", 1000L, min = 10, step = 100)
          )
        ),
        .cfg_sec("Heatmap configuration",
          layout_columns(col_widths = c(6, 6),
            selectInput("da_s4_sr_color_col",
                        "Peptide color label",
                        choices = c("(none)" = "", pm_cols)),
            numericInput("da_s4_n_subclusters", "Number of row subclusters",
                         2L, min = 1, step = 1)
          )
        ),
        .cfg_sec("Reactivity",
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

  da_step5_ui <- function() {
    pept_m   <- rv$pept_meta_f
    pm_cols  <- if (!is.null(pept_m)) names(pept_m) else character(0)
    sm       <- rv$sm_trt
    sm_cols  <- if (!is.null(sm)) names(sm) else character(0)

    card(fill = FALSE,
      card_header(tags$span(icon("chart-line"), " DA — Section 5: Time-series Analysis"),
                  class = "bg-primary text-white"),
      card_body(
        .cfg_sec("Peptide subsetting",
          layout_columns(col_widths = c(4, 5, 3),
            selectInput("da_s5_pept_attr", "Peptide attribute", choices = pm_cols),
            textInput("da_s5_pattern", "Category pattern (regex)",
                      placeholder = "e.g. herpesvirus"),
            div(class = "d-flex align-items-end pb-1",
                actionButton("da_s5_run", tagList(icon("play"), " Run"),
                             class = "btn-primary w-100"))
          ),
          uiOutput("da_s5_pept_matches_ui")
        ),
        .cfg_sec("Sample subsetting",
          layout_columns(col_widths = c(4, 8),
            selectInput("da_s5_samp_attr", "Sample attribute (filter by)",
                        choices = c("(none)" = "", sm_cols)),
            uiOutput("da_s5_sample_filter_ui")
          ),
          layout_columns(col_widths = c(4, 8),
            selectInput("da_s5_ptid_col", "Patient ID (PTID) column",
                        choices = c("(one point per sample)" = "", sm_cols)),
            tags$p(class = "text-muted small mb-0 mt-2",
                   "Samples sharing the same PTID within a timepoint are averaged into one point.")
          )
        ),
        .cfg_sec("Time-series variable",
          layout_columns(col_widths = c(4, 8),
            selectInput("da_s5_time_attr", "Attribute to define timepoints",
                        choices = sm_cols),
            uiOutput("da_s5_timepoint_ui")
          )
        ),
        .cfg_sec("Plots 2 & 3 — Aggregation method",
          radioButtons("da_s5_agg_method", NULL,
                       choices = c("Mean" = "mean", "Sum" = "sum",
                                   "Stouffer (sum/√n)" = "stouffer"),
                       selected = "mean", inline = TRUE)
        ),
        .cfg_sec("Plot 3 — Per-subcategory aggregation (optional)",
          layout_columns(col_widths = c(4, 8),
            tags$div(
              checkboxInput("da_s5_cat_agg_enabled",
                            "Aggregate by peptide subcategory", FALSE),
              conditionalPanel("input.da_s5_cat_agg_enabled",
                selectInput("da_s5_cat_agg_col",
                            "Peptide attribute for subcategories",
                            choices = pm_cols)
              )
            ),
            conditionalPanel("input.da_s5_cat_agg_enabled",
              uiOutput("da_s5_cat_avail_ui")
            )
          ),
          conditionalPanel("input.da_s5_cat_agg_enabled",
            layout_columns(col_widths = c(5, 7),
              tags$div(
                textInput("da_s5_cat_label_regex",
                          "Label extraction regex",
                          placeholder = "e.g. strain [^)]+"),
                textInput("da_s5_cat_label_regex2",
                          "Fallback regex (if no primary match)",
                          placeholder = "e.g. \\(HHV-[^)]+\\)")
              ),
              uiOutput("da_s5_cat_label_preview_ui")
            )
          )
        ),
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("da_s5_results_ui")
        )
      )
    )
  }

  da_step1_ui <- function() {
    meta    <- rv$sm_trt
    sm_cols <- if (!is.null(meta)) names(meta) else character(0)
    def_attr <- rv$s1_cfg$group_col %||% sm_cols[1]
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
                uiOutput("da_add_contrast_btn")),
            uiOutput("da_step1_next_btn")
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
            uiOutput("da_contrast_list_ui")
          )
        )
      )
    )
  }

  output$main_content <- renderUI({
    wf <- rv$current_workflow
    if (wf == "none") return(landing_ui())
    if (wf == "da")   return(da_router())
    if (wf == "nda")  return(nda_router())
    # QC scroll cascade — each section appears once the previous is done
    tagList(
      tags$div(id = "qc-step0", step0_ui()),
      if (isTRUE(rv$step0_done)) tagList(
        tags$div(class = "mt-4"),
        tags$div(id = "qc-step1", step1_ui())),
      if (isTRUE(rv$step1_done)) tagList(
        tags$div(class = "mt-4"),
        tags$div(id = "qc-step2", step2_ui())),
      if (isTRUE(rv$step2_done)) tagList(
        tags$div(class = "mt-4"),
        tags$div(id = "qc-step3", step3_ui())),
      if (isTRUE(rv$step3_done)) tagList(
        tags$div(class = "mt-4"),
        tags$div(id = "qc-step4", step6_ui()))
    )
  })

  # ════════════════════════════════════════════════════════════════════════════
  # NDA WORKFLOW — UI FUNCTIONS
  # ════════════════════════════════════════════════════════════════════════════

  nda_router <- function() {
    tagList(
      tags$div(id = "nda-s0", nda_s0_card()),
      if (isTRUE(rv$nda_s0_done)) tagList(
        tags$div(class = "mt-4"),
        tags$div(id = "nda-s1", nda_s1_card())),
      if (isTRUE(rv$nda_s1_done)) tagList(
        tags$div(class = "mt-4"),
        tags$div(id = "nda-s2", nda_s2_card()),
        tags$div(class = "mt-4"),
        tags$div(id = "nda-s3", nda_s3_card()))
    )
  }

  nda_s0_card <- function() {
    card(fill = FALSE,
      card_header(tags$span(icon("upload"), " Section 0: Load Results & Define Contrasts"),
                  class = "bg-primary text-white"),
      card_body(
        tags$div(style = "position: relative; z-index: 10;",
          layout_columns(col_widths = c(5, 7),
            .panel_div(
              tags$h6("Post-QC RDS", class = "fw-semibold mb-2"),
              fileInput("nda_rds_file", NULL, accept = c(".rds", ".RDS"),
                        placeholder = "No file selected",
                        buttonLabel = list(icon("folder-open"), " Browse")),
              tags$p(class = "upload-hint",
                     "SummarizedExperiment with assays: zscore, edgeR_logfc, edgeR_logpval,",
                     " edgeR_hits, beer_hits.")
            ),
            .panel_div(
              tags$h6("Loaded", class = "fw-semibold mb-2"),
              uiOutput("nda_load_status_ui")
            )
          )
        ),
        uiOutput("nda_contrast_section_ui")
      )
    )
  }

  nda_s1_card <- function() {
    sm     <- rv$nda_sm
    pm     <- rv$nda_pept_m
    sm_cols <- if (!is.null(sm)) names(sm) else character(0)
    pm_cols <- if (!is.null(pm)) names(pm) else character(0)
    ct_names <- names(rv$nda_contrasts)
    sp_def   <- detect_col_name(pm_cols, c("Species","Organism","species","organism"))
    ct_sel   <- isolate(input$nda_s1_contrast) %||% ct_names[1]

    card(fill = FALSE,
      card_header(tags$span(icon("chart-column"), " Section 1: edgeR Results"),
                  class = "bg-primary text-white"),
      card_body(
        uiOutput("nda_s1_mask_info_ui"),
        tags$hr(class = "my-2"),
        tags$div(style = "position: relative; z-index: 10;",
          layout_columns(col_widths = c(4, 2, 2, 2, 2),
            selectInput("nda_s1_contrast", "Contrast",
                        choices = ct_names, selected = ct_sel),
            numericInput("nda_s1_fpval",  "Wilcoxon p cutoff",
                         value = 0.05, min = 0.001, max = 0.5, step = 0.005),
            numericInput("nda_s1_fdelta", "logFC cutoff",
                         value = 1, min = 0, max = 3, step = 0.05),
            numericInput("nda_s1_n_pca",  "Top N peptides (PCA)",
                         value = 1000L, min = 50L, max = 5000L, step = 50L),
            div(class = "d-flex align-items-end pb-1",
                actionButton("nda_s1_run", list(icon("play"), " Run"),
                             class = "btn-primary w-100"))
          ),
          .cfg_sec("PCA / Boxplot configuration",
            layout_columns(col_widths = c(4, 4, 4),
              selectInput("nda_s1_shape_col", "PCA shape attribute",
                          choices = sm_cols,
                          selected = isolate(input$nda_s1_shape_col) %||% sm_cols[1]),
              selectInput("nda_s1_color_col", "PCA color attribute",
                          choices = sm_cols,
                          selected = isolate(input$nda_s1_color_col) %||% sm_cols[1]),
              tags$div()
            )
          ),
          .cfg_sec("Volcano / Barplot configuration",
            layout_columns(col_widths = c(4, 4, 4),
              selectInput("nda_s1_beer_annot_col", "Barplot annotation column",
                          choices = c("(none)" = "", pm_cols),
                          selected = isolate(input$nda_s1_beer_annot_col) %||% sp_def %||% ""),
              selectizeInput("nda_s1_top10_attr", "Top-10 table attributes (max 2)",
                             choices = c("(feature ID only)" = "", pm_cols),
                             selected = isolate(input$nda_s1_top10_attr) %||% sp_def %||% "",
                             multiple = TRUE, options = list(maxItems = 2L)),
              tags$div()
            )
          ),
          .cfg_sec("Reactivity configuration",
            layout_columns(col_widths = c(3, 3, 3, 3),
              selectInput("nda_s1_annot_col", "Peptide color label",
                          choices = c("(none)" = "", pm_cols),
                          selected = isolate(input$nda_s1_annot_col) %||% sp_def %||% ""),
              numericInput("nda_s1_sr_z_thres", "Reactivity threshold (z >)",
                           value = 3, min = 0, max = 20, step = 0.5),
              numericInput("nda_s1_sr_top_pct", "Color top % by diagonal deviation",
                           value = 5, min = 1, max = 100, step = 1),
              numericInput("nda_s1_sr_max_cats", "Max categories in legend",
                           value = 20, min = 1, max = 50, step = 1)
            )
          )
        ),
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("nda_s1_results_ui")
        )
      )
    )
  }

  nda_s2_card <- function() {
    card(fill = FALSE,
      card_header(tags$span(icon("flask-vial"), " Section 2: MCMC Results — Coming soon"),
                  class = "bg-primary text-white"),
      card_body(
        tags$div(class = "step-placeholder",
          icon("hammer", class = "fa"),
          tags$h5("Under construction"),
          tags$p("MCMC / BEER result visualisation will be added here."))
      )
    )
  }

  nda_s3_card <- function() {
    pm_cols <- if (!is.null(rv$nda_pept_m)) names(rv$nda_pept_m) else character(0)
    sm_cols <- if (!is.null(rv$nda_sm)) names(rv$nda_sm) else character(0)
    has_beer <- !is.null(rv$nda_beer_hits)

    card(fill = FALSE,
      card_header(tags$span(icon("chart-line"), " Section 3: Time-series Analysis"),
                  class = "bg-primary text-white"),
      card_body(
        .cfg_sec("Hits mask for peptide filtering",
          radioButtons("nda_s3_mask", NULL,
                       choices = if (has_beer)
                         c("edgeR hits" = "edger", "BEER hits" = "beer")
                       else
                         c("edgeR hits" = "edger"),
                       selected = "edger", inline = TRUE),
          tags$p(class = "text-muted small mb-0",
                 "Only peptides with at least one hit under the selected mask are used.")
        ),
        .cfg_sec("Peptide subsetting",
          layout_columns(col_widths = c(4, 5, 3),
            selectInput("nda_s3_pept_attr", "Peptide attribute", choices = pm_cols),
            textInput("nda_s3_pattern", "Category pattern (regex)",
                      placeholder = "e.g. herpesvirus"),
            div(class = "d-flex align-items-end pb-1",
                actionButton("nda_s3_run", tagList(icon("play"), " Run"),
                             class = "btn-primary w-100"))
          ),
          uiOutput("nda_s3_pept_matches_ui")
        ),
        .cfg_sec("Sample subsetting",
          layout_columns(col_widths = c(4, 8),
            selectInput("nda_s3_samp_attr", "Sample attribute (filter by)",
                        choices = c("(none)" = "", sm_cols)),
            uiOutput("nda_s3_sample_filter_ui")
          ),
          layout_columns(col_widths = c(4, 8),
            selectInput("nda_s3_ptid_col", "Patient ID (PTID) column",
                        choices = c("(one point per sample)" = "", sm_cols)),
            tags$p(class = "text-muted small mb-0 mt-2",
                   "Samples sharing the same PTID within a timepoint are averaged into one point.")
          )
        ),
        .cfg_sec("Time-series variable",
          layout_columns(col_widths = c(4, 8),
            selectInput("nda_s3_time_attr", "Attribute to define timepoints",
                        choices = sm_cols),
            uiOutput("nda_s3_timepoint_ui")
          )
        ),
        .cfg_sec("Plots 2 & 3 — Aggregation method",
          radioButtons("nda_s3_agg_method", NULL,
                       choices = c("Mean" = "mean", "Sum" = "sum",
                                   "Stouffer (sum/√n)" = "stouffer"),
                       selected = "mean", inline = TRUE)
        ),
        .cfg_sec("Plot 3 — Per-subcategory aggregation (optional)",
          layout_columns(col_widths = c(4, 8),
            tags$div(
              checkboxInput("nda_s3_cat_agg_enabled",
                            "Aggregate by peptide subcategory", FALSE),
              conditionalPanel("input.nda_s3_cat_agg_enabled",
                selectInput("nda_s3_cat_agg_col",
                            "Peptide attribute for subcategories",
                            choices = pm_cols)
              )
            ),
            conditionalPanel("input.nda_s3_cat_agg_enabled",
              uiOutput("nda_s3_cat_avail_ui")
            )
          ),
          conditionalPanel("input.nda_s3_cat_agg_enabled",
            layout_columns(col_widths = c(5, 7),
              tags$div(
                textInput("nda_s3_cat_label_regex",
                          "Label extraction regex",
                          placeholder = "e.g. strain [^)]+"),
                textInput("nda_s3_cat_label_regex2",
                          "Fallback regex (if no primary match)",
                          placeholder = "e.g. \\(HHV-[^)]+\\)")
              ),
              uiOutput("nda_s3_cat_label_preview_ui")
            )
          )
        ),
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("nda_s3_results_ui")
        )
      )
    )
  }

  # ════════════════════════════════════════════════════════════════════════════
  # LANDING PAGE — WORKFLOW SELECTION
  # ════════════════════════════════════════════════════════════════════════════

  landing_ui <- function() {
    wf_card <- function(btn_id, ico, title, header_class, btn_class, description,
                        header_style = NULL, btn_style = NULL) {
      card(
        full_screen = FALSE,
        card_header(tagList(icon(ico), " ", title),
                    class = header_class, style = header_style),
        card_body(
          tags$p(class = "text-muted small mb-3", description),
          div(class = "d-flex justify-content-end",
            actionButton(btn_id, tagList(icon("circle-play"), " Start"),
                         class = btn_class, style = btn_style))
        )
      )
    }
    div(
      class = "d-flex flex-column align-items-center justify-content-center",
      style = "min-height: 70vh;",
      div(class = "text-center mb-5",
        tags$h3(class = "fw-semibold",
                icon("flask"), " PhIP-seq Downstream Analysis"),
        tags$p(class = "text-muted",
               "Select a workflow to begin. ",
               "You can switch workflows at any time using the sidebar.")
      ),
      div(style = "width: 100%; max-width: 1100px;",
        layout_columns(
          col_widths = c(4, 4, 4),
          wf_card("select_qc",   "vials",     "Quality Control",
                  "bg-qc text-white fw-semibold", "btn-qc px-4",
                  paste("Full QC pipeline: load raw PhIPData, define sample types,",
                        "normalize read counts, batch-correct, compute z-scores,",
                        "filter peptides, and export analysis-ready matrices.")),
          wf_card("select_da",   "chart-bar", "Data Analysis",
                  "bg-success text-white fw-semibold", "btn-success px-4",
                  paste("Resume from a previously exported QC RDS.",
                        "Define contrasts, visualize enrichment patterns, run targeted",
                        "analyses, and export results.")),
          wf_card("select_nda",  "magnifying-glass-chart", "Result Analysis",
                  "bg-primary text-white fw-semibold", "btn-primary px-4",
                  paste("Load a post-QC SummarizedExperiment with edgeR and BEER results.",
                        "Visualize edgeR hits, BEER MCMC results, and run time-series",
                        "analyses with mask selection."))
        )
      )
    )
  }


  # ════════════════════════════════════════════════════════════════════════════
  # STEP 0 — LOAD DATA  (Quality Control workflow)
  # ════════════════════════════════════════════════════════════════════════════

  step0_ui <- function() {
    card(fill = FALSE,
      card_header(tags$span(icon("upload"), " Step 0: Load Data"),
                  class = "bg-qc text-white"),
      card_body(
        # z-index: 10 pins the upload row above the preview tables so DT
        # stacking contexts never bleed over the file-picker widgets.
        tags$div(
          style = "position: relative; z-index: 10;",
          layout_columns(
            col_widths = c(6, 6),
            .panel_div(
              tags$h6("RDS File", class = "fw-semibold mb-2"),
              fileInput("rds_file", NULL, accept = c(".rds",".RDS"),
                        placeholder = "No file selected",
                        buttonLabel = list(icon("folder-open"), " Browse")),
              tags$p(class = "upload-hint",
                     "Merged BEER PhIPData — must contain both edgeR_hits and beer_hits assays."),
              uiOutput("load_error_ui")
            ),
            .panel_div(
              tags$h6("Override Metadata", class = "fw-semibold mb-2"),
              layout_columns(
                col_widths = c(6, 6),
                div(
                  tags$strong(class = "small d-block mb-1", "Sample Metadata"),
                  fileInput("samp_meta_file", NULL, accept = c(".csv",".tsv",".txt"),
                            placeholder = "No file",
                            buttonLabel = list(icon("table"), " Browse"))
                ),
                div(
                  tags$strong(class = "small d-block mb-1", "Peptide Metadata"),
                  fileInput("pept_meta_file", NULL, accept = c(".csv",".tsv",".txt"),
                            placeholder = "No file",
                            buttonLabel = list(icon("table"), " Browse"))
                )
              )
            )
          )
        ),
        tags$h6("Validation", class = "mt-3 mb-2 fw-semibold"),
        uiOutput("validation_cards"),
        uiOutput("preview_tables"),
        tags$div(class = "d-flex justify-content-end mt-3",
                 uiOutput("step0_next_btn"))
      )
    )
  }

  # ── Data Analysis landing (Resume from QC RDS) ───────────────────────────────

  da_landing_ui <- function() {
    card(fill = FALSE,
      card_header(tags$span(icon("rotate"), " Data Analysis: Load QC Results"),
                  class = "bg-success text-white"),
      card_body(
        tags$p(class = "text-muted small mb-3",
               "Load a previously exported QC RDS to skip directly to Data Analysis."),
        tags$div(
          style = "position: relative; z-index: 10;",
          layout_columns(
            col_widths = c(5, 7),
            .panel_div(
              tags$h6("QC RDS File", class = "fw-semibold mb-2"),
              fileInput("da_resume_file", NULL, accept = c(".rds",".RDS"),
                        placeholder = "No file selected",
                        buttonLabel = list(icon("folder-open"), " Browse")),
              tags$p(class = "upload-hint",
                     "Expected: list with matrices, masks, and metadata fields."),
              tags$hr(class = "my-2"),
              selectInput("da_resume_model_type",
                          "Analysis method (auto-detected; override if needed)",
                          choices  = c("None" = "", "BEER (edgeR)" = "edger",
                                       "BEER (MCMC)" = "mcmc"),
                          selected = isolate(rv$rds_model_type),
                          width    = "100%")
            ),
            .panel_div(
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
    a_key       <- if ("counts" %in% assayNames(obj)) "counts" else assayNames(obj)[1]
    counts      <- tryCatch(as.matrix(assay(obj, a_key)), error = function(e) NULL)
    pept        <- tryCatch({ d <- as.data.frame(rowData(obj)); if (ncol(d)==0) NULL else d },
                            error = function(e) NULL)
    samp        <- tryCatch({ d <- as.data.frame(colData(obj)); if (ncol(d)==0) NULL else d },
                            error = function(e) NULL)
    .read_assay <- function(nm)
      if (nm %in% assayNames(obj))
        tryCatch(as.matrix(assay(obj, nm)), error = function(e) NULL)
      else NULL
    .read_bool  <- function(nm) { m <- .read_assay(nm); if (!is.null(m)) m == TRUE else NULL }
    edger_hits   <- .read_bool("edgeR_hits")
    beer_hits    <- .read_bool("beer_hits")
    edger_logfc  <- .read_assay("edgeR_logfc")
    edger_logpval <- .read_assay("edgeR_logpval")
    beer_fc_marg <- .read_assay("beer_fc_marg")
    beer_fc_cond <- .read_assay("beer_fc_cond")
    beer_prob    <- .read_assay("beer_prob")
    list(error=NULL, counts=counts, peptide_meta=pept, sample_meta=samp,
         edger_hits=edger_hits, beer_hits=beer_hits,
         edger_logfc=edger_logfc, edger_logpval=edger_logpval,
         beer_fc_marg=beer_fc_marg, beer_fc_cond=beer_fc_cond, beer_prob=beer_prob)
  })

  # Read input$*_file directly so the reactive dependency is always registered.
  # Upload always wins over RDS. Use is.data.frame() — NOT $error — to detect
  # a successful read, because $error does partial matching and would match any
  # column whose name starts with "error" (e.g. "error_rate").
  .meta_source <- function(file_input, rds_meta) {
    if (!is.null(file_input)) {
      up <- read_tabular(file_input)
      if (is.data.frame(up))
        return(list(df = up, src = if (!is.null(rds_meta)) "override" else "upload"))
    }
    if (!is.null(rds_meta)) return(list(df = rds_meta, src = "rds"))
    list(df = NULL, src = "none")
  }

  final_samp <- reactive({ .meta_source(input$samp_meta_file, phip_parts()$sample_meta) })
  final_pept <- reactive({ .meta_source(input$pept_meta_file, phip_parts()$peptide_meta) })

  output$load_error_ui <- renderUI({
    p <- phip_parts()
    if (!is.null(p$error)) .err_alert(p$error, "mt-2")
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

    edger_hits_card <- if (!is.null(p$edger_hits))
      val_card("ok", "edgeR_hits",
               sprintf("%s × %s",
                       format(nrow(p$edger_hits), big.mark=","),
                       format(ncol(p$edger_hits), big.mark=",")))
    else if (!is.null(p$counts))
      val_card("warn", "edgeR_hits", "Not found in RDS")
    else NULL

    beer_hits_card <- if (!is.null(p$beer_hits))
      val_card("ok", "beer_hits",
               sprintf("%s × %s",
                       format(nrow(p$beer_hits), big.mark=","),
                       format(ncol(p$beer_hits), big.mark=",")))
    else if (!is.null(p$counts))
      val_card("warn", "beer_hits", "Not found in RDS")
    else NULL

    if (is.null(edger_hits_card))
      layout_columns(col_widths=c(4,4,4), counts_card, pept_card, samp_card)
    else
      tagList(
        layout_columns(col_widths=c(4,4,4), counts_card, pept_card, samp_card),
        layout_columns(col_widths=c(6,6), edger_hits_card, beer_hits_card %||% tags$div())
      )
  })

  # Auto-detect model type from assay names on file upload.
  observeEvent(phip_obj(), {
    obj <- phip_obj()
    if (!is(obj, "SummarizedExperiment")) return()
    nms <- assayNames(obj)
    detected <- if ("beer_hits"  %in% nms) "mcmc"
                else if ("edgeR_hits" %in% nms) "edger"
                else ""
    updateSelectInput(session, "rds_model_type", selected = detected)
    rv$rds_model_type <- detected
  }, ignoreInit = TRUE)

  observeEvent(input$rds_model_type, {
    rv$rds_model_type <- input$rds_model_type
  }, ignoreInit = TRUE)

  output$s0_beads_note_ui <- renderUI({
    p <- phip_parts()
    if (is.null(p$edger_hits)) return(NULL)
    assay_nm <- if (identical(input$rds_model_type, "mcmc")) "beer_hits" else "edgeR_hits"
    div(class = "alert alert-info small py-2 mt-2 mb-0",
        icon("circle-info"),
        sprintf(" %s mask detected — beads filtering will use the pre-computed mask from this file. ", assay_nm),
        "Beads samples are still needed for z-score computation in Step 3.")
  })

  output$preview_tables <- renderUI({
    p  <- phip_parts(); s <- final_samp(); fp <- final_pept()
    if (is.null(p$counts)) return(NULL)

    tags$div(
      class = "mt-3",
      tags$h6("Data Preview", class = "fw-semibold mb-2"),
      tags$div(
        style = "position: relative; z-index: 1; height: 560px; overflow-y: auto;",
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
      actionButton("step0_next","Save", class="btn-qc")
    else
      tags$button("Save", class="btn btn-secondary", disabled=NA)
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

    rv$raw_counts        <- p$counts
    rv$peptide_metadata  <- fp$df
    rv$sample_metadata   <- sdf
    rv$edger_hits_mat    <- p$edger_hits
    rv$beer_hits_mat     <- p$beer_hits
    rv$edger_logfc_mat   <- p$edger_logfc
    rv$edger_logpval_mat <- p$edger_logpval
    rv$beer_fc_marg_mat  <- p$beer_fc_marg
    rv$beer_fc_cond_mat  <- p$beer_fc_cond
    rv$beer_prob_mat     <- p$beer_prob
    rv$step0_done        <- TRUE
    session$sendCustomMessage("scrollToSection", "qc-step1")
  })

  # ── Resume from QC RDS ───────────────────────────────────────────────────────

  observeEvent(input$da_resume_file, {
    req(input$da_resume_file)
    rv$da_resume_loaded <- FALSE
    rv$da_resume_error  <- NULL
    withProgress(message = "Loading QC RDS…", {
      tryCatch({
        obj <- readRDS(input$da_resume_file$datapath)

        if (is(obj, "SummarizedExperiment")) {
          # ── New SE format ──────────────────────────────────────────────────
          if (!"zscore" %in% assayNames(obj))
            stop("Missing 'zscore' assay in the SummarizedExperiment.")
          zm  <- as.matrix(assay(obj, "zscore"))
          sm  <- as.data.frame(colData(obj))
          pm  <- tryCatch(as.data.frame(rowData(obj)), error = function(e) NULL)
          if (!is.null(pm) && nrow(pm) == 0) pm <- NULL

          pmask <- if ("pval_mask" %in% assayNames(obj)) {
            m <- as.matrix(assay(obj, "pval_mask"))
            if (identical(dim(m), dim(zm))) m else NULL
          } else NULL
          amask <- if ("padj_mask" %in% assayNames(obj)) {
            m <- as.matrix(assay(obj, "padj_mask"))
            if (identical(dim(m), dim(zm))) m else NULL
          } else NULL

          # edgeR matrices — assays take priority; metadata is the old fallback
          meta <- S4Vectors::metadata(obj)
          .get_edger <- function(assay_nm, meta_nm) {
            if (assay_nm %in% assayNames(obj))
              tryCatch(as.matrix(assay(obj, assay_nm)), error = function(e) NULL)
            else
              meta[[meta_nm]] %||% NULL
          }
          rv$edger_logfc_mat   <- .get_edger("edgeR_logfc",   "edger_logfc")
          rv$edger_logpval_mat <- .get_edger("edgeR_logpval", "edger_logpval")
          # Accept both "edgeR_hits" (export) and "beer_hits" (raw MCMC RDS)
          rv$edger_hits_mat    <- .get_edger("edgeR_hits", "edger_hits") %||%
                                  .get_edger("beer_hits",  "beer_hits")
          rv$beer_fc_marg_mat  <- .get_edger("beer_fc_marg", "beer_fc_marg")
          rv$beer_fc_cond_mat  <- .get_edger("beer_fc_cond", "beer_fc_cond")
          rv$beer_prob_mat     <- .get_edger("beer_prob",    "beer_prob")

          # Restore model type from stored config, or detect from assay names
          detected_type <- meta$config$rds_model_type %||%
            if ("beer_hits" %in% assayNames(obj) || "beer_fc_marg" %in% assayNames(obj)) "mcmc"
            else if ("edgeR_hits" %in% assayNames(obj)) "edger"
            else ""
          rv$rds_model_type <- detected_type

        } else if (is.list(obj)) {
          # ── Legacy list format (backward compatibility) ────────────────────
          for (f in c("matrices", "masks", "metadata"))
            if (!f %in% names(obj)) stop(sprintf("Missing field: '%s'", f))
          if (!"zscore"  %in% names(obj$matrices)) stop("Missing obj$matrices$zscore")
          if (!"samples" %in% names(obj$metadata)) stop("Missing obj$metadata$samples")
          zm    <- obj$matrices$zscore
          sm    <- obj$metadata$samples
          pm    <- obj$metadata$peptides %||% NULL
          pmask <- obj$masks$pval
          amask <- obj$masks$padj
          rv$edger_logfc_mat   <- obj$matrices$edger_logfc   %||% NULL
          rv$edger_logpval_mat <- obj$matrices$edger_logpval %||% NULL
          rv$edger_hits_mat    <- NULL

        } else {
          stop("Unrecognized RDS format. Expected a SummarizedExperiment or a list.")
        }

        # Align mask dimensions to zscore
        if (!is.null(pmask) && !identical(dim(pmask), dim(zm))) pmask <- NULL
        if (!is.null(amask) && !identical(dim(amask), dim(zm))) amask <- NULL

        rv$zscore_mat        <- zm
        rv$pval_mask         <- pmask
        rv$padj_mask         <- amask
        rv$pept_meta_f       <- pm
        rv$sm_trt            <- sm
        rv$step0_done        <- TRUE
        rv$step1_done        <- TRUE
        rv$step2_done        <- TRUE
        rv$step3_done        <- TRUE
        rv$da_resume_loaded  <- TRUE
        # Sync the landing selector to the auto-detected value
        updateSelectInput(session, "da_resume_model_type",
                          selected = rv$rds_model_type)
      }, error = function(e) {
        rv$da_resume_error <- conditionMessage(e)
      })
    })
  })

  # Allow the user to override the auto-detected model type from the DA landing
  observeEvent(input$da_resume_model_type, {
    rv$rds_model_type <- input$da_resume_model_type
  }, ignoreInit = TRUE)

  output$da_resume_status_ui <- renderUI({
    err <- rv$da_resume_error
    if (!is.null(err))
      return(div(class = "alert alert-danger small py-2",
                 icon("triangle-exclamation"), " ", err))
    if (isTRUE(rv$da_resume_loaded)) {
      zm       <- rv$zscore_mat
      lfc_mat  <- .choose_lfc_mat(rv$rds_model_type, rv$beer_fc_cond_mat, rv$edger_logfc_mat)
      has_lfc  <- !is.null(lfc_mat)
      lfc_desc <- if (identical(rv$rds_model_type, "mcmc") && !is.null(rv$beer_fc_cond_mat))
        "beer_fc_cond detected — MCMC volcano available"
      else if (!is.null(rv$edger_logfc_mat))
        "edgeR_logfc detected — BEER volcano available"
      else "No FC assays found — BEER volcano will not be available"
      mt_lbl <- switch(rv$rds_model_type %||% "",
        mcmc  = "BEER (MCMC) — auto-detected",
        edger = "BEER (edgeR) — auto-detected",
        "Not detected — override above if needed"
      )
      tagList(
        val_card("ok", "QC RDS loaded",
                 sprintf("%s peptides × %s samples",
                         format(nrow(zm), big.mark = ","), ncol(zm))),
        tags$div(class = "mt-2",
          val_card(if (!is.null(rv$pval_mask)) "ok" else "warn",
                   "Masks",
                   if (!is.null(rv$pval_mask)) "pval and padj masks available"
                   else "No masks found — Fisher test will use raw z-scores")),
        tags$div(class = "mt-2",
          val_card(if (has_lfc) "ok" else "warn", "FC assays", lfc_desc)),
        tags$div(class = "mt-2",
          val_card(if (nchar(rv$rds_model_type %||% "") > 0) "ok" else "warn",
                   "Analysis method", mt_lbl))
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
    sm          <- rv$sample_metadata
    cols        <- if (!is.null(sm)) names(sm) else character(0)
    cfg         <- rv$s1_cfg
    det_grp     <- cfg$group_col %||% detect_group_col(sm)

    card(fill = FALSE,
      card_header(tags$span(icon("filter"), " Step 1: Normalization"),
                  class = "bg-qc text-white"),
      card_body(
        tags$div(style = "position: relative; z-index: 10;",

          # ── Sample types ──────────────────────────────────────────────────
          tags$p(class = "fw-bold mb-2", "Sample types"),
          layout_columns(col_widths = c(4, 4, 4),
            selectInput("s1_group_col", "PhIPSeq attribute",
                        choices = cols, selected = det_grp),
            uiOutput("s1_trt_ui"),
            uiOutput("s1_beads_ui")
          ),
          tags$hr(class = "my-3"),

          # ── Variance filtering + Matrix normalization (side-by-side) ─────
          layout_columns(col_widths = c(7, 5),
            div(
              tags$p(class = "fw-bold mb-2", "Variance filtering"),
              tags$p(class = "text-warning small mb-2",
                     icon("triangle-exclamation"),
                     " This filtering may have already been applied during model fitting."),
              .help_p("Filter peptides by their SD across TRT samples."),
              selectInput("s1_var_method", NULL,
                choices  = c("None"                  = "none",
                             "A: SD percentile range" = "interval",
                             "B: SD minimum"          = "sd_min"),
                selected = cfg$var_method %||% "none",
                width    = "260px"),
              conditionalPanel("input.s1_var_method === 'interval'",
                layout_columns(col_widths = c(6, 6),
                  numericInput("s1_sd_lo", "Lower percentile (%)",
                               value = cfg$sd_lo %||% 0,  min = 0, max = 99, step = 1),
                  numericInput("s1_sd_hi", "Upper percentile (%)",
                               value = cfg$sd_hi %||% 100, min = 1, max = 100, step = 1)
                )
              ),
              conditionalPanel("input.s1_var_method === 'sd_min'",
                numericInput("s1_sd_min", "Minimum SD",
                             value = cfg$sd_min %||% 0.5, min = 0, step = 0.1,
                             width = "180px")
              )
            ),
            div(
              tags$p(class = "fw-bold mb-2", "Matrix normalization"),
              .help_p("Normalize the filtered count matrix using edgeR."),
              selectInput("s1_norm_method", "Method",
                choices  = c("logCPM" = "lcpm",
                             "CPM"    = "cpm"),
                selected = cfg$norm_method %||% "lcpm",
                width    = "180px")
            )
          )
        ),
        div(class = "mt-3",
            actionButton("step1_run", list(icon("play"), " Run filters and normalization"),
                         class = "btn-qc")),
        tags$div(style = "position: relative; z-index: 1;",
          uiOutput("step1_results_ui")
        )
      )
    )
  }

  # ════════════════════════════════════════════════════════════════════════════
  # STEP 2 — BATCH CORRECTION
  # ════════════════════════════════════════════════════════════════════════════

  step2_ui <- function() {
    sm      <- rv$sm_collapsed
    sm_cols <- if (!is.null(sm)) names(sm) else character(0)
    cfg     <- rv$s2_cfg

    b_def <- cfg$batch_col %||%
      detect_col_name(sm_cols, c("platenum","plate","batch","Batch"))
    a_def <- cfg$attr_cols %||%
      intersect(c("PTID","Group","SampleTYPE","CATEGSAMPLE","DXF"), sm_cols)
    t_def <- cfg$tech_attrs %||%
      intersect(c("platenum"), sm_cols)
    n_def <- cfg$n_pcs %||% 15L
    c_def <- cfg$color_col %||%
      detect_col_name(sm_cols, c("Group","SampleTYPE","CATEGSAMPLE","DXF","PTID"))
    s_def <- cfg$shape_col %||%
      detect_col_name(sm_cols, c("platenum","plate","batch","Batch","DXF","Group"))

    card(fill = FALSE,
      card_header(
        tags$span(icon("layer-group"), " Step 2: PCA Exploration & Batch Correction"),
        class = "bg-qc text-white"),
      card_body(
        tags$div(style = "position: relative; z-index: 10;",

          # ── Scatterplot configuration ──────────────────────────────────────
          tags$p(class = "fw-bold mb-2", "Scatterplot configuration"),
          layout_columns(col_widths = c(6, 6),
            selectInput("s2_color_col", "Color by",
                        choices  = c("(none)" = "", sm_cols),
                        selected = c_def %||% "",
                        width    = "100%"),
            selectInput("s2_shape_col", "Shape by",
                        choices  = c("(none)" = "", sm_cols),
                        selected = s_def %||% "",
                        width    = "100%")
          ),
          tags$hr(class = "my-3"),

          # ── PCA / KW configuration ────────────────────────────────────────
          tags$p(class = "fw-bold mb-2", "PCA / KW configuration"),
          numericInput("s2_n_pcs", "Number of PCs to compute",
                       value = n_def, min = 2, max = 30, step = 1,
                       width = "180px"),

          tags$p(class = "fw-semibold small mb-1 mt-3", "Biological attributes"),
          .help_p(
            "The Kruskal–Wallis (KW) test asks whether sample groups defined by a ",
            "metadata column differ significantly in their projection onto each PC. ",
            "A low p-value means that column explains variance captured by that PC."
          ),
          selectizeInput("s2_attr_cols", NULL,
                         choices = sm_cols, selected = a_def, multiple = TRUE,
                         options = list(placeholder = "Add biological attributes…")),

          tags$p(class = "fw-semibold small mb-1 mt-3", "Technical attributes"),
          .help_p(
            "Columns flagged as technical (e.g. plate number, run ID) are highlighted ",
            "in orange in the KW heatmap, making it easy to distinguish technical ",
            "from biological sources of variance."
          ),
          selectizeInput("s2_tech_attrs", NULL,
                         choices = sm_cols, selected = t_def, multiple = TRUE,
                         options = list(placeholder = "Add technical attributes…")),
          tags$hr(class = "my-3"),

          # ── ComBat configuration ──────────────────────────────────────────
          tags$p(class = "fw-bold mb-2", "ComBat configuration"),
          selectInput("s2_batch_col", "Batch column",
                      choices = sm_cols, selected = b_def,
                      width = "260px"),
          tags$hr(class = "my-3"),

          # ── Input summary ─────────────────────────────────────────────────
          if (!is.null(rv$lcpms_ctrl))
            layout_columns(col_widths = c(4, 4, 4),
              val_card("ok", "Normalized matrix",
                sprintf("%s peptides × %s samples",
                        format(nrow(rv$lcpms_ctrl), big.mark = ","),
                        ncol(rv$lcpms_ctrl))),
              val_card(if (!is.null(rv$pval_mask)) "ok" else "warn",
                "edgeR_hits mask",
                if (!is.null(rv$pval_mask)) "available" else "not computed"),
              val_card(if (!is.null(rv$padj_mask)) "ok" else "warn",
                "beer_hits mask",
                if (!is.null(rv$padj_mask)) "available" else "not computed")
            )
          else val_card("miss", "No matrix found", "Return to Step 1."),

          tags$hr(class = "my-3"),

          # ── Sample exclusion ───────────────────────────────────────────────
          tags$div(class = "form-check form-switch mb-2",
            tags$input(type = "checkbox", class = "form-check-input",
                       id = "s2_excl_on", role = "switch"),
            tags$label(class = "form-check-label small fw-semibold",
                       `for` = "s2_excl_on",
                       "Exclude outlier samples from PCA")
          ),
          conditionalPanel(condition = "input.s2_excl_on",
            .help_p("Select a sample attribute to label each point in the PCA, ",
                    "then list the sample IDs to remove from all matrices before ",
                    "running PCA and ComBat. Exclusion is applied per run — ",
                    "samples excluded here are NOT removed from downstream steps."),
            layout_columns(col_widths = c(6, 6),
              selectInput("s2_excl_label_col", "Label points by",
                          choices = c("(none)" = "", sm_cols)),
              textInput("s2_excl_ids", "IDs to exclude (comma-separated)", "")
            )
          ),

          tags$div(class = "mt-2",
            actionButton("s2_explore_run",
                         list(icon("magnifying-glass-chart"), " Run PCA Exploration"),
                         class = "btn-qc"))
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

  s1_group_setup <- reactive({
    req(input$s1_group_col, rv$sample_metadata)
    sm  <- rv$sample_metadata
    list(sm   = sm,
         vals = sort(unique(as.character(sm[[input$s1_group_col]]))),
         cfg  = rv$s1_cfg)
  })

  output$s1_trt_ui <- renderUI({
    gs  <- s1_group_setup()
    det <- detect_group_vals(gs$sm, input$s1_group_col)
    selectizeInput("s1_trt_val", "Treatment",
                   choices  = gs$vals,
                   selected = gs$cfg$trt_val %||% det$trt,
                   multiple = TRUE,
                   options  = list(maxItems = 1, placeholder = "Select…"))
  })

  output$s1_beads_ui <- renderUI({
    gs <- s1_group_setup()
    selectizeInput("s1_beads_val", "Beads",
                   choices  = gs$vals,
                   selected = if (nzchar(gs$cfg$beads_val %||% "")) gs$cfg$beads_val else NULL,
                   multiple = TRUE,
                   options  = list(maxItems = 1, placeholder = "None (optional)"))
  })

  output$s1_negctrl_ui <- renderUI({
    gs <- s1_group_setup()
    selectInput("s1_negctrl_val", "Negative control",
                choices  = c("None" = "", gs$vals),
                selected = gs$cfg$negctrl_val %||% "")
  })

  output$s1_negctrl_filter_ui <- renderUI({
    val <- input$s1_negctrl_val %||% ""
    cfg <- rv$s1_cfg
    if (!nzchar(val)) {
      return(tagList(
        div(class = "alert alert-secondary small py-2 mb-2",
            icon("ban"),
            " Negative control set to 'None' — negative control filtering is disabled."),
        tags$hr(class = "my-3")
      ))
    }
    tagList(
      tags$p(class = "text-muted small mb-2",
             "Peptides with CPM below the threshold in negative control samples ",
             "are removed as insufficiently represented."),
      layout_columns(col_widths = c(4, 8),
        numericInput("s1_ctrl_thresh", "Min CPM threshold",
                     value = cfg$ctrl_thresh %||% 1, min = 0, step = 0.5,
                     width = "180px"),
        tags$div()
      ),
      tags$hr(class = "my-3")
    )
  })

  output$s1_beads_filter_ui <- renderUI({
    beads_val <- input$s1_beads_val %||% ""
    cfg       <- rv$s1_cfg
    has_edger <- !is.null(rv$edger_hits_mat)

    if (!nzchar(beads_val)) {
      return(div(class = "alert alert-secondary small py-2 mb-2",
                 icon("ban"),
                 " Beads set to 'None' — beads filtering is disabled. ",
                 "Beads columns will be excluded from normalization matrices."))
    }
    if (has_edger) {
      mask_assay_nm <- if (identical(rv$rds_model_type, "mcmc")) "beer_hits" else "edgeR_hits"
      return(tagList(
        div(class = "alert alert-info small py-2 mb-2",
            icon("circle-check"),
            sprintf(" %s mask loaded (%s peptides × %s samples) — Poisson test disabled.",
                    mask_assay_nm,
                    format(nrow(rv$edger_hits_mat), big.mark=","),
                    format(ncol(rv$edger_hits_mat), big.mark=","))),
        layout_columns(col_widths = c(6, 6),
          checkboxInput("s1_apply_mask", "Apply mask to z-scores (Step 3)",
                        value = cfg$apply_mask %||% FALSE),
          tags$div()
        )
      ))
    }
    tagList(
      tags$p(class = "text-muted small mb-2",
             "One-sided Poisson test (H₁: count > beads mean) per treatment cell."),
      layout_columns(col_widths = c(4, 4, 4),
        numericInput("s1_pval_thresh", "p-value threshold",
                     value = cfg$pval_thresh %||% 0.05,
                     min = 0.001, max = 0.5, step = 0.005),
        selectInput("s1_use_padj", "BH correction",
          choices  = c("Yes — adjusted p-values" = "yes",
                       "No  — raw p-values"      = "no"),
          selected = if (isTRUE(cfg$use_padj)) "yes" else "no"
        ),
        tags$div()
      ),
      layout_columns(col_widths = c(6, 6),
        checkboxInput("s1_apply_mask", "Apply mask to z-scores (Step 3)",
                      value = cfg$apply_mask %||% FALSE),
        tags$div()
      )
    )
  })

  observeEvent(input$step1_run, {
    req(rv$step0_done, input$s1_group_col, input$s1_trt_val)
    rv$s1_res <- withProgress(message = "Running normalization…", {
      tryCatch({
        sm        <- rv$sample_metadata
        raw       <- rv$raw_counts

        if (!is.null(sm) && !all(rownames(sm) %in% colnames(raw))) {
          bad <- head(setdiff(rownames(sm), colnames(raw)), 5)
          stop(sprintf(
            "Sample metadata row names do not match count matrix column names. ",
            "Example mismatches: %s. ",
            "Check the uploaded metadata file or return to Step 0.",
            paste(bad, collapse = ", ")
          ))
        }
        grp_col      <- input$s1_group_col
        trt_val      <- input$s1_trt_val
        beads_val    <- input$s1_beads_val %||% ""
        has_beads    <- nzchar(beads_val)
        negctrl_val  <- input$s1_negctrl_val %||% ""
        has_negctrl  <- nzchar(negctrl_val)
        rep_col      <- input$s1_rep_col
        ctrl_thr     <- if (has_negctrl) (input$s1_ctrl_thresh %||% 1) else 0
        norm_method  <- input$s1_norm_method %||% "cpm"
        pval_thr     <- input$s1_pval_thresh %||% 0.05
        has_edger    <- !is.null(rv$edger_hits_mat)
        var_method   <- input$s1_var_method   %||% "none"
        sd_lo        <- input$s1_sd_lo  %||% 0
        sd_hi        <- input$s1_sd_hi  %||% 100
        sd_min       <- input$s1_sd_min %||% 0.5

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

        # 2. CPM / logCPM (edgeR)
        setProgress(0.25, detail = "Computing CPMs…")
        cpms  <- edgeR::cpm(raw)
        lcpms <- edgeR::cpm(raw, log = TRUE)

        # 3. Negative control filtering (optional)
        setProgress(0.35, detail = "Negative control filter…")
        if (has_negctrl) {
          negctrl_idx <- which(as.character(sm[[grp_col]]) == negctrl_val)
          if (length(negctrl_idx) == 0)
            stop("No negative control samples found. Check group column and NC value.")
          pept_keep <- rowSums(cpms[, negctrl_idx, drop=FALSE] > ctrl_thr) > 0
        } else {
          pept_keep <- rep(TRUE, nrow(cpms))
        }
        cpms_f  <- cpms[pept_keep,  , drop=FALSE]
        lcpms_f <- lcpms[pept_keep, , drop=FALSE]
        pept_f  <- rv$peptide_metadata[pept_keep, , drop=FALSE]
        n_after_nc <- sum(pept_keep)

        # 3b. Variance filtering (on TRT columns of the normalized matrix)
        setProgress(0.45, detail = "Variance filter…")
        trt_idx_pre <- as.character(sm[[grp_col]]) == trt_val
        norm_f_pre  <- if (norm_method == "lcpm") lcpms_f else cpms_f
        sd_vec      <- rowSds(norm_f_pre[, trt_idx_pre, drop=FALSE])
        sd_keep <- switch(var_method,
          interval = {
            lo <- quantile(sd_vec, sd_lo / 100, na.rm = TRUE)
            hi <- quantile(sd_vec, sd_hi / 100, na.rm = TRUE)
            sd_vec >= lo & sd_vec <= hi
          },
          sd_min = sd_vec >= sd_min,
          rep(TRUE, length(sd_vec))
        )
        sd_keep[is.na(sd_keep)] <- FALSE
        cpms_f  <- cpms_f[sd_keep,  , drop=FALSE]
        lcpms_f <- lcpms_f[sd_keep, , drop=FALSE]
        pept_f  <- pept_f[sd_keep,  , drop=FALSE]
        n_after_sd <- sum(sd_keep)

        # 4. Split by group
        # When edgeR_hits provides the mask and beads were left as "None",
        # auto-detect beads for z-score background (mask itself comes from edgeR_hits).
        if (has_edger && !has_beads) {
          det <- detect_group_vals(sm, grp_col)
          if (!is.null(det$beads) && nzchar(det$beads)) {
            beads_val <- det$beads
            has_beads <- TRUE
          }
        }
        trt_idx   <- as.character(sm[[grp_col]]) == trt_val
        beads_idx <- if (has_beads) as.character(sm[[grp_col]]) == beads_val
                     else rep(FALSE, nrow(sm))
        cpms_trt   <- cpms_f[, trt_idx,   drop=FALSE]
        cpms_beads <- cpms_f[, beads_idx, drop=FALSE]
        # Downstream normalized matrix: TRT only when beads = "None"
        keep_cols  <- if (has_beads) (trt_idx | beads_idx) else trt_idx
        norm_f     <- if (norm_method == "lcpm") lcpms_f[, keep_cols, drop=FALSE]
                      else                       cpms_f[,  keep_cols, drop=FALSE]
        lcpms_trt   <- if (norm_method == "lcpm") lcpms_f[, trt_idx,   drop=FALSE]
                       else                       cpms_f[,  trt_idx,   drop=FALSE]
        lcpms_beads <- if (norm_method == "lcpm") lcpms_f[, beads_idx, drop=FALSE]
                       else                       cpms_f[,  beads_idx, drop=FALSE]

        # 5. Beads mask: edgeR_hits or Poisson test
        setProgress(0.60, detail = "Beads mask…")
        pval_mask <- padj_mask <- pval_stats <- NULL
        if (has_edger) {
          # Align edgeR_hits to filtered peptides × TRT samples
          ehits <- rv$edger_hits_mat
          pep_ok  <- intersect(rownames(cpms_trt), rownames(ehits))
          samp_ok <- intersect(colnames(cpms_trt), colnames(ehits))
          if (length(pep_ok) > 0 && length(samp_ok) > 0) {
            pval_mask <- ehits[pep_ok, samp_ok, drop=FALSE]
            pval_stats <- list(
              mode     = "edger_hits",
              pct      = round(mean(pval_mask, na.rm=TRUE) * 100, 1)
            )
          }
          # Also align beer_hits as padj_mask if available
          bhits <- rv$beer_hits_mat
          if (!is.null(bhits)) {
            bp_ok   <- intersect(rownames(cpms_trt), rownames(bhits))
            bs_ok   <- intersect(colnames(cpms_trt), colnames(bhits))
            if (length(bp_ok) > 0 && length(bs_ok) > 0)
              padj_mask <- bhits[bp_ok, bs_ok, drop=FALSE]
          }
        } else if (ncol(cpms_beads) > 0) {
          lambda    <- rowMeans(cpms_beads)
          pvals_pos <- matrix(NA_real_, nrow(cpms_trt), ncol(cpms_trt),
                              dimnames = list(rownames(cpms_trt), colnames(cpms_trt)))
          for (j in seq_len(ncol(cpms_trt)))
            pvals_pos[, j] <- ppois(cpms_trt[, j] - 1, lambda = lambda,
                                    lower.tail = FALSE)
          padj_pos  <- apply(pvals_pos, 2, p.adjust, method = "BH")
          pval_mask <- pvals_pos <= pval_thr
          if (identical(input$s1_use_padj, "yes"))
            padj_mask <- padj_pos <= pval_thr
          pval_stats <- list(
            mode     = "poisson",
            pval_pct = round(mean(pval_mask, na.rm=TRUE) * 100, 1),
            padj_pct = if (!is.null(padj_mask))
              round(mean(padj_mask, na.rm=TRUE) * 100, 1) else NA_real_
          )
        }

        setProgress(1, detail = "Done.")
        group_counts <- sort(table(as.character(sm[[grp_col]])), decreasing = TRUE)
        list(ok=TRUE, sm=sm, norm_method=norm_method, lcpms_ctrl=norm_f,
             lcpms_trt=lcpms_trt, lcpms_beads=lcpms_beads,
             cpms_trt=cpms_trt, pept_f=pept_f,
             pval_mask=pval_mask, padj_mask=padj_mask, bb_zero_mask=NULL,
             n_raw=nrow(rv$raw_counts), n_after_nc=n_after_nc, n_after_sd=n_after_sd,
             n_trt=n_trt_coll, n_beads=sum(beads_idx), pval_stats=pval_stats,
             group_counts=group_counts)
      }, error = function(e) list(ok=FALSE, error=conditionMessage(e)))
    })
  })

  output$step1_results_ui <- renderUI({
    res <- rv$s1_res
    if (is.null(res)) return(NULL)
    if (!res$ok)
      return(.err_alert(res$error, "mt-3"))

    lbl <- if (isTRUE(res$norm_method == "lcpm")) "logCPM" else "CPM"

    beads_method_lbl <- if (is.null(res$pval_stats)) {
      "Not computed"
    } else if (res$pval_stats$mode == "edger_hits") {
      switch(rv$rds_model_type,
        mcmc  = "BEER (MCMC)",
        edger = "BEER (edgeR)",
        "edgeR hits mask"   # fallback when method = None
      )
    } else {
      "One-sided Poisson test"
    }

    beads_detail <- if (is.null(res$pval_stats)) {
      "—"
    } else if (res$pval_stats$mode == "edger_hits") {
      sprintf("%.1f%% of TRT cells enriched", res$pval_stats$pct)
    } else {
      padj_str <- if (!is.na(res$pval_stats$padj_pct))
        sprintf("  •  BH-adj: %.1f%%", res$pval_stats$padj_pct) else ""
      sprintf("enriched: %.1f%%%s", res$pval_stats$pval_pct, padj_str)
    }

    tagList(
      tags$hr(),
      tags$h6(sprintf("Normalization: Heteroscedasticity — %s, TRT samples", lbl),
              class="fw-semibold mt-3 mb-1"),
      tags$p(class="text-muted small mb-2",
             "Each point is one peptide; color encodes local density."),
      plotOutput("s1_hetero_plot", height="480px"),
      tags$hr(class = "my-3"),
      layout_columns(col_widths = c(4, 4, 4),
        val_card("ok", "Normalized matrix",
                 sprintf("%s peptides × %s TRT samples",
                         format(res$n_after_sd, big.mark = ","), res$n_trt)),
        val_card(if (!is.null(res$pval_mask)) "ok" else "warn",
                 "edgeR_hits mask",
                 if (!is.null(res$pval_mask))
                   sprintf("%.1f%% of TRT cells enriched", res$pval_stats$pct)
                 else "Not available"),
        val_card(if (!is.null(res$padj_mask)) "ok" else "warn",
                 "beer_hits mask",
                 if (!is.null(res$padj_mask))
                   sprintf("%.1f%% of TRT cells enriched",
                           round(mean(res$padj_mask, na.rm=TRUE)*100, 1))
                 else "Not available")
      ),
      div(class="d-flex justify-content-end mt-3", uiOutput("step1_next_btn"))
    )
  })

  output$s1_hetero_plot <- renderPlot({
    res  <- rv$s1_res; req(isTRUE(res$ok))
    lm   <- res$lcpms_trt
    lbl  <- if (isTRUE(res$norm_method == "lcpm")) "logCPM" else "CPM"
    df   <- tibble(means = rowMeans(lm), sd = rowSds(lm))
    ggplot(df, aes(x=means, y=sd)) +
      geom_hex(bins = 80) +
      scale_fill_viridis_c(trans = "sqrt", name = "Count") +
      guides(fill = guide_colorbar(barheight = unit(80, "pt"), barwidth = unit(8, "pt"))) +
      labs(x=sprintf("Mean %s", lbl), y=sprintf("SD %s", lbl),
           title=sprintf("Mean-SD relationship — %s, TRT samples", lbl)) +
      theme_classic(base_size=13)
  }, res=150)

  output$step1_next_btn <- renderUI({
    if (isTRUE(rv$s1_res$ok))
      actionButton("step1_next","Save", class="btn-qc")
    else
      tags$button("Save", class="btn btn-secondary", disabled=NA)
  })

  observeEvent(input$step1_next, {
    req(isTRUE(rv$s1_res$ok))
    rv$s1_cfg <- list(
      group_col       = input$s1_group_col,
      trt_val         = input$s1_trt_val,
      beads_val       = input$s1_beads_val %||% "",
      negctrl_val     = input$s1_negctrl_val %||% "",
      rep_col         = input$s1_rep_col,
      collapse        = input$s1_collapse,
      collapse_method = input$s1_collapse_method,
      norm_method     = input$s1_norm_method %||% "cpm",
      ctrl_thresh     = input$s1_ctrl_thresh %||% 1,
      pval_thresh     = input$s1_pval_thresh %||% 0.05,
      use_padj        = identical(input$s1_use_padj, "yes"),
      apply_mask      = isTRUE(input$s1_apply_mask),
      var_method      = input$s1_var_method  %||% "none",
      sd_lo           = input$s1_sd_lo  %||% 0,
      sd_hi           = input$s1_sd_hi  %||% 100,
      sd_min          = input$s1_sd_min %||% 0.5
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
    rv$bb_zero_mask  <- res$bb_zero_mask
    rv$step1_done    <- TRUE
    session$sendCustomMessage("scrollToSection", "qc-step2")
  })

  # ── Step 2 server ────────────────────────────────────────────────────────────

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
        lbl_col  <- if (isTRUE(input$s2_excl_on)) input$s2_excl_label_col else NULL

        # Apply sample exclusions when toggled on; also subset masks to match.
        # Exclusion IDs are matched against values of the label column (what is
        # displayed on the PCA points), so the user can type exactly what they see.
        pval_mask <- rv$pval_mask
        padj_mask <- rv$padj_mask
        if (isTRUE(input$s2_excl_on) && nchar(trimws(input$s2_excl_ids)) > 0) {
          excl     <- trimws(strsplit(input$s2_excl_ids, ",")[[1]])
          excl     <- excl[nchar(excl) > 0]
          .excl_keep <- function(mat) {
            if (nchar(lbl_col %||% "") > 0 && lbl_col %in% names(sm)) {
              lbls <- as.character(sm[colnames(mat), lbl_col])
              colnames(mat)[!lbls %in% excl]
            } else {
              setdiff(colnames(mat), excl)
            }
          }
          keep_all <- .excl_keep(mat_all)
          keep_trt <- .excl_keep(mat_trt)
          mat_all  <- mat_all[, keep_all, drop = FALSE]
          mat_trt  <- mat_trt[, keep_trt, drop = FALSE]
          if (!is.null(pval_mask)) pval_mask <- pval_mask[, keep_trt, drop = FALSE]
          if (!is.null(padj_mask)) padj_mask <- padj_mask[, keep_trt, drop = FALSE]
        }

        meta_all <- sm[colnames(mat_all), , drop = FALSE]
        meta_trt <- sm[colnames(mat_trt), , drop = FALSE]

        all_attrs <- union(attrs, tech)  # technical-only cols also get KW tested

        # 1. All samples — lcpms_ctrl
        setProgress(0.15, detail = "PCA: all samples…")
        pca_all <- run_pca_kw(mat_all, meta_all, all_attrs, n_pcs)

        # 2. TRT pval-masked
        pca_pval <- NULL
        pval_pct <- NULL
        if (!is.null(pval_mask)) {
          setProgress(0.40, detail = "PCA: p-val masked…")
          lm_pval  <- ifelse(pval_mask, mat_trt, 0)
          lm_pval  <- lm_pval[rowSums(lm_pval != 0) > 0, , drop = FALSE]
          pval_pct <- round(mean(pval_mask, na.rm = TRUE) * 100, 1)
          pca_pval <- run_pca_kw(lm_pval, meta_trt, all_attrs, n_pcs)
        }

        # 3. TRT padj-masked
        pca_padj <- NULL
        padj_pct <- NULL
        if (!is.null(padj_mask)) {
          setProgress(0.65, detail = "PCA: padj masked…")
          lm_padj  <- ifelse(padj_mask, mat_trt, 0)
          lm_padj  <- lm_padj[rowSums(lm_padj != 0) > 0, , drop = FALSE]
          padj_pct <- round(mean(padj_mask, na.rm = TRUE) * 100, 1)
          pca_padj <- run_pca_kw(lm_padj, meta_trt, all_attrs, n_pcs)
        }

        setProgress(1, detail = "Done.")
        list(ok = TRUE,
             pca_all  = pca_all,  pca_pval = pca_pval,  pca_padj = pca_padj,
             meta_all = meta_all, meta_trt = meta_trt,
             tech_attrs = tech, color_col = col_col, shape_col = shp_col,
             label_col = lbl_col,
             pval_pct = pval_pct, padj_pct = padj_pct)
      }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    })
  })

  output$step2_explore_ui <- renderUI({
    res <- rv$s2_explore_res
    if (is.null(res)) return(NULL)
    if (!isTRUE(res$ok))
      return(.err_alert(res$error, "mt-3"))

    tabs <- list(
      tabPanel("Normalized",
               tags$p(class = "text-muted small mt-2 mb-0", "All samples after normalization."),
               tags$div(class = "mt-3",
                 layout_columns(col_widths = c(6, 6),
                   plotOutput("s2_e_scatter_all", height = "450px"),
                   plotOutput("s2_e_kw_all",      height = "450px"))))
    )
    if (!is.null(res$pca_pval))
      tabs[[length(tabs) + 1]] <- tabPanel(
        sprintf("TRT — edgeR_hits (%.1f%%)", res$pval_pct),
        tags$div(class = "mt-3",
          layout_columns(col_widths = c(6, 6),
            plotOutput("s2_e_scatter_pval", height = "450px"),
            plotOutput("s2_e_kw_pval",      height = "450px"))))
    if (!is.null(res$pca_padj))
      tabs[[length(tabs) + 1]] <- tabPanel(
        sprintf("TRT — beer_hits (%.1f%%)", res$padj_pct),
        tags$div(class = "mt-3",
          layout_columns(col_widths = c(6, 6),
            plotOutput("s2_e_scatter_padj", height = "450px"),
            plotOutput("s2_e_kw_padj",      height = "450px"))))

    tagList(
      tags$hr(),
      tags$h6("PCA Exploration Results", class = "fw-semibold mt-3 mb-2"),
      tags$p(class = "text-muted small mb-2",
             "Left: scatter (PC1 vs PC2). Right: Kruskal-Wallis -log10(p) per PC."),
      do.call(tabsetPanel, tabs),
      div(class = "d-flex justify-content-end mt-3", uiOutput("step2_next_btn"))
    )
  })

  output$s2_e_scatter_all <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok))
    pca_scatter_flex(res$pca_all, res$meta_all, res$color_col, res$shape_col,
                     "All samples — Normalized", label_col = res$label_col)
  }, res = 130)

  output$s2_e_kw_all <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok))
    ComplexHeatmap::draw(
      make_kw_heatmap(res$pca_all$pval_mat, res$tech_attrs,
                      "KW — All samples", pct_var = res$pca_all$pct_var))
  }, res = 130)

  output$s2_e_scatter_pval <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_pval))
    pca_scatter_flex(res$pca_pval, res$meta_trt, res$color_col, res$shape_col,
                     sprintf("TRT — edgeR_hits (%.1f%%)", res$pval_pct),
                     label_col = res$label_col)
  }, res = 130)

  output$s2_e_kw_pval <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_pval))
    ComplexHeatmap::draw(
      make_kw_heatmap(res$pca_pval$pval_mat, res$tech_attrs,
                      "KW — TRT (edgeR_hits)", pct_var = res$pca_pval$pct_var))
  }, res = 130)

  output$s2_e_scatter_padj <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_padj))
    pca_scatter_flex(res$pca_padj, res$meta_trt, res$color_col, res$shape_col,
                     sprintf("TRT — beer_hits (%.1f%%)", res$padj_pct),
                     label_col = res$label_col)
  }, res = 130)

  output$s2_e_kw_padj <- renderPlot({
    res <- rv$s2_explore_res; req(isTRUE(res$ok), !is.null(res$pca_padj))
    ComplexHeatmap::draw(
      make_kw_heatmap(res$pca_padj$pval_mat, res$tech_attrs,
                      "KW — TRT (beer_hits)", pct_var = res$pca_padj$pct_var))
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
                   class = "btn-outline-qc"),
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

        # Apply sample exclusions (same toggle as in PCA exploration); subset masks too.
        # Exclusion IDs are matched against the label column values — same as PCA explore.
        pval_mask <- rv$pval_mask
        padj_mask <- rv$padj_mask
        lbl_col   <- if (isTRUE(input$s2_excl_on)) input$s2_excl_label_col else NULL
        if (isTRUE(input$s2_excl_on) && nchar(trimws(input$s2_excl_ids)) > 0) {
          excl     <- trimws(strsplit(input$s2_excl_ids, ",")[[1]])
          excl     <- excl[nchar(excl) > 0]
          .excl_keep <- function(mat) {
            if (nchar(lbl_col %||% "") > 0 && lbl_col %in% names(sm)) {
              lbls <- as.character(sm[colnames(mat), lbl_col])
              colnames(mat)[!lbls %in% excl]
            } else {
              setdiff(colnames(mat), excl)
            }
          }
          keep_all <- .excl_keep(mat_all)
          keep_trt <- .excl_keep(mat_trt)
          mat_all  <- mat_all[, keep_all, drop = FALSE]
          mat_trt  <- mat_trt[, keep_trt, drop = FALSE]
          if (!is.null(pval_mask)) pval_mask <- pval_mask[, keep_trt, drop = FALSE]
          if (!is.null(padj_mask)) padj_mask <- padj_mask[, keep_trt, drop = FALSE]
        }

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

        all_attrs <- union(attrs, tech)  # technical-only cols also get KW tested

        setProgress(0.1, detail = "PCA all — before…")
        pca_all_pre  <- run_pca_kw(mat_all, meta_all, all_attrs, n_pcs)
        setProgress(0.25, detail = "ComBat — all samples…")
        cb_all       <- sva::ComBat(dat = mat_all, batch = batch_all)
        setProgress(0.35, detail = "PCA all — after…")
        pca_all_post <- run_pca_kw(cb_all, meta_all, all_attrs, n_pcs)

        # ── p-val masked TRT ─────────────────────────────────────────────────
        pval <- NULL
        if (!is.null(pval_mask)) {
          setProgress(0.45, detail = "PCA pval — before…")
          lm_pv     <- ifelse(pval_mask, mat_trt, 0)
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
            pre_pv   <- run_pca_kw(lm_pv, meta_trt, all_attrs, n_pcs)
            setProgress(0.55, detail = "ComBat — pval…")
            cb_pv    <- sva::ComBat(dat = lm_pv, batch = b_trt)
            post_pv  <- run_pca_kw(cb_pv, meta_trt, all_attrs, n_pcs)
            pval     <- list(pre = pre_pv, post = post_pv,
                             mat = cb_pv, meta = meta_trt)
          }
        }

        # ── padj masked TRT ──────────────────────────────────────────────────
        padj <- NULL
        if (!is.null(padj_mask)) {
          setProgress(0.65, detail = "PCA padj — before…")
          lm_pa    <- ifelse(padj_mask, mat_trt, 0)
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
            pre_pa   <- run_pca_kw(lm_pa, meta_trt, all_attrs, n_pcs)
            setProgress(0.80, detail = "ComBat — padj…")
            cb_pa    <- sva::ComBat(dat = lm_pa, batch = b_trt)
            post_pa  <- run_pca_kw(cb_pa, meta_trt, all_attrs, n_pcs)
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
      return(.err_alert(res$error, "mt-3"))

    tabs <- Filter(Negate(is.null), list(
      tabPanel("All samples",
               tags$div(class = "mt-3",
                 layout_columns(col_widths = c(6, 6),
                   plotOutput("s2_c_sp_all_post",  height = "450px"),
                   plotOutput("s2_c_kw_all_post",  height = "450px")))),
      if (!is.null(res$pval))
        tabPanel("TRT — edgeR_hits",
                 tags$div(class = "mt-3",
                   layout_columns(col_widths = c(6, 6),
                     plotOutput("s2_c_sp_pval_post", height = "450px"),
                     plotOutput("s2_c_kw_pval_post", height = "450px")))),
      if (!is.null(res$padj))
        tabPanel("TRT — beer_hits",
                 tags$div(class = "mt-3",
                   layout_columns(col_widths = c(6, 6),
                     plotOutput("s2_c_sp_padj_post", height = "450px"),
                     plotOutput("s2_c_kw_padj_post", height = "450px"))))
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
      tags$h6("PCA — After ComBat", class = "fw-semibold mt-3 mb-2"),
      tags$p(class = "text-muted small mb-2",
             "Left: scatter (PC1 vs PC2). Right: Kruskal-Wallis -log10(p) per PC."),
      do.call(tabsetPanel, c(list(id = "s2_combat_outer_tab"), tabs)),
      tags$hr(class = "mt-4 mb-2"),
      tags$p(class = "text-muted small mb-1",
             "Clicking the button below passes the batch-corrected TRT counts to Step 3."),
      div(class = "d-flex justify-content-end",
          actionButton("step2_next_combat",
                       list(icon("circle-check"), " Save"),
                       class = "btn-qc"))
    )
  })

  # ── ComBat plot renders ───────────────────────────────────────────────────────

  local({
    make_sp <- function(id, get_pca, get_meta)
      output[[id]] <- renderPlot({
        res <- rv$s2_combat_res; req(isTRUE(res$ok))
        pca_scatter_flex(get_pca(res), get_meta(res), res$color_col, res$shape_col,
                         "", pastel = TRUE)
      }, res = 130)

    make_kw <- function(id, get_pca, get_meta, title)
      output[[id]] <- renderPlot({
        res <- rv$s2_combat_res; req(isTRUE(res$ok))
        pca_res <- get_pca(res)
        ttl <- if (is.function(title)) title() else title
        ComplexHeatmap::draw(
          make_kw_heatmap(pca_res$pval_mat, res$tech_attrs, ttl,
                          pct_var = pca_res$pct_var))
      }, res = 130)

    make_sp("s2_c_sp_all_pre",   function(r) r$all_pre,                              function(r) r$meta_all)
    make_sp("s2_c_sp_all_post",  function(r) r$all_post,                             function(r) r$meta_all)
    make_sp("s2_c_sp_pval_pre",  function(r) { req(!is.null(r$pval)); r$pval$pre  }, function(r) r$pval$meta)
    make_sp("s2_c_sp_pval_post", function(r) { req(!is.null(r$pval)); r$pval$post }, function(r) r$pval$meta)
    make_sp("s2_c_sp_padj_pre",  function(r) { req(!is.null(r$padj)); r$padj$pre  }, function(r) r$padj$meta)
    make_sp("s2_c_sp_padj_post", function(r) { req(!is.null(r$padj)); r$padj$post }, function(r) r$padj$meta)

    make_kw("s2_c_kw_all_pre",   function(r) r$all_pre,                              NULL, "KW — All (before)")
    make_kw("s2_c_kw_all_post",  function(r) r$all_post,                             NULL, "KW — All (after)")
    make_kw("s2_c_kw_pval_pre",  function(r) { req(!is.null(r$pval)); r$pval$pre  }, NULL, "KW — edgeR_hits (before)")
    make_kw("s2_c_kw_pval_post", function(r) { req(!is.null(r$pval)); r$pval$post }, NULL, "KW — edgeR_hits (after)")
    make_kw("s2_c_kw_padj_pre",  function(r) { req(!is.null(r$padj)); r$padj$pre  }, NULL, "KW — beer_hits (before)")
    make_kw("s2_c_kw_padj_post", function(r) { req(!is.null(r$padj)); r$padj$post }, NULL, "KW — beer_hits (after)")
  })

  # ── ComBat 2×2 grid download ─────────────────────────────────────────────────
  output$s2_c_dl_grid <- downloadHandler(
    filename = function()
      paste0("combat_pca_grid_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      res      <- isolate(rv$s2_combat_res); req(isTRUE(res$ok))
      tab      <- isolate(input$s2_combat_outer_tab) %||% "all"
      mask_lbl <- .hits_mask_lbl(isolate(rv$rds_model_type), isolate(rv$edger_hits_mat))

      if (tab == "pval" && !is.null(res$pval)) {
        pca_pre  <- res$pval$pre;  pca_post <- res$pval$post;  meta <- res$pval$meta
        lbl_pre  <- sprintf("TRT (%s) — Before ComBat", mask_lbl)
        lbl_post <- sprintf("TRT (%s) — After ComBat",  mask_lbl)
        kw_pre   <- sprintf("KW — %s (before)", mask_lbl)
        kw_post  <- sprintf("KW — %s (after)",  mask_lbl)
      } else if (tab == "padj" && !is.null(res$padj)) {
        pca_pre  <- res$padj$pre; pca_post <- res$padj$post; meta <- res$padj$meta
        lbl_pre  <- "TRT (padj mask) — Before ComBat"
        lbl_post <- "TRT (padj mask) — After ComBat"
        kw_pre   <- "KW — padj mask (before)"
        kw_post  <- "KW — padj mask (after)"
      } else {
        pca_pre  <- res$all_pre;  pca_post <- res$all_post;  meta <- res$meta_all
        lbl_pre  <- "All samples — Before ComBat"
        lbl_post <- "All samples — After ComBat"
        kw_pre   <- "KW — Before ComBat"
        kw_post  <- "KW — After ComBat"
      }

      sp_pre  <- pca_scatter_flex(pca_pre,  meta, res$color_col, res$shape_col,
                                  lbl_pre,  pastel = TRUE)
      sp_post <- pca_scatter_flex(pca_post, meta, res$color_col, res$shape_col,
                                  lbl_post, pastel = TRUE)
      hm_pre  <- make_kw_heatmap(pca_pre$pval_mat,  res$tech_attrs, kw_pre,
                                  pct_var = pca_pre$pct_var)
      hm_post <- make_kw_heatmap(pca_post$pval_mat, res$tech_attrs, kw_post,
                                  pct_var = pca_post$pct_var)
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
      actionButton("step2_next", "Save", class = "btn-qc")
    else
      tags$button("Save", class = "btn btn-secondary", disabled = NA)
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
    session$sendCustomMessage("scrollToSection", "qc-step3")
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
    cfg     <- rv$s3_cfg
    s3b_cfg <- rv$s3b_filter_cfg %||% list()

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
      card_header(tags$span(icon("chart-line"), " Z-score"),
                  class = "bg-qc text-white"),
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
          # SD Floor — full width, no label
          numericInput("s3_sd_floor", NULL,
                       value = cfg$sd_floor %||% 0.5,
                       min = 0, max = 5, step = 0.1,
                       width = "100%"),
          tags$p(class = "text-muted small mb-3",
                 "SD Floor: beads SDs below this value are set to the floor to avoid ",
                 "inflating z-scores for near-zero-variance peptides."),
          # Filter 1 — Prevalence interval
          tags$div(class = "border rounded p-3 mb-3",
            tags$strong(class = "small",
                        "Filter 1 — Prevalence interval (% of reactive samples)"),
            tags$p(class = "text-muted small mt-1 mb-2",
                   "Discard peptides reactive in fewer than ", tags$em("min %"),
                   " or more than ", tags$em("max %"), " of samples. ",
                   "Default [0 %, 100 %] removes ubiquitous-background and never-reactive ",
                   "peptides."),
            layout_columns(col_widths = c(3, 3, 3, 3),
              selectInput("s3b_f1_matrix", "Target matrix",
                          choices = c("Z-score" = "zscore", "logCPM" = "lcpm"),
                          selected = s3b_cfg$f1_matrix %||% "zscore"),
              numericInput("s3b_f1_thresh",  "Reactivity threshold",
                           value = s3b_cfg$f1_thresh  %||% 0,  step = 0.5),
              numericInput("s3b_f1_min_pct", "Min % reactive",
                           value = s3b_cfg$f1_min_pct %||% 0,  min = 0, max = 100, step = 1),
              numericInput("s3b_f1_max_pct", "Max % reactive",
                           value = s3b_cfg$f1_max_pct %||% 100, min = 0, max = 100, step = 1)
            )
          ),
          # Filter 2 — Min samples
          tags$div(class = "border rounded p-3 mb-3",
            tags$strong(class = "small",
                        "Filter 2 — Minimum number of reactive samples"),
            tags$p(class = "text-muted small mt-1 mb-2",
                   "Keep only peptides reactive in at least N samples."),
            layout_columns(col_widths = c(4, 4, 4),
              selectInput("s3b_f2_matrix", "Target matrix",
                          choices = c("Z-score" = "zscore", "logCPM" = "lcpm"),
                          selected = s3b_cfg$f2_matrix %||% "zscore"),
              numericInput("s3b_f2_thresh",    "Reactivity threshold",
                           value = s3b_cfg$f2_thresh    %||% 0, step = 0.5),
              numericInput("s3b_f2_min_samps", "Min reactive samples (N)",
                           value = s3b_cfg$f2_min_samps %||% 1, min = 0, step = 1)
            )
          ),
          div(class = "d-flex justify-content-center mb-2",
              actionButton("step3_run", list(icon("play"), " Compute Z-scores"),
                           class = "btn-qc px-4"))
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

        # Apply BB zero-mask: cells not trusted by Poisson test → z-score set to 0
        bb_mask    <- rv$bb_zero_mask
        n_bb_zeroed <- 0L
        if (!is.null(bb_mask)) {
          shared_r    <- intersect(rownames(zscore), rownames(bb_mask))
          shared_c    <- intersect(colnames(zscore), colnames(bb_mask))
          sub_mask    <- bb_mask[shared_r, shared_c, drop = FALSE]
          zscore[shared_r, shared_c][sub_mask] <- 0
          n_bb_zeroed <- sum(sub_mask, na.rm = TRUE)
        }

        setProgress(0.8, detail = "Computing summary…")
        zs_vec <- as.vector(zscore)
        list(
          ok           = TRUE,
          zscore       = zscore,
          n_pepts      = nrow(zscore),
          n_samps      = ncol(zscore),
          zs_mean      = round(mean(zs_vec, na.rm = TRUE), 3),
          zs_median    = round(median(zs_vec, na.rm = TRUE), 3),
          zs_sd        = round(sd(zs_vec, na.rm = TRUE), 3),
          zs_min       = round(min(zs_vec, na.rm = TRUE), 2),
          zs_max       = round(max(zs_vec, na.rm = TRUE), 2),
          n_pos2       = sum(zs_vec > 2,  na.rm = TRUE),
          n_pos3       = sum(zs_vec > 3,  na.rm = TRUE),
          sd_floor     = sd_floor,
          used_combat  = !is.null(rv$lcpms_for_zs),
          n_bb_zeroed  = n_bb_zeroed,
          bb_applied   = !is.null(bb_mask)
        )
      }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    })
  })

  output$step3_results_ui <- renderUI({
    res <- rv$s3_res
    if (is.null(res)) return(NULL)
    if (!isTRUE(res$ok))
      return(.err_alert(res$error, "mt-3"))

    pct_pos2   <- round(res$n_pos2 / (res$n_pepts * res$n_samps) * 100, 1)
    pct_pos3   <- round(res$n_pos3 / (res$n_pepts * res$n_samps) * 100, 1)
    has_edger  <- !is.null(rv$pval_mask)
    has_beer   <- !is.null(rv$padj_mask)

    n_cols <- 1L + as.integer(has_edger) + as.integer(has_beer)
    col_w  <- switch(as.character(n_cols),
      "3" = c(4L, 4L, 4L),
      "2" = c(6L, 6L),
      c(12L))

    # Column header labels
    hdr_labels <- "Z-score"
    if (has_edger) hdr_labels <- c(hdr_labels, "Z-score + edgeR_hits")
    if (has_beer)  hdr_labels <- c(hdr_labels, "Z-score + beer_hits")
    hdrs <- lapply(hdr_labels, function(lbl)
      tags$div(class = "fw-semibold small text-center mb-1", lbl))

    # Z-score grid row
    zs_plots <- list(plotOutput("s3_grid_zs_norm",  height = "220px"))
    if (has_edger) zs_plots <- c(zs_plots, list(plotOutput("s3_grid_zs_edger", height = "220px")))
    if (has_beer)  zs_plots <- c(zs_plots, list(plotOutput("s3_grid_zs_beer",  height = "220px")))

    # Coverage grid row
    cv_plots <- list(plotOutput("s3_grid_cov_norm",  height = "220px"))
    if (has_edger) cv_plots <- c(cv_plots, list(plotOutput("s3_grid_cov_edger", height = "220px")))
    if (has_beer)  cv_plots <- c(cv_plots, list(plotOutput("s3_grid_cov_beer",  height = "220px")))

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
      if (isTRUE(res$bb_applied)) {
        n_total <- res$n_pepts * res$n_samps
        val_card("ok", "Below-beads zero-replace (applied to z-scores)",
                 sprintf("%s cells set to 0  (%.1f%% of matrix)",
                         format(res$n_bb_zeroed, big.mark = ","),
                         round(res$n_bb_zeroed / n_total * 100, 1)))
      },
      uiOutput("s3b_filter_stats_ui"),
      tags$hr(class = "my-3"),
      # 3×2 grid: columns = Norm | +edgeR_hits | +beer_hits, rows = Z-score | Coverage
      tags$h6("Z-score & Coverage by mask", class = "fw-semibold mb-2"),
      do.call(layout_columns, c(list(col_widths = col_w), hdrs)),
      tags$p(class = "fw-semibold small text-muted mb-1", "Z-score"),
      do.call(layout_columns, c(list(col_widths = col_w), zs_plots)),
      tags$p(class = "fw-semibold small text-muted mt-2 mb-1", "Coverage"),
      do.call(layout_columns, c(list(col_widths = col_w), cv_plots)),
      div(class = "d-flex justify-content-end mt-3",
          uiOutput("step3_next_btn"))
    )
  })

  output$s3_dist_plot <- renderPlot({
    res <- rv$s3_res; req(isTRUE(res$ok))
    print(.s3_dist_build_plot(as.vector(res$zscore), res$sd_floor,
                              "Distribution of z-scores"))
  }, res = 130)

  .s3_dist_build_plot <- function(zs_vec, sd_floor = NULL, title = NULL, subtitle_extra = NULL) {
    df <- data.frame(z = zs_vec[is.finite(zs_vec)])
    subtitle <- if (!is.null(subtitle_extra)) subtitle_extra
                else sprintf("%s values", format(nrow(df), big.mark = ","))
    ggplot(df, aes(x = z)) +
      geom_density(fill = "#2c7bb6", alpha = 0.35, color = "#2c7bb6") +
      labs(x = "Z-score", y = "Density", title = title, subtitle = subtitle) +
      theme_classic(base_size = 12)
  }

  .s3_dist_masked_build_plot <- function(zm, applied) {
    zs  <- as.vector(zm)
    df  <- data.frame(z = zs[is.finite(zs)])
    subtitle <- if (applied == "none")
      sprintf("No mask applied  ·  %s values", format(nrow(df), big.mark = ","))
    else
      sprintf("%s mask applied  ·  %s values", applied, format(nrow(df), big.mark = ","))
    ggplot(df, aes(x = z)) +
      geom_density(fill = "#2c7bb6", alpha = 0.35, color = "#2c7bb6") +
      geom_vline(xintercept = c(0, 2, 3), linetype = "dashed",
                 color = c("#555555", "#e65100", "#c62828"), linewidth = 0.7) +
      annotate("text", x = 0.1, y = Inf, label = "z=0", vjust = 1.5,
               hjust = 0, size = 3, color = "#555555") +
      annotate("text", x = 2.1, y = Inf, label = "z=2", vjust = 1.5,
               hjust = 0, size = 3, color = "#e65100") +
      annotate("text", x = 3.1, y = Inf, label = "z=3", vjust = 1.5,
               hjust = 0, size = 3, color = "#c62828") +
      labs(x = "Z-score", y = "Density",
           title = "Distribution of z-scores (current matrix)",
           subtitle = subtitle) +
      theme_classic(base_size = 12)
  }

  output$s3_dist_masked_plot <- renderPlot({
    req(isTRUE(rv$s3_res$ok))
    zm <- rv$zscore_mat %||% rv$s3_res$zscore; req(!is.null(zm))
    print(.s3_dist_masked_build_plot(zm, rv$zscore_mask_applied %||% "none"))
  }, res = 130)

  output$s3_dist_dl <- downloadHandler(
    filename = function()
      paste0("zscore_dist_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      res <- rv$s3_res; req(isTRUE(res$ok))
      p <- .s3_dist_build_plot(as.vector(res$zscore), res$sd_floor,
                               "Distribution of z-scores")
      ggsave(file, p, width = 8, height = 5, dpi = 180)
    }
  )

  output$s3_dist_masked_dl <- downloadHandler(
    filename = function()
      paste0("zscore_dist_masked_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      req(isTRUE(rv$s3_res$ok))
      zm <- rv$zscore_mat %||% rv$s3_res$zscore; req(!is.null(zm))
      p <- .s3_dist_masked_build_plot(zm, rv$zscore_mask_applied %||% "none")
      ggsave(file, p, width = 8, height = 5, dpi = 180)
    }
  )

  # ── Below-beads analysis ─────────────────────────────────────────────────────
  # Shared helper: compute which peptides/samples have at least one trusted cell
  # with logCPM below the beads-only mean for that peptide.
  .s3_neg_prep <- function() {
    req(isTRUE(rv$s3_res$ok))
    lcpm_trt   <- rv$lcpms_f_trt;   req(!is.null(lcpm_trt))
    lcpm_beads <- rv$lcpms_f_beads; req(!is.null(lcpm_beads))
    beads_mean <- rowMeans(lcpm_beads, na.rm = TRUE)

    shared_r <- intersect(rownames(lcpm_trt), names(beads_mean))
    trt_sub  <- lcpm_trt[shared_r, , drop = FALSE]
    bm_sub   <- beads_mean[shared_r]

    # Matrix: TRUE where logCPM < beads mean for that peptide
    below <- sweep(trt_sub, 1, bm_sub, FUN = "<")

    # If a mask is currently applied, restrict "below" to trusted cells only
    zm <- rv$zscore_mat %||% rv$s3_res$zscore
    if (!is.null(zm)) {
      shared_c  <- intersect(colnames(trt_sub), colnames(zm))
      shared_rz <- intersect(shared_r, rownames(zm))
      # trusted = mask was not applied OR z-score != 0 after masking
      # Simpler: below AND z < 0 in the current matrix
      below[shared_rz, shared_c] <- below[shared_rz, shared_c] &
                                    (zm[shared_rz, shared_c] < 0)
    }

    pept_flag <- rowSums(below, na.rm = TRUE) > 0  # peptides with ≥1 below-beads cell
    samp_flag <- colSums(below, na.rm = TRUE) > 0  # samples  with ≥1 below-beads cell

    list(
      lcpm_trt   = trt_sub,
      below      = below,
      beads_mean = bm_sub,
      pept_flag  = pept_flag,
      samp_flag  = samp_flag,
      n_pept     = sum(pept_flag),
      n_samp     = sum(samp_flag),
      n_cells    = sum(below, na.rm = TRUE),
      n_pept_tot = nrow(trt_sub),
      n_samp_tot = ncol(trt_sub)
    )
  }

  output$s3_neg_stats_ui <- renderUI({
    req(isTRUE(rv$s3_res$ok), !is.null(rv$lcpms_f_trt), !is.null(rv$lcpms_f_beads))
    d <- tryCatch(.s3_neg_prep(), error = function(e) NULL)
    if (is.null(d)) return(NULL)
    layout_columns(col_widths = c(6, 6),
      val_card(if (d$n_pept > 0) "warn" else "ok",
               "Peptides with ≥1 NTRs",
               sprintf("%s / %s  (%.1f%%)", format(d$n_pept, big.mark = ","),
                       format(d$n_pept_tot, big.mark = ","),
                       100 * d$n_pept / max(d$n_pept_tot, 1))),
      val_card(if (d$n_samp > 0) "warn" else "ok",
               "Samples with ≥1 NTRs",
               sprintf("%s / %s  (%.1f%%)", format(d$n_samp, big.mark = ","),
                       format(d$n_samp_tot, big.mark = ","),
                       100 * d$n_samp / max(d$n_samp_tot, 1)))
    )
  })

  output$s3_neg_pept_plot <- renderPlot({
    req(isTRUE(rv$s3_res$ok), !is.null(rv$lcpms_f_trt), !is.null(rv$lcpms_f_beads))
    d <- tryCatch(.s3_neg_prep(), error = function(e) NULL)
    req(!is.null(d), d$n_pept > 0)
    pept_ids  <- names(d$pept_flag)[d$pept_flag]
    sub_mat   <- d$lcpm_trt[pept_ids, , drop = FALSE]
    sub_below <- d$below[pept_ids, , drop = FALSE]
    vals      <- sub_mat[sub_below & !is.na(sub_below)]
    vals      <- vals[is.finite(vals)]
    req(length(vals) > 1)
    bm  <- round(mean(d$beads_mean[pept_ids], na.rm = TRUE), 2)
    mn  <- round(mean(vals), 2)
    df  <- data.frame(lcpm = vals)
    ggplot(df, aes(x = lcpm)) +
      geom_density(fill = "#c0392b", alpha = 0.30, color = "#c0392b") +
      geom_vline(xintercept = bm, linetype = "dotted", color = "#c0392b", linewidth = 0.9) +
      geom_vline(xintercept = mn, linetype = "dashed", color = "#333333", linewidth = 0.7) +
      annotate("text", x = bm, y = Inf, label = sprintf("beads mean = %.2f", bm),
               vjust = 1.6, hjust = 1.05, size = 3.2, color = "#c0392b") +
      annotate("text", x = mn, y = Inf, label = sprintf("mean = %.2f", mn),
               vjust = 3.2, hjust = -0.1, size = 3.2, color = "#333333") +
      labs(x = "logCPM", y = "Density",
           title = sprintf("Below-beads logCPM — %s peptides  ·  %s cells",
                           format(d$n_pept, big.mark = ","),
                           format(length(vals), big.mark = ",")),
           subtitle = "Only the cells where trusted logCPM < beads mean (negative z-score)") +
      theme_classic(base_size = 12)
  }, res = 130)

  output$s3_neg_samp_plot <- renderPlot({
    req(isTRUE(rv$s3_res$ok), !is.null(rv$lcpms_f_trt), !is.null(rv$lcpms_f_beads))
    d <- tryCatch(.s3_neg_prep(), error = function(e) NULL)
    req(!is.null(d), d$n_samp > 0)
    samp_ids  <- names(d$samp_flag)[d$samp_flag]
    sub_mat   <- d$lcpm_trt[, samp_ids, drop = FALSE]
    sub_below <- d$below[, samp_ids, drop = FALSE]
    vals      <- sub_mat[sub_below & !is.na(sub_below)]
    vals      <- vals[is.finite(vals)]
    req(length(vals) > 1)
    bm  <- round(mean(d$beads_mean, na.rm = TRUE), 2)
    mn  <- round(mean(vals), 2)
    df  <- data.frame(lcpm = vals)
    ggplot(df, aes(x = lcpm)) +
      geom_density(fill = "#8e44ad", alpha = 0.30, color = "#8e44ad") +
      geom_vline(xintercept = bm, linetype = "dotted", color = "#8e44ad", linewidth = 0.9) +
      geom_vline(xintercept = mn, linetype = "dashed", color = "#333333", linewidth = 0.7) +
      annotate("text", x = bm, y = Inf, label = sprintf("beads mean = %.2f", bm),
               vjust = 1.6, hjust = 1.05, size = 3.2, color = "#8e44ad") +
      annotate("text", x = mn, y = Inf, label = sprintf("mean = %.2f", mn),
               vjust = 3.2, hjust = -0.1, size = 3.2, color = "#333333") +
      labs(x = "logCPM", y = "Density",
           title = sprintf("Below-beads logCPM — %s samples  ·  %s cells",
                           format(d$n_samp, big.mark = ","),
                           format(length(vals), big.mark = ",")),
           subtitle = "Only the cells where trusted logCPM < beads mean (negative z-score)") +
      theme_classic(base_size = 12)
  }, res = 130)
  # ─────────────────────────────────────────────────────────────────────────────

  output$s3_nz_plot <- renderPlot({
    req(isTRUE(rv$s3_res$ok))
    print(.s3_nz_build_plot("none"))
  }, res = 130)

  .s3_nz_build_plot <- function(mask_choice) {
    cpms <- rv$cpms_f_trt; req(!is.null(cpms))
    # Use the same live-filtered peptide set as the z-score grid plots
    zs_rows <- if (!is.null(rv$s3_res) && !is.null(rv$s3_res$zscore))
      rownames(rv$s3_res$zscore) else rownames(cpms)
    keep <- .s3_filtered_pept_ids(zs_rows)
    cpms <- cpms[intersect(keep, rownames(cpms)), , drop = FALSE]

    mask <- switch(mask_choice %||% "none",
      pval = rv$pval_mask, padj = rv$padj_mask, NULL)
    if (!is.null(mask)) {
      shared_r    <- intersect(rownames(cpms), rownames(mask))
      shared_c    <- intersect(colnames(cpms), colnames(mask))
      trusted     <- cpms[shared_r, shared_c, drop = FALSE] > 0 &
                     mask[shared_r, shared_c, drop = FALSE]
      nz_per_pept <- rowSums(trusted, na.rm = TRUE)
      # Keep only peptides with at least one trusted hit
      nz_per_pept <- nz_per_pept[nz_per_pept > 0]
    } else {
      nz_per_pept <- rowSums(cpms > 0, na.rm = TRUE)
    }
    df_nz <- data.frame(n = nz_per_pept)
    mn    <- round(mean(nz_per_pept), 1)
    ggplot(df_nz, aes(x = n)) +
      geom_line(stat = "density", color = "#2c7bb6", linewidth = 0.9) +
      geom_area(stat = "density", fill = "#2c7bb6", alpha = 0.20) +
      labs(x = "Samples with non-zero count",
           y = "Density",
           subtitle = sprintf("%s peptides", format(nrow(df_nz), big.mark = ","))) +
      theme_classic(base_size = 12)
  }

  output$s3_nz_dl <- downloadHandler(
    filename = function()
      paste0("coverage_density_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      req(isTRUE(rv$s3_res$ok))
      p <- .s3_nz_build_plot("none")
      ggsave(file, p, width = 10, height = 5, dpi = 180)
    }
  )

  # ── 3×2 grid plots: Z-score & Coverage × Norm | +edgeR_hits | +beer_hits ───
  .s3_apply_mask_to_zscore <- function(zscore, mask) {
    shared_r <- intersect(rownames(zscore), rownames(mask))
    shared_c <- intersect(colnames(zscore), colnames(mask))
    zm <- zscore
    zm[shared_r, shared_c][!mask[shared_r, shared_c]] <- 0
    zm
  }

  # Helper: returns filtered peptide IDs from the live filter params
  .s3_filtered_pept_ids <- function(zm_rownames) {
    fr <- tryCatch(.s3b_filter_result(), error = function(e) NULL)
    keep <- if (!is.null(fr)) fr$keep_ids else zm_rownames
    intersect(keep, zm_rownames)
  }

  output$s3_grid_zs_norm <- renderPlot({
    res <- rv$s3_res; req(isTRUE(res$ok))
    keep <- .s3_filtered_pept_ids(rownames(res$zscore))
    print(.s3_dist_build_plot(as.vector(res$zscore[keep, , drop = FALSE])))
  }, res = 130)

  output$s3_grid_zs_edger <- renderPlot({
    res <- rv$s3_res; req(isTRUE(res$ok))
    mask <- rv$pval_mask; req(!is.null(mask))
    keep     <- .s3_filtered_pept_ids(rownames(res$zscore))
    shared_r <- intersect(keep, rownames(mask))
    shared_c <- intersect(colnames(res$zscore), colnames(mask))
    trusted  <- as.vector(res$zscore[shared_r, shared_c])[as.vector(mask[shared_r, shared_c])]
    print(.s3_dist_build_plot(trusted))
  }, res = 130)

  output$s3_grid_zs_beer <- renderPlot({
    res <- rv$s3_res; req(isTRUE(res$ok))
    mask <- rv$padj_mask; req(!is.null(mask))
    keep     <- .s3_filtered_pept_ids(rownames(res$zscore))
    shared_r <- intersect(keep, rownames(mask))
    shared_c <- intersect(colnames(res$zscore), colnames(mask))
    trusted  <- as.vector(res$zscore[shared_r, shared_c])[as.vector(mask[shared_r, shared_c])]
    print(.s3_dist_build_plot(trusted))
  }, res = 130)

  output$s3_grid_cov_norm <- renderPlot({
    req(isTRUE(rv$s3_res$ok))
    print(.s3_nz_build_plot("none"))
  }, res = 130)

  output$s3_grid_cov_edger <- renderPlot({
    req(isTRUE(rv$s3_res$ok), !is.null(rv$pval_mask))
    print(.s3_nz_build_plot("pval"))
  }, res = 130)

  output$s3_grid_cov_beer <- renderPlot({
    req(isTRUE(rv$s3_res$ok), !is.null(rv$padj_mask))
    print(.s3_nz_build_plot("padj"))
  }, res = 130)
  # ─────────────────────────────────────────────────────────────────────────────


  # ── Custom peptide filter ─────────────────────────────────────────────────
  .s3b_mat <- function(which) {
    zm   <- rv$zscore_mat %||% rv$s3_res$zscore
    lcpm <- rv$lcpms_f_trt
    if (which == "lcpm") { req(!is.null(lcpm)); lcpm } else { req(!is.null(zm)); zm }
  }

  .s3b_reactive_counts <- function(mat, thresh) {
    rowSums(mat > thresh, na.rm = TRUE)
  }

  .s3b_filter_result <- reactive({
    req(isTRUE(rv$s3_res$ok))
    zm <- rv$zscore_mat %||% rv$s3_res$zscore; req(!is.null(zm))
    all_ids <- rownames(zm)
    n_total <- length(all_ids)
    n_samps <- ncol(zm)

    # Filter 1 — prevalence interval
    f1_mat_key <- input$s3b_f1_matrix %||% "zscore"
    f1_thr     <- input$s3b_f1_thresh  %||% 0
    f1_min     <- input$s3b_f1_min_pct %||% 0
    f1_max     <- input$s3b_f1_max_pct %||% 100
    mat1 <- tryCatch(.s3b_mat(f1_mat_key), error = function(e) zm)
    shared1    <- intersect(all_ids, rownames(mat1))
    n_react1   <- .s3b_reactive_counts(mat1[shared1, , drop = FALSE], f1_thr)
    pct_react1 <- n_react1 / ncol(mat1) * 100
    keep1      <- setNames(rep(TRUE,  n_total), all_ids)
    keep1[shared1] <- pct_react1 >= f1_min & pct_react1 <= f1_max

    # Filter 2 — minimum samples
    f2_mat_key <- input$s3b_f2_matrix     %||% "zscore"
    f2_thr     <- input$s3b_f2_thresh     %||% 0
    f2_min_n   <- input$s3b_f2_min_samps  %||% 1
    mat2 <- tryCatch(.s3b_mat(f2_mat_key), error = function(e) zm)
    shared2    <- intersect(all_ids, rownames(mat2))
    n_react2   <- .s3b_reactive_counts(mat2[shared2, , drop = FALSE], f2_thr)
    keep2      <- setNames(rep(TRUE, n_total), all_ids)
    keep2[shared2] <- n_react2 >= f2_min_n

    keep_final <- keep1 & keep2
    list(
      n_total   = n_total,
      n_f1_rm   = sum(!keep1),
      n_f2_rm   = sum(!keep2),
      n_removed = sum(!keep_final),
      n_keep    = sum(keep_final),
      keep_ids  = all_ids[keep_final]
    )
  })

  output$s3b_filter_stats_ui <- renderUI({
    req(isTRUE(rv$s3_res$ok))
    res <- tryCatch(.s3b_filter_result(), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    pct_keep <- round(100 * res$n_keep / max(res$n_total, 1), 1)
    layout_columns(col_widths = c(4, 4, 4),
      val_card(if (res$n_f1_rm > 0) "warn" else "ok",
               "Filter 1 removes",
               sprintf("%s peptides", format(res$n_f1_rm, big.mark = ","))),
      val_card(if (res$n_f2_rm > 0) "warn" else "ok",
               "Filter 2 removes",
               sprintf("%s peptides", format(res$n_f2_rm, big.mark = ","))),
      val_card(if (res$n_removed > 0) "warn" else "ok",
               "Peptides remaining (both filters)",
               sprintf("%s / %s  (%.1f%%)",
                       format(res$n_keep,    big.mark = ","),
                       format(res$n_total,   big.mark = ","),
                       pct_keep))
    )
  })
  # ─────────────────────────────────────────────────────────────────────────────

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
      actionButton("step3_next", "Save", class = "btn-qc")
    else
      tags$button("Save", class = "btn btn-secondary", disabled = NA)
  })

  .step3_commit <- function() {
    rv$s3_cfg <- list(sd_floor = isolate(input$s3_sd_floor))
    rv$zscore_mat <- rv$s3_res$zscore
    rv$step3_done <- TRUE
    # Apply peptide filter (merged from former step 4)
    filter_res <- tryCatch(isolate(.s3b_filter_result()), error = function(e) NULL)
    if (!is.null(filter_res) && filter_res$n_removed > 0 &&
        length(filter_res$keep_ids) > 0) {
      zm   <- rv$zscore_mat
      keep <- intersect(filter_res$keep_ids, rownames(zm))
      rv$zscore_mat <- zm[keep, , drop = FALSE]
    }
    rv$s3b_filter_cfg <- isolate(list(
      f1_matrix    = input$s3b_f1_matrix,
      f1_thresh    = input$s3b_f1_thresh,
      f1_min_pct   = input$s3b_f1_min_pct,
      f1_max_pct   = input$s3b_f1_max_pct,
      f2_matrix    = input$s3b_f2_matrix,
      f2_thresh    = input$s3b_f2_thresh,
      f2_min_samps = input$s3b_f2_min_samps
    ))
    rv$step4_done <- TRUE
  }
  observeEvent(input$step3_next, {
    req(isTRUE(rv$s3_res$ok))
    .step3_commit()
    session$sendCustomMessage("scrollToSection", "qc-step4")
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


  step6_ui <- function() {
    raw_mat  <- rv$raw_counts
    trt_mat  <- rv$lcpms_f_trt
    cb_mat   <- rv$lcpms_for_zs
    zm       <- rv$zscore_mat
    dim_card <- function(label, mat, state = "ok")
      val_card(state, label,
               if (!is.null(mat))
                 sprintf("%s peptides × %s samples",
                         format(nrow(mat), big.mark = ","), ncol(mat))
               else "not available")

    card(fill = FALSE,
      card_header(tags$span(icon("download"), " Export"),
                  class = "bg-qc text-white"),
      card_body(
        tags$h6("Matrix dimensions per step", class = "fw-semibold mb-3"),
        layout_columns(col_widths = c(3, 3, 3, 3),
          dim_card("Step 0 — Raw counts",     raw_mat),
          dim_card("Step 1 — Normalized TRT", trt_mat),
          dim_card(if (!is.null(cb_mat)) "Step 2 — ComBat TRT" else "Step 2 — ComBat TRT",
                   cb_mat, if (!is.null(cb_mat)) "ok" else "warn"),
          dim_card("Step 3 — Z-score",        zm)
        ),
        tags$hr(class = "my-4"),
        div(class = "d-flex justify-content-center",
          downloadButton("export_zip",
                         list(icon("file-zipper"), " Download ZIP (RDS + report + images)"),
                         class = "btn-qc px-5"))
      )
    )
  }

  output$export_rds <- downloadHandler(
    filename = function() paste0(format(Sys.time(), "%Y.%m.%d.%H.%M"), ".rds"),
    content  = function(file) {
      zm      <- rv$zscore_mat
      zm_rows <- rownames(zm)
      sm      <- rv$sm_collapsed[colnames(zm), , drop = FALSE]
      pm      <- if (!is.null(rv$pept_meta_f))
        rv$pept_meta_f[match(zm_rows, rownames(rv$pept_meta_f)), , drop = FALSE]
      else NULL
      .align <- function(m) {
        if (is.null(m)) return(NULL)
        r <- intersect(zm_rows, rownames(m)); c <- intersect(colnames(zm), colnames(m))
        if (length(r) == 0 || length(c) == 0) return(NULL)
        m[r, c, drop = FALSE]
      }
      se <- SummarizedExperiment::SummarizedExperiment(
        assays    = Filter(Negate(is.null), list(
          zscore     = zm,
          lcpm       = .align(rv$lcpms_f_trt),
          combat     = .align(rv$lcpms_for_zs),
          pval_mask  = .align(rv$pval_mask),
          padj_mask  = .align(rv$padj_mask)
        )),
        colData   = S4Vectors::DataFrame(sm),
        rowData   = if (!is.null(pm)) S4Vectors::DataFrame(pm) else S4Vectors::DataFrame()
      )
      S4Vectors::metadata(se) <- list(
        config = list(rds_model_type = "mcmc"),
        exported = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
      )
      saveRDS(se, file)
    }
  )

  output$export_zip <- downloadHandler(
    filename = function()
      paste0("PhIP.", format(Sys.time(), "%Y.%m.%d"), ".zip"),
    content  = function(file) {
      ts      <- format(Sys.time(), "%Y.%m.%d")
      tmp     <- tempdir()
      rds_path  <- file.path(tmp, paste0("PhIP.", ts, ".rds"))
      html_path <- file.path(tmp, paste0("PhIP.", ts, "_report.html"))

      # ── Build RDS (SummarizedExperiment) ───────────────────────────────────
      # rv$zscore_mat is the authoritative reference: Step 4 may have subsetted
      # its rows (zero/coverage filter) while rv$lcpms_f_trt, rv$pept_meta_f,
      # and masks retain their original dimensions.  Align everything to zm.
      zm       <- rv$zscore_mat
      zm_rows  <- rownames(zm)
      zm_cols  <- colnames(zm)

      mask_baked <- rv$zscore_mask_applied != "none"
      pval_m     <- if (mask_baked) NULL else rv$pval_mask
      padj_m     <- if (mask_baked) NULL else rv$padj_mask

      # logcpm — align to zscore rows × cols
      lm <- rv$lcpms_f_trt
      logcpm_aligned <- tryCatch(
        if (!is.null(lm) &&
            all(zm_rows %in% rownames(lm)) &&
            all(zm_cols %in% colnames(lm)))
          lm[zm_rows, zm_cols, drop = FALSE]
        else
          matrix(NA_real_, nrow(zm), ncol(zm), dimnames = dimnames(zm)),
        error = function(e)
          matrix(NA_real_, nrow(zm), ncol(zm), dimnames = dimnames(zm))
      )

      a_list <- list(logcpm = logcpm_aligned, zscore = zm)
      if (!is.null(pval_m) && identical(dim(pval_m), dim(zm))) a_list$pval_mask <- pval_m
      if (!is.null(padj_m) && identical(dim(padj_m), dim(zm))) a_list$padj_mask <- padj_m

      # edgeR assays — align to zm dimensions via intersect, then pad NAs for
      # any missing rows/cols so all assays stay the same shape.
      # Using intersect (not all(%in%)) prevents silent drops when names differ
      # slightly (e.g. character vs numeric coercion, beads cols present in source).
      .add_edger_assay <- function(m, name) {
        if (is.null(m)) return()
        r <- intersect(zm_rows, rownames(m))
        cc <- intersect(zm_cols, colnames(m))
        if (length(r) == 0 || length(cc) == 0) {
          warning(sprintf("edgeR assay '%s': no overlapping rows/cols with zscore matrix — skipped.", name))
          return()
        }
        out <- matrix(NA, nrow = length(zm_rows), ncol = length(zm_cols),
                      dimnames = list(zm_rows, zm_cols))
        out[r, cc] <- m[r, cc, drop = FALSE]
        a_list[[name]] <<- out
      }
      .add_edger_assay(rv$edger_logfc_mat,   "edgeR_logfc")
      .add_edger_assay(rv$edger_logpval_mat, "edgeR_logpval")
      .add_edger_assay(rv$edger_hits_mat,    "edgeR_hits")
      .add_edger_assay(rv$beer_fc_marg_mat,  "beer_fc_marg")
      .add_edger_assay(rv$beer_fc_cond_mat,  "beer_fc_cond")
      .add_edger_assay(rv$beer_prob_mat,     "beer_prob")
      .add_edger_assay(rv$beer_hits_mat,     "beer_hits")

      # rowData — align to zm_rows
      rd <- tryCatch({
        pm <- rv$pept_meta_f
        if (!is.null(pm) && !is.null(rownames(pm)) && all(zm_rows %in% rownames(pm)))
          S4Vectors::DataFrame(pm[zm_rows, , drop = FALSE])
        else if (!is.null(pm) && nrow(pm) == length(zm_rows))
          S4Vectors::DataFrame(pm)
        else
          S4Vectors::DataFrame(row.names = zm_rows)
      }, error = function(e) S4Vectors::DataFrame(row.names = zm_rows))

      # colData — align to zm_cols
      cd <- tryCatch({
        sm <- rv$sm_collapsed
        if (!is.null(sm) && all(zm_cols %in% rownames(sm)))
          S4Vectors::DataFrame(sm[zm_cols, , drop = FALSE])
        else
          S4Vectors::DataFrame(row.names = zm_cols)
      }, error = function(e) S4Vectors::DataFrame(row.names = zm_cols))

      se_out <- SummarizedExperiment(assays = a_list, colData = cd, rowData = rd)
      S4Vectors::metadata(se_out) <- list(
        config = list(processed_at   = Sys.time(),
                      rds_model_type = rv$rds_model_type,
                      combat_applied = !is.null(rv$lcpms_for_zs),
                      step1 = rv$s1_cfg, step2 = rv$s2_cfg, step3 = rv$s3_cfg)
      )

      withProgress(message = "Preparing ZIP…", value = 0, {
        setProgress(0.05, detail = "Saving RDS…")
        saveRDS(se_out, rds_path, compress = FALSE)

        setProgress(0.20, detail = "Building HTML report…")
        snap <- list(
          raw_counts=rv$raw_counts, peptide_metadata=rv$peptide_metadata,
          sample_metadata=rv$sample_metadata, sm_collapsed=rv$sm_collapsed,
          lcpms_f_trt=rv$lcpms_f_trt, lcpms_for_zs=rv$lcpms_for_zs,
          pval_mask=rv$pval_mask, padj_mask=rv$padj_mask,
          pept_meta_f=rv$pept_meta_f, zscore_mat=rv$zscore_mat,
          s2_combat_res=rv$s2_combat_res, s2_explore_res=rv$s2_explore_res,
          s3b_filter_res=tryCatch(isolate(.s3b_filter_result()), error=function(e) NULL),
          s1_cfg=rv$s1_cfg, s1_res=rv$s1_res, s2_cfg=rv$s2_cfg,
          s3_cfg=rv$s3_cfg, s3_res=rv$s3_res
        )
        writeLines(build_report_html(snap), html_path)

        setProgress(0.35, detail = "Generating images…")
        img_paths <- list()

        # Step 1 — mean-SD heteroscedasticity
        .safe_img <- function(path, expr, w = 8, h = 5) {
          tryCatch({
            p <- force(expr)
            if (!is.null(p)) { ggsave(path, p, width = w, height = h, dpi = 150) ; path }
            else NULL
          }, error = function(e) NULL)
        }

        if (!is.null(rv$s1_res) && isTRUE(rv$s1_res$ok)) {
          lm  <- rv$s1_res$lcpms_trt
          lbl <- if (isTRUE(rv$s1_res$norm_method == "lcpm")) "logCPM" else "CPM"
          df_h <- tibble(means = rowMeans(lm), sd = rowSds(lm))
          p_h <- ggplot(df_h, aes(x = means, y = sd)) +
            geom_hex(bins = 80) +
            scale_fill_viridis_c(trans = "sqrt", name = "Count") +
            labs(x = sprintf("Mean %s", lbl), y = sprintf("SD %s", lbl),
                 title = sprintf("Mean-SD relationship — %s, TRT samples", lbl)) +
            theme_classic(base_size = 13)
          img_paths$s1_hetero <- .safe_img(file.path(tmp, "s1_mean_sd.png"), p_h, 8, 5)
        }

        if (!is.null(rv$s3_res) && isTRUE(rv$s3_res$ok)) {
          setProgress(0.50, detail = "Z-score plots…")
          zs   <- rv$s3_res$zscore
          sdf  <- rv$s3_res$sd_floor
          img_paths$s3_zs_norm <- .safe_img(
            file.path(tmp, "s3_zscore_norm.png"),
            .s3_dist_build_plot(as.vector(zs), sdf, "Z-score"), 7, 4)

          mk_zs_masked <- function(mask, title, fname) {
            if (is.null(mask)) return(NULL)
            shared_r <- intersect(rownames(zs), rownames(mask))
            shared_c <- intersect(colnames(zs), colnames(mask))
            trusted  <- as.vector(zs[shared_r, shared_c])[as.vector(mask[shared_r, shared_c])]
            .safe_img(file.path(tmp, fname),
                      .s3_dist_build_plot(trusted, sdf, title), 7, 4)
          }
          img_paths$s3_zs_edger <- mk_zs_masked(rv$pval_mask, "Z-score (edgeR_hits only)", "s3_zscore_edger.png")
          img_paths$s3_zs_beer  <- mk_zs_masked(rv$padj_mask,  "Z-score (beer_hits only)",  "s3_zscore_beer.png")

          setProgress(0.70, detail = "Coverage plots…")
          img_paths$s3_cov_norm  <- .safe_img(file.path(tmp, "s3_coverage_norm.png"),
            .s3_nz_build_plot("none"), 7, 4)
          img_paths$s3_cov_edger <- .safe_img(file.path(tmp, "s3_coverage_edger.png"),
            if (!is.null(rv$pval_mask)) .s3_nz_build_plot("pval") else NULL, 7, 4)
          img_paths$s3_cov_beer  <- .safe_img(file.path(tmp, "s3_coverage_beer.png"),
            if (!is.null(rv$padj_mask)) .s3_nz_build_plot("padj") else NULL, 7, 4)
        }

        # ── Step 2 — PCA scatter + KW tilemap (combined PNG per group) ────────
        setProgress(0.80, detail = "PCA plots…")
        .save_pca_combined <- function(pca_res, meta, col_col, shp_col, title,
                                       tech_attrs, fname, pastel = FALSE) {
          if (is.null(pca_res) || is.null(meta)) return(NULL)
          p_scatter <- tryCatch(
            pca_scatter_flex(pca_res, meta, col_col, shp_col, title, pastel = pastel),
            error = function(e) NULL
          )
          if (is.null(p_scatter)) return(NULL)
          combined <- if (!is.null(pca_res$pval_mat)) {
            tryCatch({
              gb_kw <- grid::grid.grabExpr(
                ComplexHeatmap::draw(
                  make_kw_heatmap(pca_res$pval_mat, tech_attrs %||% character(0),
                                  paste("KW —", title), pct_var = pca_res$pct_var)
                ),
                wrap = TRUE
              )
              cowplot::plot_grid(p_scatter, gb_kw, ncol = 2, rel_widths = c(1.1, 0.9))
            }, error = function(e) p_scatter)
          } else {
            p_scatter
          }
          w <- if (!is.null(pca_res$pval_mat)) 14 else 8
          .safe_img(file.path(tmp, fname), combined, w, 6)
        }
        if (!is.null(rv$s2_explore_res) && isTRUE(rv$s2_explore_res$ok)) {
          er <- rv$s2_explore_res
          img_paths$s2_pca_all   <- .save_pca_combined(er$pca_all,  er$meta_all, er$color_col, er$shape_col,
                                                        "PCA — All samples",      er$tech_attrs, "s2_pca_all.png")
          img_paths$s2_pca_edger <- .save_pca_combined(er$pca_pval, er$meta_trt, er$color_col, er$shape_col,
                                                        "PCA — TRT (edgeR_hits)", er$tech_attrs, "s2_pca_edger.png")
          img_paths$s2_pca_beer  <- .save_pca_combined(er$pca_padj, er$meta_trt, er$color_col, er$shape_col,
                                                        "PCA — TRT (beer_hits)",  er$tech_attrs, "s2_pca_beer.png")
        }
        if (!is.null(rv$s2_combat_res) && isTRUE(rv$s2_combat_res$ok)) {
          cr <- rv$s2_combat_res
          img_paths$s2_cb_pre  <- .save_pca_combined(cr$all_pre,  cr$meta_all, cr$color_col, cr$shape_col,
                                                      "PCA — All samples (before ComBat)", cr$tech_attrs,
                                                      "s2_combat_pre.png",  pastel = TRUE)
          img_paths$s2_cb_post <- .save_pca_combined(cr$all_post, cr$meta_all, cr$color_col, cr$shape_col,
                                                      "PCA — All samples (after ComBat)",  cr$tech_attrs,
                                                      "s2_combat_post.png", pastel = TRUE)
        }

        setProgress(0.90, detail = "Zipping…")
        all_files <- Filter(Negate(is.null),
                            c(list(rds_path, html_path), unname(img_paths)))
        utils::zip(zipfile = file, files = unlist(all_files), flags = "-j")
      })
    }
  )

  # ── Multi-object CSV ZIP download ───────────────────────────────────────────
  output$export_csv_zip <- downloadHandler(
    filename = function()
      paste0("phipseq_csv_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"),
    content = function(file) {
      sel <- isolate(input$export_csv_sel) %||% character(0)
      req(length(sel) > 0)
      tmp  <- tempdir()
      ts   <- format(Sys.time(), "%Y%m%d_%H%M%S")

      # Peptide IDs present in zscore_mat after any filtering done in Step 3
      pept_ids <- rownames(rv$zscore_mat)

      .write_mat_csv <- function(m, name) {
        if (is.null(m)) return(NULL)
        # Row-align to the filtered peptide set when the matrix has row names
        if (!is.null(rownames(m)) && !is.null(pept_ids)) {
          keep_r <- intersect(pept_ids, rownames(m))
          if (length(keep_r) > 0) m <- m[keep_r, , drop = FALSE]
        }
        p  <- file.path(tmp, paste0(name, "_", ts, ".csv"))
        df <- as.data.frame(m)
        write.csv(cbind(rowname = rownames(df), df), p, row.names = FALSE)
        p
      }
      .write_df_csv <- function(df, name) {
        if (is.null(df)) return(NULL)
        p <- file.path(tmp, paste0(name, "_", ts, ".csv"))
        write.csv(cbind(rowname = rownames(df), df), p, row.names = FALSE)
        p
      }

      trt_mat <- rv$lcpms_f_trt
      sm_trt  <- if (!is.null(trt_mat))
        rv$sm_collapsed[colnames(trt_mat), , drop = FALSE] else NULL

      paths <- Filter(Negate(is.null), list(
        if ("lcpm"       %in% sel) .write_mat_csv(rv$lcpms_f_trt,       "lcpm_trt"),
        if ("lcpm_beads" %in% sel) .write_mat_csv(rv$lcpms_f_beads,     "lcpm_beads"),
        if ("combat"     %in% sel) .write_mat_csv(rv$lcpms_for_zs,      "combat_lcpm"),
        if ("zscore"     %in% sel) .write_mat_csv(rv$zscore_mat,        "zscore"),
        if ("pval"       %in% sel) .write_mat_csv(rv$pval_mask * 1L,    "pval_mask"),
        if ("padj"       %in% sel) .write_mat_csv(rv$padj_mask * 1L,    "padj_mask"),
        if ("bbmask"     %in% sel) .write_mat_csv(rv$bb_zero_mask * 1L, "bb_zero_mask")
      ))
      req(length(paths) > 0)
      utils::zip(zipfile = file, files = unlist(paths), flags = "-j")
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
      div(class = "mt-2",
          actionButton("da_step1_next", "Save",
                       class = "btn-primary w-100"))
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
      return(.err_alert(res$error, "mt-2"))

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
        # ── Tab 1: PCA + Boxplot ─────────────────────────────────────────────
        nav_panel("PCA + Boxplot",
          if (is_pept) tagList(
            tags$div(
              class = "d-flex justify-content-end align-items-center mt-2 mb-1",
              actionButton("da_s2_expand_pca",
                           if (isTRUE(rv$da_s2_pca_expanded))
                             tagList(icon("compress"), " Collapse")
                           else tagList(icon("expand"), " Expand"),
                           class = "btn-sm btn-outline-secondary")
            ),
            tags$div(
              style = paste0(
                "height: ", if (isTRUE(rv$da_s2_pca_expanded)) "680px" else "440px", ";",
                "transition: height 0.25s ease;"),
              plotOutput("da_s2_pca_boxplot", height = "100%")
            ),
            dl_btn("dl_pca_boxplot")
          ) else tags$div(class = "step-placeholder mt-4",
            icon("chart-bar", class = "fa"),
            tags$p("PCA and boxplot available at peptide level only."))
        ),
        # ── Tab 2: Volcano ───────────────────────────────────────────────────
        nav_panel("Volcano",
          tags$div(
            class = "d-flex justify-content-end align-items-center mt-2 mb-1",
            actionButton("da_s2_expand_vol",
                         if (isTRUE(rv$da_s2_vol_expanded))
                           tagList(icon("compress"), " Collapse")
                         else tagList(icon("expand"), " Expand"),
                         class = "btn-sm btn-outline-secondary")
          ),
          tags$div(
            style = paste0(
              "height: ", if (isTRUE(rv$da_s2_vol_expanded)) "820px" else "520px", ";",
              "transition: height 0.25s ease;"),
            plotOutput("da_s2_volcano_section", height = "100%")
          ),
          dl_btn("dl_volcano_section")
        ),
        # ── Tab 3: Reactivity ────────────────────────────────────────────────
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
        # ── Tab 4: Heatmap ───────────────────────────────────────────────────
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

  observeEvent(input$da_s2_expand_pca, rv$da_s2_pca_expanded   <- !isTRUE(rv$da_s2_pca_expanded))
  observeEvent(input$da_s2_expand_vol, rv$da_s2_vol_expanded   <- !isTRUE(rv$da_s2_vol_expanded))
  observeEvent(input$da_s2_expand2,    rv$da_s2_plot2_expanded <- !isTRUE(rv$da_s2_plot2_expanded))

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
    lfc_mat  <- .choose_lfc_mat(rv$rds_model_type, rv$beer_fc_cond_mat, rv$edger_logfc_mat)
    prob_mat <- if (identical(rv$rds_model_type, "mcmc")) rv$beer_prob_mat else NULL
    tryCatch(
      if (!is.null(lfc_mat))
        .draw_beer_volcano_grid(lfc_mat, rv$sm_trt, res,
                                pept_meta = rv$pept_meta_f,
                                annot_col = input$da_s2_beer_annot_col %||% "",
                                prob_mat  = prob_mat)
      else
        .draw_volcano_grid(res),
      error = function(e) {
        msg <- if (grepl("zero dimension", conditionMessage(e), ignore.case = TRUE))
          sprintf("Layout overflow — the legend for '%s' is too large.\nSelect a color/shape attribute with fewer unique values.",
                  res$color_col %||% "color")
        else conditionMessage(e)
        .grid_err(msg)
      }
    )
  }, res = 130)

  output$da_s2_heatmap_grid <- renderPlot({
    res <- rv$da_s2_res; req(isTRUE(res$ok))
    h <- session$clientData$output_da_s2_heatmap_grid_height
    req(is.numeric(h) && h > 50)
    .draw_heatmap_grid(res)
  }, res = 130)

  output$da_s2_pca_boxplot <- renderPlot({
    res <- rv$da_s2_res; req(isTRUE(res$ok), res$level == "peptide")
    h <- session$clientData$output_da_s2_pca_boxplot_height
    req(is.numeric(h) && h > 50)
    tryCatch(
      .draw_pca_boxplot_grid(res),
      error = function(e) { .grid_err(conditionMessage(e)) }
    )
  }, res = 130)

  output$da_s2_volcano_section <- renderPlot({
    res <- rv$da_s2_res; req(isTRUE(res$ok))
    h <- session$clientData$output_da_s2_volcano_section_height
    req(is.numeric(h) && h > 50)
    lfc_mat  <- .choose_lfc_mat(rv$rds_model_type, rv$beer_fc_cond_mat, rv$edger_logfc_mat)
    prob_mat <- if (identical(rv$rds_model_type, "mcmc")) rv$beer_prob_mat else NULL
    tryCatch(
      if (!is.null(lfc_mat))
        .draw_beer_volcano_section(lfc_mat, rv$sm_trt, res,
                                   pept_meta   = rv$pept_meta_f,
                                   annot_col   = input$da_s2_beer_annot_col %||% "",
                                   top10_attrs = input$da_s2_top10_attr %||% character(0),
                                   prob_mat    = prob_mat)
      else
        .draw_volcano_grid(res),
      error = function(e) { .grid_err(conditionMessage(e)) }
    )
  }, res = 130)

  output$da_s2_beer_volcano <- renderPlot({
    res <- rv$da_s2_res; req(isTRUE(res$ok))
    lfc_mat  <- .choose_lfc_mat(rv$rds_model_type, rv$beer_fc_cond_mat, rv$edger_logfc_mat)
    req(!is.null(lfc_mat))
    prob_mat <- if (identical(rv$rds_model_type, "mcmc")) rv$beer_prob_mat else NULL
    tryCatch({
      p <- if (!is.null(prob_mat))
        .make_mcmc_volcano_gg(
          lfc_mat, prob_mat, res$contrast, rv$sm_trt,
          fpval  = res$fpval  %||% 0.05,
          fdelta = res$fdelta %||% 1
        )
      else
        .make_beer_volcano_gg(
          lfc_mat, res$contrast, rv$sm_trt,
          fpval   = res$fpval  %||% 0.05,
          fdelta  = res$fdelta %||% 1
        )
      print(p)
    }, error = function(e) { .grid_err(conditionMessage(e)) })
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
    filename = function() {
      lfc <- .choose_lfc_mat(isolate(rv$rds_model_type),
                             isolate(rv$beer_fc_cond_mat), isolate(rv$edger_logfc_mat))
      pfx <- if (!is.null(lfc)) "beer_volcano_grid_" else "volcano_grid_"
      paste0(pfx, Sys.Date(), ".png")
    },
    content  = function(file) {
      res      <- isolate(rv$da_s2_res); req(isTRUE(res$ok))
      lfc_mat  <- .choose_lfc_mat(isolate(rv$rds_model_type),
                                  isolate(rv$beer_fc_cond_mat), isolate(rv$edger_logfc_mat))
      prob_mat <- if (identical(isolate(rv$rds_model_type), "mcmc")) isolate(rv$beer_prob_mat) else NULL
      png(file, width = if (!is.null(lfc_mat)) 12 else 14,
               height = if (!is.null(lfc_mat)) 10 else 7,
               units = "in", res = 180)
      if (!is.null(lfc_mat))
        .draw_beer_volcano_grid(lfc_mat, isolate(rv$sm_trt), res,
                                pept_meta = isolate(rv$pept_meta_f),
                                annot_col = isolate(input$da_s2_beer_annot_col) %||% "",
                                prob_mat  = prob_mat)
      else
        .draw_volcano_grid(res)
      dev.off()
    }
  )

  output$dl_pca_boxplot <- downloadHandler(
    filename = function() paste0("pca_boxplot_", Sys.Date(), ".png"),
    content  = function(file) {
      res <- isolate(rv$da_s2_res)
      req(isTRUE(res$ok), res$level == "peptide")
      png(file, width = 14, height = 6, units = "in", res = 180)
      .draw_pca_boxplot_grid(res)
      dev.off()
    }
  )

  output$dl_volcano_section <- downloadHandler(
    filename = function() paste0("volcano_section_", Sys.Date(), ".png"),
    content  = function(file) {
      res      <- isolate(rv$da_s2_res); req(isTRUE(res$ok))
      lfc_mat  <- .choose_lfc_mat(isolate(rv$rds_model_type),
                                  isolate(rv$beer_fc_cond_mat), isolate(rv$edger_logfc_mat))
      prob_mat <- if (identical(isolate(rv$rds_model_type), "mcmc")) isolate(rv$beer_prob_mat) else NULL
      png(file, width = 16, height = 10, units = "in", res = 180)
      if (!is.null(lfc_mat))
        .draw_beer_volcano_section(lfc_mat, isolate(rv$sm_trt), res,
                                   pept_meta   = isolate(rv$pept_meta_f),
                                   annot_col   = isolate(input$da_s2_beer_annot_col) %||% "",
                                   top10_attrs = isolate(input$da_s2_top10_attr) %||% character(0),
                                   prob_mat    = prob_mat)
      else
        .draw_volcano_grid(res)
      dev.off()
    }
  )

  output$dl_beer_volcano <- downloadHandler(
    filename = function() paste0("beer_volcano_", Sys.Date(), ".png"),
    content  = function(file) {
      res      <- isolate(rv$da_s2_res); req(isTRUE(res$ok))
      lfc_mat  <- .choose_lfc_mat(isolate(rv$rds_model_type),
                                  isolate(rv$beer_fc_cond_mat), isolate(rv$edger_logfc_mat))
      req(!is.null(lfc_mat))
      prob_mat <- if (identical(isolate(rv$rds_model_type), "mcmc")) isolate(rv$beer_prob_mat) else NULL
      p <- if (!is.null(prob_mat))
        .make_mcmc_volcano_gg(
          lfc_mat, prob_mat, res$contrast, isolate(rv$sm_trt),
          fpval  = res$fpval  %||% 0.05,
          fdelta = res$fdelta %||% 1
        )
      else
        .make_beer_volcano_gg(
          lfc_mat, res$contrast, isolate(rv$sm_trt),
          fpval  = res$fpval  %||% 0.05,
          fdelta = res$fdelta %||% 1
        )
      png(file, width = 8, height = 7, units = "in", res = 180)
      print(p)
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

        if (!isFALSE(input$da_s3_vol_on)) {
          prog$set(detail = sprintf("[%d/%d] %s — volcano", j, n_total, ct_name))
          lfc_s3       <- .choose_lfc_mat(rv$rds_model_type, rv$beer_fc_cond_mat, rv$edger_logfc_mat)
          prob_s3      <- if (identical(rv$rds_model_type, "mcmc")) rv$beer_prob_mat else NULL
          vol_fname    <- if (!is.null(lfc_s3)) "beer_volcano" else "volcano"
          vol_w        <- if (!is.null(lfc_s3)) 12 else 14
          vol_h        <- if (!is.null(lfc_s3)) 10 else 7
          s3_annot_col <- input$da_s3_beer_annot_col %||% input$da_s3_annot_col %||% ""
          .vol_draw    <- if (!is.null(lfc_s3))
            function() .draw_beer_volcano_grid(lfc_s3, rv$sm_trt, res,
                                               pept_meta = rv$pept_meta_f,
                                               annot_col = s3_annot_col,
                                               prob_mat  = prob_s3)
          else
            function() .draw_volcano_grid(res)
          if (fmt == "pdf") {
            grDevices::pdf(file.path(sub_dir, paste0(vol_fname, ".pdf")), width = vol_w, height = vol_h)
            .vol_draw(); dev.off()
          } else {
            png(file.path(sub_dir, paste0(vol_fname, ".png")), width = vol_w, height = vol_h, units = "in", res = 180)
            .vol_draw(); dev.off()
          }
        }

        if (!isFALSE(input$da_s3_hm_on)) {
          prog$set(detail = sprintf("[%d/%d] %s — heatmap", j, n_total, ct_name))
          if (fmt == "pdf") {
            grDevices::pdf(file.path(sub_dir, paste0(hm_fname, ".pdf")), width = w_hm, height = h_hm)
            .draw_heatmap_grid(res, show_row_names = FALSE); dev.off()
          } else {
            png(file.path(sub_dir, paste0(hm_fname, ".png")), width = w_hm, height = h_hm, units = "in", res = 180)
            .draw_heatmap_grid(res, show_row_names = FALSE); dev.off()
          }
        }

        if (!isFALSE(input$da_s3_sr_on)) {
          prog$set(detail = sprintf("[%d/%d] %s — reactivity", j, n_total, ct_name))
          sr_gg <- .make_scatter_ratio_gg(
            res, rv$pept_meta_f,
            sr_z_thres   = input$da_s3_sr_z_thres   %||% 3,
            sr_color_col = input$da_s3_annot_col     %||% "",
            sr_top_pct   = input$da_s3_sr_top_pct    %||% 5,
            max_cats     = as.integer(input$da_s3_sr_max_cats %||% 20L)
          )
          sr_dims <- attr(sr_gg, "save_dims") %||% list(width = 19, height = 10)
          if (fmt == "pdf") {
            grDevices::pdf(file.path(sub_dir, paste0(sr_fname, ".pdf")),
                           width = sr_dims$width, height = sr_dims$height)
            print(sr_gg); dev.off()
          } else {
            ggsave(file.path(sub_dir, paste0(sr_fname, ".png")), sr_gg,
                   width = sr_dims$width, height = sr_dims$height, dpi = 180)
          }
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

          ta_grps <- .split_groups(zscore_ta, sm_ta, ct)
          g1_ta   <- ta_grps$g1; g2_ta <- ta_grps$g2

          if (length(feat_ids) >= 1 && length(g1_ta) >= 2 && length(g2_ta) >= 2) {
            fm_ta <- zscore_ta[feat_ids, c(g1_ta, g2_ta), drop = FALSE]
            fm_ta <- fm_ta[rowSums(fm_ta != 0, na.rm = TRUE) > 0, , drop = FALSE]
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
      grps   <- .split_groups(zscore, sm, ct)
      g1_ids <- grps$g1; g2_ids <- grps$g2
      if (length(g1_ids) < 2 || length(g2_ids) < 2)
        stop(sprintf("Need ≥ 2 samples per group. Found %d and %d.",
                     length(g1_ids), length(g2_ids)))
      feat_mat <- zscore[feat_ids, c(g1_ids, g2_ids), drop = FALSE]

      # Drop rows where every value across the contrast samples is zero or NA
      nonzero_rows <- rowSums(feat_mat != 0, na.rm = TRUE) > 0
      feat_mat     <- feat_mat[nonzero_rows, , drop = FALSE]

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
      return(.err_alert(res$error, "mt-2"))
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

  # ── DA Section 5: Time-series Analysis ──────────────────────────────────────

  .s5_is_numeric_col <- function(col_vals) {
    nums <- suppressWarnings(as.numeric(as.character(na.omit(col_vals))))
    length(nums) > 0 && mean(is.finite(nums)) > 0.8
  }

  # Extract label using a vector of regex patterns tried in order.
  # For each label: try pattern 1, if no match try pattern 2, …, else keep original.
  # Capture group 1 is used when present; otherwise the full match is used.
  .s5_shorten_labels <- function(labels, regex_patterns) {
    patterns <- trimws(regex_patterns %||% "")
    patterns <- patterns[nchar(patterns) > 0]
    if (length(patterns) == 0) return(labels)
    result    <- labels
    unmatched <- seq_along(labels)
    for (pat in patterns) {
      if (length(unmatched) == 0) break
      tryCatch({
        sub_labels    <- labels[unmatched]
        m             <- regexec(pat, sub_labels, perl = TRUE)
        matches       <- regmatches(sub_labels, m)
        newly_matched <- logical(length(unmatched))
        for (j in seq_along(matches)) {
          mt  <- matches[[j]]
          hit <- if (length(mt) >= 2L && nchar(mt[2L]) > 0L) mt[2L]
                 else if (length(mt) == 1L && nchar(mt[1L]) > 0L) mt[1L]
                 else NA_character_
          if (!is.na(hit)) {
            result[unmatched[j]] <- hit
            newly_matched[j]     <- TRUE
          }
        }
        unmatched <- unmatched[!newly_matched]
      }, error = function(e) NULL)
    }
    result
  }

  # Helper used by cat_avail and label preview: peptides matching current inputs.
  .s5_cat_subset_pept_m <- function(pept_m, patt_col, pattern) {
    if (is.null(pept_m)) return(pept_m)
    if (is.null(patt_col) || !nchar(trimws(pattern %||% ""))) return(pept_m)
    cats_vals <- as.character(pept_m[[patt_col]])
    keep <- !is.na(cats_vals) &
      tryCatch(grepl(trimws(pattern), cats_vals, ignore.case = TRUE, perl = TRUE),
               error = function(e) rep(FALSE, length(cats_vals)))
    pept_m[keep, , drop = FALSE]
  }

  output$da_s5_pept_matches_ui <- renderUI({
    req(rv$current_workflow == "da", !is.null(rv$pept_meta_f))
    col     <- input$da_s5_pept_attr
    pattern <- trimws(input$da_s5_pattern %||% "")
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
    if (!is.character(matched)) return(matched)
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

  output$da_s5_sample_filter_ui <- renderUI({
    req(rv$current_workflow == "da")
    sm  <- rv$sm_trt
    col <- input$da_s5_samp_attr
    if (is.null(col) || !nchar(col) || is.null(sm) || !col %in% names(sm))
      return(tags$p(class = "text-muted small mb-0 mt-2",
                    "Select an attribute above to add a sample filter."))
    vals <- sm[[col]]
    if (.s5_is_numeric_col(vals)) {
      nums <- suppressWarnings(as.numeric(as.character(vals)))
      mn   <- min(nums, na.rm = TRUE); mx <- max(nums, na.rm = TRUE)
      layout_columns(col_widths = c(6, 6),
        numericInput("da_s5_samp_min", "Min (≥)", value = mn, step = 1),
        numericInput("da_s5_samp_max", "Max (≤)", value = mx, step = 1)
      )
    } else {
      uv <- sort(unique(as.character(na.omit(vals))))
      selectizeInput("da_s5_samp_cats", "Include categories",
                     choices = uv, selected = uv, multiple = TRUE,
                     options = list(placeholder = "all included…"))
    }
  })

  output$da_s5_timepoint_ui <- renderUI({
    req(rv$current_workflow == "da")
    sm  <- rv$sm_trt
    col <- input$da_s5_time_attr
    if (is.null(col) || is.null(sm) || !col %in% names(sm)) return(NULL)
    vals <- sm[[col]]
    if (.s5_is_numeric_col(vals)) {
      tagList(
        tags$p(class = "small text-muted mb-2",
               "Define intervals to create named timepoint categories, ordered top to bottom."),
        uiOutput("da_s5_interval_rows_ui"),
        actionButton("da_s5_add_interval", list(icon("plus"), " Add interval"),
                     class = "btn-sm btn-outline-secondary mt-1")
      )
    } else {
      uv <- sort(unique(as.character(na.omit(vals))))
      MAX_CAT <- 30L
      if (length(uv) > MAX_CAT)
        return(div(class = "alert alert-warning small py-1 mb-0",
                   sprintf("Too many unique values (%d > %d). Consider a numeric column.",
                           length(uv), MAX_CAT)))
      tagList(
        tags$div(class = "row small fw-semibold text-muted mb-1",
          tags$div(class = "col-1"),
          tags$div(class = "col-4", "Category value"),
          tags$div(class = "col-4", "Timepoint label"),
          tags$div(class = "col-3", "Order")
        ),
        tagList(lapply(seq_along(uv), function(i) {
          cat_val <- uv[i]
          tags$div(class = "row align-items-center mb-1",
            tags$div(class = "col-1",
              checkboxInput(paste0("da_s5_tp_inc_", i),
                            label = NULL, value = TRUE)),
            tags$div(class = "col-4 small fw-semibold", cat_val),
            tags$div(class = "col-4",
              textInput(paste0("da_s5_tp_label_", i),
                        label = NULL, value = cat_val,
                        placeholder = "Timepoint label")),
            tags$div(class = "col-3",
              numericInput(paste0("da_s5_tp_order_", i),
                           label = NULL, value = i, min = 1, step = 1))
          )
        }))
      )
    }
  })

  output$da_s5_interval_rows_ui <- renderUI({
    req(rv$current_workflow == "da")
    ids <- rv$da_s5_interval_ids
    if (length(ids) == 0)
      return(tags$p(class = "text-muted small mb-1",
                    "No intervals defined — click Add interval."))
    tagList(lapply(ids, function(iid) {
      tags$div(class = "border rounded p-2 mb-1",
        layout_columns(col_widths = c(3, 3, 4, 2),
          numericInput(paste0("da_s5_iv_min_", iid), "Min (≥)",
                       value = input[[paste0("da_s5_iv_min_", iid)]] %||% 0,
                       step = 1),
          numericInput(paste0("da_s5_iv_max_", iid), "Max (<)",
                       value = input[[paste0("da_s5_iv_max_", iid)]] %||% NA,
                       step = 1),
          textInput(paste0("da_s5_iv_label_", iid), "Label",
                    value = input[[paste0("da_s5_iv_label_", iid)]] %||%
                              sprintf("Category %s", iid)),
          div(class = "d-flex align-items-end pb-1",
              tags$button(
                class = "btn btn-sm btn-outline-danger py-0 px-1 lh-1",
                onclick = sprintf(
                  "Shiny.setInputValue('da_s5_rm_interval','%s',{priority:'event'})",
                  iid),
                icon("xmark")))
        )
      )
    }))
  })

  output$da_s5_cat_avail_ui <- renderUI({
    req(rv$current_workflow == "da", !is.null(rv$pept_meta_f),
        isTRUE(input$da_s5_cat_agg_enabled))
    col    <- input$da_s5_cat_agg_col
    pept_m <- rv$pept_meta_f
    if (is.null(col) || !col %in% names(pept_m)) return(NULL)
    sub_m <- .s5_cat_subset_pept_m(pept_m, input$da_s5_pept_attr,
                                    input$da_s5_pattern)
    cats <- sort(unique(na.omit(as.character(sub_m[[col]]))))
    if (length(cats) == 0)
      return(tags$p(class = "text-muted small mb-0", "No categories found."))
    MAX_SHOW <- 30L
    shown <- head(cats, MAX_SHOW)
    tagList(
      tags$div(class = "small text-muted mb-1",
        sprintf("%d categor%s available:", length(cats),
                if (length(cats) == 1L) "y" else "ies")),
      tags$div(class = "d-flex flex-wrap gap-1",
        lapply(shown, function(cat)
          tags$span(class = "badge bg-secondary", style = "font-size: 0.7em;", cat)),
        if (length(cats) > MAX_SHOW)
          tags$span(class = "badge bg-light text-dark border",
                    style = "font-size: 0.7em;",
                    sprintf("+ %d more", length(cats) - MAX_SHOW))
      )
    )
  })

  output$da_s5_cat_label_preview_ui <- renderUI({
    req(rv$current_workflow == "da", !is.null(rv$pept_meta_f),
        isTRUE(input$da_s5_cat_agg_enabled))
    col    <- input$da_s5_cat_agg_col
    regex  <- trimws(input$da_s5_cat_label_regex  %||% "")
    regex2 <- trimws(input$da_s5_cat_label_regex2 %||% "")
    pept_m <- rv$pept_meta_f
    if (is.null(col) || !col %in% names(pept_m) ||
        (!nchar(regex) && !nchar(regex2))) return(NULL)
    sub_m <- .s5_cat_subset_pept_m(pept_m, input$da_s5_pept_attr,
                                    input$da_s5_pattern)
    cats  <- sort(unique(na.omit(as.character(sub_m[[col]]))))
    if (length(cats) == 0) return(NULL)
    short <- .s5_shorten_labels(cats, c(regex, regex2))
    MAX_SHOW <- 6L
    tagList(
      tags$div(class = "small fw-semibold text-muted mb-1", "Preview:"),
      tagList(lapply(seq_len(min(MAX_SHOW, length(cats))), function(i) {
        tags$div(class = "small",
          tags$span(class = "text-muted",  cats[i]),
          tags$span(class = "text-primary mx-1", "→"),
          tags$span(class = "fw-semibold", short[i])
        )
      }))
    )
  })

  observeEvent(input$da_s5_add_interval, {
    req(rv$current_workflow == "da")
    id <- as.character(rv$da_s5_interval_next_id)
    rv$da_s5_interval_ids     <- c(rv$da_s5_interval_ids, id)
    rv$da_s5_interval_next_id <- rv$da_s5_interval_next_id + 1L
  })

  observeEvent(input$da_s5_rm_interval, {
    rv$da_s5_interval_ids <- setdiff(rv$da_s5_interval_ids,
                                     input$da_s5_rm_interval)
  })

  observeEvent(input$da_s5_run, {
    req(rv$current_workflow == "da", !is.null(rv$zscore_mat))
    pept_m          <- rv$pept_meta_f
    sm              <- rv$sm_trt
    zscore          <- rv$zscore_mat
    pept_attr       <- input$da_s5_pept_attr
    pattern         <- trimws(input$da_s5_pattern %||% "")
    samp_attr       <- input$da_s5_samp_attr
    ptid_col        <- input$da_s5_ptid_col
    time_attr       <- input$da_s5_time_attr
    agg_method      <- input$da_s5_agg_method %||% "mean"
    cat_agg_enabled <- isTRUE(input$da_s5_cat_agg_enabled)
    cat_agg_col     <- input$da_s5_cat_agg_col
    req(!is.null(pept_m), !is.null(sm), nchar(pattern) > 0, !is.null(time_attr))

    tryCatch({
      # 1. Peptide subset
      cats_vals <- as.character(pept_m[[pept_attr]])
      feat_ids  <- rownames(pept_m)[
        !is.na(cats_vals) &
        grepl(pattern, cats_vals, ignore.case = TRUE, perl = TRUE)]
      feat_ids <- intersect(feat_ids, rownames(zscore))
      if (length(feat_ids) == 0)
        stop(sprintf("No peptides match pattern '%s' in '%s'.", pattern, pept_attr))

      # 2. Sample subset
      sm_sub <- sm
      if (!is.null(samp_attr) && nchar(samp_attr) > 0 && samp_attr %in% names(sm)) {
        col_vals <- sm[[samp_attr]]
        if (.s5_is_numeric_col(col_vals)) {
          nums <- suppressWarnings(as.numeric(as.character(col_vals)))
          mn <- input$da_s5_samp_min; mx <- input$da_s5_samp_max
          if (!is.null(mn) && !is.null(mx))
            sm_sub <- sm[!is.na(nums) & nums >= mn & nums <= mx, , drop = FALSE]
        } else {
          cats <- input$da_s5_samp_cats
          if (!is.null(cats) && length(cats) > 0)
            sm_sub <- sm[as.character(sm[[samp_attr]]) %in% cats, , drop = FALSE]
        }
      }
      if (nrow(sm_sub) == 0) stop("No samples remain after sample filtering.")

      # 3. Build timepoint label vector
      time_col_vals <- sm_sub[[time_attr]]
      uv_full       <- sort(unique(as.character(na.omit(sm[[time_attr]]))))

      if (.s5_is_numeric_col(time_col_vals)) {
        ids <- rv$da_s5_interval_ids
        if (length(ids) == 0)
          stop("No timepoint intervals defined. Add at least one interval.")
        intervals <- lapply(ids, function(iid) {
          mn_v <- input[[paste0("da_s5_iv_min_", iid)]]
          mx_v <- input[[paste0("da_s5_iv_max_", iid)]]
          lbl  <- trimws(input[[paste0("da_s5_iv_label_", iid)]] %||% paste0("t", iid))
          list(min   = if (!is.null(mn_v)) mn_v else -Inf,
               max   = if (!is.null(mx_v) && is.finite(mx_v)) mx_v else Inf,
               label = lbl)
        })
        nums_sub   <- suppressWarnings(as.numeric(as.character(time_col_vals)))
        labels_vec <- rep(NA_character_, nrow(sm_sub))
        for (j in seq_along(intervals)) {
          iv   <- intervals[[j]]
          mn_j <- if (is.finite(iv$min)) iv$min else -Inf
          mx_j <- if (is.finite(iv$max)) iv$max else  Inf
          labels_vec[!is.na(nums_sub) & nums_sub >= mn_j & nums_sub < mx_j] <- iv$label
        }
        tp_order <- setNames(seq_along(intervals),
                             vapply(intervals, `[[`, character(1), "label"))
        tp_order <- tp_order[!duplicated(names(tp_order))]
      } else {
        included <- list()
        for (i in seq_along(uv_full)) {
          if (!isTRUE(input[[paste0("da_s5_tp_inc_", i)]])) next
          lbl <- trimws(input[[paste0("da_s5_tp_label_", i)]] %||% uv_full[i])
          ord <- input[[paste0("da_s5_tp_order_", i)]] %||% i
          included[[uv_full[i]]] <- list(label = lbl, order = as.numeric(ord))
        }
        if (length(included) == 0) stop("No categories selected for timepoint assignment.")
        samp_vals  <- as.character(sm_sub[[time_attr]])
        labels_vec <- vapply(samp_vals, function(v)
          if (v %in% names(included)) included[[v]]$label else NA_character_,
          character(1))
        tp_order <- setNames(
          vapply(names(included), function(v) included[[v]]$order, numeric(1)),
          vapply(names(included), function(v) included[[v]]$label, character(1))
        )
        tp_order <- tp_order[!duplicated(names(tp_order))]
      }

      # 4. Filter to samples with assigned timepoints in zscore
      names(labels_vec) <- rownames(sm_sub)
      valid_ids <- intersect(names(labels_vec)[!is.na(labels_vec)], colnames(zscore))
      if (length(valid_ids) == 0)
        stop("No samples have assigned timepoints. Check your interval/category settings.")

      feat_mat  <- zscore[feat_ids, valid_ids, drop = FALSE]
      tp_labels <- labels_vec[valid_ids]

      # 5. Ordered factor levels
      all_lbls    <- unique(tp_labels[!is.na(tp_labels)])
      order_vals  <- tp_order[all_lbls]; order_vals[is.na(order_vals)] <- Inf
      sorted_lbls <- all_lbls[order(order_vals)]

      # Helper: aggregate a finite numeric vector by method
      .agg_vec <- function(z_vec, method) {
        z_vec <- z_vec[is.finite(z_vec)]
        if (length(z_vec) == 0) return(NA_real_)
        switch(method,
          mean     = mean(z_vec),
          sum      = sum(z_vec),
          stouffer = sum(z_vec) / sqrt(length(z_vec))
        )
      }

      # 6. Per-sample aggregate across peptides (then group by PTID if set)
      per_samp_agg <- switch(agg_method,
        mean     = colMeans(feat_mat, na.rm = TRUE),
        sum      = colSums(feat_mat,  na.rm = TRUE),
        stouffer = {
          n <- colSums(!is.na(feat_mat)); s <- colSums(feat_mat, na.rm = TRUE)
          ifelse(n > 0, s / sqrt(n), NA_real_)
        }
      )
      use_ptid <- !is.null(ptid_col) && nchar(ptid_col) > 0 &&
                  ptid_col %in% names(sm_sub)
      raw_pt_df <- data.frame(
        ptid      = if (use_ptid) as.character(sm_sub[valid_ids, ptid_col])
                    else valid_ids,
        aggregate = as.numeric(per_samp_agg),
        timepoint = factor(tp_labels, levels = sorted_lbls),
        stringsAsFactors = FALSE
      )
      # Average replicates within PTID × timepoint → one point per patient per timepoint
      pt_agg_df <- aggregate(aggregate ~ ptid + timepoint,
                             data = raw_pt_df,
                             FUN  = function(x) mean(x, na.rm = TRUE))
      pt_agg_df$timepoint <- factor(pt_agg_df$timepoint, levels = sorted_lbls)

      # 7. One aggregate value per timepoint for plot 2 (aggregate of patient values)
      agg_line_df <- do.call(rbind, lapply(sorted_lbls, function(lbl) {
        sub <- pt_agg_df[as.character(pt_agg_df$timepoint) == lbl, "aggregate"]
        data.frame(timepoint = lbl, aggregate = .agg_vec(sub, agg_method),
                   stringsAsFactors = FALSE)
      }))
      agg_line_df$timepoint <- factor(agg_line_df$timepoint, levels = sorted_lbls)

      # 8. Per-subcategory aggregation for plot 3 (optional)
      cat_agg_df <- NULL
      if (cat_agg_enabled && !is.null(cat_agg_col) && cat_agg_col %in% names(pept_m)) {
        sub_cats    <- as.character(pept_m[[cat_agg_col]][match(feat_ids, rownames(pept_m))])
        unique_cats <- sort(unique(na.omit(sub_cats)))
        # Per-category peptide count (used for "(n=X)" legend labels in Plot 3)
        cat_n_pept  <- setNames(tabulate(match(sub_cats, unique_cats)), unique_cats)
        if (length(unique_cats) > 0) {
          cat_agg_df <- do.call(rbind, lapply(unique_cats, function(cat) {
            cat_idx <- !is.na(sub_cats) & sub_cats == cat
            if (!any(cat_idx)) return(NULL)
            cat_mat <- feat_mat[cat_idx, , drop = FALSE]
            do.call(rbind, lapply(sorted_lbls, function(lbl) {
              samp_tp <- valid_ids[tp_labels == lbl]
              z_vec   <- as.vector(cat_mat[, samp_tp, drop = FALSE])
              data.frame(timepoint = lbl, aggregate = .agg_vec(z_vec, agg_method),
                         category = cat, stringsAsFactors = FALSE)
            }))
          }))
          if (!is.null(cat_agg_df))
            cat_agg_df$timepoint <- factor(cat_agg_df$timepoint, levels = sorted_lbls)
        }
      } else {
        cat_n_pept <- integer(0)
      }

      full_cat_vals <- if (cat_agg_enabled && !is.null(cat_agg_col) &&
                           cat_agg_col %in% names(pept_m))
        sort(unique(na.omit(as.character(pept_m[[cat_agg_col]]))))
      else character(0)

      rv$da_s5_res <- list(
        ok            = TRUE,
        pt_agg_df     = pt_agg_df,
        agg_line_df   = agg_line_df,
        cat_agg_df    = cat_agg_df,
        cat_agg_col   = if (cat_agg_enabled) cat_agg_col else NULL,
        full_cat_vals = full_cat_vals,
        cat_n_pept    = cat_n_pept,
        sorted_lbls   = sorted_lbls,
        n_peptides    = length(feat_ids),
        n_samples     = length(valid_ids),
        pept_attr     = pept_attr,
        pattern       = pattern,
        time_attr     = time_attr,
        agg_method    = agg_method
      )
    }, error = function(e) {
      rv$da_s5_res <- list(ok = FALSE, error = conditionMessage(e))
    })
  })

  output$da_s5_results_ui <- renderUI({
    if (is.null(rv$da_s5_res))
      return(tags$div(class = "step-placeholder mt-4",
        icon("chart-line"), tags$h5("Configure and run Time-series Analysis"),
        tags$p("Select peptides, samples, and time variable, then click Run.")))
    res <- rv$da_s5_res
    if (!isTRUE(res$ok))
      return(.err_alert(res$error, "mt-2"))
    has_p3 <- !is.null(res$cat_agg_df)
    tagList(
      layout_columns(col_widths = c(6, 6),
        val_card("ok", "Peptides",
                 sprintf("%s ~ /%s/ | %d peptides",
                         res$pept_attr, res$pattern, res$n_peptides)),
        val_card("ok", "Samples & timepoints",
                 sprintf("%d samples across %d timepoint%s: %s",
                         res$n_samples, length(res$sorted_lbls),
                         if (length(res$sorted_lbls) == 1L) "" else "s",
                         paste(res$sorted_lbls, collapse = " → ")))
      ),
      div(class = "d-flex justify-content-end mt-2 mb-1",
          downloadButton("da_s5_dl_grid", label = NULL,
                         class = "btn-sm btn-outline-secondary")),
      tags$div(class = "mt-1",
        layout_columns(col_widths = c(6, 6),
          tags$div(style = "height: 420px;",
            plotOutput("da_s5_p1_box",  height = "100%")),
          tags$div(style = "height: 420px;",
            plotOutput("da_s5_p2_line", height = "100%"))
        )
      ),
      if (has_p3)
        tags$div(class = "mt-2",
          tags$div(style = "height: 380px;",
            plotOutput("da_s5_p3_line", height = "100%")))
    )
  })

  output$da_s5_p1_box <- renderPlot({
    res  <- rv$da_s5_res; req(isTRUE(res$ok))
    df   <- res$pt_agg_df[!is.na(res$pt_agg_df$timepoint) &
                          is.finite(res$pt_agg_df$aggregate), ]
    lvls <- res$sorted_lbls
    pal  <- .assign_cat_colors(lvls)
    y_label <- switch(res$agg_method,
      mean     = "Mean Z-score",
      sum      = "Sum of Z-scores",
      stouffer = "Stouffer score (sum / √n)"
    )
    n_pts <- nrow(df)
    p <- ggplot(df, aes(x = timepoint, y = aggregate)) +
      geom_boxplot(aes(fill = timepoint), alpha = 0.35, outlier.shape = NA,
                   width = 0.5, color = "#333333", linewidth = 0.6) +
      geom_jitter(aes(color = timepoint), width = 0.2, size = 2.5, alpha = 0.75) +
      scale_fill_manual(values  = pal, guide = "none") +
      scale_color_manual(values = pal, guide = "none") +
      scale_x_discrete(limits = lvls) +
      labs(x = res$time_attr, y = y_label,
           title = sprintf("Plot 1 — Per-patient reactivity\n%s: /%s/",
                           res$pept_attr, res$pattern),
           subtitle = sprintf("%d peptides  ·  %d patients",
                              res$n_peptides, n_pts)) +
      theme_classic(base_size = 12)
    print(p)
  }, res = 130)

  output$da_s5_p2_line <- renderPlot({
    res  <- rv$da_s5_res; req(isTRUE(res$ok))
    df   <- res$agg_line_df
    lvls <- res$sorted_lbls
    pal  <- .assign_cat_colors(lvls)
    y_label <- switch(res$agg_method,
      mean     = "Mean Z-score",
      sum      = "Sum of Z-scores",
      stouffer = "Stouffer score (sum / √n)"
    )
    p <- ggplot(df, aes(x = timepoint, y = aggregate, group = 1)) +
      geom_line(color = "#2c7bb6", linewidth = 1) +
      geom_point(aes(fill = timepoint), shape = 21, size = 4, color = "white",
                 stroke = 1.2) +
      scale_fill_manual(values = pal, guide = "none") +
      scale_x_discrete(limits = lvls) +
      labs(x = res$time_attr, y = y_label,
           title = sprintf("Plot 2 — Aggregate reactivity (all peptides)"),
           subtitle = sprintf("%s across %d peptides  ·  %d samples",
                              y_label, res$n_peptides, res$n_samples)) +
      theme_classic(base_size = 12)
    print(p)
  }, res = 130)

  output$da_s5_p3_line <- renderPlot({
    res   <- rv$da_s5_res; req(isTRUE(res$ok), !is.null(res$cat_agg_df))
    df    <- res$cat_agg_df[!is.na(res$cat_agg_df$timepoint), ]
    lvls  <- res$sorted_lbls
    regex  <- trimws(input$da_s5_cat_label_regex  %||% "")
    regex2 <- trimws(input$da_s5_cat_label_regex2 %||% "")
    # Apply label shortening (primary then fallback)
    orig_cats  <- sort(unique(df$category))
    short_cats <- .s5_shorten_labels(orig_cats, c(regex, regex2))
    # Append (n=X) peptide count to each legend label
    cat_n   <- res$cat_n_pept
    n_sfx   <- ifelse(orig_cats %in% names(cat_n),
                      sprintf(" (n=%d)", cat_n[orig_cats]), "")
    labeled_cats <- paste0(short_cats, n_sfx)
    df$category  <- labeled_cats[match(df$category, orig_cats)]
    cats <- sort(unique(df$category))
    # Same palette logic as targeted analysis: assign over full column so the
    # same organism always gets the same colour regardless of which subset is shown.
    full_orig <- res$full_cat_vals
    pal <- if (length(full_orig) > 0 && length(orig_cats) > 0) {
      pal_full  <- .assign_cat_colors_distinct(full_orig)
      pal_sub   <- pal_full[orig_cats]
      names(pal_sub) <- labeled_cats
      pal_sub[!duplicated(names(pal_sub))]
    } else {
      .assign_cat_colors_distinct(cats)
    }
    y_label <- switch(res$agg_method,
      mean     = "Mean Z-score",
      sum      = "Sum of Z-scores",
      stouffer = "Stouffer score (sum / √n)"
    )
    leg_nrow <- max(1L, ceiling(length(cats) / 4L))
    p <- ggplot(df, aes(x = timepoint, y = aggregate,
                        color = category, group = category)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 3) +
      scale_color_manual(values = pal, name = res$cat_agg_col) +
      scale_x_discrete(limits = lvls) +
      guides(color = guide_legend(nrow = leg_nrow)) +
      labs(x = res$time_attr, y = y_label,
           title = sprintf("Plot 3 — Aggregate reactivity by %s", res$cat_agg_col),
           subtitle = sprintf("%s per subcategory  ·  %d peptides  ·  %d patients",
                              y_label, res$n_peptides, nrow(res$pt_agg_df))) +
      theme_classic(base_size = 12) +
      theme(legend.position = "right")
    print(p)
  }, res = 130)

  output$da_s5_dl_grid <- downloadHandler(
    filename = function()
      paste0("timeseries_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      res <- isolate(rv$da_s5_res)
      req(isTRUE(res$ok))
      lvls <- res$sorted_lbls
      pal  <- .assign_cat_colors(lvls)
      y_label <- switch(res$agg_method,
        mean     = "Mean Z-score",
        sum      = "Sum of Z-scores",
        stouffer = "Stouffer score (sum / √n)"
      )

      # Plot 1
      df1 <- res$pt_agg_df[!is.na(res$pt_agg_df$timepoint) &
                           is.finite(res$pt_agg_df$aggregate), ]
      p1 <- ggplot(df1, aes(x = timepoint, y = aggregate)) +
        geom_boxplot(aes(fill = timepoint), alpha = 0.35, outlier.shape = NA,
                     width = 0.5, color = "#333333", linewidth = 0.6) +
        geom_jitter(aes(color = timepoint), width = 0.2, size = 2.5, alpha = 0.75) +
        scale_fill_manual(values  = pal, guide = "none") +
        scale_color_manual(values = pal, guide = "none") +
        scale_x_discrete(limits = lvls) +
        labs(x = res$time_attr, y = y_label,
             title = sprintf("Plot 1 — Per-patient reactivity\n%s: /%s/",
                             res$pept_attr, res$pattern),
             subtitle = sprintf("%d peptides  ·  %d patients",
                                res$n_peptides, nrow(df1))) +
        theme_classic(base_size = 12)

      # Plot 2
      df2 <- res$agg_line_df
      p2 <- ggplot(df2, aes(x = timepoint, y = aggregate, group = 1)) +
        geom_line(color = "#2c7bb6", linewidth = 1) +
        geom_point(aes(fill = timepoint), shape = 21, size = 4,
                   color = "white", stroke = 1.2) +
        scale_fill_manual(values = pal, guide = "none") +
        scale_x_discrete(limits = lvls) +
        labs(x = res$time_attr, y = y_label,
             title = "Plot 2 — Aggregate reactivity (all peptides)",
             subtitle = sprintf("%s  ·  %d peptides  ·  %d samples",
                                y_label, res$n_peptides, res$n_samples)) +
        theme_classic(base_size = 12)

      has_p3 <- !is.null(res$cat_agg_df)
      if (has_p3) {
        df3      <- res$cat_agg_df[!is.na(res$cat_agg_df$timepoint), ]
        regex_dl  <- trimws(isolate(input$da_s5_cat_label_regex)  %||% "")
        regex2_dl <- trimws(isolate(input$da_s5_cat_label_regex2) %||% "")
        orig_cats3  <- sort(unique(df3$category))
        short_cats3 <- .s5_shorten_labels(orig_cats3, c(regex_dl, regex2_dl))
        cat_n3      <- res$cat_n_pept
        n_sfx3      <- ifelse(orig_cats3 %in% names(cat_n3),
                              sprintf(" (n=%d)", cat_n3[orig_cats3]), "")
        labeled_cats3 <- paste0(short_cats3, n_sfx3)
        df3$category  <- labeled_cats3[match(df3$category, orig_cats3)]
        cats <- sort(unique(df3$category))
        full_orig3 <- res$full_cat_vals
        pal3 <- if (length(full_orig3) > 0 && length(orig_cats3) > 0) {
          pf3        <- .assign_cat_colors_distinct(full_orig3)
          ps3        <- pf3[orig_cats3]
          names(ps3) <- labeled_cats3
          ps3[!duplicated(names(ps3))]
        } else {
          .assign_cat_colors_distinct(cats)
        }
        n_cats <- length(cats)
        p3 <- ggplot(df3, aes(x = timepoint, y = aggregate,
                               color = category, group = category)) +
          geom_line(linewidth = 0.8) +
          geom_point(size = 3) +
          scale_color_manual(values = pal3, name = res$cat_agg_col) +
          scale_x_discrete(limits = lvls) +
          guides(color = guide_legend(nrow = max(1L, ceiling(n_cats / 4L)))) +
          labs(x = res$time_attr, y = y_label,
               title = sprintf("Plot 3 — Aggregate by %s", res$cat_agg_col),
               subtitle = sprintf("%s per subcategory  ·  %d peptides",
                                  y_label, res$n_peptides)) +
          theme_classic(base_size = 12) +
          theme(legend.position = "right")
        top_row <- cowplot::plot_grid(p1, p2, ncol = 2L,
                                      labels = c("A", "B"), label_size = 11)
        full    <- cowplot::plot_grid(top_row, p3, ncol = 1L,
                                      rel_heights = c(1, 0.85),
                                      labels = c("", "C"), label_size = 11)
        ggsave(file, full, width = 14, height = 12, dpi = 180)
      } else {
        full <- cowplot::plot_grid(p1, p2, ncol = 2L,
                                   labels = c("A", "B"), label_size = 11)
        ggsave(file, full, width = 14, height = 6, dpi = 180)
      }
    }
  )

  # ════════════════════════════════════════════════════════════════════════════
  # NDA WORKFLOW — SERVER
  # ════════════════════════════════════════════════════════════════════════════

  # ── Sidebar nav ──────────────────────────────────────────────────────────────
  output$nda_nav_ui <- renderUI({
    steps <- list(
      list("nda-s0", 0L, "Load & Contrasts", TRUE,              isTRUE(rv$nda_s0_done)),
      list("nda-s1", 1L, "edgeR Results",    isTRUE(rv$nda_s0_done), isTRUE(rv$nda_s1_done)),
      list("nda-s2", 2L, "MCMC (placeholder)", isTRUE(rv$nda_s1_done), FALSE),
      list("nda-s3", 3L, "Time-series",      isTRUE(rv$nda_s1_done), FALSE)
    )
    tags$div(class = "step-nav", Filter(Negate(is.null), lapply(steps, function(s) {
      sec_id <- s[[1]]; num <- s[[2]]; lbl <- s[[3]]
      visible <- s[[4]]; done <- s[[5]]
      if (!visible) return(NULL)
      state <- if (done) "done" else "current"
      onclick_js <- sprintf(
        "document.getElementById('%s').scrollIntoView({behavior:'smooth',block:'start'})", sec_id)
      tags$div(onclick = onclick_js, style = "cursor:pointer;",
               step_nav_item(num, lbl, state))
    })))
  })

  # ── Section 0: Load RDS ──────────────────────────────────────────────────────

  observeEvent(input$nda_rds_file, {
    req(input$nda_rds_file)
    rv$nda_loaded     <- FALSE
    rv$nda_load_error <- NULL
    withProgress(message = "Loading Result RDS…", {
      tryCatch({
        obj <- readRDS(input$nda_rds_file$datapath)
        if (!is(obj, "SummarizedExperiment"))
          stop("Expected a SummarizedExperiment. Got: ", class(obj)[1])
        if (!"zscore" %in% assayNames(obj))
          stop("Missing 'zscore' assay.")
        if (!"edgeR_hits" %in% assayNames(obj))
          stop("Missing 'edgeR_hits' assay — is this a post-BEER result RDS?")

        rv$nda_zscore     <- as.matrix(assay(obj, "zscore"))
        rv$nda_logfc      <- if ("edgeR_logfc"   %in% assayNames(obj)) as.matrix(assay(obj, "edgeR_logfc"))   else NULL
        rv$nda_logpval    <- if ("edgeR_logpval" %in% assayNames(obj)) as.matrix(assay(obj, "edgeR_logpval")) else NULL
        rv$nda_edger_hits <- if ("edgeR_hits"    %in% assayNames(obj)) as.matrix(assay(obj, "edgeR_hits"))    else NULL
        rv$nda_beer_hits  <- if ("beer_hits"     %in% assayNames(obj)) as.matrix(assay(obj, "beer_hits"))     else NULL

        sm <- as.data.frame(colData(obj))
        pm <- tryCatch(as.data.frame(rowData(obj)), error = function(e) NULL)
        if (!is.null(pm) && nrow(pm) == 0) pm <- NULL

        rv$nda_sm     <- sm
        rv$nda_pept_m <- pm
        rv$nda_loaded <- TRUE
      }, error = function(e) {
        rv$nda_load_error <- conditionMessage(e)
      })
    })
  })

  output$nda_load_status_ui <- renderUI({
    err <- rv$nda_load_error
    if (!is.null(err))
      return(div(class = "alert alert-danger small py-2",
                 icon("triangle-exclamation"), " ", err))
    if (!isTRUE(rv$nda_loaded))
      return(tags$p(class = "text-muted small mb-0",
                    "Browse and select a .rds file to load."))
    zs   <- rv$nda_zscore
    eh   <- rv$nda_edger_hits
    bh   <- rv$nda_beer_hits
    n_eh <- if (!is.null(eh)) sum(rowSums(eh) > 0) else 0L
    n_bh <- if (!is.null(bh)) sum(rowSums(bh) > 0) else 0L
    tagList(
      val_card("ok", "RDS loaded",
               sprintf("%s peptides × %s samples",
                       format(nrow(zs), big.mark = ","), ncol(zs))),
      tags$div(class = "mt-2",
        val_card(if (n_eh > 0) "ok" else "warn", "edgeR hits",
                 sprintf("%s peptides with ≥ 1 trusted hit",
                         format(n_eh, big.mark = ",")))
      ),
      if (!is.null(bh))
        tags$div(class = "mt-2",
          val_card("ok", "BEER hits",
                   sprintf("%s peptides with ≥ 1 trusted hit",
                           format(n_bh, big.mark = ",")))
        )
    )
  })

  output$nda_contrast_section_ui <- renderUI({
    if (!isTRUE(rv$nda_loaded)) return(NULL)
    sm      <- rv$nda_sm; req(!is.null(sm))
    sm_cols <- names(sm)
    def_attr <- sm_cols[1]
    tagList(
      tags$hr(class = "my-3"),
      tags$h6("Define Contrasts", class = "fw-semibold mb-2"),
      layout_columns(col_widths = c(5, 7),
        tags$div(style = "position: relative; z-index: 10;",
          tags$h6("Contrast definition", class = "fw-semibold mb-2"),
          selectInput("nda_attr_col", "Attribute column",
                      choices = sm_cols, selected = def_attr),
          uiOutput("nda_class_selectors"),
          tags$hr(class = "my-2"),
          tags$h6("Additional Filters", class = "fw-semibold mb-1"),
          tags$p(class = "text-muted small mb-2",
                 "Restrict the sample pool before splitting by class."),
          uiOutput("nda_filter_rows_ui"),
          actionButton("nda_add_filter", list(icon("plus"), " Add filter"),
                       class = "btn-sm btn-outline-secondary mt-1"),
          tags$hr(class = "my-2"),
          uiOutput("nda_preview_ui"),
          uiOutput("nda_contrast_name_ui"),
          div(class = "d-flex justify-content-end mt-2",
              uiOutput("nda_add_contrast_btn")),
          if (isTRUE(rv$nda_s0_done))
            tags$div(class = "mt-2",
              div(class = "alert alert-success small py-2",
                  icon("circle-check"), " Contrasts saved — scroll down to continue."))
          else if (length(rv$nda_contrasts) > 0)
            div(class = "d-flex justify-content-end mt-2",
                actionButton("nda_save_contrasts",
                             list(icon("floppy-disk"), " Save & Continue"),
                             class = "btn-primary"))
          else NULL
        ),
        tags$div(style = "position: relative; z-index: 1;",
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
                   "TSV recommended — allows commas inside filter values. ",
                   "CSV also accepted but commas in filter values must be avoided."),
            fileInput("nda_import_file", NULL,
                      accept = c(".tsv", ".txt", ".tab", ".csv"),
                      placeholder = "No file selected",
                      buttonLabel = list(icon("table"), " Browse")),
            uiOutput("nda_import_result_ui")
          ),
          tags$h6("Defined Contrasts", class = "fw-semibold mb-2"),
          tags$p(class = "text-muted small mb-2",
                 "Each contrast defines two groups to compare in Section 1."),
          uiOutput("nda_contrast_list_ui")
        )
      )
    )
  })

  output$nda_class_selectors <- renderUI({
    req(rv$current_workflow == "nda", isTRUE(rv$nda_loaded))
    meta <- rv$nda_sm; req(!is.null(meta))
    attr <- input$nda_attr_col; req(!is.null(attr), attr %in% names(meta))
    vals <- sort(unique(as.character(meta[[attr]])))
    c1   <- if (!is.null(input$nda_class1) && input$nda_class1 %in% vals) input$nda_class1 else vals[1]
    c2   <- if (!is.null(input$nda_class2) && input$nda_class2 %in% vals) input$nda_class2 else vals[min(2L, length(vals))]
    layout_columns(col_widths = c(6, 6),
      selectInput("nda_class1", "Class 1", choices = vals, selected = c1),
      selectInput("nda_class2", "Class 2", choices = vals, selected = c2)
    )
  })

  output$nda_filter_rows_ui <- renderUI({
    req(rv$current_workflow == "nda", isTRUE(rv$nda_loaded))
    ids  <- rv$nda_filter_ids
    meta <- rv$nda_sm
    if (length(ids) == 0)
      return(tags$p(class = "text-muted small mb-1", "No extra filters."))
    tagList(lapply(ids, function(fid) {
      col_id  <- paste0("nda_f_col_",  fid)
      vals_id <- paste0("nda_f_vals_", fid)
      min_id  <- paste0("nda_f_min_",  fid)
      max_id  <- paste0("nda_f_max_",  fid)
      sel_col <- input[[col_id]] %||% names(meta)[1]
      if (!sel_col %in% names(meta)) sel_col <- names(meta)[1]
      cd      <- meta[[sel_col]]
      is_num  <- is.numeric(cd)
      val_ui  <- if (is_num) {
        mn <- min(cd, na.rm = TRUE); mx <- max(cd, na.rm = TRUE)
        layout_columns(col_widths = c(6, 6),
          numericInput(min_id, "Min", value = input[[min_id]] %||% mn, step = 1),
          numericInput(max_id, "Max", value = input[[max_id]] %||% mx, step = 1))
      } else {
        uv  <- sort(unique(as.character(cd)))
        cur <- input[[vals_id]]
        cur <- if (!is.null(cur)) cur[cur %in% uv] else NULL
        selectizeInput(vals_id, "Values (include)", choices = uv, selected = cur,
                       multiple = TRUE, options = list(placeholder = "all values included…"))
      }
      tags$div(class = "border rounded p-2 mb-2",
        tags$div(class = "d-flex justify-content-between align-items-center mb-1",
          tags$small(class = "fw-semibold text-muted", sprintf("Filter %s", fid)),
          tags$button(class = "btn btn-sm btn-outline-danger py-0 px-1 lh-1",
            onclick = sprintf(
              "Shiny.setInputValue('nda_rm_filter_id','%s',{priority:'event'})", fid),
            icon("xmark"))
        ),
        selectInput(col_id, NULL, choices = names(meta), selected = sel_col),
        val_ui
      )
    }))
  })

  observeEvent(input$nda_add_filter, {
    req(rv$current_workflow == "nda")
    id                 <- as.character(rv$nda_filter_next)
    rv$nda_filter_ids  <- c(rv$nda_filter_ids, id)
    rv$nda_filter_next <- rv$nda_filter_next + 1L
  })

  observeEvent(input$nda_rm_filter_id, {
    rv$nda_filter_ids <- setdiff(rv$nda_filter_ids, input$nda_rm_filter_id)
  })

  nda_read_filters <- function() {
    meta <- rv$nda_sm
    Filter(Negate(is.null), lapply(rv$nda_filter_ids, function(fid) {
      col <- input[[paste0("nda_f_col_", fid)]]
      if (is.null(col) || !col %in% names(meta)) return(NULL)
      cd <- meta[[col]]
      if (is.numeric(cd)) {
        mn <- input[[paste0("nda_f_min_", fid)]]; mx <- input[[paste0("nda_f_max_", fid)]]
        if (!is.null(mn) && !is.null(mx)) list(col = col, type = "numeric", min = mn, max = mx)
        else NULL
      } else {
        vals <- input[[paste0("nda_f_vals_", fid)]]
        if (!is.null(vals) && length(vals) > 0) list(col = col, type = "categorical", vals = vals)
        else NULL
      }
    }))
  }

  output$nda_preview_ui <- renderUI({
    req(rv$current_workflow == "nda", isTRUE(rv$nda_loaded))
    meta <- rv$nda_sm; attr <- input$nda_attr_col
    c1 <- input$nda_class1; c2 <- input$nda_class2
    req(!is.null(meta), !is.null(attr), attr %in% names(meta), !is.null(c1), !is.null(c2))
    df   <- apply_stored_filters(meta, nda_read_filters())
    vals <- as.character(df[[attr]])
    n1   <- sum(vals == c1, na.rm = TRUE); n2 <- sum(vals == c2, na.rm = TRUE)
    st   <- if (n1 >= 2 && n2 >= 2 && c1 != c2) "ok" else "warn"
    tags$div(class = "mb-2",
      val_card(st, "Sample preview",
               sprintf("After filters: %d total  |  %s: %d  ·  %s: %d",
                       nrow(df), c1, n1, c2, n2)))
  })

  output$nda_contrast_name_ui <- renderUI({
    req(rv$current_workflow == "nda", isTRUE(rv$nda_loaded))
    c1   <- input$nda_class1 %||% ""; c2 <- input$nda_class2 %||% ""
    auto <- if (nchar(c1) && nchar(c2)) paste0(c1, "_vs_", c2) else ""
    textInput("nda_contrast_name", "Contrast name", value = auto,
              placeholder = "e.g. Case_vs_Control")
  })

  output$nda_add_contrast_btn <- renderUI({
    req(rv$current_workflow == "nda", isTRUE(rv$nda_loaded))
    c1 <- input$nda_class1; c2 <- input$nda_class2
    nm <- trimws(input$nda_contrast_name %||% "")
    ok <- !is.null(c1) && !is.null(c2) && c1 != c2 &&
          nchar(nm) > 0 && !nm %in% names(rv$nda_contrasts)
    if (ok)
      actionButton("nda_add_contrast", list(icon("plus-circle"), " Add Contrast"),
                   class = "btn-success")
    else
      tags$button(list(icon("plus-circle"), " Add Contrast"),
                  class = "btn btn-secondary", disabled = NA)
  })

  observeEvent(input$nda_add_contrast, {
    req(rv$current_workflow == "nda", isTRUE(rv$nda_loaded))
    meta <- rv$nda_sm; attr <- input$nda_attr_col
    c1   <- input$nda_class1; c2 <- input$nda_class2
    nm   <- trimws(input$nda_contrast_name %||% "")
    req(!is.null(meta), !is.null(attr), attr %in% names(meta),
        !is.null(c1), !is.null(c2), c1 != c2, nchar(nm) > 0)
    rv$nda_contrasts[[nm]] <- list(
      name      = nm,
      attribute = attr,
      class1    = c1,
      class2    = c2,
      filters   = nda_read_filters()
    )
  })

  output$nda_contrast_list_ui <- renderUI({
    cts <- rv$nda_contrasts
    if (length(cts) == 0)
      return(tags$p(class = "text-muted small", "No contrasts defined yet."))
    tagList(lapply(seq_along(cts), function(i) {
      ct <- cts[[i]]
      tags$div(class = "border rounded p-2 mb-2 d-flex justify-content-between align-items-start",
        tags$div(
          tags$div(class = "fw-semibold small", ct$name),
          tags$div(class = "text-muted small",
                   sprintf("%s: %s vs %s", ct$attribute, ct$class1, ct$class2))
        ),
        tags$button(class = "btn btn-sm btn-outline-danger py-0 px-1 lh-1",
          onclick = sprintf(
            "Shiny.setInputValue('nda_rm_contrast','%s',{priority:'event'})", ct$name),
          icon("xmark"))
      )
    }))
  })

  observeEvent(input$nda_rm_contrast, {
    rv$nda_contrasts[[input$nda_rm_contrast]] <- NULL
  })

  # ── Contrast TSV import ───────────────────────────────────────────────────────

  observeEvent(input$nda_import_file, {
    req(input$nda_import_file, rv$current_workflow == "nda")
    rv$nda_import_parsed <- NULL
    withProgress(message = "Parsing contrast file…", {
      tryCatch({
        path <- input$nda_import_file$datapath
        df   <- NULL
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
          if (!is.null(candidate) && ncol(candidate) >= 4) { df <- candidate; break }
        }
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
        if (is.null(df))
          stop("Could not parse file — expected ≥ 4 columns (tried tab, comma, semicolon, whitespace).")
        rv$nda_import_parsed <- parse_contrast_csv(df, rv$nda_sm)
      }, error = function(e) {
        rv$nda_import_parsed <- list(contrasts = list(), errors = conditionMessage(e))
      })
    })
  })

  output$nda_import_result_ui <- renderUI({
    req(rv$current_workflow == "nda")
    p <- rv$nda_import_parsed
    if (is.null(p)) return(NULL)
    n_ok  <- length(p$contrasts)
    n_err <- length(p$errors)
    tagList(
      if (n_err > 0)
        div(class = "alert alert-warning small py-1 mb-1",
            tags$ul(class = "mb-0 ps-3", lapply(p$errors, tags$li))),
      if (n_ok > 0)
        tagList(
          tags$p(class = "small text-success mb-1",
                 sprintf("%d contrast(s) ready to import.", n_ok)),
          tags$ul(class = "small mb-2 ps-3",
                  lapply(names(p$contrasts), function(nm) {
                    ct <- p$contrasts[[nm]]
                    tags$li(sprintf("%s: %s (n=%d) vs %s (n=%d)",
                                    nm, ct$class1, ct$n_class1, ct$class2, ct$n_class2))
                  })),
          actionButton("nda_import_add",
                       list(icon("file-import"), sprintf(" Add %d contrast(s)", n_ok)),
                       class = "btn-sm btn-success")
        )
      else if (n_err == 0)
        tags$p(class = "text-muted small", "No valid contrasts found in file.")
    )
  })

  observeEvent(input$nda_import_add, {
    req(!is.null(rv$nda_import_parsed), length(rv$nda_import_parsed$contrasts) > 0)
    for (nm in names(rv$nda_import_parsed$contrasts))
      rv$nda_contrasts[[nm]] <- rv$nda_import_parsed$contrasts[[nm]]
    rv$nda_import_parsed <- NULL
  })

  observeEvent(input$nda_save_contrasts, {
    req(rv$current_workflow == "nda", length(rv$nda_contrasts) > 0)
    rv$nda_s0_done <- TRUE
    session$sendCustomMessage("scrollToSection", "nda-s1")
  })

  # ── Section 1: edgeR ─────────────────────────────────────────────────────────

  output$nda_s1_mask_info_ui <- renderUI({
    req(isTRUE(rv$nda_s0_done))
    zs <- rv$nda_zscore; eh <- rv$nda_edger_hits
    req(!is.null(zs), !is.null(eh))
    # Align hits to zscore rows
    shared_r <- intersect(rownames(zs), rownames(eh))
    n_total  <- length(shared_r)
    hits_sub <- eh[shared_r, intersect(colnames(zs), colnames(eh)), drop = FALSE]
    n_hit    <- sum(rowSums(hits_sub) > 0)
    n_drop   <- n_total - n_hit
    layout_columns(col_widths = c(4, 4, 4),
      val_card("ok", "Peptides in zscore", format(n_total, big.mark = ",")),
      val_card("ok", "With ≥1 edgeR hit",
               sprintf("%s peptides (%.1f%%)", format(n_hit, big.mark = ","),
                       100 * n_hit / max(n_total, 1))),
      val_card("warn", "All-untrusted (will be dropped)",
               sprintf("%s peptides discarded", format(n_drop, big.mark = ",")))
    )
  })

  observeEvent(input$nda_s1_run, {
    req(rv$current_workflow == "nda", isTRUE(rv$nda_s0_done))
    req(!is.null(input$nda_s1_contrast),
        input$nda_s1_contrast %in% names(rv$nda_contrasts))

    rv$nda_s1_res <- withProgress(message = "Running edgeR analysis…", {
      tryCatch({
        ct      <- rv$nda_contrasts[[input$nda_s1_contrast]]
        zs      <- rv$nda_zscore
        eh      <- rv$nda_edger_hits
        sm      <- rv$nda_sm
        pept_m  <- rv$nda_pept_m

        # Apply edgeR mask: keep peptides with ≥1 hit, zero-replace untrusted cells
        shared_r <- intersect(rownames(zs), rownames(eh))
        shared_c <- intersect(colnames(zs), colnames(eh))
        hits_sub <- eh[shared_r, shared_c, drop = FALSE]
        keep_r   <- shared_r[rowSums(hits_sub) > 0]
        if (length(keep_r) == 0) stop("No peptides with edgeR hits found.")
        zs_m  <- zs[keep_r, shared_c, drop = FALSE]
        eh_m  <- hits_sub[keep_r, , drop = FALSE]
        zs_m  <- ifelse(eh_m, zs_m, 0)

        setProgress(0.2, detail = "Running DA analysis…")
        res <- .run_da_analysis(
          ct          = ct,
          zscore      = zs_m,
          pept_m      = pept_m,
          sm          = sm,
          mask_choice = "none",
          bb          = FALSE,
          level       = "peptide",
          z_thres     = 3,
          fpval       = input$nda_s1_fpval   %||% 0.05,
          wilcox_pval = input$nda_s1_fpval   %||% 0.05,
          fdelta      = input$nda_s1_fdelta   %||% 1,
          n_pca       = as.integer(input$nda_s1_n_pca %||% 1000L),
          shape_col   = input$nda_s1_shape_col %||% ct$attribute,
          color_col   = input$nda_s1_color_col,
          annot_col   = input$nda_s1_annot_col %||%
                        detect_col_name(names(pept_m), c("Species","Organism","species","organism")),
          pval_mask   = NULL,
          padj_mask   = NULL,
          progress_fn = function(v, d) setProgress(0.2 + v * 0.8, detail = d)
        )
        res$edger_logfc_mat <- rv$nda_logfc
        res
      }, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    })

    if (isTRUE(rv$nda_s1_res$ok)) {
      rv$nda_s1_done <- TRUE
      session$sendCustomMessage("scrollToSection", "nda-s1")
    }
  })

  output$nda_s1_results_ui <- renderUI({
    if (is.null(rv$nda_s1_res))
      return(tags$div(class = "step-placeholder mt-4",
                      icon("chart-column", class = "fa"),
                      tags$h5("Configure and click Run"),
                      tags$p("Select a contrast and click Run to generate plots.")))
    res <- rv$nda_s1_res
    if (!isTRUE(res$ok)) return(.err_alert(res$error, "mt-2"))

    n_up   <- sum(res$wilcox_tbl$DE == "UP",   na.rm = TRUE)
    n_down <- sum(res$wilcox_tbl$DE == "DOWN",  na.rm = TRUE)
    n_ns   <- nrow(res$wilcox_tbl) - n_up - n_down
    ct     <- res$contrast
    dl_btn <- function(id)
      div(class = "text-end mt-1",
          downloadButton(id, label = NULL, class = "btn-sm btn-outline-secondary"))

    tagList(
      layout_columns(col_widths = c(4, 4, 4),
        val_card("ok", "Contrast",
                 sprintf("%s (n=%d)  vs  %s (n=%d)",
                         ct$class1, res$n_class1, ct$class2, res$n_class2)),
        val_card(if (n_up + n_down > 0) "ok" else "warn", "Wilcoxon DE",
                 sprintf("UP: %d  ·  DOWN: %d  ·  NS: %d", n_up, n_down, n_ns)),
        val_card("ok", "Peptides analysed",
                 format(nrow(res$wilcox_tbl), big.mark = ","))
      ),
      tags$hr(class = "my-3"),
      navset_tab(
        nav_panel("PCA + Boxplot",
          tags$div(
            class = "d-flex justify-content-end align-items-center mt-2 mb-1",
            actionButton("nda_s1_expand_pca",
                         if (isTRUE(rv$nda_s1_exp_pca))
                           tagList(icon("compress"), " Collapse")
                         else tagList(icon("expand"), " Expand"),
                         class = "btn-sm btn-outline-secondary")
          ),
          tags$div(
            style = paste0("height: ",
                           if (isTRUE(rv$nda_s1_exp_pca)) "680px" else "440px", ";",
                           "transition: height 0.25s ease;"),
            plotOutput("nda_s1_pca_boxplot", height = "100%")
          ),
          dl_btn("nda_dl_pca_boxplot")
        ),
        nav_panel("Volcano",
          tags$div(
            class = "d-flex justify-content-end align-items-center mt-2 mb-1",
            actionButton("nda_s1_expand_vol",
                         if (isTRUE(rv$nda_s1_exp_vol))
                           tagList(icon("compress"), " Collapse")
                         else tagList(icon("expand"), " Expand"),
                         class = "btn-sm btn-outline-secondary")
          ),
          tags$div(
            style = paste0("height: ",
                           if (isTRUE(rv$nda_s1_exp_vol)) "820px" else "520px", ";",
                           "transition: height 0.25s ease;"),
            plotOutput("nda_s1_volcano", height = "100%")
          ),
          dl_btn("nda_dl_volcano")
        ),
        nav_panel("Reactivity",
          dl_btn("nda_dl_scatter_ratio"),
          layout_columns(col_widths = c(6, 6),
            tags$div(style = "height: 620px;",
              plotOutput("nda_s1_scatter_ratio", width = "100%", height = "100%")),
            tags$div(style = "height: 620px;",
              plotlyOutput("nda_s1_scatter_ratio_bar", width = "100%", height = "100%"))
          )
        )
      )
    )
  })

  observeEvent(input$nda_s1_expand_pca, rv$nda_s1_exp_pca <- !isTRUE(rv$nda_s1_exp_pca))
  observeEvent(input$nda_s1_expand_vol, rv$nda_s1_exp_vol <- !isTRUE(rv$nda_s1_exp_vol))

  output$nda_s1_pca_boxplot <- renderPlot({
    res <- rv$nda_s1_res; req(isTRUE(res$ok))
    h   <- session$clientData$output_nda_s1_pca_boxplot_height
    req(is.numeric(h) && h > 50)
    tryCatch(.draw_pca_boxplot_grid(res), error = function(e) .grid_err(conditionMessage(e)))
  }, res = 130)

  output$nda_s1_volcano <- renderPlot({
    res <- rv$nda_s1_res; req(isTRUE(res$ok))
    h   <- session$clientData$output_nda_s1_volcano_height
    req(is.numeric(h) && h > 50)
    lfc_mat <- rv$nda_logfc
    tryCatch({
      if (!is.null(lfc_mat))
        .draw_beer_volcano_section(
          lfc_mat, rv$nda_sm, res,
          pept_meta = rv$nda_pept_m,
          annot_col = input$nda_s1_beer_annot_col %||% ""
        )
      else
        print(.make_volcano_gg(res))
    }, error = function(e) .grid_err(conditionMessage(e)))
  }, res = 130)

  nda_s1_sr_prep <- reactive({
    res <- rv$nda_s1_res; req(isTRUE(res$ok))
    .prep_scatter_ratio(
      res, rv$nda_pept_m,
      sr_z_thres   = input$nda_s1_sr_z_thres   %||% res$z_thres %||% 3,
      sr_color_col = input$nda_s1_annot_col     %||% "",
      sr_top_pct   = input$nda_s1_sr_top_pct    %||% 5,
      max_cats     = as.integer(input$nda_s1_sr_max_cats %||% 20L)
    )
  })

  output$nda_s1_scatter_ratio <- renderPlot({
    print(.make_scatter_ratio_scatter_gg(nda_s1_sr_prep()))
  }, res = 72)

  output$nda_s1_scatter_ratio_bar <- renderPlotly({
    p_bar <- .make_scatter_ratio_bar_gg(nda_s1_sr_prep())
    req(!is.null(p_bar))
    plotly::ggplotly(p_bar, tooltip = "text") %>% plotly::layout(showlegend = FALSE)
  })

  output$nda_dl_pca_boxplot <- downloadHandler(
    filename = function() paste0("nda_pca_boxplot_", Sys.Date(), ".png"),
    content  = function(file) {
      res <- isolate(rv$nda_s1_res); req(isTRUE(res$ok))
      png(file, width = 12, height = 6, units = "in", res = 180)
      .draw_pca_boxplot_grid(res)
      dev.off()
    }
  )

  output$nda_dl_volcano <- downloadHandler(
    filename = function() paste0("nda_volcano_", Sys.Date(), ".png"),
    content  = function(file) {
      res     <- isolate(rv$nda_s1_res); req(isTRUE(res$ok))
      lfc_mat <- isolate(rv$nda_logfc)
      png(file, width = 10, height = 7, units = "in", res = 180)
      if (!is.null(lfc_mat))
        .draw_beer_volcano_section(
          lfc_mat, isolate(rv$nda_sm), res,
          pept_meta = isolate(rv$nda_pept_m),
          annot_col = isolate(input$nda_s1_beer_annot_col) %||% ""
        )
      else
        print(.make_volcano_gg(res))
      dev.off()
    }
  )

  output$nda_dl_scatter_ratio <- downloadHandler(
    filename = function() paste0("nda_reactivity_", Sys.Date(), ".png"),
    content  = function(file) {
      prep <- isolate(nda_s1_sr_prep())
      p    <- .make_scatter_ratio_scatter_gg(prep)
      ggsave(file, p, width = 8, height = 7, dpi = 180)
    }
  )

  # ── Section 3: Time-series ───────────────────────────────────────────────────

  # Helper: return the masked zscore for the selected mask
  .nda_s3_get_zscore <- function() {
    zs   <- rv$nda_zscore
    mask_choice <- input$nda_s3_mask %||% "edger"
    hits <- if (mask_choice == "beer") rv$nda_beer_hits else rv$nda_edger_hits
    if (is.null(hits)) return(zs)
    shared_r <- intersect(rownames(zs), rownames(hits))
    shared_c <- intersect(colnames(zs), colnames(hits))
    hits_sub <- hits[shared_r, shared_c, drop = FALSE]
    keep_r   <- shared_r[rowSums(hits_sub) > 0]
    if (length(keep_r) == 0) return(zs[character(0), , drop = FALSE])
    zs_m <- zs[keep_r, shared_c, drop = FALSE]
    ifelse(hits_sub[keep_r, , drop = FALSE], zs_m, 0)
  }

  output$nda_s3_pept_matches_ui <- renderUI({
    req(rv$current_workflow == "nda", !is.null(rv$nda_pept_m))
    col     <- input$nda_s3_pept_attr
    pattern <- trimws(input$nda_s3_pattern %||% "")
    pept_m  <- rv$nda_pept_m
    if (is.null(col) || !col %in% names(pept_m)) return(NULL)
    all_cats <- sort(unique(na.omit(as.character(pept_m[[col]]))))
    if (nchar(pattern) == 0)
      return(tags$div(class = "small text-muted mt-1",
        sprintf("%d categories available — type a regex to filter", length(all_cats))))
    matched <- tryCatch(
      all_cats[grepl(pattern, all_cats, ignore.case = TRUE, perl = TRUE)],
      error = function(e)
        return(tags$div(class = "small text-danger mt-1",
               icon("triangle-exclamation"), " Invalid regex: ", conditionMessage(e)))
    )
    if (!is.character(matched)) return(matched)
    if (length(matched) == 0)
      return(tags$div(class = "small text-warning mt-1",
             icon("triangle-exclamation"), " No categories match."))
    MAX_SHOW <- 40L; shown <- head(matched, MAX_SHOW)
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

  output$nda_s3_sample_filter_ui <- renderUI({
    req(rv$current_workflow == "nda")
    sm  <- rv$nda_sm; col <- input$nda_s3_samp_attr
    if (is.null(col) || !nchar(col) || is.null(sm) || !col %in% names(sm))
      return(tags$p(class = "text-muted small mb-0 mt-2",
                    "Select an attribute above to add a sample filter."))
    vals <- sm[[col]]
    if (.s5_is_numeric_col(vals)) {
      nums <- suppressWarnings(as.numeric(as.character(vals)))
      mn   <- min(nums, na.rm = TRUE); mx <- max(nums, na.rm = TRUE)
      layout_columns(col_widths = c(6, 6),
        numericInput("nda_s3_samp_min", "Min (≥)", value = mn, step = 1),
        numericInput("nda_s3_samp_max", "Max (≤)", value = mx, step = 1))
    } else {
      uv <- sort(unique(as.character(na.omit(vals))))
      selectizeInput("nda_s3_samp_cats", "Include categories",
                     choices = uv, selected = uv, multiple = TRUE,
                     options = list(placeholder = "all included…"))
    }
  })

  output$nda_s3_timepoint_ui <- renderUI({
    req(rv$current_workflow == "nda")
    sm <- rv$nda_sm; col <- input$nda_s3_time_attr
    if (is.null(col) || is.null(sm) || !col %in% names(sm)) return(NULL)
    vals <- sm[[col]]
    if (.s5_is_numeric_col(vals)) {
      tagList(
        tags$p(class = "small text-muted mb-2",
               "Define intervals to create named timepoint categories, ordered top to bottom."),
        uiOutput("nda_s3_interval_rows_ui"),
        actionButton("nda_s3_add_interval", list(icon("plus"), " Add interval"),
                     class = "btn-sm btn-outline-secondary mt-1")
      )
    } else {
      uv <- sort(unique(as.character(na.omit(vals))))
      MAX_CAT <- 30L
      if (length(uv) > MAX_CAT)
        return(div(class = "alert alert-warning small py-1 mb-0",
                   sprintf("Too many unique values (%d > %d). Consider a numeric column.",
                           length(uv), MAX_CAT)))
      tagList(
        tags$div(class = "row small fw-semibold text-muted mb-1",
          tags$div(class = "col-1"),
          tags$div(class = "col-4", "Category value"),
          tags$div(class = "col-4", "Timepoint label"),
          tags$div(class = "col-3", "Order")
        ),
        tagList(lapply(seq_along(uv), function(i) {
          cat_val <- uv[i]
          tags$div(class = "row align-items-center mb-1",
            tags$div(class = "col-1",
              checkboxInput(paste0("nda_s3_tp_inc_", i), label = NULL, value = TRUE)),
            tags$div(class = "col-4 small fw-semibold", cat_val),
            tags$div(class = "col-4",
              textInput(paste0("nda_s3_tp_label_", i), label = NULL, value = cat_val,
                        placeholder = "Timepoint label")),
            tags$div(class = "col-3",
              numericInput(paste0("nda_s3_tp_order_", i), label = NULL,
                           value = i, min = 1, step = 1))
          )
        }))
      )
    }
  })

  output$nda_s3_interval_rows_ui <- renderUI({
    req(rv$current_workflow == "nda")
    ids <- rv$nda_s3_interval_ids
    if (length(ids) == 0)
      return(tags$p(class = "text-muted small mb-1",
                    "No intervals defined — click Add interval."))
    tagList(lapply(ids, function(iid) {
      tags$div(class = "border rounded p-2 mb-1",
        layout_columns(col_widths = c(3, 3, 4, 2),
          numericInput(paste0("nda_s3_iv_min_", iid), "Min (≥)",
                       value = input[[paste0("nda_s3_iv_min_", iid)]] %||% 0, step = 1),
          numericInput(paste0("nda_s3_iv_max_", iid), "Max (<)",
                       value = input[[paste0("nda_s3_iv_max_", iid)]] %||% NA, step = 1),
          textInput(paste0("nda_s3_iv_label_", iid), "Label",
                    value = input[[paste0("nda_s3_iv_label_", iid)]] %||%
                              sprintf("Category %s", iid)),
          div(class = "d-flex align-items-end pb-1",
              tags$button(
                class = "btn btn-sm btn-outline-danger py-0 px-1 lh-1",
                onclick = sprintf(
                  "Shiny.setInputValue('nda_s3_rm_interval','%s',{priority:'event'})", iid),
                icon("xmark")))
        )
      )
    }))
  })

  observeEvent(input$nda_s3_add_interval, {
    req(rv$current_workflow == "nda")
    id <- as.character(rv$nda_s3_interval_next)
    rv$nda_s3_interval_ids  <- c(rv$nda_s3_interval_ids, id)
    rv$nda_s3_interval_next <- rv$nda_s3_interval_next + 1L
  })

  observeEvent(input$nda_s3_rm_interval, {
    rv$nda_s3_interval_ids <- setdiff(rv$nda_s3_interval_ids, input$nda_s3_rm_interval)
  })

  output$nda_s3_cat_avail_ui <- renderUI({
    req(rv$current_workflow == "nda", !is.null(rv$nda_pept_m),
        isTRUE(input$nda_s3_cat_agg_enabled))
    col    <- input$nda_s3_cat_agg_col; pept_m <- rv$nda_pept_m
    if (is.null(col) || !col %in% names(pept_m)) return(NULL)
    sub_m <- .s5_cat_subset_pept_m(pept_m, input$nda_s3_pept_attr, input$nda_s3_pattern)
    cats  <- sort(unique(na.omit(as.character(sub_m[[col]]))))
    if (length(cats) == 0)
      return(tags$p(class = "text-muted small mb-0", "No categories found."))
    MAX_SHOW <- 30L; shown <- head(cats, MAX_SHOW)
    tagList(
      tags$div(class = "small text-muted mb-1",
        sprintf("%d categor%s available:", length(cats),
                if (length(cats) == 1L) "y" else "ies")),
      tags$div(class = "d-flex flex-wrap gap-1",
        lapply(shown, function(cat)
          tags$span(class = "badge bg-secondary", style = "font-size: 0.7em;", cat)),
        if (length(cats) > MAX_SHOW)
          tags$span(class = "badge bg-light text-dark border",
                    style = "font-size: 0.7em;",
                    sprintf("+ %d more", length(cats) - MAX_SHOW))
      )
    )
  })

  output$nda_s3_cat_label_preview_ui <- renderUI({
    req(rv$current_workflow == "nda", !is.null(rv$nda_pept_m),
        isTRUE(input$nda_s3_cat_agg_enabled))
    col    <- input$nda_s3_cat_agg_col
    regex  <- trimws(input$nda_s3_cat_label_regex  %||% "")
    regex2 <- trimws(input$nda_s3_cat_label_regex2 %||% "")
    pept_m <- rv$nda_pept_m
    if (is.null(col) || !col %in% names(pept_m) ||
        (!nchar(regex) && !nchar(regex2))) return(NULL)
    sub_m <- .s5_cat_subset_pept_m(pept_m, input$nda_s3_pept_attr, input$nda_s3_pattern)
    cats  <- sort(unique(na.omit(as.character(sub_m[[col]]))))
    if (length(cats) == 0) return(NULL)
    short <- .s5_shorten_labels(cats, c(regex, regex2))
    MAX_SHOW <- 6L
    tagList(
      tags$div(class = "small fw-semibold text-muted mb-1", "Preview:"),
      tagList(lapply(seq_len(min(MAX_SHOW, length(cats))), function(i) {
        tags$div(class = "small",
          tags$span(class = "text-muted",  cats[i]),
          tags$span(class = "text-primary mx-1", "→"),
          tags$span(class = "fw-semibold", short[i]))
      }))
    )
  })

  observeEvent(input$nda_s3_run, {
    req(rv$current_workflow == "nda", isTRUE(rv$nda_s1_done))
    pept_m          <- rv$nda_pept_m
    sm              <- rv$nda_sm
    zscore          <- .nda_s3_get_zscore()
    pept_attr       <- input$nda_s3_pept_attr
    pattern         <- trimws(input$nda_s3_pattern %||% "")
    samp_attr       <- input$nda_s3_samp_attr
    ptid_col        <- input$nda_s3_ptid_col
    time_attr       <- input$nda_s3_time_attr
    agg_method      <- input$nda_s3_agg_method %||% "mean"
    cat_agg_enabled <- isTRUE(input$nda_s3_cat_agg_enabled)
    cat_agg_col     <- input$nda_s3_cat_agg_col
    req(!is.null(pept_m), !is.null(sm), nchar(pattern) > 0, !is.null(time_attr))

    tryCatch({
      cats_vals <- as.character(pept_m[[pept_attr]])
      feat_ids  <- rownames(pept_m)[
        !is.na(cats_vals) &
        grepl(pattern, cats_vals, ignore.case = TRUE, perl = TRUE)]
      feat_ids <- intersect(feat_ids, rownames(zscore))
      if (length(feat_ids) == 0)
        stop(sprintf("No peptides match pattern '%s' in '%s'.", pattern, pept_attr))

      sm_sub <- sm
      if (!is.null(samp_attr) && nchar(samp_attr) > 0 && samp_attr %in% names(sm)) {
        col_vals <- sm[[samp_attr]]
        if (.s5_is_numeric_col(col_vals)) {
          nums <- suppressWarnings(as.numeric(as.character(col_vals)))
          mn <- input$nda_s3_samp_min; mx <- input$nda_s3_samp_max
          if (!is.null(mn) && !is.null(mx))
            sm_sub <- sm[!is.na(nums) & nums >= mn & nums <= mx, , drop = FALSE]
        } else {
          cats <- input$nda_s3_samp_cats
          if (!is.null(cats) && length(cats) > 0)
            sm_sub <- sm[as.character(sm[[samp_attr]]) %in% cats, , drop = FALSE]
        }
      }
      if (nrow(sm_sub) == 0) stop("No samples remain after sample filtering.")

      time_col_vals <- sm_sub[[time_attr]]
      uv_full       <- sort(unique(as.character(na.omit(sm[[time_attr]]))))

      if (.s5_is_numeric_col(time_col_vals)) {
        ids <- rv$nda_s3_interval_ids
        if (length(ids) == 0) stop("No timepoint intervals defined.")
        intervals <- lapply(ids, function(iid) {
          mn_v <- input[[paste0("nda_s3_iv_min_", iid)]]
          mx_v <- input[[paste0("nda_s3_iv_max_", iid)]]
          lbl  <- trimws(input[[paste0("nda_s3_iv_label_", iid)]] %||% paste0("t", iid))
          list(min = if (!is.null(mn_v)) mn_v else -Inf,
               max = if (!is.null(mx_v) && is.finite(mx_v)) mx_v else Inf,
               label = lbl)
        })
        nums_sub   <- suppressWarnings(as.numeric(as.character(time_col_vals)))
        labels_vec <- rep(NA_character_, nrow(sm_sub))
        for (j in seq_along(intervals)) {
          iv   <- intervals[[j]]
          mn_j <- if (is.finite(iv$min)) iv$min else -Inf
          mx_j <- if (is.finite(iv$max)) iv$max else  Inf
          labels_vec[!is.na(nums_sub) & nums_sub >= mn_j & nums_sub < mx_j] <- iv$label
        }
        tp_order <- setNames(seq_along(intervals),
                             vapply(intervals, `[[`, character(1), "label"))
        tp_order <- tp_order[!duplicated(names(tp_order))]
      } else {
        included <- list()
        for (i in seq_along(uv_full)) {
          if (!isTRUE(input[[paste0("nda_s3_tp_inc_", i)]])) next
          lbl <- trimws(input[[paste0("nda_s3_tp_label_", i)]] %||% uv_full[i])
          ord <- input[[paste0("nda_s3_tp_order_", i)]] %||% i
          included[[uv_full[i]]] <- list(label = lbl, order = as.numeric(ord))
        }
        if (length(included) == 0) stop("No categories selected for timepoint assignment.")
        samp_vals  <- as.character(sm_sub[[time_attr]])
        labels_vec <- vapply(samp_vals, function(v)
          if (v %in% names(included)) included[[v]]$label else NA_character_,
          character(1))
        tp_order <- setNames(
          vapply(names(included), function(v) included[[v]]$order, numeric(1)),
          vapply(names(included), function(v) included[[v]]$label, character(1))
        )
        tp_order <- tp_order[!duplicated(names(tp_order))]
      }

      names(labels_vec) <- rownames(sm_sub)
      valid_ids <- intersect(names(labels_vec)[!is.na(labels_vec)], colnames(zscore))
      if (length(valid_ids) == 0)
        stop("No samples have assigned timepoints. Check your interval/category settings.")

      feat_mat  <- zscore[feat_ids, valid_ids, drop = FALSE]
      tp_labels <- labels_vec[valid_ids]

      all_lbls   <- unique(tp_labels[!is.na(tp_labels)])
      order_vals <- tp_order[all_lbls]; order_vals[is.na(order_vals)] <- Inf
      sorted_lbls <- all_lbls[order(order_vals)]

      .agg_vec <- function(z_vec, method) {
        z_vec <- z_vec[is.finite(z_vec)]
        if (length(z_vec) == 0) return(NA_real_)
        switch(method, mean = mean(z_vec), sum = sum(z_vec),
               stouffer = sum(z_vec) / sqrt(length(z_vec)))
      }

      per_samp_agg <- switch(agg_method,
        mean     = colMeans(feat_mat, na.rm = TRUE),
        sum      = colSums(feat_mat,  na.rm = TRUE),
        stouffer = { n <- colSums(!is.na(feat_mat)); s <- colSums(feat_mat, na.rm = TRUE)
                     ifelse(n > 0, s / sqrt(n), NA_real_) }
      )
      use_ptid <- !is.null(ptid_col) && nchar(ptid_col) > 0 && ptid_col %in% names(sm_sub)
      raw_pt_df <- data.frame(
        ptid      = if (use_ptid) as.character(sm_sub[valid_ids, ptid_col]) else valid_ids,
        aggregate = as.numeric(per_samp_agg),
        timepoint = factor(tp_labels, levels = sorted_lbls),
        stringsAsFactors = FALSE)
      pt_agg_df <- aggregate(aggregate ~ ptid + timepoint, data = raw_pt_df,
                             FUN = function(x) mean(x, na.rm = TRUE))
      pt_agg_df$timepoint <- factor(pt_agg_df$timepoint, levels = sorted_lbls)

      agg_line_df <- do.call(rbind, lapply(sorted_lbls, function(lbl) {
        sub <- pt_agg_df[as.character(pt_agg_df$timepoint) == lbl, "aggregate"]
        data.frame(timepoint = lbl, aggregate = .agg_vec(sub, agg_method),
                   stringsAsFactors = FALSE)
      }))
      agg_line_df$timepoint <- factor(agg_line_df$timepoint, levels = sorted_lbls)

      cat_agg_df <- NULL; cat_n_pept <- integer(0)
      if (cat_agg_enabled && !is.null(cat_agg_col) && cat_agg_col %in% names(pept_m)) {
        sub_cats    <- as.character(pept_m[[cat_agg_col]][match(feat_ids, rownames(pept_m))])
        unique_cats <- sort(unique(na.omit(sub_cats)))
        cat_n_pept  <- setNames(tabulate(match(sub_cats, unique_cats)), unique_cats)
        if (length(unique_cats) > 0) {
          cat_agg_df <- do.call(rbind, lapply(unique_cats, function(cat) {
            cat_idx <- !is.na(sub_cats) & sub_cats == cat
            if (!any(cat_idx)) return(NULL)
            cat_mat <- feat_mat[cat_idx, , drop = FALSE]
            do.call(rbind, lapply(sorted_lbls, function(lbl) {
              samp_tp <- valid_ids[tp_labels == lbl]
              z_vec   <- as.vector(cat_mat[, samp_tp, drop = FALSE])
              data.frame(timepoint = lbl, aggregate = .agg_vec(z_vec, agg_method),
                         category = cat, stringsAsFactors = FALSE)
            }))
          }))
          if (!is.null(cat_agg_df))
            cat_agg_df$timepoint <- factor(cat_agg_df$timepoint, levels = sorted_lbls)
        }
      }

      full_cat_vals <- if (cat_agg_enabled && !is.null(cat_agg_col) &&
                           cat_agg_col %in% names(pept_m))
        sort(unique(na.omit(as.character(pept_m[[cat_agg_col]]))))
      else character(0)

      rv$nda_s3_res <- list(
        ok            = TRUE,
        pt_agg_df     = pt_agg_df,
        agg_line_df   = agg_line_df,
        cat_agg_df    = cat_agg_df,
        cat_agg_col   = if (cat_agg_enabled) cat_agg_col else NULL,
        full_cat_vals = full_cat_vals,
        cat_n_pept    = cat_n_pept,
        sorted_lbls   = sorted_lbls,
        n_peptides    = length(feat_ids),
        n_samples     = length(valid_ids),
        pept_attr     = pept_attr,
        pattern       = pattern,
        time_attr     = time_attr,
        agg_method    = agg_method
      )
    }, error = function(e) {
      rv$nda_s3_res <- list(ok = FALSE, error = conditionMessage(e))
    })
  })

  output$nda_s3_results_ui <- renderUI({
    if (is.null(rv$nda_s3_res))
      return(tags$div(class = "step-placeholder mt-4",
        icon("chart-line"), tags$h5("Configure and run Time-series Analysis"),
        tags$p("Select peptides, samples, and time variable, then click Run.")))
    res <- rv$nda_s3_res
    if (!isTRUE(res$ok)) return(.err_alert(res$error, "mt-2"))
    has_p3 <- !is.null(res$cat_agg_df)
    tagList(
      layout_columns(col_widths = c(6, 6),
        val_card("ok", "Peptides",
                 sprintf("%s ~ /%s/ | %d peptides", res$pept_attr, res$pattern, res$n_peptides)),
        val_card("ok", "Samples & timepoints",
                 sprintf("%d samples across %d timepoint%s: %s",
                         res$n_samples, length(res$sorted_lbls),
                         if (length(res$sorted_lbls) == 1L) "" else "s",
                         paste(res$sorted_lbls, collapse = " → ")))
      ),
      div(class = "d-flex justify-content-end mt-2 mb-1",
          downloadButton("nda_s3_dl_grid", label = NULL,
                         class = "btn-sm btn-outline-secondary")),
      tags$div(class = "mt-1",
        layout_columns(col_widths = c(6, 6),
          tags$div(style = "height: 420px;", plotOutput("nda_s3_p1_box",  height = "100%")),
          tags$div(style = "height: 420px;", plotOutput("nda_s3_p2_line", height = "100%"))
        )
      ),
      if (has_p3)
        tags$div(class = "mt-2",
          tags$div(style = "height: 380px;", plotOutput("nda_s3_p3_line", height = "100%")))
    )
  })

  output$nda_s3_p1_box <- renderPlot({
    res  <- rv$nda_s3_res; req(isTRUE(res$ok))
    df   <- res$pt_agg_df[!is.na(res$pt_agg_df$timepoint) &
                          is.finite(res$pt_agg_df$aggregate), ]
    lvls <- res$sorted_lbls; pal <- .assign_cat_colors(lvls)
    y_label <- switch(res$agg_method,
      mean = "Mean Z-score", sum = "Sum of Z-scores",
      stouffer = "Stouffer score (sum / √n)")
    p <- ggplot(df, aes(x = timepoint, y = aggregate)) +
      geom_boxplot(aes(fill = timepoint), alpha = 0.35, outlier.shape = NA,
                   width = 0.5, color = "#333333", linewidth = 0.6) +
      geom_jitter(aes(color = timepoint), width = 0.2, size = 2.5, alpha = 0.75) +
      scale_fill_manual(values = pal, guide = "none") +
      scale_color_manual(values = pal, guide = "none") +
      scale_x_discrete(limits = lvls) +
      labs(x = res$time_attr, y = y_label,
           title = sprintf("Plot 1 — Per-patient reactivity\n%s: /%s/",
                           res$pept_attr, res$pattern),
           subtitle = sprintf("%d peptides  ·  %d patients", res$n_peptides, nrow(df))) +
      theme_classic(base_size = 12)
    print(p)
  }, res = 130)

  output$nda_s3_p2_line <- renderPlot({
    res  <- rv$nda_s3_res; req(isTRUE(res$ok))
    df   <- res$agg_line_df; lvls <- res$sorted_lbls; pal <- .assign_cat_colors(lvls)
    y_label <- switch(res$agg_method,
      mean = "Mean Z-score", sum = "Sum of Z-scores",
      stouffer = "Stouffer score (sum / √n)")
    p <- ggplot(df, aes(x = timepoint, y = aggregate, group = 1)) +
      geom_line(color = "#2c7bb6", linewidth = 1) +
      geom_point(aes(fill = timepoint), shape = 21, size = 4, color = "white", stroke = 1.2) +
      scale_fill_manual(values = pal, guide = "none") +
      scale_x_discrete(limits = lvls) +
      labs(x = res$time_attr, y = y_label,
           title = "Plot 2 — Aggregate reactivity (all peptides)",
           subtitle = sprintf("%s across %d peptides  ·  %d samples",
                              y_label, res$n_peptides, res$n_samples)) +
      theme_classic(base_size = 12)
    print(p)
  }, res = 130)

  output$nda_s3_p3_line <- renderPlot({
    res   <- rv$nda_s3_res; req(isTRUE(res$ok), !is.null(res$cat_agg_df))
    df    <- res$cat_agg_df[!is.na(res$cat_agg_df$timepoint), ]
    lvls  <- res$sorted_lbls
    regex  <- trimws(input$nda_s3_cat_label_regex  %||% "")
    regex2 <- trimws(input$nda_s3_cat_label_regex2 %||% "")
    orig_cats  <- sort(unique(df$category))
    short_cats <- .s5_shorten_labels(orig_cats, c(regex, regex2))
    cat_n      <- res$cat_n_pept
    n_sfx      <- ifelse(orig_cats %in% names(cat_n), sprintf(" (n=%d)", cat_n[orig_cats]), "")
    labeled_cats <- paste0(short_cats, n_sfx)
    df$category  <- labeled_cats[match(df$category, orig_cats)]
    cats <- sort(unique(df$category))
    full_orig <- res$full_cat_vals
    pal <- if (length(full_orig) > 0 && length(orig_cats) > 0) {
      pal_full  <- .assign_cat_colors_distinct(full_orig)
      pal_sub   <- pal_full[orig_cats]
      names(pal_sub) <- labeled_cats
      pal_sub[!duplicated(names(pal_sub))]
    } else .assign_cat_colors_distinct(cats)
    y_label <- switch(res$agg_method,
      mean = "Mean Z-score", sum = "Sum of Z-scores",
      stouffer = "Stouffer score (sum / √n)")
    leg_nrow <- max(1L, ceiling(length(cats) / 4L))
    p <- ggplot(df, aes(x = timepoint, y = aggregate, color = category, group = category)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 3) +
      scale_color_manual(values = pal, name = res$cat_agg_col) +
      scale_x_discrete(limits = lvls) +
      guides(color = guide_legend(nrow = leg_nrow)) +
      labs(x = res$time_attr, y = y_label,
           title = sprintf("Plot 3 — Aggregate reactivity by %s", res$cat_agg_col),
           subtitle = sprintf("%s per subcategory  ·  %d peptides  ·  %d patients",
                              y_label, res$n_peptides, nrow(res$pt_agg_df))) +
      theme_classic(base_size = 12) + theme(legend.position = "right")
    print(p)
  }, res = 130)

  output$nda_s3_dl_grid <- downloadHandler(
    filename = function() paste0("nda_timeseries_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      res <- isolate(rv$nda_s3_res); req(isTRUE(res$ok))
      lvls <- res$sorted_lbls; pal <- .assign_cat_colors(lvls)
      y_label <- switch(res$agg_method,
        mean = "Mean Z-score", sum = "Sum of Z-scores",
        stouffer = "Stouffer score (sum / √n)")
      df1 <- res$pt_agg_df[!is.na(res$pt_agg_df$timepoint) & is.finite(res$pt_agg_df$aggregate), ]
      p1 <- ggplot(df1, aes(x = timepoint, y = aggregate)) +
        geom_boxplot(aes(fill = timepoint), alpha = 0.35, outlier.shape = NA,
                     width = 0.5, color = "#333333", linewidth = 0.6) +
        geom_jitter(aes(color = timepoint), width = 0.2, size = 2.5, alpha = 0.75) +
        scale_fill_manual(values = pal, guide = "none") +
        scale_color_manual(values = pal, guide = "none") +
        scale_x_discrete(limits = lvls) +
        labs(x = res$time_attr, y = y_label,
             title = sprintf("Plot 1 — Per-patient reactivity\n%s: /%s/",
                             res$pept_attr, res$pattern),
             subtitle = sprintf("%d peptides  ·  %d patients", res$n_peptides, nrow(df1))) +
        theme_classic(base_size = 12)
      p2 <- ggplot(res$agg_line_df, aes(x = timepoint, y = aggregate, group = 1)) +
        geom_line(color = "#2c7bb6", linewidth = 1) +
        geom_point(aes(fill = timepoint), shape = 21, size = 4, color = "white", stroke = 1.2) +
        scale_fill_manual(values = pal, guide = "none") +
        scale_x_discrete(limits = lvls) +
        labs(x = res$time_attr, y = y_label,
             title = "Plot 2 — Aggregate reactivity (all peptides)",
             subtitle = sprintf("%s  ·  %d peptides  ·  %d samples",
                                y_label, res$n_peptides, res$n_samples)) +
        theme_classic(base_size = 12)
      if (!is.null(res$cat_agg_df)) {
        df3 <- res$cat_agg_df[!is.na(res$cat_agg_df$timepoint), ]
        r1  <- trimws(isolate(input$nda_s3_cat_label_regex)  %||% "")
        r2  <- trimws(isolate(input$nda_s3_cat_label_regex2) %||% "")
        orig_cats3   <- sort(unique(df3$category))
        labeled_cats3 <- paste0(.s5_shorten_labels(orig_cats3, c(r1, r2)),
          ifelse(orig_cats3 %in% names(res$cat_n_pept),
                 sprintf(" (n=%d)", res$cat_n_pept[orig_cats3]), ""))
        df3$category <- labeled_cats3[match(df3$category, orig_cats3)]
        cats3 <- sort(unique(df3$category)); full3 <- res$full_cat_vals
        pal3 <- if (length(full3) > 0 && length(orig_cats3) > 0) {
          pf3 <- .assign_cat_colors_distinct(full3); ps3 <- pf3[orig_cats3]
          names(ps3) <- labeled_cats3; ps3[!duplicated(names(ps3))]
        } else .assign_cat_colors_distinct(cats3)
        p3 <- ggplot(df3, aes(x = timepoint, y = aggregate, color = category, group = category)) +
          geom_line(linewidth = 0.8) + geom_point(size = 3) +
          scale_color_manual(values = pal3, name = res$cat_agg_col) +
          scale_x_discrete(limits = lvls) +
          guides(color = guide_legend(nrow = max(1L, ceiling(length(cats3)/4L)))) +
          labs(x = res$time_attr, y = y_label,
               title = sprintf("Plot 3 — Aggregate by %s", res$cat_agg_col),
               subtitle = sprintf("%s per subcategory  ·  %d peptides", y_label, res$n_peptides)) +
          theme_classic(base_size = 12) + theme(legend.position = "right")
        top_row <- cowplot::plot_grid(p1, p2, ncol = 2L, labels = c("A", "B"), label_size = 11)
        full    <- cowplot::plot_grid(top_row, p3, ncol = 1L, rel_heights = c(1, 0.85),
                                      labels = c("", "C"), label_size = 11)
        ggsave(file, full, width = 14, height = 12, dpi = 180)
      } else {
        full <- cowplot::plot_grid(p1, p2, ncol = 2L, labels = c("A", "B"), label_size = 11)
        ggsave(file, full, width = 14, height = 6, dpi = 180)
      }
    }
  )

}

shinyApp(ui, server)
