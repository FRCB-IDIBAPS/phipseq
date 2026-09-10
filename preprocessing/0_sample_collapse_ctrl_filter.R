suppressPackageStartupMessages({
  library(argparse)
  library(SummarizedExperiment)
  library(PhIPData)
})

# ── Arguments ─────────────────────────────────────────────────────────────────
parser <- ArgumentParser(
  description = paste(
    "Collapse technical replicates in a PhIPData RDS by summing read counts,",
    "then optionally filter low-coverage peptides using the Input_Library control.",
    "",
    "HOW COUNTS ARE COLLAPSED",
    "  The metadata TSV (--metadata) is joined to the PhIPData colData on the",
    "  'sample_id' column (0-indexed integer matching the colData row order).",
    "  A composite collapse key is built from the columns named in --vars.",
    "  trt samples that share the same key are treated as technical replicates",
    "  of the same patient x timepoint: their raw counts are summed into one",
    "  column. Beads and ctrl samples are always kept as individual columns",
    "  regardless of --vars (beads are never merged; ctrl is a single sample).",
    "  QC fields raw_total_sequences and reads_mapped are also summed across",
    "  replicates. All other colData fields are taken from the first replicate.",
    "",
    "CTRL FILTER (--ctrl TRUE)",
    "  After collapsing, the Input_Library ctrl sample is used to compute CPM",
    "  across all peptides. Peptides with CPM < 1 in the ctrl are removed.",
    "  This discards peptides with insufficient library coverage (~62%% of the",
    "  original library). When --ctrl TRUE (default), the ctrl sample is dropped",
    "  from the saved RDS (it has served its purpose). When --ctrl FALSE, the",
    "  filter is skipped and the ctrl sample is retained in the output.",
    sep = "\n"
  ),
  formatter_class = "argparse.RawDescriptionHelpFormatter"
)

parser$add_argument(
  "--input",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = "Path to the input PhIPData RDS to collapse."
)
parser$add_argument(
  "--output",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = "Path for the collapsed output PhIPData RDS."
)
parser$add_argument(
  "--metadata",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = paste(
    "Path to a tab-delimited metadata TSV. Must contain a 'sample_id' column",
    "(0-indexed integer) matching the row order of the PhIPData colData, plus",
    "the columns named in --vars."
  )
)
parser$add_argument(
  "--vars",
  type    = "character",
  nargs   = "+",
  default = "ID",
  metavar = "COL",
  help    = paste(
    "One or more metadata column names whose combination uniquely identifies a",
    "biological sample (patient x timepoint). trt samples that share the same",
    "values across all --vars columns are collapsed together.",
    "Default: ID  (a pre-computed unique-sample identifier in the metadata)."
  )
)
parser$add_argument(
  "--ctrl",
  type    = "character",
  default = "TRUE",
  choices = c("TRUE", "FALSE"),
  metavar = "TRUE|FALSE",
  help    = paste(
    "Whether to apply the Input_Library CPM filter and drop the ctrl sample.",
    "TRUE  (default): filter peptides with CPM < 1 in Input_Library; ctrl",
    "                 sample is removed from the saved RDS.",
    "FALSE: skip the filter; ctrl sample is retained in the output RDS."
  )
)

args       <- parser$parse_args()
apply_ctrl <- as.logical(args$ctrl)

# ── 1. Load ───────────────────────────────────────────────────────────────────
cat("=== collapse pipeline ===\n")
for (f in c(args$input, args$metadata))
  if (!file.exists(f)) stop(sprintf("File not found: %s", f))

obj <- readRDS(args$input)
cat(sprintf("Loaded PhIPData: %d peptides × %d samples\n", nrow(obj), ncol(obj)))
cat("Group distribution:\n"); print(table(obj$group))

cd  <- as.data.frame(colData(obj))   # rownames = "0","1",...
cnt <- counts(obj)                    # peptides × samples; colnames match cd rownames

# ── 2. Join metadata and define collapse key ──────────────────────────────────
cat("\n── Joining metadata ──\n")
meta <- read.table(args$metadata, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

missing_vars <- setdiff(args$vars, names(meta))
if (length(missing_vars) > 0)
  stop(sprintf("--vars column(s) not found in metadata: %s", paste(missing_vars, collapse = ", ")))

m <- match(as.integer(rownames(cd)), meta$sample_id)
if (any(is.na(m)))
  warning(sprintf("%d colData rows had no matching metadata row (sample_id mismatch).", sum(is.na(m))))
cat(sprintf("  %d / %d samples matched\n", sum(!is.na(m)), nrow(cd)))

# Attach all --vars columns plus SEX/AgeOYAprox if present
extra_cols <- unique(c(args$vars, intersect(c("SEX", "AgeOYAprox"), names(meta))))
for (col in extra_cols) cd[[col]] <- meta[[col]][m]

# Composite collapse key from --vars (paste handles single-column case too)
trt_key <- apply(cd[, args$vars, drop = FALSE], 1, paste, collapse = "__|__")

# Beads and ctrl are never merged — each row keeps its own unique key
cd$collapse_key <- ifelse(
  cd$group == "trt",
  paste0("trt__", trt_key),
  paste0(cd$group, "__", rownames(cd))   # e.g. "beads__258", "ctrl__227"
)

cat(sprintf("  Collapse vars: %s\n", paste(args$vars, collapse = ", ")))
cat("  Replicates-per-key distribution:\n"); print(table(table(cd$collapse_key)))

# ── 3. Sum counts and aggregate metadata ──────────────────────────────────────
cat("\n── Collapsing ──\n")

groups <- split(rownames(cd), cd$collapse_key)

cnt_col <- do.call(cbind, lapply(groups, function(samp_names) {
  if (length(samp_names) == 1) cnt[, samp_names, drop = FALSE]
  else                         matrix(rowSums(cnt[, samp_names, drop = FALSE]),
                                      ncol = 1, dimnames = list(rownames(cnt), NULL))
}))
colnames(cnt_col) <- names(groups)

meta_col <- do.call(rbind, lapply(names(groups), function(key) {
  rows <- cd[groups[[key]], , drop = FALSE]
  out  <- rows[1L, , drop = FALSE]
  out$n_replicates        <- nrow(rows)
  out$raw_total_sequences <- sum(rows$raw_total_sequences, na.rm = TRUE)
  out$reads_mapped        <- sum(rows$reads_mapped, na.rm = TRUE)
  rownames(out) <- key
  out
}))

cat(sprintf("  %d samples → %d unique samples\n", ncol(cnt), length(groups)))
cat("  Group distribution after collapse:\n"); print(table(meta_col$group))
cat("  n_replicates distribution:\n");         print(table(meta_col$n_replicates))

# ── 4. Rebuild PhIPData ───────────────────────────────────────────────────────
meta_col$group <- factor(as.character(meta_col$group), levels = c("beads", "ctrl", "trt"))

obj_col <- PhIPData(
  counts      = cnt_col[, rownames(meta_col)],
  sampleInfo  = DataFrame(meta_col),
  peptideInfo = DataFrame(rowData(obj))
)

# ── 5. CTRL (Input_Library) coverage filter ───────────────────────────────────
CTRL_TYPE    <- "Input_Library"
CTRL_CPM_MIN <- 1

if (apply_ctrl) {
  cat(sprintf("\n── CTRL filter (SampleTYPE == '%s', CPM >= %.1f) ──\n",
              CTRL_TYPE, CTRL_CPM_MIN))

  cd_col   <- as.data.frame(colData(obj_col))
  ctrl_idx <- which(cd_col$SampleTYPE == CTRL_TYPE)

  if (length(ctrl_idx) == 0)
    stop(sprintf("No sample found with SampleTYPE == '%s'. Use --ctrl FALSE to skip.", CTRL_TYPE))
  if (length(ctrl_idx) > 1)
    warning(sprintf("%d samples match SampleTYPE '%s'; using first.", length(ctrl_idx), CTRL_TYPE))

  ctrl_counts <- counts(obj_col)[, ctrl_idx[1L]]
  ctrl_cpm    <- ctrl_counts / sum(ctrl_counts) * 1e6
  keep        <- ctrl_cpm >= CTRL_CPM_MIN

  cat(sprintf("  Kept   : %d / %d peptides (%.1f%%)\n",
              sum(keep), length(keep), 100 * mean(keep)))
  cat(sprintf("  Removed: %d peptides (CPM < %.1f in %s)\n",
              sum(!keep), CTRL_CPM_MIN, CTRL_TYPE))

  obj_filt <- obj_col[keep, obj_col$group != "ctrl"]
  cat("  ctrl sample dropped from output.\n")

} else {
  cat("\n── CTRL filter skipped (--ctrl FALSE) ──\n")
  obj_filt <- obj_col
}
# PhIPData constructor promotes counts to double; brew() requires integer
storage.mode(assay(obj_filt, "counts")) <- "integer"

# ── 6. Save ───────────────────────────────────────────────────────────────────
saveRDS(obj_filt, args$output)
cat(sprintf("\nSaved: %d peptides × %d samples → %s\n",
            nrow(obj_filt), ncol(obj_filt), args$output))
cat("Groups in output:\n"); print(table(obj_filt$group))
cat("Done.\n")
