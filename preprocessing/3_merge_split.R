suppressPackageStartupMessages({
  library(argparse)
  library(SummarizedExperiment)
  library(PhIPData)
})

# ── Arguments ─────────────────────────────────────────────────────────────────
parser <- ArgumentParser(
  description = paste(
    "Merge n BEER/edgeR-MCMC split PhIPData RDS files back into one.",
    "",
    "Each split (produced by 1_split_collapsed_rds_beer_mcmc.R and then run",
    "through 2_beer_edgeR_mcmc.R) contains a disjoint partition of trt samples",
    "plus the SAME beads (and ctrl, if present) columns, repeated in every split",
    "so BEER had reference distributions to fit against.",
    "",
    "MERGING:",
    "  Peptide sets (rownames) and beads/ctrl columns must be identical across",
    "  all splits -- this is checked before merging. The merged object is the",
    "  trt columns from every split (in split order) plus beads/ctrl taken from",
    "  the first split.",
    sep = "\n"
  ),
  formatter_class = "argparse.RawDescriptionHelpFormatter"
)

parser$add_argument(
  "--indir",
  type     = "character",
  required = TRUE,
  metavar  = "DIR",
  help     = "Directory containing the split RDS files."
)
parser$add_argument(
  "--pattern",
  type    = "character",
  default = "beer_out_PhIPData_collapsed_split%d.rds",
  metavar = "PATTERN",
  help    = paste(
    "sprintf pattern (with one %%d) for split file names, matched against --indir.",
    "Default: beer_out_PhIPData_collapsed_split%%d.rds"
  )
)
parser$add_argument(
  "--splits",
  type    = "integer",
  default = 5L,
  metavar = "N",
  help    = "Number of split files to merge. Default: 5."
)
parser$add_argument(
  "--output",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = "Path for the merged output PhIPData RDS."
)

args <- parser$parse_args()

# ── 1. Load ───────────────────────────────────────────────────────────────────
cat("=== merge pipeline ===\n")
cat(sprintf("In dir  : %s\n", args$indir))
cat(sprintf("Splits  : %d\n", args$splits))

files <- file.path(args$indir, sprintf(args$pattern, seq_len(args$splits)))
missing <- files[!file.exists(files)]
if (length(missing) > 0)
  stop(sprintf("Split file(s) not found:\n  %s", paste(missing, collapse = "\n  ")))

objs <- lapply(files, readRDS)
for (i in seq_along(objs)) {
  cat(sprintf("  Split %d: %d peptides × %d samples  (%s)\n",
              i, nrow(objs[[i]]), ncol(objs[[i]]), basename(files[i])))
  print(table(objs[[i]]$group))
}

# ── 2. Sanity checks ────────────────────────────────────────────────────────
cat("\n── Consistency checks ──\n")

same_peptides <- all(sapply(objs[-1], function(o) identical(rownames(o), rownames(objs[[1]]))))
cat(sprintf("  Peptide sets identical across splits : %s\n", same_peptides))
if (!same_peptides)
  stop("Peptide sets differ across splits -- were they all filtered/split from the same input?")

ref_cols  <- setdiff(colnames(objs[[1]]), colnames(objs[[1]])[objs[[1]]$group == "trt"])
same_ref  <- all(sapply(objs[-1], function(o) {
  o_ref <- setdiff(colnames(o), colnames(o)[o$group == "trt"])
  identical(o_ref, ref_cols)
}))
cat(sprintf("  Beads/ctrl columns identical across splits : %s\n", same_ref))
if (!same_ref)
  stop("Beads/ctrl columns differ across splits -- cannot pick a single representative set.")

trt_cols <- lapply(objs, function(o) colnames(o)[o$group == "trt"])
n_overlap <- 0L
for (i in seq_len(length(trt_cols) - 1))
  for (j in seq((i + 1), length(trt_cols)))
    n_overlap <- n_overlap + length(intersect(trt_cols[[i]], trt_cols[[j]]))
cat(sprintf("  trt sample overlap across splits (should be 0) : %d\n", n_overlap))
if (n_overlap > 0)
  stop("trt samples overlap across splits -- refusing to merge duplicated samples.")

# ── 3. Merge ─────────────────────────────────────────────────────────────────
cat("\n── Merging ──\n")

trt_only <- lapply(objs, function(o) o[, o$group == "trt"])
ref_obj  <- objs[[1]][, ref_cols]   # beads (+ ctrl) from split 1, representative of all

merged <- do.call(cbind, c(trt_only, list(ref_obj)))

cat(sprintf("  Merged: %d peptides × %d samples\n", nrow(merged), ncol(merged)))
cat("  Group distribution:\n"); print(table(merged$group))
cat("  Assays:\n"); print(assayNames(merged))

# ── 4. Save ──────────────────────────────────────────────────────────────────
out_dir <- dirname(args$output)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

saveRDS(merged, args$output)
cat(sprintf("\nSaved: %s\n", args$output))
cat("Done.\n")
