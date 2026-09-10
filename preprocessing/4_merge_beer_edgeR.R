suppressPackageStartupMessages({
  library(argparse)
  library(SummarizedExperiment)
  library(PhIPData)
})

# ── Arguments ─────────────────────────────────────────────────────────────────
parser <- ArgumentParser(
  description = paste(
    "Combine an edgeR-scored and a BEER/MCMC-scored PhIPData RDS (same peptides,",
    "same samples) into one object carrying both sets of enrichment assays.",
    "",
    "SAMPLE MATCHING:",
    "  The two inputs are expected to come from independent pipeline runs, so",
    "  their column order/names can differ (and did, in practice: the edgeR",
    "  branch names columns '<group>_<sample_id>' for beads/ctrl and",
    "  '<group>_<meta_ID>' for trt; the BEER branch uses a collapse_key string).",
    "  Samples are matched on a group-aware key instead of colnames:",
    "    beads/ctrl -> group + sample_id   (sample_id is stable across pipelines)",
    "    trt        -> group + the trt sample ID column (--id-col-edger / --id-col-mcmc)",
    "  counts are compared post-alignment as a sanity check that the match is correct.",
    "",
    "OUTPUT:",
    "  Base object = the edgeR RDS (counts/logfc/prob + edgeR_logfc/edgeR_logpval/",
    "  edgeR_hits), with the BEER assays (beer_fc_marg/beer_fc_cond/beer_prob/",
    "  beer_hits) added in aligned sample order. BEER's per-sample 'c'/'pi'",
    "  columns are also copied into colData if present.",
    sep = "\n"
  ),
  formatter_class = "argparse.RawDescriptionHelpFormatter"
)

parser$add_argument(
  "--edger",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = "Path to the edgeR-scored PhIPData RDS."
)
parser$add_argument(
  "--mcmc",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = "Path to the BEER/MCMC-scored PhIPData RDS (already merged, if it was split)."
)
parser$add_argument(
  "--output",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = "Path for the combined output PhIPData RDS."
)
parser$add_argument(
  "--id-col-edger",
  type    = "character",
  default = "meta_ID",
  metavar = "COL",
  help    = "colData column identifying trt samples in --edger. Default: meta_ID."
)
parser$add_argument(
  "--id-col-mcmc",
  type    = "character",
  default = "ID",
  metavar = "COL",
  help    = "colData column identifying trt samples in --mcmc. Default: ID."
)

args <- parser$parse_args()

for (f in c(args$edger, args$mcmc))
  if (!file.exists(f)) stop(sprintf("File not found: %s", f))

# ── 1. Load ───────────────────────────────────────────────────────────────────
cat("=== merge beer + edgeR pipeline ===\n")
edger <- readRDS(args$edger)
mcmc  <- readRDS(args$mcmc)

cat(sprintf("edgeR: %d peptides × %d samples  (%s)\n", nrow(edger), ncol(edger), basename(args$edger)))
print(table(edger$group))
cat(sprintf("MCMC : %d peptides × %d samples  (%s)\n", nrow(mcmc), ncol(mcmc), basename(args$mcmc)))
print(table(mcmc$group))

# ── 2. Consistency checks ────────────────────────────────────────────────────
cat("\n── Consistency checks ──\n")

same_peptides <- identical(rownames(edger), rownames(mcmc))
cat(sprintf("  Peptide sets identical (rownames, order too) : %s\n", same_peptides))
if (!same_peptides)
  stop("Peptide sets/order differ between the edgeR and MCMC objects -- cannot align assays row-wise.")

same_groups <- setequal(table(edger$group), table(mcmc$group)) &&
  identical(sort(names(table(edger$group))), sort(names(table(mcmc$group))))
cat(sprintf("  Group composition matches                    : %s\n", same_groups))

for (col in c(args$id_col_edger)) if (!col %in% names(colData(edger)))
  stop(sprintf("--id-col-edger '%s' not found in edgeR colData.", col))
for (col in c(args$id_col_mcmc)) if (!col %in% names(colData(mcmc)))
  stop(sprintf("--id-col-mcmc '%s' not found in MCMC colData.", col))

# ── 3. Build a group-aware match key and align sample order ─────────────────
build_key <- function(obj, id_col) {
  cd <- as.data.frame(colData(obj))
  ifelse(cd$group %in% c("beads", "ctrl"),
         paste0(cd$group, "_", cd$sample_id),
         paste0(cd$group, "_", cd[[id_col]]))
}
key_edger <- build_key(edger, args$id_col_edger)
key_mcmc  <- build_key(mcmc,  args$id_col_mcmc)

if (any(duplicated(key_edger))) stop("Duplicate sample keys within the edgeR object.")
if (any(duplicated(key_mcmc)))  stop("Duplicate sample keys within the MCMC object.")
if (!setequal(key_edger, key_mcmc))
  stop("Sample keys differ between edgeR and MCMC objects -- cannot align samples.\n",
       "  Only in edgeR: ", paste(setdiff(key_edger, key_mcmc), collapse = ", "), "\n",
       "  Only in MCMC : ", paste(setdiff(key_mcmc, key_edger), collapse = ", "))

ord       <- match(key_edger, key_mcmc)
mcmc_ord  <- mcmc[, ord]
cat("  Sample keys matched 1:1, MCMC reordered to edgeR's column order.\n")

max_diff <- max(abs(assay(edger, "counts") - assay(mcmc_ord, "counts")))
cat(sprintf("  Max |counts diff| after alignment (should be 0) : %s\n", max_diff))
if (!isTRUE(max_diff == 0))
  stop("counts differ between edgeR and MCMC objects after alignment -- sample matching is likely wrong.")

# ── 4. Combine assays ─────────────────────────────────────────────────────────
cat("\n── Combining assays ──\n")
merged <- edger
beer_assays <- c("beer_fc_marg", "beer_fc_cond", "beer_prob", "beer_hits")
for (a in beer_assays) {
  if (!a %in% assayNames(mcmc_ord)) stop(sprintf("Expected assay '%s' not found in MCMC object.", a))
  assay(merged, a) <- assay(mcmc_ord, a)
}
for (col in c("c", "pi")) {
  if (col %in% names(colData(mcmc_ord))) colData(merged)[[col]] <- colData(mcmc_ord)[[col]]
}

cat(sprintf("  Merged: %d peptides × %d samples\n", nrow(merged), ncol(merged)))
cat("  Assays:\n"); print(assayNames(merged))

# ── 5. Save ──────────────────────────────────────────────────────────────────
out_dir <- dirname(args$output)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

saveRDS(merged, args$output)
cat(sprintf("\nSaved: %s\n", args$output))
cat("Done.\n")
