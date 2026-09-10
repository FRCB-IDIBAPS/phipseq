suppressPackageStartupMessages({
  library(argparse)
  library(SummarizedExperiment)
  library(edgeR)
})

# ── Arguments ─────────────────────────────────────────────────────────────────
parser <- ArgumentParser(
  description = paste(
    "Filter and split a collapsed PhIPData RDS into n equal parts for",
    "parallelised BEER/MCMC runs on an HPC cluster.",
    "",
    "FILTER (applied once before splitting so all splits share the same peptide set):",
    "  Prevalence filter — keeps peptides detected (CPM > 0) in more than",
    "                   --prev-min samples across the full dataset.",
    "  The CPM/Input_Library filter belongs in the upstream collapse step",
    "  (collapse.R --ctrl TRUE) and must not be repeated here.",
    "",
    "SPLITTING:",
    "  trt samples are divided into --splits equal parts. Each output RDS",
    "  contains one partition of trt samples plus ALL beads and ctrl samples",
    "  (so that BEER has the reference distributions it needs).",
    "  Output files are written to --outdir as",
    "  <basename>_split1.RDS, <basename>_split2.RDS, ...",
    sep = "\n"
  ),
  formatter_class = "argparse.RawDescriptionHelpFormatter"
)

parser$add_argument(
  "--input",
  type     = "character",
  required = TRUE,
  metavar  = "PATH",
  help     = "Path to the collapsed PhIPData RDS to split."
)
parser$add_argument(
  "--outdir",
  type    = "character",
  default = NULL,
  metavar = "DIR",
  help    = "Output directory for split RDS files. Defaults to the input file's directory."
)
parser$add_argument(
  "--splits",
  type    = "integer",
  default = 4L,
  metavar = "N",
  help    = "Number of trt partitions to produce. Default: 4."
)
parser$add_argument(
  "--prev-min",
  type    = "integer",
  default = 0L,
  metavar = "N",
  help    = paste(
    "Minimum number of samples (across the full dataset) in which a peptide",
    "must have CPM > 0 to be retained. Default: 0."
  )
)

args <- parser$parse_args()

if (!file.exists(args$input))
  stop(sprintf("Input file not found: %s", args$input))

out_dir  <- if (!is.null(args$outdir)) args$outdir else dirname(args$input)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

base_name <- tools::file_path_sans_ext(basename(args$input))

# ── 1. Load ───────────────────────────────────────────────────────────────────
cat("=== split pipeline ===\n")
cat(sprintf("Input   : %s\n", args$input))
cat(sprintf("Splits  : %d\n", args$splits))
cat(sprintf("Out dir : %s\n\n", out_dir))

full_data <- readRDS(args$input)
cat(sprintf("Loaded: %d peptides × %d samples\n", nrow(full_data), ncol(full_data)))
cat("Group distribution:\n"); print(table(full_data$group))

counts_mat <- counts(full_data)
cpms       <- edgeR::cpm(counts_mat, log = FALSE)

# ── 2. Prevalence filter ──────────────────────────────────────────────────────
cat(sprintf("\n── Prevalence filter (CPM > 0 in > %d samples) ──\n", args$prev_min))
n_pos     <- rowSums(cpms > 0)
prev_keep <- n_pos > args$prev_min
full_data <- full_data[prev_keep, ]
cat(sprintf("  After prevalence filter: %d peptides\n", nrow(full_data)))

# ── 4. Split trt into n equal parts ──────────────────────────────────────────
cat(sprintf("\n── Splitting %d trt samples into %d parts ──\n",
            sum(full_data$group == "trt"), args$splits))

bead_idx <- which(full_data$group == "beads")
ctrl_idx <- which(full_data$group == "ctrl")
trt_idx  <- which(!full_data$group %in% c("beads", "ctrl"))

part_ids <- cut(seq_along(trt_idx), breaks = args$splits, labels = FALSE)

for (p in seq_len(args$splits)) {
  idx_p    <- sort(c(trt_idx[part_ids == p], bead_idx, ctrl_idx))
  subset_p <- full_data[, idx_p]
  out_path <- file.path(out_dir, sprintf("%s_split%d.RDS", base_name, p))
  cat(sprintf("  Split %d: %d peptides × %d samples  →  %s\n",
              p, nrow(subset_p), ncol(subset_p), basename(out_path)))
  saveRDS(subset_p, out_path)
}

cat("\nDone.\n")
