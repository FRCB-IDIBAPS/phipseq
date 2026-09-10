suppressPackageStartupMessages({
  library(argparse)
  library(beer)
  library(PhIPData)
  library(SummarizedExperiment)
  library(BiocParallel)
})

options(warn = 1)

# ── 0. Arguments ──────────────────────────────────────────────────────────────
parser <- ArgumentParser(
  description = paste(
    "Run BEER/edgeR on a pre-collapsed, pre-split, pre-filtered PhIPData RDS.",
    "Assumes: technical replicates already summed, samples already partitioned,",
    "CPM and prevalence filters already applied on the full dataset before splitting.",
    "Input must contain ctrl + beads-only + TRT samples."
  )
)

parser$add_argument(
  "--input",
  type     = "character",
  required = TRUE,
  help     = "Pre-collapsed PhIPData RDS (e.g. sim_data_part1.rds)."
)

parser$add_argument(
  "--model",
  type    = "character",
  default = "beer",
  choices = c("beer", "edgeR"),
  help    = "Enrichment model: beer (MCMC) or edgeR (NB exact test). Default: beer."
)

parser$add_argument(
  "--mode",
  type    = "character",
  default = "full",
  choices = c("pilot", "full"),
  help    = paste(
    "pilot – reduced MCMC iterations (exploratory/stress-test).",
    "full  – publication-grade iterations. Default: full.",
    sep = "\n"
  )
)

parser$add_argument(
  "--workers",
  type    = "integer",
  default = -1L,
  help    = "Parallel workers. -1 = auto (SLURM_CPUS_PER_TASK or detectCores, capped at n_trt)."
)

parser$add_argument(
  "--thin",
  type    = "integer",
  default = 30L,
  help    = paste(
    "JAGS thinning interval (beer only). Stored samples = n.iter / thin.",
    "RAM/worker ≈ (n.iter/thin) × n_peptides × 3 × 8 B × 1.5 × ceil(n_trt/workers).",
    "With ~35 TRT, 97k peptides, 48 workers (1 samp/worker), n.iter=10000:",
    "  thin=20 → ~83 GB   thin=30 → ~55 GB   thin=50 → ~33 GB",
    "Default 30 is safe on a 384 GB fat node.",
    sep = "\n"
  )
)

args <- parser$parse_args()

# ── Helpers ───────────────────────────────────────────────────────────────────
fmt_elapsed <- function(secs) {
  h <- floor(secs / 3600); m <- floor((secs %% 3600) / 60); s <- round(secs %% 60)
  if (h > 0) sprintf("%dh %02dm %02ds", h, m, s)
  else if (m > 0) sprintf("%dm %02ds", m, s)
  else sprintf("%.1fs", secs)
}

script_start <- proc.time()
out_dir      <- "/gpfs/projects/idib57/Projectes/Externs/E037/output"
setwd("/gpfs/projects/idib57/Projectes/Externs/E037")

# ── 1. Load ───────────────────────────────────────────────────────────────────
if (!file.exists(args$input))
  stop(sprintf("Input file not found: '%s'", args$input))

input_tag <- tools::file_path_sans_ext(basename(args$input))

cat("=== beer_collapsed pipeline ===\n")
cat(sprintf("Input : %s\n", args$input))
cat(sprintf("Model : %s   Mode: %s\n\n", args$model, args$mode))

sim_data <- readRDS(args$input)
cat("Loaded PhIPData:\n"); print(sim_data)
cat("\nGroups:\n"); print(table(sim_data$group))
cat(sprintf("\nInput dimensions: %d peptides × %d samples\n",
            nrow(sim_data), ncol(sim_data)))

# ── 2. Remove ctrl — not used by BEER/edgeR ───────────────────────────────────
sim_data <- sim_data[, sim_data$group != "ctrl"]
cat(sprintf("After ctrl removal: %d peptides × %d samples\n",
            nrow(sim_data), ncol(sim_data)))
cat("Groups:\n"); print(table(sim_data$group))

# ── 3. MCMC parameters ────────────────────────────────────────────────────────
jags_params <- list(
  n.chains = 1,
  n.adapt  = if (args$mode == "pilot") 500L  else 1000L,
  n.iter   = if (args$mode == "pilot") 3000L else 10000L,
  thin     = args$thin,
  na.rm    = TRUE, burn.in = 0, post.thin = 1
)

# ── 4. Parallelization ────────────────────────────────────────────────────────
n_trt <- sum(sim_data$group != "beads")

slurm_cpus <- suppressWarnings(
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA_character_))
)
avail  <- if (!is.na(slurm_cpus) && slurm_cpus > 0) slurm_cpus else parallel::detectCores(logical = FALSE)
n_cpus <- if (args$workers > 0) args$workers else min(n_trt, avail)

run_param <- MulticoreParam(workers = n_cpus, progressbar = TRUE)

cat(sprintf("\n── Parallelization ──\n"))
cat(sprintf("  SLURM_CPUS_PER_TASK : %s\n", Sys.getenv("SLURM_CPUS_PER_TASK", "not set")))
cat(sprintf("  detectCores()       : %d\n", parallel::detectCores(logical = FALSE)))
cat(sprintf("  Workers used        : %d\n", n_cpus))
cat(sprintf("  TRT samples         : %d  (~%.1f per worker)\n", n_trt, n_trt / n_cpus))

if (args$model == "beer") {
  stored          <- jags_params$n.iter %/% jags_params$thin
  gb_chain        <- (stored * nrow(sim_data) * 3 * 8) / 1e9
  samp_per_worker <- ceiling(n_trt / n_cpus)
  gb_worker       <- gb_chain * 1.5 * samp_per_worker
  gb_total        <- gb_worker * n_cpus
  cat(sprintf(
    "  RAM estimate        : %.1f GB/chain × 1.5 × %d samp/worker = %.1f GB/worker × %d = %.0f GB total\n",
    gb_chain, samp_per_worker, gb_worker, n_cpus, gb_total))
  if (gb_total > 300)
    warning(sprintf(
      "Estimated RAM (%.0f GB) may exceed node limit — increase --thin (current: %d) or reduce --workers.",
      gb_total, args$thin))
  cat(sprintf("  n.iter / thin       : %d / %d = %d stored samples\n",
              jags_params$n.iter, jags_params$thin, stored))
}

cat(sprintf("\n── Run summary ──\n"))
cat(sprintf("  Peptides : %d\n", nrow(sim_data)))
cat(sprintf("  Samples  : %d (%d TRT + %d beads)\n", ncol(sim_data), n_trt,
            sum(sim_data$group == "beads")))

# ── 5. Run model ──────────────────────────────────────────────────────────────
if (args$model == "beer") {

  assay_locations <- c(
    phi   = "beer_fc_marg",
    phi_Z = "beer_fc_cond",
    Z     = "beer_prob",
    c     = "sampleInfo",
    pi    = "sampleInfo"
  )

  cat(sprintf("\nRunning brew() on %d TRT samples...\n", n_trt))
  t0       <- proc.time()
  main_out <- brew(sim_data, assay.names = assay_locations,
                   jags.params = jags_params, BPPARAM = run_param)
  brew_sec <- (proc.time() - t0)[["elapsed"]]
  cat(sprintf("brew() done in %s  (%.1f s/sample)\n", fmt_elapsed(brew_sec), brew_sec / n_trt))

  was_run <- matrix(rep(main_out$group != "beads", each = nrow(main_out)), nrow = nrow(main_out))
  are_se  <- was_run & is.na(assay(main_out, "beer_prob"))
  assay(main_out, "beer_hits") <- assay(main_out, "beer_prob") > 0.5 | are_se

  cat("\n=== BEER hits per TRT sample ===\n")
  print(colSums(assay(main_out, "beer_hits"), na.rm = TRUE))
  cat("=== Super-enriched per TRT sample ===\n")
  print(colSums(are_se, na.rm = TRUE))

  out_files <- list(beer_out = main_out)

} else {

  edgeR_assays <- c(logfc = "edgeR_logfc", prob = "edgeR_logpval")

  cat(sprintf("\nRunning runEdgeR() on %d TRT samples...\n", n_trt))
  t0       <- proc.time()
  main_out <- runEdgeR(sim_data, assay.names = edgeR_assays, BPPARAM = run_param)
  cat(sprintf("runEdgeR() done in %s\n", fmt_elapsed((proc.time() - t0)[["elapsed"]])))

  assay(main_out, "edgeR_hits") <- apply(assay(main_out, "edgeR_logpval"), 2, function(s) {
    p.adjust(10^(-s), method = "BH") < 0.05
  })

  cat("\n=== edgeR hits per TRT sample ===\n")
  print(colSums(assay(main_out, "edgeR_hits"), na.rm = TRUE))

  out_files <- list(edgeR_out = main_out)

}

# ── 6. Save ───────────────────────────────────────────────────────────────────
cat(sprintf("\nTotal time: %s\n", fmt_elapsed((proc.time() - script_start)[["elapsed"]])))

saved <- character(0)
for (nm in names(out_files)) {
  fname <- paste0(nm, "_", input_tag, ".rds")
  saveRDS(out_files[[nm]], file.path(out_dir, fname))
  saved <- c(saved, fname)
}
cat("Saved to", out_dir, "\n")
cat("Files:", paste(saved, collapse = ", "), "\n")
