# PhIP-seq Preprocessing Pipeline

Pre-processing scripts that transform raw PhIPData output into the post-QC
`SummarizedExperiment` RDS consumed by the Shiny app.  Run the scripts in
numeric order.  Each script is self-contained and CLI-driven via `argparse`;
pass `--help` to any script for the full argument reference.

---

## Pipeline overview

```
Raw PhIPData RDS (from upstream alignment)
        │
        ▼
  0_sample_collapse_ctrl_filter.R
        │  collapsed + peptide-filtered RDS
        │
        ├──────────────────────────────────────────────────┐
        │  BEER / MCMC branch                              │  edgeR branch
        ▼                                                  ▼
  1_split_collapsed_rds_beer_mcmc.R             2_beer_edgeR_mcmc.R --model edgeR
        │  *_split1.RDS … *_splitN.RDS                     │  edgeR_out_*.rds
        ▼  (one per HPC job)                               │
  2_beer_edgeR_mcmc.R --model beer  × N jobs               │
        │  beer_out_*_split1.rds … beer_out_*_splitN.rds   │
        ▼                                                  │
  3_merge_split.R                                          │
        │  merged_beer.rds                                 │
        └────────────────────┬─────────────────────────────┘
                             ▼
                   4_merge_beer_edgeR.R
                             │  final_combined.rds
                             ▼
                        Shiny app
```

---

## Step-by-step reference

### `0_sample_collapse_ctrl_filter.R` — Collapse replicates & filter peptides

**Purpose.**  Reduces the PhIPData object from technical-replicate level to
biological-sample level, then removes peptides with insufficient library
coverage.

**What it does.**

1. Joins a user-supplied metadata TSV to `colData` on `sample_id`.
2. Builds a collapse key from the `--vars` columns (e.g. patient × timepoint).
   `trt` samples that share the same key are treated as technical replicates:
   their raw counts are **summed** into a single column.
   `beads` and `ctrl` samples are always kept as individual columns.
3. QC fields (`raw_total_sequences`, `reads_mapped`) are also summed; all
   other metadata fields are taken from the first replicate.
4. **CTRL filter** (default on): computes CPM across all peptides using the
   `Input_Library` control sample, then **removes peptides with CPM < 1**.
   This discards ~62 % of the original library (very low-abundance peptides).
   After filtering, the ctrl sample is dropped from the output.

**In this study:** 288 raw samples → 144 unique biological samples.

```bash
Rscript 0_sample_collapse_ctrl_filter.R \
  --input  raw_phipdata.rds \
  --output collapsed_filtered.rds \
  --metadata metadata.tsv \
  --vars ID \
  --ctrl TRUE
```

Key arguments: `--vars` (one or more metadata columns that together identify
a unique biological sample), `--ctrl TRUE|FALSE`.

---

### `1_split_collapsed_rds_beer_mcmc.R` — Prevalence filter & split for HPC

**Purpose.**  Prepares the collapsed RDS for parallelised BEER/MCMC runs by
optionally filtering low-prevalence peptides and partitioning the `trt` samples
into equal subsets.

**What it does.**

1. **Prevalence filter**: retains only peptides detected (CPM > 0) in more
   than `--prev-min` samples across the full dataset.  (Default 0 = keep all.)
2. **Split**: divides `trt` samples into `--splits` equal partitions.  Each
   output RDS contains one partition of `trt` samples **plus all `beads` and
   `ctrl` samples** — BEER needs the reference distributions in every job.

The splitting step is necessary because BEER (MCMC) is too computationally
expensive to run on the full cohort in a single job.  edgeR is fast enough to
run unsplit (directly via script 2).

```bash
Rscript 1_split_collapsed_rds_beer_mcmc.R \
  --input    collapsed_filtered.rds \
  --outdir   splits/ \
  --splits   5 \
  --prev-min 0
```

Output: `collapsed_filtered_split1.RDS` … `collapsed_filtered_split5.RDS`.

---

### `2_beer_edgeR_mcmc.R` — Run enrichment model (BEER or edgeR)

**Purpose.**  Runs the chosen enrichment model on a single PhIPData RDS.
Called once per split for BEER; called once on the full collapsed RDS for
edgeR.

**BEER (`--model beer`).**  Runs `brew()` from the `beer` Bioconductor package.
MCMC sampling is performed via JAGS (`n.iter = 10 000`, `thin = 30` by
default; use `--mode pilot` for a fast exploratory run with reduced iterations).
Parallelisation is automatic: the script reads `SLURM_CPUS_PER_TASK` on the
cluster or falls back to `detectCores()`.  Added assays: `beer_fc_marg`,
`beer_fc_cond`, `beer_prob`.  Hit calls (`beer_hits`) are set to `TRUE` where
`beer_prob > 0.5` or where the peptide is super-enriched (JAGS returned `NA`).

**edgeR (`--model edgeR`).**  Runs `runEdgeR()`.  Added assays:
`edgeR_logfc`, `edgeR_logpval`.  Hit calls (`edgeR_hits`) use
Benjamini–Hochberg FDR < 0.05 applied to the back-transformed p-values.

```bash
# BEER — one job per split (submit to SLURM)
Rscript 2_beer_edgeR_mcmc.R \
  --input  splits/collapsed_filtered_split1.RDS \
  --model  beer \
  --mode   full \
  --thin   30

# edgeR — single job on the full collapsed RDS
Rscript 2_beer_edgeR_mcmc.R \
  --input  collapsed_filtered.rds \
  --model  edgeR
```

Output files are written to the hard-coded HPC path
`/gpfs/projects/idib57/Projectes/Externs/E037/output/` as
`beer_out_<input_tag>.rds` or `edgeR_out_<input_tag>.rds`.

---

### `3_merge_split.R` — Reassemble BEER splits

**Purpose.**  Merges the N per-split BEER output RDS files produced by
script 2 back into a single PhIPData object.

**What it does.**  Collects the `trt` columns from each split (they are
disjoint by construction) and combines them with the `beads`/`ctrl` columns
taken from split 1 (they are identical across splits).  Sanity checks confirm
that peptide sets and reference columns are identical across all splits and
that no `trt` sample appears in more than one split.

```bash
Rscript 3_merge_split.R \
  --indir   /gpfs/.../output/ \
  --pattern "beer_out_collapsed_filtered_split%d.rds" \
  --splits  5 \
  --output  merged_beer.rds
```

---

### `4_merge_beer_edgeR.R` — Combine edgeR + BEER

**Purpose.**  Takes the edgeR-scored object and the (already merged) BEER
object — which were produced by independent pipeline runs and may have
different column orders or naming conventions — and combines them into a
single PhIPData RDS carrying both sets of assays.  This is the final output
loaded by the Shiny app.

**What it does.**

1. Builds a group-aware sample key for each object
   (`group + sample_id` for `beads`/`ctrl`; `group + trt ID column` for
   `trt`) and matches samples across the two objects irrespective of column
   order.
2. Verifies that raw counts are identical after alignment (hard error if not).
3. Adds the four BEER assays (`beer_fc_marg`, `beer_fc_cond`, `beer_prob`,
   `beer_hits`) and the per-sample hyperparameters (`c`, `pi`) to the edgeR
   base object.

```bash
Rscript 4_merge_beer_edgeR.R \
  --edger       edgeR_out_collapsed_filtered.rds \
  --mcmc        merged_beer.rds \
  --output      final_combined.rds \
  --id-col-edger meta_ID \
  --id-col-mcmc  ID
```

The resulting RDS contains the following assays, and is ready to be loaded
into the app (Result Analysis → Section 0):

| Assay | Source | Description |
|---|---|---|
| `counts` | raw | Raw read counts |
| `logcpm` | edgeR | log₂ CPM-normalised counts |
| `zscore` | edgeR | Z-score relative to beads distribution |
| `edgeR_logfc` | edgeR | log₂ fold-change vs beads |
| `edgeR_logpval` | edgeR | −log₂(p-value) |
| `edgeR_hits` | edgeR | Boolean; BH FDR < 0.05 |
| `beer_fc_marg` | BEER | Marginal fold-change posterior estimate |
| `beer_fc_cond` | BEER | Conditional fold-change (given enrichment) |
| `beer_prob` | BEER | Posterior probability of enrichment |
| `beer_hits` | BEER | Boolean; `beer_prob > 0.5` or super-enriched |

---

## Prerequisites

```r
# Bioconductor
BiocManager::install(c("PhIPData", "SummarizedExperiment", "BiocParallel", "beer"))

# CRAN
install.packages(c("argparse", "edgeR"))
```

Script 2 with `--model beer` requires JAGS to be installed system-wide
(`sudo apt install jags` or equivalent) and the `rjags` R package.
On the HPC cluster, load the appropriate module before submitting.
