#!/usr/bin/env Rscript
# =============================================================================
# dss_dmr.R  —  Roberts Lab differential methylation with DSS
#
# DSS (Dispersion Shrinkage for Sequencing) is the recommended alternative to
# methylKit when you have:
#   - a MULTIFACTOR design (e.g. OA × temperature, or a covariate to adjust for)
#   - few biological replicates (DSS's dispersion shrinkage is well-suited here)
#   - a need for smoothing across neighbouring CpGs (WGBS)
#
# Two modes:
#   (A) TWO-GROUP  — DMLtest() + callDML() / callDMR()   [--mode two_group]
#   (B) MULTIFACTOR— DMLfit.multiFactor() + DMLtest.multiFactor()  [--mode multifactor]
#
# Input:  Bismark coverage2cytosine output files (same as methylkit_dmr.R):
#         chr  start  end  pct_meth  count_meth  count_unmeth
#         DSS needs per-CpG:  chr, pos, N (total reads), X (methylated reads)
#
# Usage (two-group):
#   Rscript dss_dmr.R --mode two_group \
#     --cov_dir /path/to/cov2cyt --sample_sheet sample_sheet.csv \
#     --group_col treatment --output_dir dss_results
#
# Usage (multifactor, e.g. main effects + interaction):
#   Rscript dss_dmr.R --mode multifactor \
#     --cov_dir /path/to/cov2cyt --sample_sheet sample_sheet.csv \
#     --formula "~ oa * temperature" \
#     --test_term "oa" \
#     --output_dir dss_results
#
# sample_sheet.csv: sample_id, cov_file, <factor columns...>
# =============================================================================
suppressPackageStartupMessages({
  library(DSS)
  library(bsseq)
  library(optparse)
})

option_list <- list(
  make_option("--mode",         type="character", default="two_group",
              help="two_group | multifactor [two_group]"),
  make_option("--cov_dir",      type="character", help="Directory with .cov files"),
  make_option("--sample_sheet", type="character", help="CSV sample sheet"),
  make_option("--output_dir",   type="character", default="dss_results"),

  # two-group options
  make_option("--group_col",    type="character", default="treatment",
              help="[two_group] column with two group labels (0/1 or names)"),

  # multifactor options
  make_option("--formula",      type="character", default=NULL,
              help="[multifactor] R model formula, e.g. '~ oa * temperature'"),
  make_option("--test_term",    type="character", default=NULL,
              help="[multifactor] coefficient/term to test (must match a design column)"),

  # shared statistical thresholds
  make_option("--mincov",       type="integer", default=5,  help="Min coverage per CpG [5]"),
  make_option("--smoothing",    type="logical", default=TRUE, help="Smooth (recommended for WGBS) [TRUE]"),
  make_option("--delta",        type="numeric", default=0.10,
              help="[two_group] min methylation difference for callDML/callDMR (0-1) [0.10]"),
  make_option("--p_threshold",  type="numeric", default=0.05, help="p-value threshold for DMR calling [0.05]"),
  make_option("--fdr",          type="numeric", default=0.05, help="[multifactor] FDR for significant DMLs [0.05]"),
  make_option("--ncores",       type="integer", default=1,
              help="Cores for DSS. Set explicitly; some cluster nodes/containers report an unknown core count which breaks DSS's auto-detection. [1]")
)

opt <- parse_args(OptionParser(option_list=option_list))
if (is.null(opt$cov_dir) || is.null(opt$sample_sheet))
  stop("--cov_dir and --sample_sheet are required.")
dir.create(opt$output_dir, showWarnings=FALSE, recursive=TRUE)

# Some containers / cluster nodes cannot report their CPU count, so
# parallel::detectCores() returns NA. DSS's DMLtest() has an internal guard,
# `if (ncores > detectCores()) stop(...)`, which errors on NA. When detection
# fails, pin detectCores() to the requested --ncores so the guard passes.
# DSS calls detectCores() unqualified (resolved via its imports), so override
# it in the parallel namespace AND, once DSS is loaded, in DSS's own imports.
if (is.na(parallel::detectCores())) {
  nc <- max(as.integer(opt$ncores), 1L)
  fake_dc <- function(...) nc
  try(assignInNamespace("detectCores", fake_dc, ns = "parallel"), silent = TRUE)
  # DSS Depends on parallel, so DMLtest() resolves detectCores() via the
  # attached "package:parallel" on the search path — override that copy too.
  try({
    pe <- as.environment("package:parallel")
    unlockBinding("detectCores", pe)
    assign("detectCores", fake_dc, envir = pe)
  }, silent = TRUE)
}

# ── Load sample sheet ─────────────────────────────────────────────────────────
ss <- read.csv(opt$sample_sheet, stringsAsFactors=FALSE)
if (!"cov_file" %in% colnames(ss) || !"sample_id" %in% colnames(ss))
  stop("sample_sheet must have columns: sample_id, cov_file")
ss$cov_full <- ifelse(file.exists(ss$cov_file), ss$cov_file,
                      file.path(opt$cov_dir, ss$cov_file))
bad <- ss$cov_full[!file.exists(ss$cov_full)]
if (length(bad) > 0) stop(paste("Coverage files not found:\n", paste(bad, collapse="\n")))

# ── Read Bismark coverage into DSS BSseq object ──────────────────────────────
# Bismark cov columns: chr, start, end, pct_meth, count_meth, count_unmeth
# DSS wants:           chr, pos, N=(meth+unmeth), X=meth
read_bismark_cov <- function(path) {
  df <- read.table(path, header=FALSE, sep="\t", stringsAsFactors=FALSE,
                   col.names=c("chr","start","end","pct","meth","unmeth"))
  data.frame(
    chr = df$chr,
    pos = df$start,
    N   = df$meth + df$unmeth,
    X   = df$meth,
    stringsAsFactors = FALSE
  )
}

cat(sprintf("Reading %d coverage files...\n", nrow(ss)))
dat_list <- lapply(ss$cov_full, read_bismark_cov)
BSobj <- makeBSseqData(dat_list, ss$sample_id)
cat(sprintf("  BSseq object: %d CpGs × %d samples\n", nrow(BSobj), ncol(BSobj)))

# Attach factor columns as pData for multifactor use
factor_cols <- setdiff(colnames(ss), c("sample_id","cov_file","cov_full"))
for (fc in factor_cols) pData(BSobj)[[fc]] <- ss[[fc]]

# =============================================================================
# MODE A — TWO GROUP
# =============================================================================
if (opt$mode == "two_group") {
  cat("=== DSS two-group analysis ===\n")
  grp <- ss[[opt$group_col]]
  ug  <- unique(grp)
  if (length(ug) != 2) stop(sprintf("group_col '%s' must have exactly 2 levels, found %d",
                                     opt$group_col, length(ug)))
  g1 <- ss$sample_id[grp == ug[1]]
  g2 <- ss$sample_id[grp == ug[2]]
  cat(sprintf("  Group '%s': %s\n  Group '%s': %s\n",
              ug[1], paste(g1, collapse=","), ug[2], paste(g2, collapse=",")))

  dml_test <- DMLtest(BSobj, group1=g1, group2=g2, smoothing=opt$smoothing,
                      ncores=opt$ncores)

  # Per-CpG DMLs
  dmls <- callDML(dml_test, delta=opt$delta, p.threshold=opt$p_threshold)
  write.csv(dmls, file.path(opt$output_dir, "dss_dml_significant.csv"), row.names=FALSE)
  write.csv(as.data.frame(dml_test), file.path(opt$output_dir, "dss_dml_all.csv"), row.names=FALSE)

  # Regional DMRs
  dmrs <- callDMR(dml_test, delta=opt$delta, p.threshold=opt$p_threshold)
  write.csv(dmrs, file.path(opt$output_dir, "dss_dmr_significant.csv"), row.names=FALSE)

  cat(sprintf("  Significant DMLs: %d\n  Significant DMRs: %d\n",
              nrow(dmls), if (is.null(dmrs)) 0 else nrow(dmrs)))

  summary_df <- data.frame(
    metric = c("Samples","Group1","Group2","CpGs_tested","DMLs","DMRs"),
    value  = c(nrow(ss), length(g1), length(g2), nrow(dml_test),
               nrow(dmls), if (is.null(dmrs)) 0 else nrow(dmrs)))
  write.csv(summary_df, file.path(opt$output_dir, "run_summary.csv"), row.names=FALSE)
  print(summary_df)

# =============================================================================
# MODE B — MULTIFACTOR
# =============================================================================
} else if (opt$mode == "multifactor") {
  cat("=== DSS multifactor analysis ===\n")
  if (is.null(opt$formula) || is.null(opt$test_term))
    stop("--formula and --test_term are required for multifactor mode.")

  design <- pData(BSobj)[, factor_cols, drop=FALSE]
  design <- as.data.frame(design)
  # Coerce character columns to factors
  for (cc in colnames(design))
    if (is.character(design[[cc]])) design[[cc]] <- as.factor(design[[cc]])
  cat("Design table:\n"); print(design)

  fm <- as.formula(opt$formula)
  cat(sprintf("Fitting model: %s\n", opt$formula))
  dml_fit <- DMLfit.multiFactor(BSobj, design=design, formula=fm, smoothing=opt$smoothing)

  cat("Available coefficients:\n"); print(colnames(dml_fit$X))
  if (!opt$test_term %in% colnames(dml_fit$X)) {
    cat(sprintf("NOTE: '%s' not an exact coefficient name; passing to DMLtest.multiFactor as 'coef'.\n",
                opt$test_term))
  }

  dml_test <- DMLtest.multiFactor(dml_fit, coef=opt$test_term)

  res <- dml_test[order(dml_test$pvals), ]
  write.csv(res, file.path(opt$output_dir, "dss_multifactor_all.csv"), row.names=FALSE)
  sig <- res[!is.na(res$fdrs) & res$fdrs < opt$fdr, ]
  write.csv(sig, file.path(opt$output_dir, "dss_multifactor_significant.csv"), row.names=FALSE)

  # Regional DMRs from the test statistics
  dmrs <- tryCatch(callDMR(dml_test, p.threshold=opt$p_threshold),
                   error=function(e) { cat("callDMR note:", conditionMessage(e), "\n"); NULL })
  if (!is.null(dmrs))
    write.csv(dmrs, file.path(opt$output_dir, "dss_multifactor_dmr.csv"), row.names=FALSE)

  cat(sprintf("  Tested term: %s\n  Significant DMLs (FDR<%g): %d\n  DMRs: %d\n",
              opt$test_term, opt$fdr, nrow(sig), if (is.null(dmrs)) 0 else nrow(dmrs)))

  summary_df <- data.frame(
    metric = c("Samples","Formula","Test_term","CpGs_tested","Sig_DMLs","DMRs"),
    value  = c(nrow(ss), opt$formula, opt$test_term, nrow(res),
               nrow(sig), if (is.null(dmrs)) 0 else nrow(dmrs)))
  write.csv(summary_df, file.path(opt$output_dir, "run_summary.csv"), row.names=FALSE)
  print(summary_df)

} else {
  stop(sprintf("Unknown --mode '%s' (use two_group or multifactor)", opt$mode))
}

cat("\nOutput directory:", opt$output_dir, "\n")
