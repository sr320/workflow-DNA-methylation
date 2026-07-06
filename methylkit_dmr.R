#!/usr/bin/env Rscript
# =============================================================================
# methylkit_dmr.R  —  Roberts Lab differential methylation analysis
#
# Input:  *.CpG_report.merged_CpG_evidence.cov files from bismark_wgbs.sh
#         (stage 6 output, in OUTPUT_DIR/cov2cyt/)
# Output: DMC/DMR tables (CSV), tiled region results, QC plots (PDF)
#
# Usage:
#   Rscript methylkit_dmr.R \
#     --cov_dir   /path/to/output/cov2cyt \
#     --sample_sheet sample_sheet.csv \
#     --output_dir  /path/to/dmr_results \
#     --treatment_col treatment \
#     --mincov 5 \
#     --diff   25 \
#     --qvalue 0.01
#
# sample_sheet.csv columns: sample_id, cov_file, treatment  (0=control, 1=treatment)
# =============================================================================
suppressPackageStartupMessages({
  library(methylKit)
  library(optparse)
  library(ggplot2)
})

# ── CLI options ───────────────────────────────────────────────────────────────
option_list <- list(
  make_option("--cov_dir",       type="character", help="Directory with .cov files"),
  make_option("--sample_sheet",  type="character", help="CSV: sample_id, cov_file, treatment"),
  make_option("--output_dir",    type="character", default="dmr_results", help="Output directory"),
  make_option("--treatment_col", type="character", default="treatment",   help="Column with 0/1 treatment labels"),
  make_option("--mincov",        type="integer",   default=5,  help="Min read coverage per CpG [5]"),
  make_option("--diff",          type="numeric",   default=25, help="% methylation difference threshold [25]"),
  make_option("--qvalue",        type="numeric",   default=0.01, help="q-value cutoff [0.01]"),
  make_option("--tile_bp",       type="integer",   default=100, help="Tile size (bp) for regional analysis [100]"),
  make_option("--tile_step",     type="integer",   default=100, help="Tile step size [100]"),
  make_option("--assembly",      type="character", default="custom", help="Genome assembly name (for metadata)"),
  make_option("--covariates",    type="character", default=NULL,
              help="Comma-separated sample_sheet column names to adjust for as covariates (e.g. 'sex,batch'). For a full multifactor design, use dss_dmr.R instead."),
  make_option("--loci_bed",       type="character", default=NULL,
              help="Optional BED file of loci (genes, promoters, CpG islands) to test differential methylation over, in addition to per-CpG and tiles."),
  make_option("--loci_gff",       type="character", default=NULL,
              help="Optional GFF3/GTF of loci to test over (alternative to --loci_bed)."),
  make_option("--loci_feature",   type="character", default="gene",
              help="If --loci_gff given, which feature type to use as loci [gene].")
)

opt <- parse_args(OptionParser(option_list=option_list))

if (is.null(opt$cov_dir) || is.null(opt$sample_sheet)) {
  stop("--cov_dir and --sample_sheet are required.")
}

dir.create(opt$output_dir, showWarnings=FALSE, recursive=TRUE)
pdf_path <- file.path(opt$output_dir, "methylkit_qc_plots.pdf")

# ── Load sample sheet ─────────────────────────────────────────────────────────
ss <- read.csv(opt$sample_sheet, stringsAsFactors=FALSE)
required_cols <- c("sample_id", "cov_file", opt$treatment_col)
missing <- setdiff(required_cols, colnames(ss))
if (length(missing) > 0) stop(paste("sample_sheet missing columns:", paste(missing, collapse=", ")))

# Resolve full paths
ss$cov_full <- ifelse(
  file.exists(ss$cov_file),
  ss$cov_file,
  file.path(opt$cov_dir, ss$cov_file)
)
bad <- ss$cov_full[!file.exists(ss$cov_full)]
if (length(bad) > 0) stop(paste("Coverage files not found:\n", paste(bad, collapse="\n")))

treatment_vec <- as.integer(ss[[opt$treatment_col]])
cat(sprintf("Loaded %d samples: %d control, %d treatment\n",
            nrow(ss), sum(treatment_vec==0), sum(treatment_vec==1)))

# Optional covariates for adjusted differential methylation
covariates_df <- NULL
if (!is.null(opt$covariates)) {
  cov_cols <- trimws(strsplit(opt$covariates, ",")[[1]])
  miss_cov <- setdiff(cov_cols, colnames(ss))
  if (length(miss_cov) > 0)
    stop(paste("Covariate columns not in sample_sheet:", paste(miss_cov, collapse=", ")))
  covariates_df <- ss[, cov_cols, drop=FALSE]
  # Character/factor covariates are kept as factors; numeric stay numeric
  for (cc in cov_cols) {
    if (is.character(covariates_df[[cc]])) covariates_df[[cc]] <- as.factor(covariates_df[[cc]])
  }
  cat(sprintf("Adjusting for covariates: %s\n", paste(cov_cols, collapse=", ")))
}

# ── Read coverage files ───────────────────────────────────────────────────────
# Input format from bismark coverage2cytosine (--zero_based --merge_CpG):
#   chr  start  end  pct_meth  count_meth  count_unmeth
# This is exactly the Bismark coverage layout, so use methylKit's built-in
# "bismarkCoverage" preset: it reads pct_meth from col 4 and computes
# coverage = count_meth + count_unmeth (cols 5+6), rather than us hand-mapping
# columns (which risks feeding a single count as "coverage").
cat("Reading coverage files...\n")
meth_list <- methRead(
  location  = as.list(ss$cov_full),
  sample.id = as.list(ss$sample_id),
  assembly  = opt$assembly,
  treatment = treatment_vec,
  context   = "CpG",
  mincov    = opt$mincov,
  pipeline  = "bismarkCoverage"
)

# ── QC plots ──────────────────────────────────────────────────────────────────
cat("Generating QC plots →", pdf_path, "\n")
pdf(pdf_path, width=10, height=6)
  getMethylationStats(meth_list[[1]], plot=TRUE, both.strands=FALSE)
  getCoverageStats(meth_list[[1]], plot=TRUE, both.strands=FALSE)
  for (i in seq_along(meth_list)) {
    getCoverageStats(meth_list[[i]], plot=TRUE, both.strands=FALSE)
  }
dev.off()

# ── Filter & normalise ────────────────────────────────────────────────────────
cat("Filtering (mincov=", opt$mincov, ") and normalising...\n")
filtered <- filterByCoverage(meth_list,
  lo.count=opt$mincov, lo.perc=NULL,
  hi.count=NULL, hi.perc=99.9)

normalised <- normalizeCoverage(filtered, method="median")

# ── Merge samples ─────────────────────────────────────────────────────────────
cat("Uniting samples (CpGs covered in all samples)...\n")
meth_united <- unite(normalised, destrand=FALSE)
cat(sprintf("  %d CpGs retained after unite\n", nrow(meth_united)))

# ── Correlation & clustering ──────────────────────────────────────────────────
pdf(file.path(opt$output_dir, "sample_correlation.pdf"), width=8, height=7)
  getCorrelation(meth_united, plot=TRUE)
  clusterSamples(meth_united, dist="correlation", method="ward.D2", plot=TRUE)
  PCASamples(meth_united)
dev.off()

# ── Per-CpG differential methylation ─────────────────────────────────────────
cat("Testing differential methylation (CpG-level)...\n")
dmc <- calculateDiffMeth(meth_united,
  covariates     = covariates_df,
  overdispersion = "MN",
  adjust = "BH",
  mc.cores = 1)

dmc_sig <- getMethylDiff(dmc,
  difference = opt$diff,
  qvalue     = opt$qvalue)

cat(sprintf("  Significant DMCs: %d (diff≥%g%%, q≤%g)\n",
            nrow(dmc_sig), opt$diff, opt$qvalue))

write.csv(as.data.frame(dmc_sig),
          file.path(opt$output_dir, "dmc_significant.csv"),
          row.names=FALSE)
write.csv(as.data.frame(dmc),
          file.path(opt$output_dir, "dmc_all.csv"),
          row.names=FALSE)

# ── Tiled / regional DMRs ─────────────────────────────────────────────────────
cat(sprintf("Tiling genome (%d bp windows)...\n", opt$tile_bp))
tiled <- tileMethylCounts(meth_united,
  win.size  = opt$tile_bp,
  step.size = opt$tile_step,
  cov.bases = 1)

dmr <- calculateDiffMeth(tiled,
  covariates     = covariates_df,
  overdispersion = "MN",
  adjust = "BH",
  mc.cores = 1)

dmr_sig <- getMethylDiff(dmr,
  difference = opt$diff,
  qvalue     = opt$qvalue)

cat(sprintf("  Significant DMRs: %d\n", nrow(dmr_sig)))

write.csv(as.data.frame(dmr_sig),
          file.path(opt$output_dir, "dmr_significant.csv"),
          row.names=FALSE)
write.csv(as.data.frame(dmr),
          file.path(opt$output_dir, "dmr_all.csv"),
          row.names=FALSE)

# ── Loci-level differential methylation (user-defined regions) ────────────────
# Test DM over specific loci — genes, promoters, CpG islands — supplied as a
# BED or GFF. Uses regionCounts() to sum CpG counts within each locus, then the
# same overdispersion-corrected test.
n_loci_sig <- NA
if (!is.null(opt$loci_bed) || !is.null(opt$loci_gff)) {
  suppressPackageStartupMessages({ library(GenomicRanges) })
  if (!is.null(opt$loci_bed)) {
    cat(sprintf("Loci-level test over BED: %s\n", opt$loci_bed))
    # Build GRanges directly from BED (0-based, half-open) — robust to the
    # number of extra columns, unlike genomation::readBed.
    bed <- read.table(opt$loci_bed, header=FALSE, sep="\t", stringsAsFactors=FALSE,
                      comment.char="#", quote="")
    if (ncol(bed) < 3) stop("BED file must have at least 3 columns (chr, start, end)")
    loci_gr <- GRanges(seqnames = bed[[1]],
                       ranges   = IRanges(start = bed[[2]] + 1L, end = bed[[3]]))
    if (ncol(bed) >= 4) loci_gr$name <- bed[[4]]
  } else {
    cat(sprintf("Loci-level test over GFF %s (feature: %s)\n", opt$loci_gff, opt$loci_feature))
    suppressPackageStartupMessages(library(genomation))
    g <- genomation::gffToGRanges(opt$loci_gff)
    loci_gr <- g[g$type == opt$loci_feature]
    if (length(loci_gr) == 0)
      stop(sprintf("No '%s' features in %s", opt$loci_feature, opt$loci_gff))
  }
  loci_counts <- regionCounts(normalised, regions=loci_gr)
  loci_united <- methylKit::unite(loci_counts, destrand=FALSE)
  cat(sprintf("  %d loci covered in all samples\n", nrow(loci_united)))

  loci_diff <- calculateDiffMeth(loci_united,
    covariates     = covariates_df,
    overdispersion = "MN", adjust = "BH", mc.cores = 1)
  loci_sig <- getMethylDiff(loci_diff, difference=opt$diff, qvalue=opt$qvalue)
  n_loci_sig <- nrow(loci_sig)
  cat(sprintf("  Significant differentially methylated loci: %d\n", n_loci_sig))

  write.csv(as.data.frame(loci_sig),
            file.path(opt$output_dir, "loci_significant.csv"), row.names=FALSE)
  write.csv(as.data.frame(loci_diff),
            file.path(opt$output_dir, "loci_all.csv"), row.names=FALSE)
}

# ── Summary ───────────────────────────────────────────────────────────────────
summary_df <- data.frame(
  metric = c("Samples", "Control", "Treatment", "CpGs_after_unite",
             "DMCs_hyper", "DMCs_hypo", "DMRs_hyper", "DMRs_hypo",
             "Loci_significant"),
  value  = c(nrow(ss), sum(treatment_vec==0), sum(treatment_vec==1),
             nrow(meth_united),
             nrow(getMethylDiff(dmc_sig, type="hyper")),
             nrow(getMethylDiff(dmc_sig, type="hypo")),
             nrow(getMethylDiff(dmr_sig, type="hyper")),
             nrow(getMethylDiff(dmr_sig, type="hypo")),
             ifelse(is.na(n_loci_sig), "not_run", n_loci_sig))
)
write.csv(summary_df,
          file.path(opt$output_dir, "run_summary.csv"),
          row.names=FALSE)
cat("\n=== Run summary ===\n")
print(summary_df)
cat("\nOutput directory:", opt$output_dir, "\n")
