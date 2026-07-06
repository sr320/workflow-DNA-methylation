#!/usr/bin/env Rscript
# =============================================================================
# methylation_landscape.R  —  Roberts Lab genome-wide methylation description
#
# Answers "where does methylation occur in this genome?" — a descriptive
# characterization run BEFORE (or alongside) differential testing. For each
# sample and pooled across samples it reports:
#   - global weighted % mCpG
#   - the bimodal distribution of per-CpG methylation (low/intermediate/high)
#   - per-chromosome / per-scaffold methylation
#   - optional: distribution of methylation across genome features
#     (gene body, promoter, exon, intron, intergenic) if a GFF/GTF is given
#
# Input: Bismark coverage2cytosine merged-CpG .cov files
#        chr  start  end  pct_meth  count_meth  count_unmeth
#
# Usage:
#   Rscript methylation_landscape.R \
#     --cov_dir /path/to/cov2cyt \
#     --sample_sheet sample_sheet.csv \
#     --output_dir landscape_results \
#     --mincov 5 \
#     [--gff annotation.gff3]      # optional feature annotation
#     [--feature_type gene]        # GFF feature to summarise (default: gene)
# =============================================================================
suppressPackageStartupMessages({
  library(methylKit)
  library(optparse)
  library(ggplot2)
})

option_list <- list(
  make_option("--cov_dir",      type="character", help="Directory with .cov files"),
  make_option("--sample_sheet", type="character", help="CSV: sample_id, cov_file, ..."),
  make_option("--output_dir",   type="character", default="landscape_results"),
  make_option("--mincov",       type="integer",   default=5, help="Min coverage per CpG [5]"),
  make_option("--assembly",     type="character", default="custom"),
  make_option("--low_cutoff",   type="numeric",   default=25,
              help="%% methylation below this = 'sparsely methylated' [25]"),
  make_option("--high_cutoff",  type="numeric",   default=75,
              help="%% methylation above this = 'methylated' [75]"),
  make_option("--gff",          type="character", default=NULL,
              help="Optional GFF3/GTF for feature-level summary"),
  make_option("--feature_type", type="character", default="gene",
              help="GFF feature type to summarise [gene]")
)
opt <- parse_args(OptionParser(option_list=option_list))
if (is.null(opt$cov_dir) || is.null(opt$sample_sheet))
  stop("--cov_dir and --sample_sheet are required.")
dir.create(opt$output_dir, showWarnings=FALSE, recursive=TRUE)

# ── Sample sheet ──────────────────────────────────────────────────────────────
ss <- read.csv(opt$sample_sheet, stringsAsFactors=FALSE)
if (!all(c("sample_id","cov_file") %in% colnames(ss)))
  stop("sample_sheet must have columns: sample_id, cov_file")
ss$cov_full <- ifelse(file.exists(ss$cov_file), ss$cov_file,
                      file.path(opt$cov_dir, ss$cov_file))
bad <- ss$cov_full[!file.exists(ss$cov_full)]
if (length(bad) > 0) stop(paste("Coverage files not found:\n", paste(bad, collapse="\n")))

# ── Read with the bismarkCoverage preset (coverage = meth + unmeth) ──────────
cat(sprintf("Reading %d coverage files (mincov=%d)...\n", nrow(ss), opt$mincov))
meth_list <- methRead(
  location  = as.list(ss$cov_full),
  sample.id = as.list(ss$sample_id),
  assembly  = opt$assembly,
  treatment = rep(0, nrow(ss)),   # not used for a descriptive summary
  context   = "CpG",
  mincov    = opt$mincov,
  pipeline  = "bismarkCoverage"
)

# ── Per-sample global statistics ──────────────────────────────────────────────
per_sample <- lapply(seq_along(meth_list), function(i) {
  obj <- meth_list[[i]]
  df  <- getData(obj)
  cov <- df$coverage
  # per-CpG percent methylation
  pm  <- 100 * df$numCs / cov
  # weighted global % = total methylated reads / total reads
  weighted_pct <- 100 * sum(df$numCs) / sum(cov)
  data.frame(
    sample_id        = ss$sample_id[i],
    n_CpG            = nrow(df),
    median_coverage  = median(cov),
    mean_coverage    = round(mean(cov), 2),
    weighted_pct_meth= round(weighted_pct, 3),
    mean_pct_meth    = round(mean(pm), 3),
    frac_low         = round(mean(pm <  opt$low_cutoff),  4),  # sparsely methylated
    frac_intermediate= round(mean(pm >= opt$low_cutoff & pm <= opt$high_cutoff), 4),
    frac_high        = round(mean(pm >  opt$high_cutoff), 4),  # methylated
    stringsAsFactors = FALSE
  )
})
per_sample <- do.call(rbind, per_sample)
write.csv(per_sample, file.path(opt$output_dir, "global_methylation_per_sample.csv"), row.names=FALSE)
cat("\n=== Global methylation per sample ===\n"); print(per_sample)

# ── Per-CpG methylation distribution (pooled) for the classic bimodal plot ────
all_pm <- unlist(lapply(meth_list, function(obj){
  df <- getData(obj); 100 * df$numCs / df$coverage
}))

p_hist <- ggplot(data.frame(pct=all_pm), aes(x=pct)) +
  geom_histogram(binwidth=5, boundary=0, fill="#2c7fb8", colour="white") +
  geom_vline(xintercept=c(opt$low_cutoff, opt$high_cutoff),
             linetype="dashed", colour="grey30") +
  labs(title="Genome-wide per-CpG methylation distribution",
       subtitle=sprintf("pooled across %d samples, mincov=%d", nrow(ss), opt$mincov),
       x="% methylation at a CpG", y="number of CpGs") +
  theme_bw(base_size=12)
ggsave(file.path(opt$output_dir, "cpg_methylation_distribution.png"),
       plot=p_hist, width=8, height=5, dpi=150)

# ── Per-chromosome / scaffold methylation (pooled) ───────────────────────────
chrom_tab <- do.call(rbind, lapply(seq_along(meth_list), function(i){
  df <- getData(meth_list[[i]])
  agg <- aggregate(cbind(numCs, coverage) ~ chr, data=df, FUN=sum)
  agg$weighted_pct_meth <- round(100 * agg$numCs / agg$coverage, 3)
  agg$n_CpG   <- as.integer(table(df$chr)[agg$chr])
  agg$sample  <- ss$sample_id[i]
  agg[, c("sample","chr","n_CpG","weighted_pct_meth")]
}))
write.csv(chrom_tab, file.path(opt$output_dir, "methylation_per_chromosome.csv"), row.names=FALSE)

# Plot top-N chromosomes/scaffolds by CpG count (pooled mean across samples)
chrom_summary <- aggregate(cbind(n_CpG, weighted_pct_meth) ~ chr, data=chrom_tab,
                           FUN=function(x) mean(x))
chrom_summary <- chrom_summary[order(-chrom_summary$n_CpG), ]
top <- head(chrom_summary, 30)
top$chr <- factor(top$chr, levels=rev(top$chr))
p_chr <- ggplot(top, aes(x=chr, y=weighted_pct_meth)) +
  geom_col(fill="#41b6c4") + coord_flip() +
  labs(title="Weighted % mCpG by chromosome/scaffold",
       subtitle="top 30 by CpG count, mean across samples",
       x=NULL, y="weighted % methylation") +
  theme_bw(base_size=11)
ggsave(file.path(opt$output_dir, "methylation_per_chromosome.png"),
       plot=p_chr, width=8, height=8, dpi=150)

# ── Optional: feature-level methylation from a GFF/GTF ───────────────────────
if (!is.null(opt$gff)) {
  if (!file.exists(opt$gff)) stop(paste("GFF not found:", opt$gff))
  suppressPackageStartupMessages({ library(genomation); library(GenomicRanges) })
  cat(sprintf("Annotating against %s (feature: %s)...\n", opt$gff, opt$feature_type))

  gff <- genomation::gffToGRanges(opt$gff)
  feat <- gff[gff$type == opt$feature_type]
  if (length(feat) == 0)
    stop(sprintf("No features of type '%s' in GFF. Available: %s",
                 opt$feature_type, paste(unique(gff$type), collapse=", ")))

  # Pool all samples: unite then average, summarise methylation within features
  united <- methylKit::unite(meth_list, destrand=FALSE)
  udata  <- getData(united)
  gr_cpg <- GRanges(seqnames=udata$chr,
                    ranges=IRanges(start=udata$start, end=udata$end))
  # mean per-CpG methylation across samples
  cs_cols  <- grep("^numCs",     colnames(udata))
  cov_cols <- grep("^coverage",  colnames(udata))
  cpg_pct  <- 100 * rowSums(udata[, cs_cols, drop=FALSE]) /
                    rowSums(udata[, cov_cols, drop=FALSE])

  ov <- findOverlaps(gr_cpg, feat)
  fe <- data.frame(feature_idx = subjectHits(ov), pct = cpg_pct[queryHits(ov)])
  feat_meth <- aggregate(pct ~ feature_idx, data=fe,
                         FUN=function(x) c(mean=mean(x), n=length(x)))
  feat_df <- data.frame(
    feature_type = opt$feature_type,
    chr   = as.character(seqnames(feat))[feat_meth$feature_idx],
    start = start(feat)[feat_meth$feature_idx],
    end   = end(feat)[feat_meth$feature_idx],
    mean_pct_meth = round(feat_meth$pct[, "mean"], 3),
    n_CpG_covered = as.integer(feat_meth$pct[, "n"])
  )
  if (!is.null(feat$ID))
    feat_df$feature_id <- feat$ID[feat_meth$feature_idx]
  write.csv(feat_df, file.path(opt$output_dir,
            sprintf("methylation_by_%s.csv", opt$feature_type)), row.names=FALSE)

  p_feat <- ggplot(feat_df, aes(x=mean_pct_meth)) +
    geom_histogram(binwidth=5, boundary=0, fill="#7a0177", colour="white") +
    labs(title=sprintf("Mean %% mCpG per %s", opt$feature_type),
         x="mean % methylation", y=sprintf("number of %ss", opt$feature_type)) +
    theme_bw(base_size=12)
  ggsave(file.path(opt$output_dir, sprintf("methylation_by_%s.png", opt$feature_type)),
         plot=p_feat, width=8, height=5, dpi=150)
  cat(sprintf("  Summarised %d %s features.\n", nrow(feat_df), opt$feature_type))
}

cat("\nOutput directory:", opt$output_dir, "\n")
cat("Files: global_methylation_per_sample.csv, methylation_per_chromosome.csv,\n")
cat("       cpg_methylation_distribution.png, methylation_per_chromosome.png\n")
if (!is.null(opt$gff)) cat(sprintf("       methylation_by_%s.{csv,png}\n", opt$feature_type))
