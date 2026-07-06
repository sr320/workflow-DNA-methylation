# Roberts Lab — WGBS Bismark Pipeline

End-to-end whole-genome bisulfite sequencing pipeline from raw reads through
differential methylation, built from the lab's established workflows
(see [robertslab.github.io/resources/bio_DNA-methylation](https://robertslab.github.io/resources/bio_DNA-methylation/)).

---

## Files

| File | Purpose |
|---|---|
| `bismark_wgbs.sh` | Main pipeline script (stages 1–8) |
| `config.env.template` | All configurable parameters — copy, edit, source |
| `validate_config.sh` | Pre-flight check before a real run |
| `R/methylkit_dmr.R` | methylKit DM analysis — per-CpG, tiles, **loci** (BED/GFF), covariate adjustment |
| `R/dss_dmr.R` | DSS analysis — two-group **and** full multifactor designs |
| `R/methylation_landscape.R` | Descriptive genome-wide methylation landscape (where methylation occurs) |
| `sample_sheet.csv.template` | Sample metadata for the R steps |

---

## Quick start

```bash
# 1. Copy and edit the config
cp config.env.template config.env
nano config.env      # set GENOME_FOLDER, READS_DIR, OUTPUT_DIR
                     # and tell it how Bismark loads (see below)

# 2. Validate paths and tool availability
bash validate_config.sh --config config.env

# 3. (First time only) Build the Bismark genome index
bash bismark_wgbs.sh --config config.env --stages genome_prep

# 4. Run the full pipeline (trim → align → dedup → extract → cov2cyt → report)
bash bismark_wgbs.sh --config config.env

# 5. Optional: add MultiQC summary
bash bismark_wgbs.sh --config config.env --stages multiqc
```

---

## How Bismark loads (you don't have to know in advance)

The pipeline does not assume Bismark is installed in any particular place.
`config.env` has a `load_environment()` function where you pick **one** of three
ways the tools become available. To find out which applies on your machine, run
on a login node:

```bash
module avail 2>&1 | grep -i bismark    # → modules available  → use Option A
conda env list                          # → a bismark conda env → use Option B
which bismark                           # → already on PATH     → use Option C
```

Then uncomment the matching block in `config.env`:

```bash
load_environment() {
  # Option A: environment modules
  # module load Bismark/0.24.0 Bowtie2/2.4.5 Trim_Galore/0.6.10 FastQC/0.12.1

  # Option B: conda (Mox/srlab pattern)
  # source /gscratch/srlab/programs/anaconda3/etc/profile.d/conda.sh
  # conda activate bismark_env

  # Option C: already on PATH — leave everything commented
  :
}
```

Leave `BISMARK_DIR=""` and `BOWTIE2_DIR=""` empty unless you run Bismark from an
un-installed copy in a specific directory. `validate_config.sh` runs
`load_environment()` too, so its checks reflect exactly what the pipeline will see.

---

## Pipeline stages

| # | Name | Tool | Notes |
|---|---|---|---|
| 1 | `genome_prep` | `bismark_genome_preparation` | Run once per genome; skipped if index exists |
| 2 | `trim` | Trim Galore | Paired-end; runs FastQC automatically |
| 3 | `align` | `bismark` | Uses `--score_min L,0,-0.6` and `--non_directional` (lab defaults for marine invertebrates) |
| 4 | `dedup` | `deduplicate_bismark` | WGBS only — skip with `--no-dedup` for RRBS |
| 5 | `extract` | `bismark_methylation_extractor` | `--bedGraph --counts --scaffolds` |
| 6 | `cov2cyt` | `coverage2cytosine` | Merged CpG, zero-based `.CpG_report.merged_CpG_evidence.cov` |
| 7 | `report` | `bismark2report` + `bismark2summary` | Per-sample HTML + summary table |
| 8 | `multiqc` | MultiQC | Optional; requires `multiqc` in PATH |

Default run (no `--stages` flag): stages 2–7 (trim through report).

---

## Re-running individual stages

```bash
# Re-extract only (e.g. after changing extractor options):
bash bismark_wgbs.sh --config config.env --stages extract,cov2cyt

# Re-run alignment and everything downstream:
bash bismark_wgbs.sh --config config.env --stages align,dedup,extract,cov2cyt,report
```

---

## SLURM / Mox submission

Wrap the pipeline call in an `#SBATCH` header. Example:

```bash
#!/bin/bash
#SBATCH --job-name=wgbs_pipeline
#SBATCH --account=srlab
#SBATCH --partition=srlab
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=28
#SBATCH --time=48:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your@email.uw.edu

# Tool loading is handled by load_environment() inside config.env —
# no need to activate anything here.
bash /path/to/bismark_wgbs.sh --config /path/to/config.env
```

---

## Describe the methylation landscape (where methylation occurs)

Before (or alongside) differential testing, characterize the genome-wide
methylation pattern with `methylation_landscape.R`:

```bash
Rscript R/methylation_landscape.R \
  --cov_dir /path/to/output/cov2cyt \
  --sample_sheet sample_sheet.csv \
  --output_dir landscape_results \
  --mincov 5 \
  [--gff annotation.gff3 --feature_type gene]   # optional feature summary
```

Outputs in `landscape_results/`:
- `global_methylation_per_sample.csv` — weighted % mCpG, mean coverage, and the
  fraction of CpGs that are sparsely / intermediately / highly methylated
  (invertebrate genomes are typically mosaic: most CpGs unmethylated, a
  methylated minority concentrated in gene bodies)
- `cpg_methylation_distribution.png` — the characteristic bimodal per-CpG histogram
- `methylation_per_chromosome.csv` / `.png` — weighted % mCpG per chromosome/scaffold
- with `--gff`: `methylation_by_<feature>.csv` / `.png` — mean methylation per
  gene (or other feature), showing where in the genome methylation is enriched

The low/high cutoffs default to 25% / 75% (`--low_cutoff`, `--high_cutoff`).

---

## Downstream: differential methylation

Both R scripts read the same `cov2cyt/` output and the same sample sheet. Start
by filling in the sheet — one row per sample, plus whatever factor columns your
design needs:

```bash
cp sample_sheet.csv.template sample_sheet.csv
# edit: sample_id, cov_file (required); treatment / oa / temperature / sex etc.
```

### Which tool to use

| Situation | Use |
|---|---|
| Simple two-group (control vs treated) | either; **methylKit** is the lab standard |
| Two-group but adjust for a nuisance factor (sex, batch) | methylKit `--covariates`, or DSS two-group |
| **Multifactor design** (e.g. OA × temperature, interaction terms) | **DSS multifactor** — proper model formulas |
| Few replicates / WGBS smoothing | **DSS** (dispersion shrinkage + smoothing) |

### Option 1 — methylKit

```bash
# Two-group:
Rscript R/methylkit_dmr.R \
  --cov_dir /path/to/output/cov2cyt \
  --sample_sheet sample_sheet.csv \
  --output_dir methylkit_results \
  --mincov 5 --diff 25 --qvalue 0.01

# Two-group adjusting for covariates (sex, batch):
Rscript R/methylkit_dmr.R \
  --cov_dir /path/to/output/cov2cyt \
  --sample_sheet sample_sheet.csv \
  --output_dir methylkit_results \
  --covariates sex,batch \
  --mincov 5 --diff 25 --qvalue 0.01
```

Outputs in `methylkit_results/`: `dmc_significant.csv`, `dmc_all.csv`,
`dmr_significant.csv`, `dmr_all.csv`, `run_summary.csv`,
`methylkit_qc_plots.pdf`, `sample_correlation.pdf`.

> methylKit's `--covariates` **adjusts for** the listed factors while testing the
> `treatment` column. It does not test interactions — for that, use DSS.

#### Loci-level testing (genes, promoters, CpG islands)

`methylkit_dmr.R` can test differential methylation over **specific loci** you
supply, in addition to per-CpG DMCs and fixed tiles. Give it a BED or a GFF:

```bash
# Test DM over genes from a GFF:
Rscript R/methylkit_dmr.R \
  --cov_dir /path/to/output/cov2cyt \
  --sample_sheet sample_sheet.csv \
  --output_dir methylkit_results \
  --loci_gff annotation.gff3 --loci_feature gene \
  --mincov 5 --diff 25 --qvalue 0.01

# Or over arbitrary regions from a BED (e.g. promoters, CpG islands):
Rscript R/methylkit_dmr.R ... --loci_bed promoters.bed
```

This adds `loci_significant.csv` and `loci_all.csv` to the output, and a
`Loci_significant` row to `run_summary.csv`. Each locus is tested by summing
CpG read counts within it (`regionCounts`) before the overdispersion-corrected
test — the standard way to get gene-body or feature-level DM.

### Option 2 — DSS (two-group or multifactor)

```bash
# Two-group (per-CpG DMLs + regional DMRs, with smoothing):
Rscript R/dss_dmr.R --mode two_group \
  --cov_dir /path/to/output/cov2cyt \
  --sample_sheet sample_sheet.csv \
  --group_col treatment \
  --output_dir dss_results \
  --delta 0.10 --p_threshold 0.05 --ncores 1

# Multifactor — test the OA main effect in an OA × temperature design:
Rscript R/dss_dmr.R --mode multifactor \
  --cov_dir /path/to/output/cov2cyt \
  --sample_sheet sample_sheet.csv \
  --formula "~ oa * temperature" \
  --test_term "oahigh" \
  --output_dir dss_oa_effect \
  --fdr 0.05

# Multifactor — test the interaction term:
Rscript R/dss_dmr.R --mode multifactor \
  --cov_dir /path/to/output/cov2cyt \
  --sample_sheet sample_sheet.csv \
  --formula "~ oa * temperature" \
  --test_term "oahigh:temperatureheat" \
  --output_dir dss_interaction \
  --fdr 0.05
```

`--ncores` sets DSS's parallelism (default 1). Bump it up on a multi-core node;
the script also guards against nodes/containers that can't report their core
count (which otherwise breaks DSS's internal auto-detection).

DSS outputs in the given `--output_dir`:
- two-group: `dss_dml_significant.csv`, `dss_dml_all.csv`, `dss_dmr_significant.csv`, `run_summary.csv`
- multifactor: `dss_multifactor_significant.csv`, `dss_multifactor_all.csv`, `dss_multifactor_dmr.csv`, `run_summary.csv`

> **Finding the right `--test_term`:** the script prints the available design
> coefficients (`colnames(dml_fit$X)`) when it runs. Factor levels are encoded as
> `<factor><level>` — e.g. factor `oa` with level `high` becomes `oahigh`, and the
> interaction becomes `oahigh:temperatureheat`. Run once and read the printed list
> if unsure, then re-run with the exact coefficient name.

---

## Key lab-specific defaults

These match patterns in published Roberts Lab scripts:

| Parameter | Value | Rationale |
|---|---|---|
| `--score_min` | `L,0,-0.6` | More permissive alignment for marine invertebrate genomes (higher repetitive content) |
| `--non_directional` | on | Lab libraries prepared without strand specificity |
| `--bedGraph --counts` | on | Required for `coverage2cytosine` input |
| `--merge_CpG --zero_based` | on | Merges C/G strand CpGs; zero-based coordinates match BED convention |
| dedup | on by default | Appropriate for WGBS; disable with `--no-dedup` for MBD-BS or RRBS |

---

## Dependencies

**Shell pipeline:**
- Bismark ≥ 0.23
- Bowtie2 ≥ 2.4
- Trim Galore ≥ 0.6 (requires cutadapt)
- FastQC
- MultiQC (optional, stage 8)

**R scripts:**
```r
install.packages(c("optparse", "ggplot2"))
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("methylKit", "DSS", "bsseq", "genomation", "GenomicRanges"))
```
(`genomation` / `GenomicRanges` are only needed for the loci-level test and the
optional GFF feature summary in the landscape script.)

---

## References

- Bismark: Krueger & Andrews, *Bioinformatics* 2011. https://felixkrueger.github.io/Bismark/
- methylKit: Akalin et al., *Genome Biology* 2012. https://doi.org/10.1186/gb-2012-13-10-r87
- Lab resource page: https://robertslab.github.io/resources/bio_DNA-methylation/
