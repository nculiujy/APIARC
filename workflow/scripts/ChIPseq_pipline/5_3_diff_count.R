#!/usr/bin/env Rscript

# Differential binding, primary model (module 5).
#
# Two replicates per group leave two residual degrees of freedom, which is too
# few to estimate a variance per region. DESeq2 does not try: it fits a
# dispersion per region and then shrinks it towards the genome-wide trend
# (empirical Bayes). The test is therefore powered by the other regions, not by
# the replicates, which is why it stays valid at two per group. What two
# replicates cannot do is calibrate that p-value by permutation -- that is a
# separate control (5_7) with its own skip rule.

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
})

option_list <- list(
  make_option("--counts", type = "character"),
  make_option("--metadata", type = "character"),
  make_option("--support", type = "character"),
  make_option("--mark", type = "character"),
  make_option("--reference", type = "character"),
  make_option("--treatment", type = "character"),
  # optparse keeps the dash in the name, so opt$min_support would be NULL
  # and the support filter would drop every region.
  make_option("--min-support", type = "integer", default = 2L, dest = "min_support"),
  make_option("--fdr", type = "double", default = 0.05),
  make_option("--lfc", type = "double", default = 1.0),
  make_option("--out", type = "character"),
  make_option("--norm-out", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
for (required in c("counts", "metadata", "support", "mark", "reference", "treatment", "out")) {
  if (is.null(opt[[required]])) stop("missing --", required)
}

meta <- read.csv(opt$metadata, stringsAsFactors = FALSE)
if ("role" %in% names(meta)) {
  # Input rows are controls, not contrast members.
  meta <- meta[tolower(trimws(meta$role)) == "ip", , drop = FALSE]
}
if ("input_sample" %in% names(meta)) {
  # Role-aware schema: sample_name names the group and condition is only the
  # replicate tag, so the contrast is between sample_names.
  meta$replicate <- as.integer(sub("^rep", "", meta$condition))
  meta$condition <- meta$sample_name
} else {
  meta <- meta[meta$mark == opt$mark, ]
}
meta <- meta[meta$condition %in% c(opt$reference, opt$treatment), ]
meta <- meta[order(meta$condition, meta$replicate), ]
if (nrow(meta) == 0) stop("no samples for mark ", opt$mark)

counts <- read.delim(opt$counts, check.names = FALSE, stringsAsFactors = FALSE)
support <- read.delim(opt$support, check.names = FALSE, stringsAsFactors = FALSE)
counts <- counts[counts$region_id %in% support$region_id[support$n_support >= opt$min_support], ]
if (nrow(counts) == 0) stop("no regions pass the replicate support filter")

rownames(counts) <- counts$region_id
mat <- as.matrix(counts[, meta$sample, drop = FALSE])
mat <- mat[rowSums(mat) > 0, , drop = FALSE]
if (ncol(mat) < 2 || nrow(mat) < 10) stop("not enough data for DESeq2")

condition <- factor(meta$condition, levels = c(opt$reference, opt$treatment))
coldata <- data.frame(condition = condition, row.names = meta$sample)

dds <- DESeqDataSetFromMatrix(countData = round(mat), colData = coldata, design = ~condition)
dds <- DESeq(dds, quiet = TRUE)

res <- results(dds, contrast = c("condition", opt$treatment, opt$reference), alpha = opt$fdr)

# apeglm is called directly instead of through lfcShrink(): the wrapper keeps
# only the MAP estimate and its posterior SD, while the fit also returns the
# local false sign rate (fsr) -- the posterior probability that the direction
# itself is wrong. That is the number worth reporting next to the FDR when a
# group has two replicates: a region can clear padj < 0.05 while fsr stays near
# 0.5, meaning the model cannot say which way it moved. The call below repeats
# the parameters lfcShrink() uses for type = "apeglm" with apeAdapt = TRUE.
fit <- tryCatch(
  {
    design <- model.matrix(design(dds), data = colData(dds))
    if (ncol(design) != 2L) stop("expected a two-column design for a single contrast")
    offset <- if (is.null(normalizationFactors(dds))) {
      matrix(log(sizeFactors(dds)), nrow = nrow(dds), ncol = ncol(dds), byrow = TRUE)
    } else {
      log(normalizationFactors(dds))
    }
    weights <- if ("weights" %in% assayNames(dds)) {
      assays(dds)[["weights"]]
    } else {
      matrix(1, nrow = nrow(dds), ncol = ncol(dds))
    }
    apeglm::apeglm(
      Y = counts(dds), x = design, log.lik = NULL, param = dispersions(dds),
      coef = 2L, mle = log(2) * cbind(res$log2FoldChange, res$lfcSE),
      weights = weights, offset = offset, method = "nbinomCR"
    )
  },
  error = function(e) NULL
)
if (!is.null(fit)) {
  # The prior scale is estimated from the MLE distribution. When the effects
  # are centred tightly on zero (H3K4me1 2 h: MLE median -0.003), the scale
  # collapses and every region is shrunk to its starting value: MAP < 1e-4 and
  # posterior SD 0.001 for all 77,592 regions. Those zeros would read as
  # "measured no change" while the FDR column still comes from the unshrunk
  # Wald test, so a degenerate fit falls back to the MLE instead.
  degenerate <- median(fit$sd[, 2], na.rm = TRUE) < 0.01 ||
    max(abs(fit$map[, 2]), na.rm = TRUE) < 1e-3
} else {
  degenerate <- FALSE
}
if (!is.null(fit) && !degenerate) {
  res$log2FoldChange <- log2(exp(1)) * fit$map[, 2]
  res$lfcSE <- log2(exp(1)) * fit$sd[, 2]
  # fsr is already a probability; the scale factors above apply to coefficients
  # only, so it is copied as is.
  fsr <- as.numeric(fit$fsr[, 1])
  shrinkage <- "apeglm"
} else if (!is.null(fit)) {
  # log2FC keeps the MLE; fsr has no meaning without a posterior.
  fsr <- rep(NA_real_, nrow(res))
  shrinkage <- "mle"
} else {
  fsr <- rep(NA_real_, nrow(res))
  shrinkage <- "none"
}

out <- data.frame(
  region_id = rownames(res),
  baseMean = res$baseMean,
  log2FC = res$log2FoldChange,
  lfcSE = res$lfcSE,
  stat = res$stat,
  pvalue = res$pvalue,
  FDR = res$padj,
  fsr = fsr,
  n_ref = sum(meta$condition == opt$reference),
  n_treat = sum(meta$condition == opt$treatment),
  stringsAsFactors = FALSE
)
out <- out[!is.na(out$FDR), ]
out$direction <- ifelse(out$log2FC > 0, "up", "down")
out$significant <- out$FDR < opt$fdr & abs(out$log2FC) >= opt$lfc
out$method <- "count"
out$shrinkage <- shrinkage

write.table(out, opt$out, sep = "\t", quote = FALSE, row.names = FALSE)

if (!is.null(opt[["norm-out"]])) {
  norm <- counts(dds, normalized = TRUE)
  write.table(
    data.frame(region_id = rownames(norm), norm, check.names = FALSE),
    opt[["norm-out"]], sep = "\t", quote = FALSE, row.names = FALSE
  )
}

cat(sprintf(
  paste0(
    "[diff-count] %s %s_vs_%s: %d regions tested, %d significant ",
    "(FDR<%.3g, |log2FC|>=%.2f), shrinkage=%s, replicates=%d+%d\n"
  ),
  opt$mark, opt$treatment, opt$reference, nrow(out), sum(out$significant, na.rm = TRUE),
  opt$fdr, opt$lfc, shrinkage, sum(meta$condition == opt$reference),
  sum(meta$condition == opt$treatment)
))
