#!/usr/bin/env Rscript

# Differential binding, secondary model (module 5).
#
# The count model borrows a dispersion from the genome-wide trend; limma-voom
# instead models the mean-variance relationship of log-CPMs and then moderates
# the residual variance towards a common value. The two models share the null
# but not the variance assumption, so a region called by both is not an artefact
# of one model's shrinkage. Two replicates per group are enough for either,
# which is exactly why the call set needs this second opinion: the permutation
# control cannot be computed at that size (5_7 skips it), so agreement between
# two independent variance models is the only internal check left.

suppressPackageStartupMessages({
  library(optparse)
  library(edgeR)
  library(limma)
})

option_list <- list(
  make_option("--counts", type = "character"),
  make_option("--metadata", type = "character"),
  make_option("--support", type = "character"),
  make_option("--mark", type = "character"),
  make_option("--reference", type = "character"),
  make_option("--treatment", type = "character"),
  # Dashed names need an explicit dest, or opt$min_support reads NULL and every
  # region is dropped by the support filter.
  make_option("--min-support", type = "integer", default = 2L, dest = "min_support"),
  # A region with a handful of reads gets a large voom weight by chance; the
  # count model tolerates that through its dispersion prior, voom does not.
  make_option("--min-count", type = "integer", default = 10L, dest = "min_count"),
  make_option("--fdr", type = "double", default = 0.05),
  make_option("--lfc", type = "double", default = 1.0),
  make_option("--out", type = "character")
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
n_ref <- sum(meta$condition == opt$reference)
n_treat <- sum(meta$condition == opt$treatment)
if (min(n_ref, n_treat) < 2) {
  stop(sprintf("limma-voom needs >= 2 replicates per group, got %d vs %d", n_ref, n_treat))
}

counts <- read.delim(opt$counts, check.names = FALSE, stringsAsFactors = FALSE)
support <- read.delim(opt$support, check.names = FALSE, stringsAsFactors = FALSE)
counts <- counts[counts$region_id %in% support$region_id[support$n_support >= opt$min_support], ]
if (nrow(counts) == 0) stop("no regions pass the replicate support filter")

rownames(counts) <- counts$region_id
mat <- as.matrix(counts[, meta$sample, drop = FALSE])
mat <- mat[rowSums(mat) >= opt$min_count, , drop = FALSE]
if (ncol(mat) < 2 || nrow(mat) < 10) stop("not enough data for limma-voom")

group <- factor(meta$condition, levels = c(opt$reference, opt$treatment))
design <- model.matrix(~group)

dge <- DGEList(counts = round(mat), group = group)
dge <- calcNormFactors(dge, method = "TMM")
voomed <- voom(dge, design, plot = FALSE)
fit <- lmFit(voomed, design)
# trend=TRUE ties the prior to the mean expression, robust=TRUE stops a few
# outlier regions from setting the prior for all of them.
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
tab <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
if (nrow(tab) == 0) stop("limma-voom produced an empty result table")

out <- data.frame(
  region_id = rownames(tab),
  logCPM = tab$AveExpr,
  log2FC = tab$logFC,
  t = tab$t,
  pvalue = tab$P.Value,
  FDR = tab$adj.P.Val,
  n_ref = n_ref,
  n_treat = n_treat,
  stringsAsFactors = FALSE
)
out$direction <- ifelse(out$log2FC > 0, "up", "down")
out$significant <- out$FDR < opt$fdr & abs(out$log2FC) >= opt$lfc
out$method <- "voom"

write.table(out, opt$out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf(
  paste0(
    "[diff-voom] %s %s_vs_%s: %d regions tested, %d significant ",
    "(FDR<%.3g, |log2FC|>=%.2f), replicates=%d+%d, norm=TMM\n"
  ),
  opt$mark, opt$treatment, opt$reference, nrow(out), sum(out$significant, na.rm = TRUE),
  opt$fdr, opt$lfc, n_ref, n_treat
))
