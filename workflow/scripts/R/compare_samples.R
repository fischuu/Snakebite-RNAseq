# Compare the samples by the expression of their genes. Usage:
#   Rscript compare_samples.R <counts> <output folder> <number of genes> <number of principal components for the independent ones>
# With less than 3 samples, or genes, there is nothing to compare. The tables are then empty, and the log has a warning.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "expression_functions.R"))
folder <- args[[2]]
number <- as.integer(args[[3]])
components <- as.integer(args[[4]])

data <- read_counts(args[[1]])
samples <- colnames(data$counts)
y <- DGEList(data$counts)
# The genes that enough samples have enough reads of. The limits follow from the size of the libraries
enough <- sum(y$samples$lib.size > 0) == length(samples) && length(samples) > 1
if (enough) {
  y <- y[filterByExpr(y, group = rep(1, length(samples))), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
}
empty <- setNames(data.frame(matrix(character(0), 0, 1)), "sample_id")

if (!enough || length(samples) < 3 || nrow(y) < 3) {
  cat("WARNING: ", length(samples), " samples and ", nrow(y), " genes with enough reads in all of them can't be compared. The tables are empty\n", sep = "")
  for (name in c("pca.tsv", "ics.tsv", "correlation.tsv")) write_table(empty, folder, name)
  write_table(data.frame(component = character(0), variance_pct = numeric(0)), folder, "pca_variance.tsv")
  write_table(data.frame(gene_id = character(0)), folder, "logcpm.tsv")
  write_table(data.frame(sample_id = samples, library_size = colSums(data$counts), norm_factor = NA, median_correlation = NA, score = NA, outlier = "no"),
              folder, "samples.tsv")
  quit(status = 0)
}

logcpm <- cpm(y, log = TRUE, prior.count = 2)
write_table(data.frame(gene_id = rownames(logcpm), round(logcpm, 4), check.names = FALSE), folder, "logcpm.tsv")
cat(nrow(logcpm), "genes have enough reads in enough samples\n")

correlation <- cor(logcpm, method = "spearman")
write_table(data.frame(sample_id = samples, round(correlation, 5), check.names = FALSE), folder, "correlation.tsv")
similar <- similarity(correlation)
write_table(data.frame(sample_id = samples, library_size = colSums(data$counts), norm_factor = y$samples$norm.factors, similar[-1]), folder, "samples.tsv")
if (any(similar$outlier == "yes")) cat("WARNING: unlike the other samples: ", paste(similar$sample_id[similar$outlier == "yes"], collapse = ", "), "\n", sep = "")

pca <- prcomp(t(most_variable(logcpm, number)))
kept <- seq_len(min(10, length(samples) - 1))
write_table(data.frame(sample_id = samples, round(pca$x[, kept, drop = FALSE], 5)), folder, "pca.tsv")
write_table(data.frame(component = paste0("PC", seq_along(pca$sdev)), variance_pct = round(100 * pca$sdev^2 / sum(pca$sdev^2), 3)), folder, "pca_variance.tsv")

# The fourth moments need some samples for each component
components <- min(components, length(samples) %/% 3)
if (components < 2) {
  cat("No independent components: they need 6 samples or more, and ics_components of 2 or more\n")
  write_table(empty, folder, "ics.tsv")
} else {
  ics <- ics_axes(pca$x[, seq_len(components), drop = FALSE])
  write_table(data.frame(sample_id = samples, round(ics$axes, 5)), folder, "ics.tsv")
  cat("Independent components of", components, "principal components, with the kurtosis", round(ics$kurtosis, 3), "\n")
}
