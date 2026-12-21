# Statistics of compare_samples.R and differential_expression.R. These scripts run in the container of edgeR, which has no tidyverse.
# The tests of these functions are in tests/functions/test_report_own.R

# The joined table of counts, as a matrix with one column for each sample, and a data frame that says what the rows are
read_counts <- function(path) {
  table <- read.delim(path, check.names = FALSE, quote = "", comment.char = "", colClasses = c(gene_id = "character"))
  about <- names(table) %in% c("gene_id", "gene_name", "gene_biotype")
  counts <- as.matrix(table[!about])
  storage.mode(counts) <- "double"
  rownames(counts) <- table$gene_id
  list(counts = counts, genes = table[about])
}

# The genes with the largest differences between the samples
most_variable <- function(values, number) {
  spread <- apply(values, 1, var)
  values[head(order(spread, decreasing = TRUE), number), , drop = FALSE]
}

# Independent components of the rows of a matrix, from two scatter matrices: the covariance, and the one with fourth moments (FOBI).
# The first axis has the highest kurtosis, so a few samples that are unlike all others are at its end. A principal component
# only has the largest variance, and can miss them. It needs clearly more samples than columns.
ics_axes <- function(scores) {
  centred <- scale(scores, scale = FALSE)
  first <- eigen(cov(centred), symmetric = TRUE)
  whitened <- centred %*% first$vectors %*% diag(1 / sqrt(first$values), ncol(scores)) %*% t(first$vectors)
  distance <- rowSums(whitened^2)
  fourth <- crossprod(whitened * sqrt(distance)) / (nrow(scores) * (ncol(scores) + 2))
  second <- eigen(fourth, symmetric = TRUE)
  axes <- whitened %*% second$vectors
  # The sign of an axis has no meaning, so it is the one with the sample that is furthest out on the positive side
  axes <- sweep(axes, 2, apply(axes, 2, function(x) if (max(x) >= -min(x)) 1 else -1), "*")
  dimnames(axes) <- list(rownames(scores), paste0("IC", seq_len(ncol(axes))))
  list(axes = axes, kurtosis = second$values)
}

# How similar each sample is to the others: the median of its correlations with them, and how far this is from the usual. Samples from different
# tissues or groups lower each other's values only a little, as the median looks at most samples. Below `least` samples, none is called an outlier
similarity <- function(correlation, limit = -3, least = 6, smallest_spread = 0.005) {
  medians <- vapply(seq_len(nrow(correlation)), function(i) median(correlation[i, -i]), numeric(1))
  spread <- max(mad(medians), smallest_spread)
  score <- (medians - median(medians)) / spread
  data.frame(
    sample_id = rownames(correlation), median_correlation = medians, score = score,
    outlier = ifelse(nrow(correlation) >= least & score < limit, "yes", "no")
  )
}

# The samples' groups as R wants them: text is a group, also if it looks like a number, as a batch 3 isn't three times a batch 1.
# Only the columns named in `numbers` are numbers
prepare_design <- function(design, numbers = character(0)) {
  for (column in setdiff(names(design), "sample_id")) {
    if (column %in% numbers) {
      values <- suppressWarnings(as.numeric(design[[column]]))
      if (anyNA(values)) stop("The column ", column, " of the design should have numbers, and has ", paste(unique(design[[column]][is.na(values)]), collapse = ", "))
      design[[column]] <- values
    } else {
      design[[column]] <- factor(design[[column]])
    }
  }
  design
}

# The model as a matrix, after a check that the samples can answer what it asks
model_of <- function(formula, design) {
  model <- model.matrix(as.formula(formula), design)
  if (qr(model)$rank < ncol(model)) {
    stop("The formula ", formula, " can't be used with this design, as two of its columns say the same about the samples. If all treated samples ",
         "are in one batch, for example, nobody can tell the treatment from the batch")
  }
  if (nrow(model) <= ncol(model)) {
    stop("The formula ", formula, " has ", ncol(model), " unknowns, and there are only ", nrow(model), " samples. It needs more samples or a shorter formula")
  }
  model
}

# Which coefficients of the model give group minus reference. The first level of a column has no coefficient, as the others are compared with it
contrast_of <- function(model, column, group, reference) {
  names <- colnames(model)
  if (any(grepl(":", names) & grepl(column, names, fixed = TRUE))) {
    stop("The formula has an interaction with ", column, ", so the difference between two of its groups isn't one number. Make one column with the ",
         "combined groups instead, such as treated_male")
  }
  contrast <- setNames(numeric(length(names)), names)
  for (part in list(list(group, 1), list(reference, -1))) {
    coefficient <- paste0(column, part[[1]])
    if (coefficient %in% names) contrast[[coefficient]] <- part[[2]]
  }
  if (all(contrast == 0)) stop("The model has no coefficient for ", column, " with the groups ", group, " and ", reference)
  contrast
}

# Up, down or no for each gene
direction_of <- function(change, fdr, limit) ifelse(fdr > limit, "no", ifelse(change > 0, "up", "down"))

write_table <- function(table, folder, name) {
  write.table(table, file.path(folder, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

