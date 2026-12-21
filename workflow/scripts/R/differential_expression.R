# Test which genes differ between groups of samples, with the quasi-likelihood method of edgeR. Usage:
#   Rscript differential_expression.R <counts> <design> <output folder> <formula> <columns with numbers, or -> <min_count> <fdr> <fold change> <name=column,group,reference> ...
# One model is made from all samples of the design, so each comparison also uses what the others say about the variation.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "expression_functions.R"))
folder <- args[[3]]
formula <- args[[4]]
numbers <- if (args[[5]] == "-") character(0) else trimws(strsplit(args[[5]], ",")[[1]])
min_count <- as.numeric(args[[6]])
limit <- as.numeric(args[[7]])
fold_change <- as.numeric(args[[8]])
contrasts <- args[-(1:8)]

design <- prepare_design(read.delim(args[[2]], comment.char = "#", colClasses = "character"), numbers)
data <- read_counts(args[[1]])
left_out <- setdiff(colnames(data$counts), design$sample_id)
if (length(left_out) > 0) cat("Not in the design, so not used:", paste(left_out, collapse = ", "), "\n")
counts <- data$counts[, design$sample_id, drop = FALSE]
model <- model_of(formula, design)

y <- DGEList(counts, genes = data$genes)
y <- y[filterByExpr(y, model, min.count = min_count), , keep.lib.sizes = FALSE]
cat(nrow(y), "of", nrow(counts), "genes have enough reads for a test\n")
if (nrow(y) == 0) stop("No gene has enough reads. Are these the right samples?")
y <- normLibSizes(y)
# The method of edgeR 4 (legacy = FALSE), which is more exact for genes with few reads. It finds the dispersions by itself
fit <- glmQLFit(y, model, robust = TRUE, legacy = FALSE)

spread <- if (is.null(fit$s2.post)) fit$var.post else fit$s2.post
write_table(data.frame(gene_id = y$genes$gene_id, average_log2_cpm = round(aveLogCPM(y), 4), quasi_dispersion = signif(spread, 5)), folder, "dispersions.tsv")

dir.create(file.path(folder, "genes"), showWarnings = FALSE)
summary <- do.call(rbind, lapply(contrasts, function(text) {
  name <- sub("=.*", "", text)
  parts <- strsplit(sub("^[^=]*=", "", text), ",")[[1]]
  contrast <- contrast_of(model, parts[[1]], parts[[2]], parts[[3]])
  # A test against a smallest change is stricter than leaving out small changes afterwards, which would make the false discovery rate wrong
  result <- if (fold_change > 1) glmTreat(fit, contrast = contrast, lfc = log2(fold_change)) else glmQLFTest(fit, contrast = contrast)
  table <- result$table
  fdr <- p.adjust(table$PValue, "BH")
  direction <- direction_of(table$logFC, fdr, limit)
  genes <- data.frame(
    y$genes, log2_fold_change = round(table$logFC, 4), average_log2_cpm = round(table$logCPM, 4),
    p_value = signif(table$PValue, 5), fdr = signif(fdr, 5), direction = direction
  )
  write_table(genes[order(table$PValue), ], folder, file.path("genes", paste0(name, ".tsv")))
  cat(name, ": ", sum(direction == "up"), " genes up and ", sum(direction == "down"), " down in ", parts[[2]], " against ", parts[[3]], "\n", sep = "")
  data.frame(
    contrast = name, column = parts[[1]], group = parts[[2]], reference = parts[[3]],
    samples_group = sum(design[[parts[[1]]]] == parts[[2]]), samples_reference = sum(design[[parts[[1]]]] == parts[[3]]),
    genes_tested = nrow(genes), up = sum(direction == "up"), down = sum(direction == "down"), fdr = limit, fold_change = fold_change
  )
}))
write_table(summary, folder, "summary.tsv")
