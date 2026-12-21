# The functions that only the reports of Snakebite-RNAseq have, and those of expression_functions.R

test("samples, contaminants and files of the run", {
  ctx$samples <- data.frame(sample_id = c("cow", "cow", "bull"), library_id = c("L1", "L2", "L1"))
  ctx$features <- list(decontamination = list(rrna = "a.fa", phix = "b.fa"))
  equal(sample_names(), c("cow", "bull"))
  equal(levels(sample_factor("cow")), c("bull", "cow"))
  equal(contaminant_names(), c("rrna", "phix"))
  ctx$features <- list(decontamination = NULL)
  equal(contaminant_names(), character(0))
  equal(c(is_true("True"), is_true(TRUE), is_true("False"), is_true(NULL)), c(TRUE, TRUE, FALSE, FALSE))
  file <- write("results/align/star/cow.txt", "x")
  equal(sample_files("align/star", ".txt"), c(cow = file))
})

test("the log of STAR", {
  found <- read_star_log(write("l", c(" Started job on |\tDec 20", "Number of input reads |\t1000", "Uniquely mapped reads number |\t800", "Number of reads mapped to multiple loci |\t100",
    "Number of reads mapped to too many loci |\t20", "Average input read length |\t200", "Average mapped length |\t198.5", "Number of splices: Total |\t300", "Mismatch rate per base, % |\t0.31%")))
  equal(c(found$pairs, found$one_place, found$unmapped, found$mismatch_pct, found$mapped_length), c(1000, 800, 80, 0.31, 198.5))
})

test("files with names and values", {
  equal(read_key_values(write("k", c("a\t1", "b\t", "c\tx\ty"))), c(a = "1", b = "", c = "x"))
})

test("metrics of Picard with and without a histogram", {
  head <- c("## htsjdk", "", "## METRICS CLASS\tx", "A\tB", "1.5\t?", "")
  found <- read_picard(write("p", c(head, "## HISTOGRAM\tx", "position\tcoverage", "0\t0.1", "1\t0.2", "")))
  equal(list(found$metrics$A, is.na(found$metrics$B), found$histogram$coverage), list(1.5, TRUE, c(0.1, 0.2)))
  equal(nrow(read_picard(write("q", head))$histogram), 0L)
})

test("genes that less reads would find", {
  equal(expected_found(c(1, 1, 0), c(0.5, 1)), c(1, 2))
  equal(expected_found(c(2, 5), 0.5, 2), 0.25 + 26 / 32)
  equal(expected_found(c(9, 10, 500), 1, 10), 2)
})

test("similar samples are next to each other", {
  m <- matrix(0.1, 4, 4, dimnames = list(c("a1", "b1", "a2", "b2"), NULL))
  diag(m) <- 1
  m[1, 3] <- m[3, 1] <- m[2, 4] <- m[4, 2] <- 0.9
  order <- cluster_order(m)
  equal(abs(diff(match(c("a1", "a2"), order))), 1)
  equal(abs(diff(match(c("b1", "b2"), order))), 1)
  equal(cluster_order(m[1:2, 1:2]), c("a1", "b1"))
})

test("a table of counts", {
  ctx$samples <- data.frame(sample_id = c("cow", "bull"), library_id = "L1")
  found <- read_count_table(write("c", c("gene_id\tgene_name\tgene_biotype\tbull\tcow", "G1\t5'a\tx\t1\t2", "G2\tb\ty\t3\t4")))
  equal(found$counts["G1", ], c(cow = 2, bull = 1))
  equal(found$genes$gene_name, c("5'a", "b"))
})

# ---- expression_functions.R ----
# run.R looks only at report_helpers.R. So these checks are a function, which the second test also runs with each function broken

check_expression <- function(f, write, equal, stops) {
  counts <- f$read_counts(write("counts", c("gene_id\tgene_name\tgene_biotype\tcow\tbull", "G1\t5'a\tx\t1\t2", "G2\tb\ty\t3\t4.5")))
  equal(counts$counts["G2", ], c(cow = 3, bull = 4.5))
  equal(names(counts$genes), c("gene_id", "gene_name", "gene_biotype"))

  values <- rbind(same = c(1, 1, 1), much = c(0, 5, 9), some = c(1, 2, 3))
  equal(rownames(f$most_variable(values, 2)), c("much", "some"))

  # Independent components don't change with the scale of the data, and have a covariance of 1. The sample far out is at the end of the first
  set.seed(7)
  x <- matrix(rnorm(300), 100, 3, dimnames = list(paste0("s", 1:100), NULL))
  x[5, 2] <- 12
  found <- f$ics_axes(x)
  equal(round(cov(found$axes), 8), diag(3))
  equal(which.max(found$axes[, 1])[[1]], 5L)
  equal(abs(f$ics_axes(x %*% matrix(c(9, 1, 0, 0, 2, 0, 3, 0, 0.1), 3))$axes), abs(found$axes))
  equal(order(found$kurtosis, decreasing = TRUE), 1:3)

  m <- matrix(0.95, 7, 7, dimnames = list(letters[1:7], NULL))
  m[7, ] <- m[, 7] <- 0.6
  diag(m) <- 1
  equal(f$similarity(m)$outlier, c(rep("no", 6), "yes"))
  equal(f$similarity(m[3:7, 3:7])$outlier, rep("no", 5))

  design <- data.frame(sample_id = letters[1:6], group = c("a", "a", "a", "b", "b", "c"), batch = c("1", "2", "1", "2", "1", "2"), age = c("1", "2", "3", "4", "5", "7"))
  ready <- f$prepare_design(design, "age")
  equal(c(is.factor(ready$batch), is.numeric(ready$age)), c(TRUE, TRUE))
  stops(f$prepare_design(transform(design, age = "old"), "age"), "should have numbers, and has old")
  equal(colnames(f$model_of("~ group + batch", ready)), c("(Intercept)", "groupb", "groupc", "batch2"))
  stops(f$model_of("~ group + same", transform(ready, same = group)), "two of its columns say the same")
  stops(f$model_of("~ group + batch + age + I(age^2)", ready), "needs more samples or a shorter formula")

  model <- f$model_of("~ group + batch", ready)
  equal(f$contrast_of(model, "group", "b", "a"), c(0, 1, 0, 0))
  equal(f$contrast_of(model, "group", "a", "b"), c(0, -1, 0, 0))
  equal(f$contrast_of(model, "group", "b", "c"), c(0, 1, -1, 0))
  equal(f$contrast_of(f$model_of("~ 0 + group", ready), "group", "b", "a"), c(-1, 1, 0))
  stops(f$contrast_of(model.matrix(~ group * batch, ready), "group", "b", "a"), "has an interaction with group")
  stops(f$contrast_of(model, "group", "x", "y"), "no coefficient for group with the groups x and y")

  equal(f$direction_of(c(2, -2, 2), c(0.01, 0.05, 0.06), 0.05), c("up", "down", "no"))

  folder <- dirname(write("out/x", ""))
  f$write_table(data.frame(a = 1, `b c` = NA, check.names = FALSE), folder, "t.tsv")
  equal(readLines(file.path(folder, "t.tsv")), c("a\tb c", "1\t"))
}

expression_functions <- function() {
  space <- new.env(parent = globalenv())
  source(file.path(root, "workflow/scripts/R/expression_functions.R"), local = space)
  space
}

test("the statistics of the expression", {
  check_expression(expression_functions(), write, equal, stops)
})

test("these checks notice each function that does nothing", {
  for (name in ls(expression_functions())) {
    broken <- expression_functions()
    body(broken[[name]]) <- quote(NULL)
    noticed <- tryCatch({ check_expression(broken, write, equal, stops); FALSE }, error = function(e) TRUE)
    if (!noticed) stop(name, " can do nothing, and no check notices it")
  }
})
