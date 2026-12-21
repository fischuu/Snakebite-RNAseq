# Join salmon's estimates of all samples, and add up the transcripts of each gene with tximport. Usage:
#   Rscript import_salmon.R <table of the transcripts> <start of the output names> <quant.sf> ...
# The counts of the genes are made from the abundances and scaled with the average length of the transcripts (lengthScaledTPM). A gene that
# changes to a shorter transcript has less reads without being expressed less, and these counts take that into account.
suppressPackageStartupMessages(library(tximport))
args <- commandArgs(TRUE)
transcripts <- read.delim(args[[1]], quote = "", comment.char = "", colClasses = c(transcript_id = "character", gene_id = "character"))
files <- args[-(1:2)]
names(files) <- basename(dirname(files))

# tximport takes readr by itself if it is there, and this reads the same without it
importer <- function(path) read.delim(path, quote = "", colClasses = c(Name = "character"))
of_transcripts <- tximport(files, type = "salmon", txOut = TRUE, importer = importer, dropInfReps = TRUE)
missing <- setdiff(rownames(of_transcripts$counts), transcripts$transcript_id)
if (length(missing) > 0) stop(length(missing), " transcripts of salmon are not in the annotation, such as ", missing[[1]], ". The index belongs to another one")
of_genes <- summarizeToGene(of_transcripts, transcripts[c("transcript_id", "gene_id")], countsFromAbundance = "lengthScaledTPM")

save_table <- function(values, about, name, digits) {
  about <- about[match(rownames(values), about[[1]]), , drop = FALSE]
  write.table(data.frame(about, round(values, digits), check.names = FALSE), paste0(args[[2]], "_", name, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
genes <- unique(transcripts[c("gene_id", "gene_name", "gene_biotype")])
genes <- genes[!duplicated(genes$gene_id), ]
about <- transcripts[c("transcript_id", "gene_id", "gene_name", "gene_biotype")]
save_table(of_genes$counts, genes, "gene_counts", 3)
save_table(of_genes$abundance, genes, "gene_tpm", 4)
save_table(of_transcripts$counts, about, "transcript_counts", 3)
save_table(of_transcripts$abundance, about, "transcript_tpm", 4)
saveRDS(of_genes, paste0(args[[2]], "_tximport.rds"))
cat(nrow(of_genes$counts), "genes and", nrow(of_transcripts$counts), "transcripts in", length(files), "samples\n")
