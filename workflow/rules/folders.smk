# Generate more configuration keys
# Define the script_folder dynamically based on the pipeline_folder
SCRIPT_FOLDER = os.path.join(config["pipeline_folder"], "workflow", "scripts")

WD = os.getcwd()

# reads
READS = Path("results/reads")

# reference
REFERENCE = Path("results/reference")
GENOME = REFERENCE / "genome"
ANNOTATION = REFERENCE / "annotation"
TRANSCRIPTS = REFERENCE / "gffread"
GENOME_INDEX = REFERENCE / "star"
SALMON_INDEX = REFERENCE / "salmon"

# preprocess
PREPROCESS = Path("results/preprocess")
FASTP = PREPROCESS / "fastp"
CONTAMINANT_INDEX = PREPROCESS / "index"
CONTAMINANT_MAPPING = PREPROCESS / "bowtie2"
CLEAN_READS = PREPROCESS / "clean"

# align
ALIGN = Path("results/align")
STAR = ALIGN / "star"
BAMS = ALIGN / "bam"
STRANDEDNESS = ALIGN / "strandedness"
COVERAGE = ALIGN / "coverage"

# assemble
ASSEMBLE = Path("results/assemble")
STRINGTIE = ASSEMBLE / "stringtie"
MERGED = ASSEMBLE / "merged"
GFFCOMPARE = ASSEMBLE / "gffcompare"
ASSEMBLED_TRANSCRIPTS = ASSEMBLE / "gffread"

# quantify
QUANTIFY = Path("results/quantify")
FEATURECOUNTS = QUANTIFY / "featurecounts"
FEATURECOUNTS_ASSEMBLED = QUANTIFY / "featurecounts_assembled"
SALMON = QUANTIFY / "salmon"
STRINGTIE_ESTIMATES = QUANTIFY / "stringtie"
TABLES = QUANTIFY / "tables"

# qc
QC = Path("results/qc")
RNASEQ_METRICS = QC / "rnaseq_metrics"
DUPLICATES = QC / "duplicates"
EXPRESSION = QC / "expression"
QC_SAMPLES = QC / "samples"
MULTIQC = QC / "multiqc"

# differential
DIFFERENTIAL = Path("results/differential")
EDGER = DIFFERENTIAL / "edger"

# reports
PIPELINE_REPORT = Path("Rreports")

# Files that several rules or modules read, so that each path is only spelled out once
LIBRARY = "{sample_id}.{library_id}"
GENOME_FASTA = GENOME / "genome.fa"
GENOME_FAI = GENOME / "genome.fa.fai"
GENES_GTF = ANNOTATION / "annotation.gtf"
GENES_TABLE = ANNOTATION / "genes.tsv"
TRANSCRIPTS_TABLE = ANNOTATION / "transcripts.tsv"
SAMPLE_BAM = BAMS / "{sample_id}.bam"
SAMPLE_BAI = BAMS / "{sample_id}.bam.bai"
SAMPLE_STRANDEDNESS = STRANDEDNESS / "{sample_id}.tsv"
ASSEMBLED_GTF = MERGED / "transcripts.gtf"
GENE_COUNTS = TABLES / "gene_counts.tsv"
