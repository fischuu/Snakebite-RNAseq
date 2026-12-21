def _sample_row(wildcards):
    """Look up the samples.tsv row matching a sample_id/library_id wildcard pair"""
    matches = samples.query("sample_id == @wildcards.sample_id and library_id == @wildcards.library_id")
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one samples.tsv row for sample_id={wildcards.sample_id!r}, "
            f"library_id={wildcards.library_id!r}; found {len(matches)}"
        )
    return matches.iloc[0]


def adapter_options(wildcards):
    """fastp's adapter options

    Without adapters in samples.tsv, fastp finds them where the two reads of a pair overlap. Its option --detect_adapter_for_pe isn't
    used: it guesses the sequence from the most common ends of the reads, and in RNA these can come from a gene with very many reads.
    """
    row = _sample_row(wildcards)
    given = [row.get(column) for column in ("forward_adapter", "reverse_adapter")]
    if any(pd.isna(adapter) or not str(adapter).strip() for adapter in given):
        return ""
    return f"--adapter_sequence {given[0]} --adapter_sequence_r2 {given[1]}"


def _reads_left_by(contaminant):
    """Folder of the reads that did not map to one contaminant"""
    return CONTAMINANT_MAPPING / f"non{contaminant}"


def reads_for_contaminant(end):
    """Function giving one mate's reads that enter the mapping against one contaminant

    Decontamination is a chain: each contaminant gets the reads that the one before it left over, and the first one gets
    fastp's reads.
    """

    def reads(wildcards):
        position = CONTAMINANTS.index(wildcards.contaminant)
        folder = _reads_left_by(CONTAMINANTS[position - 1]) if position else FASTP
        return folder / f"{wildcards.sample_id}.{wildcards.library_id}_{end}.fq.gz"

    return reads


def reads_after_last_contaminant(wildcards):
    """One mate's reads at the end of that chain (fastp's reads without any contaminant)"""
    folder = _reads_left_by(CONTAMINANTS[-1]) if CONTAMINANTS else FASTP
    return folder / f"{wildcards.sample_id}.{wildcards.library_id}_{wildcards.end}.fq.gz"
