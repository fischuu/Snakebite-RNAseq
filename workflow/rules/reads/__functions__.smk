def _reads_sample_row(wildcards):
    """Look up the samples.tsv row matching a sample/library wildcard pair"""
    matches = samples.query(
        "sample_id == @wildcards.sample_id and library_id == @wildcards.library_id"
    )
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one samples.tsv row for sample={wildcards.sample_id!r}, "
            f"library={wildcards.library_id!r}; found {len(matches)}"
        )
    return matches.iloc[0]


def get_forward(wildcards):
    """Path to the forward FASTQ listed in samples.tsv for this sample/library"""
    return _reads_sample_row(wildcards)["forward_filename"]


def get_reverse(wildcards):
    """Path to the reverse FASTQ listed in samples.tsv for this sample/library"""
    return _reads_sample_row(wildcards)["reverse_filename"]
