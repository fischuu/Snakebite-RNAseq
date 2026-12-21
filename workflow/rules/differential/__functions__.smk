def contrasts_or_stop(wildcards):
    """The tables of all comparisons. Without any, the module has nothing to do, so it says what to write"""
    if not CONTRASTS:
        stop(
            "The module differential needs comparisons. Write the groups of the samples into config/design.tsv, and the"
            " comparisons into differential: edger: contrasts in config/params.yaml. docs/04-Usage.md has an example."
        )
    return [EDGER / "genes" / f"{contrast}.tsv" for contrast in CONTRASTS]
