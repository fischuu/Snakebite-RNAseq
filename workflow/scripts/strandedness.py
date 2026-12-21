#!/usr/bin/env python3
"""Find out how a library is stranded from the gene counts that STAR makes with --quantMode GeneCounts.

STAR counts each gene three times: without regard to the strand, and with the first or the second read of a pair on the strand of the
gene. In a forward library nearly all read pairs are in the second of these columns, in a reverse one in the third, and in a library
without strands half in each. All reads of the sample are used, and not only those at the start of a file.

A library that is none of the three (70% on one strand, say) is unclear: often a mixture of two, or RNA with much DNA. It is then
used as unstranded, which loses nothing, and the log has a warning.
"""
import argparse

# The same thing in the words of each tool that has to know it
WORDS = {
    "unstranded": {"featurecounts": "0", "stringtie": "", "picard": "NONE"},
    "forward": {"featurecounts": "1", "stringtie": "--fr", "picard": "FIRST_READ_TRANSCRIPTION_STRAND"},
    "reverse": {"featurecounts": "2", "stringtie": "--rf", "picard": "SECOND_READ_TRANSCRIPTION_STRAND"},
}


def count_strands(lines):
    """Read pairs on genes for a forward and for a reverse library, without STAR's lines for reads that are on no gene"""
    forward = reverse = 0
    for line in lines:
        name, _, first, second = line.rstrip("\n").split("\t")
        if not name.startswith("N_"):
            forward += int(first)
            reverse += int(second)
    return forward, reverse


def decide(forward, reverse, stranded, unstranded, min_reads):
    """How the library is stranded: forward, reverse, unstranded or unclear"""
    total = forward + reverse
    if total < max(min_reads, 1):
        return "unclear"
    if max(forward, reverse) / total >= stranded:
        return "forward" if forward > reverse else "reverse"
    return "unstranded" if max(forward, reverse) / total <= unstranded else "unclear"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--counts", required=True, help="ReadsPerGene.out.tab of STAR")
    parser.add_argument("--output", required=True)
    parser.add_argument("--setting", required=True, choices=["auto", *WORDS], help="what the user says")
    parser.add_argument("--stranded", type=float, default=0.8)
    parser.add_argument("--unstranded", type=float, default=0.55)
    parser.add_argument("--min-reads", type=int, default=1000)
    args = parser.parse_args()

    with open(args.counts) as handle:
        forward, reverse = count_strands(handle)
    detected = decide(forward, reverse, args.stranded, args.unstranded, args.min_reads)
    used = args.setting if args.setting != "auto" else ("unstranded" if detected == "unclear" else detected)
    share = 100 * forward / (forward + reverse) if forward + reverse else 0

    print(f"{args.sample}: {forward} read pairs fit a forward library, {reverse} a reverse one, so it is {detected}. Used: {used}")
    if detected == "unclear":
        print(f"WARNING: it isn't clear how {args.sample} is stranded. It can be a mixture of libraries, RNA with much DNA, or too few reads")
    elif args.setting not in ("auto", detected):
        print(f"WARNING: params.yaml says {args.setting}, and the reads of {args.sample} say {detected}. With a wrong setting, most reads are not counted")

    with open(args.output, "w") as out:
        values = dict(sample_id=args.sample, forward_pairs=forward, reverse_pairs=reverse, forward_pct=f"{share:.2f}", detected=detected,
                      setting=args.setting, used=used, **WORDS[used])
        for key, value in values.items():
            print(key, value, sep="\t", file=out)


if __name__ == "__main__":
    main()
