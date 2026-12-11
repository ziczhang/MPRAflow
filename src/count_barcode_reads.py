"""Read synchronized count FASTQs and emit one barcode and optional UMI per merged cluster."""

import argparse
import collections
import contextlib
import itertools
import sys

import pysam

import MergeTrimReads as merge

NORMALIZE = str.maketrans("acgtACGT.", "ACGTACGTN")
PROBABILITY = dict(zip(map(chr, range(33, 127)), merge.convert_logprob_prob(range(94))))
QC_FIELDS = ("raw_reads", "merged_full", "merged_partial", "merged_legacy", "unmerged_no_overlap",
             "unmerged_discordant", "unmerged_legacy", "merged_reads", "wrong_barcode_length",
             "ambiguous_barcode", "short_umi", "ambiguous_umi", "valid_reads")


# Step 1: Read synchronized mates and optional UMI, rejecting incomplete records.
def synchronized_reads(paths):
    with contextlib.ExitStack() as stack:
        streams = [stack.enter_context(pysam.FastxFile(str(path), persist=False)) for path in paths]
        for index, records in enumerate(itertools.zip_longest(*streams), 1):
            if None in records:
                raise ValueError(f"FASTQ record count differs at record {index}")
            names = [record.name for record in records]
            names = [name[:-2] if name.endswith(("/1", "/2", "/3")) else name for name in names]
            if any(name != names[0] for name in names[1:]):
                raise ValueError(f"FASTQ identifiers differ at record {index}: {names}")
            reads = [(r.sequence, r.quality) for r in records]
            if any(not seq or qual is None or len(seq) != len(qual) for seq, qual in reads):
                raise ValueError(f"Invalid FASTQ sequence or quality at record {index}: {names[0]}")
            yield names[0], reads


# Step 2: Compare the ends at the unique offset fixed by the designed barcode length.
def barcode_consensus(forward, reverse, length):
    f, fq = forward
    r, rq = reverse
    if len(f) > length or len(r) > length:
        minimum = min(11, max(1, len(f) + len(r) - length - 1))
        merge.set_options(1, False, True, False, minimum - 1)
        flag, sequence, _ = merge.process_PE(f, fq, r, rq)
        return (sequence, "merged_legacy") if sequence and not flag else ("", "unmerged_legacy")

    overlap = len(f) + len(r) - length
    if overlap <= 0:
        return "", "unmerged_no_overlap"
    rc = merge.revcompl(r)
    full = len(f) == len(r) == length
    status = "merged_full" if full else "merged_partial"
    left, right = f[-overlap:], rc[:overlap]
    if left == right:
        return (f if full else f + rc[overlap:]), status

    fp = [PROBABILITY[q] for q in fq[-overlap:]]
    rp = [PROBABILITY[q] for q in rq[::-1][:overlap]]
    if merge.quality_ident(left, fp, right, rp) <= merge.cutoff_merge_seqs:
        return "", "unmerged_discordant"
    calls = list(left)
    for pos, (a, b) in enumerate(zip(left, right)):
        if a == b or b == "N":
            continue
        if a == "N":
            calls[pos] = b
        else:
            calls[pos] = merge.cons_base_prob(a, b, fp[pos], rp[pos])[0]
    return f[:-overlap] + "".join(calls) + rc[overlap:], status


# Step 3: Stream raw observations and reconcile read-level filters.
def run(forward_path, reverse_path, umi_path, bc_length, umi_length, output, qc):
    paths = [forward_path, reverse_path]
    if umi_path:
        paths.append(umi_path)
    counts = collections.Counter()
    merge.set_adapter_sequences("", "", "", 30)
    for _, reads in synchronized_reads(paths):
        counts["raw_reads"] += 1
        f, fq = reads[0]
        r, rq = reads[1]
        barcode, status = barcode_consensus((f.upper().translate(NORMALIZE), fq),
                                            (r.upper().translate(NORMALIZE), rq), bc_length)
        counts[status] += 1
        if not barcode:
            continue
        counts["merged_reads"] += 1
        umi = reads[2][0][:umi_length].upper().translate(NORMALIZE) if umi_path else ""
        output.write(barcode + ("\t" + umi if umi_path else "") + "\n")
        if len(barcode) != bc_length:
            reason = "wrong_barcode_length"
        elif "N" in barcode:
            reason = "ambiguous_barcode"
        elif umi_path and len(umi) != umi_length:
            reason = "short_umi"
        elif "N" in umi:
            reason = "ambiguous_umi"
        else:
            reason = "valid_reads"
        counts[reason] += 1
    qc.write("metric\tcount\n")
    for field in QC_FIELDS:
        qc.write(f"{field}\t{counts[field]}\n")


# Step 4: Parse the command-line inputs.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--forward", required=True)
    parser.add_argument("--reverse", required=True)
    parser.add_argument("--umi")
    parser.add_argument("--bc-length", type=int, required=True)
    parser.add_argument("--umi-length", type=int, required=True)
    parser.add_argument("--qc", required=True)
    args = parser.parse_args()
    if args.bc_length <= 0 or (args.umi and args.umi_length <= 0):
        parser.error("Barcode and UMI lengths must be positive")
    with open(args.qc, "w") as qc:
        run(args.forward, args.reverse, args.umi, args.bc_length, args.umi_length, sys.stdout, qc)


if __name__ == "__main__":
    main()
