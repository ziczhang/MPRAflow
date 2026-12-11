"""Identify full inserts by sequence or BWA-MEM and count their barcode support."""
import argparse
import csv
import gzip
import itertools
import pickle
import re
import sys
from collections import Counter, defaultdict
from contextlib import ExitStack
from urllib.parse import quote
from pathlib import Path

import pysam
from Bio.SeqIO.FastaIO import SimpleFastaParser

METRICS = ('unique', 'primary', 'ambiguous', 'unmatched', 'rejected_barcode_quality',
           'rejected_barcode_N', 'rejected_barcode_length', 'accepted_observations')


# Step 1: Index the expected insert orientation and mark keys shared by different CRE identifiers.
def design_index(path, strand):
    index = {}
    noncanonical = 0
    complement = str.maketrans('ACGT', 'TGCA')
    with open(path) as src:
        for title, sequence in SimpleFastaParser(src):
            name, sequence = title.split()[0], sequence.upper()
            if not set(sequence).issubset('ACGT'):
                noncanonical += 1
                continue
            keys = []
            if strand in ('forward', 'both'):
                keys.append(sequence)
            if strand in ('reverse', 'both'):
                keys.append(sequence.translate(complement)[::-1])
            for key in keys:
                if index.setdefault(key, name) != name:
                    index[key] = None
    if noncanonical:
        print(f'{noncanonical} design entries contain unresolved bases and are excluded from full-insert matching', file=sys.stderr)
    return index


# Step 2a: Index disjoint design blocks. At most k edits leave at least one of k+1 blocks intact.
def global_seed_index(designs, max_edits):
    seeds = defaultdict(lambda: defaultdict(set))
    for seq in designs:
        width = len(seq) // (max_edits + 1)
        buckets = seeds[len(seq)]
        if width == 0:
            buckets[''].add(seq)
            continue
        for block in range(max_edits + 1):
            start = block * width
            buckets[seq[start:start + width]].add(seq)
    return seeds


# Step 2b: Score complete candidate sequences and resolve ties across distinct CRE IDs.
def global_match(query, designs, seeds, max_edits):
    import edlib

    if not set(query).issubset('ACGT'):
        return False, None
    candidates = set()
    for length, buckets in seeds.items():
        if abs(len(query) - length) > max_edits:
            continue
        width = length // (max_edits + 1)
        if width == 0:
            candidates.update(buckets[''])
            continue
        # Checking every read offset also finds blocks shifted by insertions or deletions.
        for start in range(len(query) - width + 1):
            candidates.update(buckets.get(query[start:start + width], ()))

    target, distance = False, None
    for seq in candidates:
        limit = min(max_edits, max(len(query), len(seq))) if distance is None else distance
        score = edlib.align(query, seq, mode='NW', task='distance', k=limit)['editDistance']
        if score < 0:
            continue
        if distance is None or score < distance:
            target, distance = designs[seq], score
        elif target != designs[seq]:
            target = None
    return target, distance


# Step 2c: Prefer exact hits and apply bounded global alignment only to unresolved reads.
def sequence_matches(args):
    designs = design_index(args.design, args.exact_strand)
    seeds = global_seed_index(designs, args.max_edits) if args.aligner == 'global' and args.max_edits else {}
    with pysam.FastxFile(args.reads, persist=False) as reads:
        for read in reads:
            query = read.sequence.upper()
            target = designs.get(query, False)
            distance = None if target is False else 0
            if target is False and seeds:
                target, distance = global_match(query, designs, seeds, args.max_edits)
            status = 'unmatched' if target is False else 'ambiguous' if target is None else 'unique'
            yield read.name, status, target, distance, ()


# Step 3: Group native BWA records before changing their names or sorting by coordinate.
def bwa_matches(args, bam):
    for name, group in itertools.groupby(bam, key=lambda read: read.query_name):
        records = list(group)
        targets = {read.reference_name for read in records if not
                   (read.is_unmapped or read.is_secondary or read.is_supplementary)
                   and read.mapping_quality >= args.mapq and (args.cigar == 'n' or read.cigarstring == args.cigar)}
        status = 'primary' if len(targets) == 1 else 'ambiguous' if targets else 'unmatched'
        yield name, status, next(iter(targets)) if len(targets) == 1 else None, None, records


# Step 4: Recover the exact R1 identifier, skipping pairs discarded by the insert merger.
def original_read_id(names, ordinal):
    for line in names:
        number, name = line.rstrip('\n').split('\t', 1)
        position = int(number)
        if position == ordinal:
            return name
        if position > ordinal:
            break
    raise ValueError(f'Missing or out-of-order association read {ordinal} in the original ID table')


# Step 5: Apply barcode filters after a unique exact match or qualifying primary alignment.
def read_filter(outcome, quality, barcode, args):
    if outcome not in ('unique', 'primary'):
        return 'not_evaluated'
    if quality < args.baseq:
        return 'rejected_barcode_quality'
    if 'N' in barcode or '.' in barcode:
        return 'rejected_barcode_N'
    if args.bc_length and len(barcode) != args.bc_length:
        return 'rejected_barcode_length'
    return 'accepted_observations'


# Step 6: Accumulate support and optionally stream the evidence for each analyzed insert.
def analyze(args):
    qc, support = Counter(), defaultdict(Counter)
    with ExitStack() as files:
        names = files.enter_context(gzip.open(args.read_ids, 'rt')) if args.read_ids else None
        if bool(names) != bool(args.evidence):
            raise ValueError('--read-ids and --evidence must be supplied together')
        if args.aligner != 'mem':
            matches = sequence_matches(args)
            if names:
                table = files.enter_context(gzip.open(args.evidence, 'wt', compresslevel=1, newline=''))
                writer = csv.writer(table, delimiter='\t', lineterminator='\n')
        else:
            bam = files.enter_context(pysam.AlignmentFile(args.bam, 'r'))
            matches = bwa_matches(args, bam)
            if names:
                output = files.enter_context(pysam.AlignmentFile(args.evidence, 'wb0', template=bam))
        for tag, outcome, target, distance, records in matches:
            ordinal, quality, barcode = tag.split(':', 2)
            quality = int(quality)
            reason = read_filter(outcome, quality, barcode, args)
            qc[outcome] += 1
            if reason != 'not_evaluated':
                qc[reason] += 1
            if reason == 'accepted_observations':
                support[target][barcode] += 1
            if names:
                name = original_read_id(names, int(ordinal))
                if args.aligner != 'mem':
                    row = (name, barcode, quality, outcome, target if outcome == 'unique' else '', reason)
                    writer.writerow((*row, distance) if args.aligner == 'global' else row)
                else:
                    # SAM QNAME allows 1 to 254 printable ASCII characters excluding @; * means missing.
                    valid_qname = name != '*' and re.fullmatch(r'[!-?A-~]{1,254}', name)
                    for record in records:
                        record.query_name = name if valid_qname else '*'
                        if not valid_qname:
                            record.set_tag('oi', quote(name, safe=''), value_type='Z')
                        record.set_tag('BC', barcode, value_type='Z')
                        record.set_tag('bq', quality, value_type='i')
                        record.set_tag('xm', outcome, value_type='Z')
                        record.set_tag('xf', reason, value_type='Z')
                        output.write(record)
    with open(args.output, 'wb') as out:
        pickle.dump((qc, dict(support)), out)


# Step 7: Merge independent chunks and write the original pickle and Feather schemas.
def combine(args):
    import pandas as pd

    qc, support = Counter(), defaultdict(Counter)
    for path in sorted(args.chunks):
        with open(path, 'rb') as src:
            part_qc, part = pickle.load(src)
        qc.update(part_qc)
        for name, counts in part.items():
            support[name].update(counts)
    del part
    total = Counter()
    for counts in support.values():
        total.update(counts)
    with open(f'{args.prefix}_barcode_counts.pickle', 'wb') as out:
        pickle.dump(total, out)
    jackpots = {bc for bc, _ in total.most_common(50)}
    stats = {suffix: {} for suffix in ('', '-no_repeats', '-no_jackpots', '-no_repeats-no_jackpots')}
    raw = {}
    for name, counts in support.items():
        raw[name] = list(counts.elements())
        stats[''][name] = len(raw[name])
        stats['-no_repeats'][name] = len(counts)
        stats['-no_jackpots'][name] = sum(n for bc, n in counts.items() if bc not in jackpots)
        stats['-no_repeats-no_jackpots'][name] = sum(bc not in jackpots for bc in counts)
    with open(f'{args.prefix}_coords_to_barcodes.pickle', 'wb') as out:
        pickle.dump(raw, out)
    for suffix, values in stats.items():
        table = pd.Series(values, dtype='int64', name='n_barcodes').rename_axis('coord').reset_index()
        table.to_feather(f'{args.prefix}_barcodes_per_candidate{suffix}.feather')
    raw_reads = int(Path(args.raw_lines).read_text()) // 4
    analyzed = sum(qc[key] for key in ('unique', 'primary', 'ambiguous', 'unmatched'))
    if analyzed > raw_reads or sum(qc[k] for k in METRICS[4:]) != qc['unique'] + qc['primary']:
        raise ValueError('Inconsistent association read or barcode totals')
    Path('count_merged.txt').write_text(f'{analyzed}\n')
    with open(f'{args.prefix}_association_qc.tsv', 'w') as out:
        metrics = dict(aligner=args.aligner, raw_inserts=raw_reads, analyzed_inserts=analyzed, failed_merge=raw_reads-analyzed)
        metrics.update({key: qc[key] for key in METRICS})
        metrics['exact_strand'] = args.exact_strand if args.aligner != 'mem' else ''
        if args.aligner == 'global':
            metrics['max_edits'] = args.max_edits
        writer = csv.DictWriter(out, list(metrics), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerow(metrics)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_subparsers(dest='action', required=True)
    chunk = mode.add_parser('chunk')
    for key in ('design', 'reads', 'output'):
        chunk.add_argument('--' + key, required=True)
    chunk.add_argument('--bam')
    chunk.add_argument('--read-ids', help='Gzipped ordinal and original R1 ID table for this chunk')
    chunk.add_argument('--evidence', help='Headerless gzip TSV for sequence matching, or BAM for BWA')
    chunk.add_argument('--mapq', type=int, default=30)
    chunk.add_argument('--cigar', default='n')
    chunk.add_argument('--baseq', type=int, default=30)
    chunk.add_argument('--bc-length', type=int, default=0)
    merge = mode.add_parser('combine')
    for key in ('raw-lines', 'prefix'):
        merge.add_argument('--' + key, required=True)
    merge.add_argument('--chunks', nargs='+', required=True)
    for command in (chunk, merge):
        command.add_argument('--aligner', choices=('exact', 'global', 'mem'), required=True)
        command.add_argument('--max-edits', type=int)
        command.add_argument('--exact-strand', choices=('forward', 'reverse', 'both'), default='forward')
    args = parser.parse_args()
    if args.aligner == 'global' and (args.max_edits is None or args.max_edits < 0):
        parser.error('global matching requires a nonnegative --max-edits')
    if args.aligner != 'global' and args.max_edits is not None:
        parser.error('--max-edits requires --aligner global')
    (analyze if args.action == 'chunk' else combine)(args)
