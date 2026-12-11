# Modified in the ziczhang/MPRAflow maintenance fork.


import itertools
import os
import pandas as pd
import pickle
import pysam
import sys

from collections import Counter, defaultdict
from tqdm import tqdm

##CMD python ori_map_barcodes.py data_assoc/  

#verify trailing arguments
project_dir=sys.argv[1]
fastq_in=sys.argv[2]
n_fastq_f=sys.argv[3]
bamfile=sys.argv[4]
n_bam_f=sys.argv[5]
prefix=sys.argv[6]
mapq=sys.argv[7]
baseq=sys.argv[8]
cigar=sys.argv[9]

print(project_dir)
print(fastq_in)
#print(n_fastq)
print(bamfile)
#print(n_bam)

if cigar=='n':
    cigar=''


print(n_fastq_f)
print(n_bam_f)
with open(n_fastq_f, 'r') as file:
    n_fastq = file.read().replace('\n','')

#f=open(n_fastq_f, 'r')
#n_fastq=f.read().replace('\n','')

with open(n_bam_f, 'r') as file:
    n_bam = file.read().replace('\n','')

print('counts')
print(n_bam)
print(n_fastq)
# Step 1: Match primary alignments to barcodes that pass the quality filters.
def get_coords_to_barcodes(fastq_in, n_fastq, bamfile, n_bam, mapq=30, baseq=30, cigar=''):
    query_to_coords = {}
    with pysam.AlignmentFile(bamfile, 'rb') as bam:
        references = bam.references
        for read in tqdm(bam, 'aligned reads', total=int(n_bam)):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < int(mapq) or (cigar and read.cigarstring != cigar):
                continue
            # Conflicting primary alignments with the same identifier have no unique CRE.
            previous = query_to_coords.setdefault(read.query_name, read.reference_id)
            if previous != read.reference_id:
                query_to_coords[read.query_name] = None

    coords_to_barcodes = defaultdict(list)
    with pysam.FastxFile(fastq_in) as fastq:
        for barcode in tqdm(fastq, 'barcodes', total=int(n_fastq)//4):
            name = barcode.name
            if name.endswith(("/1", "/2", "/3")):
                name = name.rsplit("/", 1)[0]
            coord = query_to_coords.get(name)
            if coord is None:
                continue
            if not barcode.quality or len(barcode.quality) != len(barcode.sequence):
                raise ValueError(f"Missing or incomplete FASTQ quality for {barcode.name}")
            if ord(min(barcode.quality)) - 33 >= int(baseq) and "N" not in barcode.sequence.upper():
                coords_to_barcodes[references[coord]].append(barcode.sequence)

    del query_to_coords
    with open(f'{prefix}_coords_to_barcodes.pickle', 'wb') as stream:
        pickle.dump(coords_to_barcodes, stream)
    return coords_to_barcodes

# Step 2: Write per-CRE barcode statistics in Feather format.
def save_barcodes_per_candidate(stats, fn):
    pd.Series(stats, dtype="int64", name="n_barcodes").rename_axis("coord").reset_index().to_feather(fn)

coords_to_barcodes = get_coords_to_barcodes(fastq_in, n_fastq, bamfile, n_bam, mapq, baseq, cigar)
counter = Counter(itertools.chain.from_iterable(coords_to_barcodes.values()))
with open(f'{prefix}_barcode_counts.pickle', 'wb') as stream:
    pickle.dump(counter, stream)
jackpots = {barcode for barcode, count in counter.most_common(50)}
stats = {suffix: {} for suffix in ('', '-no_repeats', '-no_jackpots', '-no_repeats-no_jackpots')}
for coord, barcodes in coords_to_barcodes.items():
    support = Counter(barcodes)
    stats[''][coord] = len(barcodes)
    stats['-no_repeats'][coord] = len(support)
    stats['-no_jackpots'][coord] = sum(n for b, n in support.items() if b not in jackpots)
    stats['-no_repeats-no_jackpots'][coord] = sum(b not in jackpots for b in support)
for suffix, per_coord in stats.items():
    save_barcodes_per_candidate(per_coord, f'{prefix}_barcodes_per_candidate{suffix}.feather')
