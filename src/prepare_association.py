"""Pair association reads by instrument identifier and batch inserts with their barcode evidence."""
import argparse
import gzip
import itertools
import os
import sqlite3
import subprocess
import tempfile
from contextlib import ExitStack
from pathlib import Path

import pysam
from Bio.SeqIO.FastaIO import SimpleFastaParser


# Step 1: Read FASTQ and normalize the instrument mate suffix.
def records(path, keep_name=False):
    with pysam.FastxFile(str(path), persist=False) as reads:
        for read in reads:
            seq, qual = read.sequence, read.quality
            if not seq or qual is None or len(seq) != len(qual):
                raise ValueError(f"Incomplete FASTQ record in {path}: {read.name}")
            name = read.name
            key = name[:-2] if name.endswith(('/1', '/2', '/3')) else name
            record = (key, seq, qual)
            yield (*record, name) if keep_name else record


# Step 2: Match an independently reordered barcode file on disk only when necessary.
def pair_barcodes(forward, barcodes):
    for read, bc in itertools.zip_longest(forward, barcodes):
        if read is None or bc is None:
            raise ValueError("Insert and barcode FASTQ record counts differ")
        if read[0] == bc[0]:
            yield read, bc
            continue
        with tempfile.TemporaryDirectory(dir='.') as tmp:
            db = sqlite3.connect(str(Path(tmp) / 'barcodes'))
            try:
                db.execute('CREATE TABLE bc (name TEXT PRIMARY KEY, sequence TEXT, quality TEXT) WITHOUT ROWID')
                try:
                    db.executemany('INSERT INTO bc VALUES (?,?,?)', itertools.chain([bc], barcodes))
                except sqlite3.IntegrityError as exc:
                    raise ValueError("Repeated identifier in reordered barcode FASTQ is ambiguous") from exc
                for read in itertools.chain([read], forward):
                    hit = db.execute('SELECT sequence, quality FROM bc WHERE name=?', (read[0],)).fetchone()
                    if hit is None:
                        raise ValueError(f"Missing or repeated barcode FASTQ identifier {read[0]}")
                    db.execute('DELETE FROM bc WHERE name=?', (read[0],))
                    yield read, (read[0], *hit)
                if db.execute('SELECT 1 FROM bc LIMIT 1').fetchone():
                    raise ValueError("Extra identifiers in barcode FASTQ")
            finally:
                db.close()
        return


# Step 3: Prepare consistent FASTA and label identifiers.
def prepare_design(design, labels):
    names = {}
    translate = str.maketrans('[]', '__')
    with open(design) as src, open('design_rmIllegalChars.fa', 'w') as out:
        for title, sequence in SimpleFastaParser(src):
            if not title.strip():
                raise ValueError('Design FASTA contains an empty identifier')
            name = title.split()[0].translate(translate)
            if name in names or not sequence or name in {'*', '=', 'no_BC'}:
                raise ValueError(f"Duplicate, empty or reserved design entry: {name}")
            names[name] = None
            out.write(f'>{name}\n{sequence.upper()}\n')
    if not names:
        raise ValueError("Empty association design FASTA")
    with open('label_rmIllegalChars.txt', 'w') as out:
        if not labels:
            out.writelines(f'{name}\tna\n' for name in names)
            return
        with open(labels) as src:
            for i, line in enumerate(src):
                fields = line.rstrip('\r\n').split('\t')
                if i == 0 and [v.lower() for v in fields] == ['coord', 'label']:
                    continue
                if len(fields) != 2:
                    raise ValueError(f"Expected two tab-separated label fields at line {i + 1}")
                name, label = fields
                out.write(f'{name.translate(translate)}\t{label}\n')


# Step 4: Carry barcode and minimum Phred score through merge or BWA without a global read-name map.
def prepare(args):
    prepare_design(args.design, args.labels)
    reverse = records(args.reverse) if args.reverse else None
    pairs = pair_barcodes(records(args.forward, keep_name=True), records(args.barcode))
    count = 0
    # Sorting the instrument IDs checks uniqueness across chunks with bounded memory.
    with tempfile.TemporaryFile(dir='.') as unique_ids, subprocess.Popen(
        ['sort', '-u', '--parallel=1', '-S', '128M', '-T', '.'], stdin=subprocess.PIPE, stdout=unique_ids,
        text=True, env={**os.environ, 'LC_ALL': 'C'}
    ) as sorter, ExitStack() as chunks:
        for count, (read, bc) in enumerate(pairs, start=1):
            if (count - 1) % args.split == 0:
                chunks.close()
                folder = Path('parts') / f'p{(count - 1) // args.split:08}'
                folder.mkdir(parents=True)
                names = chunks.enter_context(gzip.open(folder / 'read_ids.tsv.gz', 'wt', compresslevel=1))
                fw = chunks.enter_context((folder / 'forward.fq').open('w'))
                if reverse is not None:
                    rv = chunks.enter_context((folder / 'reverse.fq').open('w'))
            name, seq, qual, original_name = read
            names.write(f'{count}\t{original_name}\n')
            sorter.stdin.write(name + '\n')
            barcode = bc[1].upper()
            tag = f'@{count}:{ord(min(bc[2])) - 33}:{barcode}\n'
            fw.write(f'{tag}{seq}\n+\n{qual}\n')
            if reverse is not None:
                mate = next(reverse, None)
                if mate is None or name != mate[0]:
                    raise ValueError(f"Missing association mate or mismatched FASTQ identifier for {name} at record {count}")
                rv.write(f'{tag}{mate[1]}\n+\n{mate[2]}\n')
        sorter.stdin.close()
        if sorter.wait():
            raise RuntimeError('Sorting association FASTQ identifiers failed')
        unique_ids.seek(0)
        unique_count = sum(block.count(b'\n') for block in iter(lambda: unique_ids.read(1048576), b''))
        if unique_count != count:
            raise ValueError('Repeated association FASTQ identifier: a cluster must have exactly one insert and one barcode')
    if reverse is not None and next(reverse, None) is not None:
        raise ValueError("Missing association mate in forward FASTQ")
    if count == 0:
        raise ValueError("No association FASTQ records")
    Path('count_fastq.txt').write_text(f'{4 * count}\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('forward', 'barcode', 'design'):
        parser.add_argument('--' + flag, required=True)
    parser.add_argument('--reverse')
    parser.add_argument('--labels')
    parser.add_argument('--split', type=int, required=True)
    prepare(parser.parse_args())
