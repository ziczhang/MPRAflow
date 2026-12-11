"""Check insert and barcode FASTQ read identifiers and report the equivalent four-line count."""
import filecmp
from itertools import chain, zip_longest
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import pysam


# Step 1: Read FASTQ identifiers and strip instrument mate-number suffixes.
def names(path):
    with pysam.FastxFile(path, persist=False) as records:
        for record in records:
            if not record.sequence or record.quality is None or len(record.quality) != len(record.sequence):
                raise ValueError(f"Invalid FASTQ record in {path}: {record.name}")
            name = record.name
            yield name.rsplit('/', 1)[0] if name.endswith(('/1', '/2', '/3')) else name


# Step 2: Check that each read ID occurs equally often in both files, even if the order differs.
def check_names(insert, barcode):
    pairs = zip_longest(names(insert), names(barcode))
    count = 0
    for fw, bc in pairs:
        if fw == bc:
            count += 1
            continue

        # Earlier pairs already match. Sort only the remaining identifiers on disk.
        with tempfile.TemporaryDirectory(dir='.') as scratch:
            left, right = Path(scratch)/'insert.ids', Path(scratch)/'barcode.ids'
            with left.open('w') as a, right.open('w') as b:
                for fw, bc in chain([(fw, bc)], pairs):
                    if fw is not None:
                        a.write(fw + '\n')
                        count += 1
                    if bc is not None:
                        b.write(bc + '\n')
            for path in (left, right):
                subprocess.run(['sort', '-T', scratch, '-o', path, path], env={**os.environ, 'LC_ALL':'C'}, check=True)
            if not filecmp.cmp(left, right, shallow=False):
                raise ValueError(f"Insert and barcode FASTQ read identifier sets or multiplicities differ: {insert}, {barcode}")
        break
    return count


if __name__ == '__main__':
    print(4 * check_names(*sys.argv[1:]))
