"""Integration checks for the optional saturation-mutagenesis DSL2 entry points."""
import csv
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import pysam


ROOT = Path(__file__).resolve().parents[1]


# Step 1: Check unchanged cache reuse and reruns after an edit in an isolated copy of the workflow.
def run_with_resume(tmp, name, changed_file, affected, unaffected, *args, env=None):
    project = tmp / 'workflow'
    project.mkdir()
    for entry in (name, 'nextflow.config'):
        shutil.copy2(ROOT / entry, project / entry)
    for folder in ('conf', 'src'):
        shutil.copytree(ROOT / folder, project / folder)
    for attempt in ('initial', 'unchanged', 'edited'):
        if attempt == 'edited':
            with (project / 'src' / changed_file).open('a') as f:
                f.write('\n# Cache invalidation test\n')
        trace = tmp / f'{attempt}.tsv'
        resume = [] if attempt == 'initial' else ['-resume']
        run = subprocess.run(['nextflow', 'run', project / name, '-w', tmp / 'work', '-ansi-log', 'false', '-with-trace', trace,
                              *resume, *args], cwd=tmp, env=env, capture_output=True, text=True)
        if run.returncode:
            raise AssertionError(run.stdout + run.stderr)
        with trace.open() as f:
            tasks = list(csv.DictReader(f, delimiter='\t'))
        if attempt == 'unchanged' and (not tasks or any(row['status'] != 'CACHED' for row in tasks)):
            raise AssertionError(f'Expected a fully cached run: {tasks}')
        if attempt == 'edited':
            for process, expected_status in ((affected, 'COMPLETED'), (unaffected, 'CACHED')):
                statuses = {row['status'] for row in tasks if row['name'].split()[0] == process}
                if statuses != {expected_status}:
                    raise AssertionError((process, expected_status, tasks))


@unittest.skipUnless(shutil.which('nextflow'), 'Nextflow is required')
class SatMutWorkflows(unittest.TestCase):
    # Step 2: Verify WT and a designed substitution through alignment, filtering and calling.
    @unittest.skipUnless(all(shutil.which(tool) for tool in ('bwa', 'samtools', 'bcftools')), 'alignment tools required')
    def test_variant_assignment(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            ref = ('AAGTATGTTTCAATAGGTGACTAAAGACAGGCAACGCGAGGCTCCGATTAAGCATCGGAA'
                   'CACCGTACGCCACTAGGAACCTTGACAGACCTTGGACGAGAGTCGGCGAGTATCAGGATC')
            wt, alt = 'AACCGGTTGCAATGC', 'TCGAGGTTGCAATGC'
            self.assertEqual(ref[55], 'C')
            sequences = [ref, ref[:55] + 'T' + ref[56:]] * 6
            rc = str.maketrans('ACGT', 'TGCA')
            (tmp / 'design.fa').write_text('>REF\n' + ref + '\n')
            for name, rows in [('f', [seq[:85] for seq in sequences]), ('b', [wt, alt] * 6),
                               ('r', [seq[-85:].translate(rc)[::-1] for seq in sequences])]:
                with gzip.open(tmp / (name + '.fq.gz'), 'wt') as stream:
                    for i, seq in enumerate(rows):
                        stream.write(f'@sample{i} {name}\n{seq}\n+\n{"I" * len(seq)}\n')
            run_with_resume(tmp, 'association_saturationMutagenesis.nf', 'MergeTrimReads.py', 'create_BAM', 'create_BWA_ref',
                            '--name', 'example', '--design', 'design.fa',
                     '--fastq-insert', 'f.fq.gz', '--fastq-insertPE', 'r.fq.gz', '--fastq-bc', 'b.fq.gz', '--split', '4')
            out = tmp / 'outs' / 'example'
            with gzip.open(out / 'REF.variants.txt.gz', 'rt') as result:
                self.assertEqual(result.read().splitlines(), [wt, alt + ' REF:56:C>T'])
            with gzip.open(out / 'counts_REF.filtered.tsv.gz', 'rt') as result:
                self.assertEqual([ln.split() for ln in result], [[bc, '6xREF:0-120', '6', '6'] for bc in (wt, alt)])

    # Step 3: Check real variant matrices, pooled models, pairwise plots and replicate wiring.
    def test_matrix_and_replicate_grouping(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            with gzip.open(tmp / 'variants.gz', 'wt') as stream:
                stream.write('WT\nALT REF:31:A>T\n')
            sample_rows = [('A', '2'), ('B', '1'), ('A', '3'), ('B', '2'), ('A', '1')]
            with (tmp / 'sheet.csv').open('w') as sheet:
                sheet.write('Condition,Replicate,COUNTS\n')
                for i, (cond, rep) in enumerate(sample_rows, 1):
                    name = f'{cond}-{rep}.gz'
                    with gzip.open(tmp / name, 'wt') as counts:
                        counts.write(f'WT 10 12\nALT {i} {i + 1}\n')
                    sheet.write(f'{cond},{rep},{name}\n')

            # Stand in for the remaining legacy R stages; run the Python model and plots normally.
            mock = tmp / 'Rscript'
            mock.write_text("""#!/bin/bash
set -eu
tool=${1##*/}
shift
case "$tool" in
    fitModel.R) printf 'X31_A.T\\t1\\t1\\t1\\t0.5\\n' > "$2" ;;
    combineStats.R) output=$1; shift; printf '%s\\n' "$@" > "$output" ;;
    plotElements.R) printf '%s\\n' "$@" > "${!#}" ;;
    *) exit 1 ;;
esac
""")
            mock.chmod(0o755)
            env = dict(os.environ, PATH=str(tmp) + os.pathsep + os.environ['PATH'])
            run_with_resume(tmp, 'saturationMutagenesis.nf', 'satMut/fitModel.R', 'fitModel', 'summarizeVariantMatrix',
                            '--experiment-file', 'sheet.csv', '--dir', '.',
                     '--assignment', 'variants.gz', env=env)
            for mode in ('VarMatrix', 'VarMatrix1bpDel'):
                for i, (cond, rep) in enumerate(sample_rows, 1):
                    folder = tmp / 'outs' / cond / rep
                    stem = f'{cond}_{rep}.{mode}.tsv.gz'
                    with gzip.open(folder / stem, 'rt') as matrix:
                        self.assertCountEqual(matrix.read().splitlines(),
                            ['#Barcode\tDNA\tRNA\t31_A.T', 'WT\t10\t12\t0', f'ALT\t{i}\t{i+1}\t1'])
                    stats = (folder / (stem + '.stats')).read_text().splitlines()
                    self.assertIn(f'31_A.T\t1\t{i}\t{i+1}', stats)
                for cond, reps in [('A', ['1', '2', '3']), ('B', ['1', '2'])]:
                    out = tmp / 'outs' / cond
                    matrices = [f'{cond}_{r}.{mode}.tsv.gz' for r in reps]
                    pooled = out / f'{cond}.Combined.{mode}.ModelCoefficients.txt'
                    coefficients = [row.split('\t')[0] for row in pooled.read_text().splitlines()]
                    self.assertEqual(coefficients, ['(Intercept)', *('isRep' + r for r in reps), 'X31_A.T'])
                    self.assertEqual((out / f'{cond}.Combined.{mode}.stats').read_text().splitlines(),
                                     [m + '.stats' for m in matrices])
                    pairs = {(r, s) for i, r in enumerate(reps) for s in reps[i+1:]}
                    self.assertEqual({f.name for f in out.glob(f'{cond}.{mode}.*.correlation.png')},
                                     {f'{cond}.{mode}.{r}_{s}.correlation.png' for r, s in pairs})
                    for r, s in pairs:
                        with (out / f'{cond}.{mode}.{r}_{s}.correlation.png').open('rb') as image:
                            self.assertEqual(image.read(8), b'\x89PNG\r\n\x1a\n')

    # Step 4: A single trimmed read from an older BAM must remain a valid unmapped read.
    def test_legacy_unmapped_header(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            header = {'HD': {'VN': '1.4', 'SO': 'queryname'}, 'SQ': [{'SN': '*', 'LN': 0}]}
            body, adapter = 'AGTCGATTAAGCGCTTACCA', 'GTTGATCCGGTCCTAGGCAGTGAAGATCTC'
            with pysam.AlignmentFile(tmp / 'legacy.bam', 'wb', header=header) as old:
                read = pysam.AlignedSegment()
                read.query_name, read.flag, read.query_sequence = 'id', 4, body + adapter
                read.qual = 'I' * len(read.query_sequence)
                old.write(read)
            subprocess.run([sys.executable, ROOT / 'src' / 'MergeTrimReadsBAM.py', '--adapterFirstRead', adapter,
                            '--FirstReadChimeraFilter', '', 'legacy.bam'], cwd=tmp, check=True, capture_output=True)
            with pysam.AlignmentFile(tmp / 'MergeTrim.bam', 'rb', check_sq=False) as new:
                self.assertEqual(new.references, ())
                trimmed, = new.fetch(until_eof=True)
                self.assertEqual((trimmed.query_name, trimmed.query_sequence), ('T_id', body))
                self.assertEqual((trimmed.reference_id, trimmed.next_reference_id), (-1, -1))
