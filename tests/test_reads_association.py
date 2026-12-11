"""End-to-end checks for barcode assignment, paired FASTQs and exact-molecule counting."""
import csv
import gzip
import os
from pathlib import Path
import pickle
import shutil
import subprocess
import sys
import tempfile
import unittest

import pysam

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / 'src'


# Step 1: Write FASTQ records for testing.
def write_fastq(path, rows):
    with gzip.open(path, 'wt') as handle:
        for name, seq, qual in rows:
            handle.write(f'@{name}\n{seq}\n+\n{qual}\n')


class ReadAssignmentTests(unittest.TestCase):
    # Step 2: Check Phred cutoffs, primary alignments and ambiguous assignments.
    def test_assignment(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            header = {'SQ': [{'SN': name, 'LN': 100} for name in ['CRE1', 'CRE2']]}
            # Three reads on each CRE supporting GGG: exact tie, rejected at min_frac=0.5.
            records = [(f'tie{i}', i // 3, 0, 30, 'GGG', '?') for i in range(6)]
            records.extend([('good', 0, 0, 30, 'AAA', '?'), ('good', 1, 2048, 60, None, None),
                            ('good', 1, 256, 60, None, None), ('bad_q', 0, 0, 60, 'CCC', '>'),
                            ('bad_mapq', 0, 0, 29, 'TTT', 'I'), ('ambig_base', 0, 0, 30, 'NAA', 'I'),
                            ('ambig_name', 0, 0, 60, 'TTA', 'I'), ('ambig_name', 1, 0, 60, None, None)])
            rows = []
            with pysam.AlignmentFile(tmp/'reads.bam', 'wb', header=header) as bam:
                for name, target, flag, mapq, bc, quality in records:
                    read = pysam.AlignedSegment()
                    read.query_name = name
                    read.query_sequence = 'A' * 10
                    read.flag = flag
                    read.reference_id, read.reference_start = target, 0
                    read.mapping_quality = mapq
                    read.cigarstring = '10M'
                    bam.write(read)
                    if bc:
                        rows.append((name, bc, quality * len(bc)))
            write_fastq(tmp/'bc.fq.gz', rows)
            (tmp/'nfastq').write_text(str(len(rows)*4))
            (tmp/'nbam').write_text(str(len(records)))
            (tmp/'labels.tsv').write_text('CRE1\t1\nCRE2\t2\n')
            subprocess.run([sys.executable, SRC/'nf_ori_map_barcodes.py', SRC, 'bc.fq.gz', 'nfastq',
                            'reads.bam', 'nbam', 'test', '30', '30', '10M'], cwd=tmp, check=True, stdout=subprocess.DEVNULL)
            raw = pickle.loads((tmp/'test_coords_to_barcodes.pickle').read_bytes())
            self.assertCountEqual(raw['CRE1'], ['AAA', 'GGG', 'GGG', 'GGG'])
            self.assertCountEqual(raw['CRE2'], ['GGG'] * 3)
            subprocess.run([sys.executable, SRC/'nf_filter_barcodes.py', 'test', 'test_coords_to_barcodes.pickle',
                            'test_barcodes_per_candidate-no_repeats-no_jackpots.feather', '1', '0.5',
                            'labels.tsv'], cwd=tmp, check=True, stdout=subprocess.DEVNULL)
            self.assertEqual(pickle.loads((tmp/'test_filtered_coords_to_barcodes.pickle').read_bytes()),
                             {'CRE1': {'AAA'}, 'CRE2': set()})

    # Step 3: Detect mismatched IDs and extra records in paired FASTQs.
    def test_fastq_synchronization(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            write_fastq(tmp/'fw.gz', [('one/1', 'AAA', 'III')])
            for rows in [[('other/2', 'TTT', 'III')], [('one/2', 'TTT', 'III'), ('extra/2', 'CCC', 'III')]]:
                write_fastq(tmp/'rv.gz', rows)
                proc = subprocess.run([sys.executable, SRC/'FastQ2doubleIndexBAM.py', '-p', '--paired-fastq',
                                       tmp/'fw.gz', tmp/'rv.gz'], capture_output=True)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn(b'FASTQ', proc.stderr)

    # Step 4: Test UMI deduplication, length and N filters, and counting without UMIs through the CLI.
    @unittest.skipUnless(shutil.which('nextflow') and shutil.which('samtools'), 'Nextflow DSL2 and samtools required')
    def test_count_workflow(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            barcode = 'AGTGACTCTACGTGA'
            reverse = barcode.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
            # Two reads of one molecule, a one-base UMI variant, a short and an N-containing UMI.
            umis = ['AAAA','AAAA','AAAT','CAA','NAAA']
            fw = [(str(i), barcode, 'I'*15) for i in range(len(umis))]
            rv = [(str(i), reverse, 'I'*15) for i in range(len(umis))]
            # Conflicting bases with the same quality have no preferred nucleotide.
            fw.append(('tie', barcode, 'I'*15))
            mutated = barcode[:5] + ('C' if barcode[5] != 'C' else 'G') + barcode[6:]
            rv.append(('tie', mutated.translate(str.maketrans('ACGT','TGCA'))[::-1], 'I'*15))
            for typ in ['DNA', 'RNA']:
                write_fastq(tmp/f'{typ}f.gz', fw)
                write_fastq(tmp/f'{typ}r.gz', rv)
                write_fastq(tmp/f'{typ}u.gz', [(name, u, 'I'*len(u)) for (name, _, _), u in zip(fw, umis+['CCCC'])])
            (tmp/'sheet.csv').write_text('Condition,Replicate,DNA_BC_F,DNA_UMI,DNA_BC_R,RNA_BC_F,RNA_UMI,RNA_BC_R\n'
                                        'C,1,DNAf.gz,DNAu.gz,DNAr.gz,RNAf.gz,RNAu.gz,RNAr.gz\n')
            for mode, flags, expected in [('umi',['--umi-length','4'],2), ('reads',['--no-umi'],5)]:
                out = tmp/mode
                env = os.environ.copy()
                if mode == 'reads':
                    work = tmp/'external-work'
                    work.mkdir()
                    (work/'unrelated').write_text('keep')
                    env['NXF_WORK'] = str(work)
                run = subprocess.run(['nextflow','run',ROOT/'count.nf','--e',tmp/'sheet.csv','--dir',tmp,
                                     '--outdir',out,'-ansi-log','false',*flags], cwd=tmp,env=env,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                self.assertEqual(run.returncode, 0, run.stdout)
                if mode == 'reads':
                    self.assertTrue(any(work.glob('*/*/.command.sh')))
                    self.assertEqual((work/'unrelated').read_text(), 'keep')
                for typ in ['DNA','RNA']:
                    self.assertEqual((out/'C'/'1'/f'C_1_{typ}_counts.tsv').read_text().split(), [str(expected),barcode])
                with gzip.open(out/'C'/'1'/'C_1_counts.tsv.gz', 'rt') as merged:
                    self.assertEqual(merged.read().split(), [barcode,str(expected),str(expected)])
    # Step 5: Accept reordered barcode reads and reject missing or repeated IDs in this fixture.
    def test_association_fastq_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            rows = [(name, 'ACA', 'III') for name in ('one/1', 'two/1', 'three/1')]
            write_fastq(tmp/'insert.gz', rows)
            for ids, expected in [(['three/2','one/2','two/2'],0), (['one/2','two/2','two/2'],1), (['one/2'],1)]:
                write_fastq(tmp/'bc.gz', [(name, 'AGA', 'III') for name in ids])
                run = subprocess.run([sys.executable,SRC/'check_association_fastqs.py',tmp/'insert.gz',tmp/'bc.gz'],
                                     cwd=tmp,capture_output=True,text=True)
                self.assertEqual(run.returncode, expected)
                if expected == 0:
                    self.assertEqual(run.stdout.strip(), '12')

    # Step 6: Check single-end and paired-end BWA-MEM, successful cleanup and retained diagnostics on failure.
    @unittest.skipUnless(all(shutil.which(tool) for tool in ('nextflow','bwa','samtools','fastq-join')), 'association tools required')
    def test_association_workflow(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            insert = 'ATGGTAGCCGACTTCTAGTCGGAGTCACATTCCAGCTGGCCATCGAGTGTCTAAGCGGTCCGGTAAGGATCCTGTGCGAA'
            reverse = insert.translate(str.maketrans('ACGT','TGCA'))[::-1]
            (tmp/'design.fa').write_text(f'>CRE1\n{insert[:40]}\n{insert[40:]}\n')
            fw = [(str(i),insert,'I'*len(insert)) for i in range(6)]
            rv = [(str(i),reverse,'I'*len(insert)) for i in range(6)]
            write_fastq(tmp/'fw.gz', fw)
            write_fastq(tmp/'rv.gz', rv)
            write_fastq(tmp/'bc.gz', [(str(i),'AGT','???' if i < 5 else '>>>') for i in range(6)])
            scratch = tmp/'scratch'
            scratch.mkdir()
            sentinel = scratch/'unrelated'
            sentinel.write_text('keep')
            inputs = tmp/'input-directory'
            inputs.mkdir()
            source = inputs/'source.txt'
            source.write_text('original input')
            env = os.environ.copy()
            env.pop('NXF_WORK', None)
            env['TMPDIR'] = str(scratch)
            env['NXF_OPTS'] = env.get('NXF_OPTS', '') + f' -Djava.io.tmpdir={scratch}'
            env['MPRAFLOW_TEST_INPUT'] = str(inputs)
            (tmp/'trace.config').write_text("trace.fields = 'name,status,workdir'\n"
                                            "process.beforeScript = 'ln -s -- \"$MPRAFLOW_TEST_INPUT\" external-input'\n")
            args = ['nextflow','-c',tmp/'trace.config','run',ROOT/'association.nf','--fastq-insert',tmp/'fw.gz','--design',
                    tmp/'design.fa','--fastq-bc',tmp/'bc.gz','--min-cov','5','--split','2','--outdir',tmp/'out',
                    '--cigar',f'{len(insert)}M','-ansi-log','false']
            roots = set()
            for name, flags in [('mem', ['--aligner','mem']), ('mem_pe', ['--aligner','mem','--fastq-insertPE',tmp/'rv.gz'])]:
                trace = tmp/f'{name}.tsv'
                run = subprocess.run([*args,'--name',name,'-with-trace',trace,*flags], cwd=tmp,env=env,capture_output=True,text=True)
                self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
                with trace.open() as src:
                    workdirs = [Path(row['workdir']) for row in csv.DictReader(src, delimiter='\t')]
                run_roots = {path.parent.parent for path in workdirs}
                self.assertEqual(len(run_roots), 1)
                root = run_roots.pop()
                self.assertEqual(root.parent, scratch)
                self.assertNotIn(root, roots)
                roots.add(root)
                self.assertFalse(root.exists(), root)
                self.assertEqual(sentinel.read_text(), 'keep')
                self.assertEqual(source.read_text(), 'original input')
                out = tmp/'out'/name
                raw = pickle.loads((out/f'{name}_coords_to_barcodes.pickle').read_bytes())
                self.assertEqual(dict(raw), {'CRE1':['AGT']*5}, name)
                assigned = pickle.loads((out/f'{name}_filtered_coords_to_barcodes.pickle').read_bytes())
                self.assertEqual(assigned, {'CRE1':{'AGT'}})
                with pysam.AlignmentFile(out/f'{name}_association.bam', 'rb', require_index=True) as bam:
                    self.assertEqual(bam.header.to_dict()['HD']['SO'], 'coordinate')
                    records = list(bam.fetch('CRE1'))
                self.assertCountEqual([r.query_name for r in records], [str(i) for i in range(6)])
                evidence = {r.query_name:(r.get_tag('BC'),r.get_tag('bq'),r.get_tag('xf')) for r in records}
                self.assertEqual(evidence['5'], ('AGT',29,'rejected_barcode_quality'))
                for i in range(5):
                    self.assertEqual(evidence[str(i)], ('AGT',30,'accepted_observations'))
            write_fastq(tmp/'rv.gz', rv[:4])
            trace = tmp/'missing.tsv'
            run = subprocess.run([*args,'--name','missing','--fastq-insertPE',tmp/'rv.gz','-with-trace',trace],
                                 cwd=tmp,env=env,capture_output=True,text=True)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn('Missing association mate',run.stdout + run.stderr)
            with trace.open() as src:
                failed = [Path(row['workdir']) for row in csv.DictReader(src, delimiter='\t') if row['status'] == 'FAILED']
            self.assertEqual(len(failed), 1)
            self.assertEqual(failed[0].parents[2], scratch)
            self.assertIn('Missing association mate', (failed[0]/'.command.err').read_text())
            self.assertEqual(sentinel.read_text(), 'keep')
