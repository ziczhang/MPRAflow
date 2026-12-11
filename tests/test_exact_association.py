"""Check complete insert identity, read pairing and intersection of barcode filters through the public CLI."""
import csv
from collections import Counter
import gzip
import pickle
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from urllib.parse import unquote

import pysam

ROOT = Path(__file__).resolve().parents[1]
A = 'AGATCGCGAGTCTGCCTAGTTCATATGGACTGGTAGACATTATGTTGTGCGCGTACCCTTGCTC'
B = 'TCATACCTGCGTGATAAGCCTCCGCAGAGTTTGGAGCAACTGGGTGGGTCTGATTAGTCATTTG'
TWIN = 'CATGACTATCTTAC'
STRAND_TWIN = 'CGTGCCATTATC'


# Step 1: Obtain the opposite strand for a designed insert.
def rc(seq):
    return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


# Step 2: Write cluster identifiers and paired qualities in plain or gzip format.
def write_fastq(path, records):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'wt') as out:
        for name, seq, quality in records:
            out.write(f'@{name}\n{seq}\n+\n{quality}\n')


class ExactWorkflow(unittest.TestCase):
    # Step 3: Set up design IDs that distinguish direct duplicates, reverse-strand aliases and a palindrome.
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.design = self.root / 'design.fa'
        self.design.write_text(f'>A[1] multi-line title\n{A[:30]}\n{A[30:]}\n>B\n{B}\n'
                               f'>C\n{TWIN}\n>D\n{TWIN}\n>E\n{STRAND_TWIN}\n>F\n{rc(STRAND_TWIN)}\n>P\nACGTACGT\n')

    # Step 4: Run the workflow normally and load both the published QC and the count-workflow input.
    def run_workflow(self, label, options=(), config=None):
        args = ['nextflow']
        if config:
            args += ['-c', str(config)]
        args += ['run', str(ROOT/'association.nf'), '-ansi-log', 'false', '--fastq-insert', 'insert.fq.gz',
                 '--fastq-bc', 'bc.fq', '--design', str(self.design), '--name', label, '--outdir', 'out', *options]
        run = subprocess.run(args, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
        root = self.root/'out'/label
        with (root/f'{label}_association_qc.tsv').open() as src:
            qc = next(csv.DictReader(src, delimiter='\t'))
        with (root/f'{label}_filtered_coords_to_barcodes.pickle').open('rb') as src:
            return qc, pickle.load(src)

    # Step 5: Test forward and reverse hits, whole length, all edit types, duplicate design IDs per sequence and quality thresholds.
    @unittest.skipUnless(shutil.which('nextflow'), 'Nextflow required')
    def test_full_length_and_barcode_filters(self):
        # Two reads for A, one for B: min_cov=2 and min_frac=0.6 identify A.
        rows = [(A,'AAA','?'),(rc(A),'AAA','?'),(B,'AAA','?'),
                (A,'CCC','?'),(A,'CCC','?'),(B,'CCC','?'),(B,'CCC','?'),
                (A,'CAT','>'),(A,'ATN','?'),(A,'AT.','?'),(A,'AT','?'),(A,'ATGC','?'),
                ('ACGTACGT','GGG','?'),('ACGTACGT','GGG','?'),
                (TWIN,'AGG','?'),(rc(TWIN),'AGG','?'),(STRAND_TWIN,'TGA','?'),(rc(STRAND_TWIN),'TGA','?'),
                (A[1:],'CGC','?'),(A[:20]+A[21:],'CGC','?'),(A[:20]+'A'+A[20:],'CGC','?'),
                ('T'+A[1:],'CGC','?'),(A[:30]+'N'+A[31:],'CGC','?')]
        write_fastq(self.root/'insert.fq.gz', [(f'id{i}/1 read 1', seq, 'I'*len(seq)) for i,(seq,_,_) in enumerate(rows)])
        bcs = [(f'id{i}/2 read 2', bc, quality*len(bc)) for i,(_,bc,quality) in enumerate(rows)]
        write_fastq(self.root/'bc.fq', bcs[4:]+bcs[:4])
        qc, mapping = self.run_workflow('anystrand', ['--exact-strand','both','--split','7','--min-cov','2','--min-frac','0.6','--bc-length','3'])
        expected = {'raw_inserts':23,'analyzed_inserts':23,'failed_merge':0,'unique':14,'ambiguous':4,'unmatched':5,
                    'rejected_barcode_quality':1,'rejected_barcode_N':2,'rejected_barcode_length':2,'accepted_observations':9}
        self.assertEqual((qc['aligner'], qc['exact_strand']), ('exact', 'both'))
        self.assertEqual({key:int(qc[key]) for key in expected}, expected)
        self.assertEqual(mapping, {'A_1_':{'AAA'},'B':set(),'P':{'GGG'}})
        out = self.root/'out'/'anystrand'
        with gzip.open(out/'anystrand_association_reads.tsv.gz', 'rt') as src:
            audit = list(csv.DictReader(src, delimiter='\t'))
        self.assertEqual([row['read_id'] for row in audit], [f'id{i}/1' for i in range(len(rows))])
        self.assertEqual([(row['barcode'], int(row['min_barcode_phred'])) for row in audit],
                         [(bc, ord(qual)-33) for _, bc, qual in rows])
        self.assertEqual([row['match_status'] for row in audit], ['unique']*14 + ['ambiguous']*4 + ['unmatched']*5)
        self.assertEqual([row['cre'] for row in audit], ['A_1_']*2 + ['B'] + ['A_1_']*2 + ['B']*2 +
                         ['A_1_']*5 + ['P']*2 + ['']*9)
        self.assertEqual([row['read_filter'] for row in audit],
                         ['accepted_observations']*7 + ['rejected_barcode_quality'] + ['rejected_barcode_N']*2 +
                         ['rejected_barcode_length']*2 + ['accepted_observations']*2 + ['not_evaluated']*9)
        with (out/'anystrand_coords_to_barcodes.pickle').open('rb') as src:
            support = pickle.load(src)
        self.assertEqual(Counter((r['cre'], r['barcode']) for r in audit if r['read_filter']=='accepted_observations'),
                         Counter((cre, bc) for cre, barcodes in support.items() for bc in barcodes))
        self.assertFalse(list(out.glob('*.bam')))

    # Step 6: Merge paired reads in R1 orientation and distinguish the two reverse-complement designs.
    @unittest.skipUnless(all(shutil.which(p) for p in ('nextflow','fastq-join')), 'paired-end workflow tools required')
    def test_directional_pairs(self):
        duplicate = A[:32] + B[-32:]
        palindrome = A[:32] + rc(A[:32])
        self.design.write_text(f'>E\n{A}\n>F\n{rc(A)}\n>C\n{duplicate}\n>D\n{duplicate}\n'
                               f'>U\n{B}\n>P\n{palindrome}\n')
        reads = [(A,'AAA'), (rc(A),'CCC'), (B,'GGG'), (rc(B),'TTT'),
                 (duplicate,'ACG'), (rc(duplicate),'GTA'), (palindrome,'CAT')]
        write_fastq(self.root/'insert.fq.gz', [(f'id{i}/1',seq[:40],'I'*40) for i,(seq,_) in enumerate(reads)])
        write_fastq(self.root/'reverse.fq', [(f'id{i}/3',rc(seq[-40:]),'I'*40) for i,(seq,_) in enumerate(reads)])
        write_fastq(self.root/'bc.fq', [(f'id{i}/2',barcode,'III') for i,(_,barcode) in enumerate(reads)])
        opts = ['--fastq-insertPE','reverse.fq','--min-cov','1']
        config = self.root/'direction.config'
        config.write_text("params.exactStrand = 'reverse'\n")
        for mode, config_path, expected in [
            ('forward', None, {'E':{'AAA'},'F':{'CCC'},'U':{'GGG'},'P':{'CAT'}}),
            ('reverse', config, {'E':{'CCC'},'F':{'AAA'},'U':{'TTT'},'P':{'CAT'}}),
        ]:
            with self.subTest(mode=mode):
                qc, actual = self.run_workflow(mode, opts, config_path)
                self.assertEqual(qc['exact_strand'], mode)
                self.assertEqual((qc['unique'],qc['ambiguous'],qc['unmatched']), ('4','1','2'))
                self.assertEqual(actual, expected)

    # Step 7: Reject invalid mode names and strand constraints on the legacy BWA route.
    @unittest.skipUnless(shutil.which('nextflow'), 'Nextflow required')
    def test_invalid_exact_strand(self):
        for extra, message in [(['--exact-strand','auto'],'must be forward, reverse or both'),
                               (['--aligner','mem','--exact-strand','reverse'],'requires --aligner exact or global'),
                               (['--aligner','aln'],'must be exact, global or mem'),
                               (['--aligner','global'],'requires a nonnegative integer --max-edits'),
                               (['--aligner','global','--max-edits','-1'],'requires a nonnegative integer --max-edits'),
                               (['--max-edits','1'],'requires --aligner global')]:
            run = subprocess.run(['nextflow','run',str(ROOT/'association.nf'),'--name','invalid',*extra],
                                 cwd=self.root,capture_output=True,text=True)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn(message, run.stdout + run.stderr)

    # Step 8: Verify the indexed single-chunk BWA BAM keeps original IDs and rejected reads.
    @unittest.skipUnless(all(shutil.which(p) for p in ('nextflow','bwa','samtools')), 'BWA workflow tools required')
    def test_bwa_mem(self):
        reads = [('instrument:4:1', B, 'GAG'), ('instrument:4:2', A, 'ATC'),
                 ('instrument:4:3', A, 'AT.'), ('instrument@4:4', 'T'*64, 'GGA')]
        write_fastq(self.root/'insert.fq.gz', [(name+'/1 read 1', seq, 'I'*len(seq)) for name,seq,bc in reads])
        write_fastq(self.root/'bc.fq', [(name+'/2 read 2',bc,'III') for name,seq,bc in reversed(reads)])
        work = self.root/'custom-work'
        work.mkdir()
        (work/'unrelated').write_text('keep')
        qc, mapping = self.run_workflow('legacy', ['--aligner','mem','--min-cov','1','--cigar',f'{len(A)}M','-w',str(work)])
        self.assertTrue(any(work.glob('*/*/.command.sh')))
        self.assertEqual((work/'unrelated').read_text(), 'keep')
        self.assertEqual((qc['aligner'],qc['exact_strand'],int(qc['primary']),mapping),
                         ('mem','',3,{'A_1_':{'ATC'}, 'B':{'GAG'}}))
        self.assertEqual((qc['rejected_barcode_N'], qc['accepted_observations'], qc['unmatched']), ('1','2','1'))
        out = self.root/'out'/'legacy'
        self.assertFalse((out/'legacy_association_reads.tsv.gz').exists())
        with pysam.AlignmentFile(out/'legacy_association.bam', 'rb', require_index=True) as bam:
            self.assertEqual(bam.header.to_dict()['HD']['SO'], 'coordinate')
            records = list(bam.fetch(until_eof=True))
            self.assertEqual([r.reference_name for r in records], ['A_1_', 'A_1_', 'B', None])
            self.assertEqual([r.query_name for r in bam.fetch('B')], ['instrument:4:1/1'])
        by_id = {unquote(r.get_tag('oi')) if r.has_tag('oi') else r.query_name:r for r in records}
        self.assertEqual(set(by_id), {name+'/1' for name,seq,bc in reads})
        for name,seq,bc in reads:
            rec = by_id[name+'/1']
            self.assertEqual((rec.get_tag('BC'), rec.get_tag('bq')), (bc,40))
        self.assertEqual((by_id['instrument:4:3/1'].get_tag('xm'), by_id['instrument:4:3/1'].get_tag('xf')),
                         ('primary','rejected_barcode_N'))
        unmapped = by_id['instrument@4:4/1']
        self.assertEqual((unmapped.query_name, unmapped.get_tag('xm'), unmapped.get_tag('xf')),
                         ('*','unmatched','not_evaluated'))

    # Step 9: Exercise the actual fastq-join minimum-overlap and maximum-difference CLI/config bindings.
    @unittest.skipUnless(all(shutil.which(p) for p in ('nextflow','fastq-join')), 'paired-end workflow tools required')
    def test_merge_options(self):
        # 40+40-64=16 shared bases. One pair mismatches at the first overlapping base.
        self.assertEqual(len(A),64)
        left, right = A[:40], A[-40:]
        bad_right = ('C' if right[0]!='C' else 'A') + right[1:]
        write_fastq(self.root/'insert.fq.gz', [(f'id{i}/1',left,'I'*40) for i in (1,2)])
        write_fastq(self.root/'reverse.fq', [('id1/3',rc(right),'I'*40),('id2/3',rc(bad_right),'I'*39+'!')])
        write_fastq(self.root/'bc.fq', [('id1/2','ACA','???'),('id2/2','GAG','???')])
        config = self.root/'merge.config'
        config.write_text('params.minOverlap = 16\nparams.maxMismatchPct = 0\n')
        opts = ['--fastq-insertPE','reverse.fq','--min-cov','1']
        for name,extra,expected in [('strict',[],1),('allow',['--max-mismatch-pct','8'],2),('too_long',['--min-overlap','17'],0)]:
            qc, mapping = self.run_workflow(name, opts+extra, config)
            self.assertEqual(int(qc['analyzed_inserts']), expected)
            self.assertEqual(int(qc['unique']), expected)
            self.assertEqual(sum(map(len,mapping.values())), expected)
            audit = self.root/'out'/name/f'{name}_association_reads.tsv.gz'
            with gzip.open(audit, 'rt') as src:
                self.assertEqual([row['read_id'] for row in csv.DictReader(src, delimiter='\t')],
                                 [f'id{i+1}/1' for i in range(expected)])

    # Step 10: Reject duplicate, leftover or missing cluster IDs even when they span chunk boundaries.
    def test_bad_cluster_ids(self):
        for case,fw,bc,rv in [('duplicate',['1','2','1'],['1','2','1'],None),
                              ('barcode_missing',['1','2'],['1','9'],None),
                              ('barcode_extra',['1'],['1','9'],None),
                              ('reverse_mismatch',['1','2'],['1','2'],['2','1'])]:
            with self.subTest(case=case):
                path = self.root/case
                path.mkdir()
                write_fastq(path/'f', [(x+'/1',A,'I'*len(A)) for x in fw])
                write_fastq(path/'b', [(x+'/2','AGT','???') for x in bc])
                opts = []
                if rv is not None:
                    write_fastq(path/'r', [(x+'/3',rc(A),'I'*len(A)) for x in rv])
                    opts = ['--reverse','r']
                run = subprocess.run([sys.executable, ROOT/'src'/'prepare_association.py','--forward','f','--barcode','b',
                                      '--design',self.design,'--split','1',*opts],cwd=path,capture_output=True,text=True)
                self.assertNotEqual(run.returncode,0)
                self.assertIn('ValueError',run.stderr)

    # Step 11: Catch the count workflow's reserved identifier before processing association reads.
    def test_reserved_no_bc_design(self):
        self.design.write_text(f'>no_BC description\n{A}\n')
        run = subprocess.run([sys.executable, ROOT/'src'/'prepare_association.py', '--design', self.design,
                              '--forward', 'unused.fq', '--barcode', 'unused.fq', '--split', '1'],
                             cwd=self.root, capture_output=True, text=True)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn('reserved design entry: no_BC', run.stderr)
        self.assertFalse((self.root/'parts').exists())

    # Step 12: Check the full-insert distance, ambiguous candidates, strand and barcode decisions through the CLI.
    @unittest.skipUnless(shutil.which('nextflow'), 'Nextflow required')
    def test_global_assignments(self):
        self.design.write_text('>A\nAAAACCCC\n>B\nAAAACCGG\n>D\nTGATGATA\n>D2\nTGATGATA\n'
                               '>F\nAGCTACCC\n>R\nGGGTAGCT\n>unresolved\nNAAACCCC\n')
        rows = [
            ('AAAACCCC','unique','A','0'), ('TAAAACCCC','unique','A','1'),
            ('AAAACCC','unique','A','1'), ('AATACCCC','unique','A','1'),
            ('AAAACCCG','ambiguous','','1'), ('TGATGATA','ambiguous','','0'),
            ('TGATGAT','ambiguous','','1'), ('NAAACCCC','unmatched','',''),
            ('AACC','unmatched','',''), ('AGCTACCC','unique','F','0'), ('GGGTAGCT','unique','R','0'),
            ('AAAACCCC','unique','A','0'),
        ]
        write_fastq(self.root/'insert.fq.gz',[(f'id{i}/1',seq,'I'*len(seq)) for i,(seq,*_) in enumerate(rows)])
        write_fastq(self.root/'bc.fq',[(f'id{i}/2','ACT','>>>' if i==len(rows)-1 else 'III') for i in range(len(rows))])
        for limit in (1,0):
            label = f'global{limit}'
            qc, assigned = self.run_workflow(label, ['--aligner','global','--max-edits',str(limit),'--split','4','--min-cov','1'])
            self.assertEqual((qc['aligner'],qc['max_edits'],qc['exact_strand']),('global',str(limit),'forward'))
            out = self.root/'out'/label
            with gzip.open(out/f'{label}_association_reads.tsv.gz','rt') as src:
                evidence=list(csv.DictReader(src,delimiter='\t'))
            self.assertEqual(len(evidence),len(rows))
            support = []
            for i,((seq,status,cre,distance),row) in enumerate(zip(rows,evidence)):
                if distance=='1' and limit==0:
                    status,cre,distance='unmatched','',''
                self.assertEqual((row['read_id'],row['match_status'],row['cre'],row['edit_distance']),
                                 (f'id{i}/1',status,cre,distance))
                if i==len(rows)-1:
                    self.assertEqual(row['read_filter'],'rejected_barcode_quality')
                elif status=='unique':
                    support.append(cre)
            with (out/f'{label}_coords_to_barcodes.pickle').open('rb') as f:
                self.assertEqual({cre:len(bcs) for cre,bcs in pickle.load(f).items()},dict(Counter(support)))
            self.assertEqual(assigned, {'A': {'ACT'} if limit == 1 else set(), 'F': set(), 'R': set()})

    # Step 13: Compare indexed candidate retrieval against exhaustive global scoring on mixed-length designs.
    def test_global_index_against_all_designs(self):
        import random
        from Bio.Align import PairwiseAligner
        from types import SimpleNamespace
        sys.path.insert(0,str(ROOT/'src'))
        try:
            from association_matches import sequence_matches
        finally:
            sys.path.pop(0)
        rng=random.Random(47)
        refs={f'CRE{i}': ''.join(rng.choices('ACGT',k=rng.randint(3,12))) for i in range(36)}
        refs.update(dup=refs['CRE0'],opposite=rc(refs['CRE1']),palindrome='ACGT')
        self.design.write_text(''.join(f'>{name}\n{seq}\n' for name,seq in refs.items()))
        reads=[]
        for seq in refs.values():
            reads.extend([seq,rc(seq),seq[1:], 'G'+seq+'C', seq[2:]+'T', seq[:-1]+'C'])
        path=self.root/'queries.fastq'
        write_fastq(path,[(str(i),seq,'I'*len(seq)) for i,seq in enumerate(reads)])
        scorer=PairwiseAligner(mode='global', match_score=0, mismatch_score=-1, open_gap_score=-1, extend_gap_score=-1)
        for strand in ('forward','reverse','both'):
            distances=[]
            oriented = {}
            for name, seq in refs.items():
                oriented[name] = [seq] if strand == 'forward' else [rc(seq)]
                if strand == 'both':
                    oriented[name].append(seq)
            for q in reads:
                by_id = {name: min(-scorer.score(q,s) for s in sequences) for name,sequences in oriented.items()}
                best=int(min(by_id.values()))
                ties=[name for name,d in by_id.items() if d==best]
                distances.append((best,ties))
            for limit in (0,1,2,4):
                args=SimpleNamespace(design=self.design, reads=path, exact_strand=strand, max_edits=limit, aligner='global')
                actual=list(sequence_matches(args))
                self.assertEqual(len(actual),len(reads))
                for (name,status,target,distance,_),(best,ties) in zip(actual,distances):
                    if best > limit:
                        result = ('unmatched', False, None)
                    elif len(ties) == 1:
                        result = ('unique', ties[0], best)
                    else:
                        result = ('ambiguous', None, best)
                    self.assertEqual((status,target,distance),result,(strand,limit,name))
