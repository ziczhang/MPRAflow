"""Independent regression cases for count read geometry and the DSL2 count workflow."""

import csv
import gzip
import io
import math
from pathlib import Path
import pickle
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from count_barcode_reads import barcode_consensus, run

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


# Step 1: Encode a reverse read and its quality in the sequencing orientation.
def rev(sequence, quality=None):
    return sequence.translate(COMPLEMENT)[::-1], quality[::-1] if quality is not None else "I" * len(sequence)


# Step 2: Write a synthetic FASTQ independently of the program being tested.
def fastq(path, rows):
    with gzip.open(path, "wt") as handle:
        for identifier, sequence, quality in rows:
            handle.write(f"@{identifier}\n{sequence}\n+\n{quality}\n")


class BarcodeConsensusTests(unittest.TestCase):
    # Step 3: Exercise both read lengths, the known insert geometry and disagreement handling.
    def test_geometry_and_quality(self):
        barcode = "AGTGACTCTACGTGA"
        changed = "C" + barcode[1:]
        for forward, backward in [(barcode, barcode), (barcode[:8], barcode[-11:]),
                                  (barcode[:11], barcode[-8:]), (barcode[:5], barcode[-11:]),
                                  (barcode[:7], barcode)]:
            with self.subTest(lengths=(len(forward), len(backward))):
                mode = "merged_full" if forward == backward == barcode else "merged_partial"
                self.assertEqual(barcode_consensus((forward, "I" * len(forward)), rev(backward), 15),
                                 (barcode, mode))
        for n in (6, 7):
            self.assertEqual(barcode_consensus((barcode[:8], "I" * 8), rev(barcode[-n:]), 15),
                             ("", "unmerged_no_overlap"))
        self.assertEqual(barcode_consensus((changed, "!" + "I" * 14), rev(barcode), 15),
                         (barcode, "merged_full"))
        self.assertEqual(barcode_consensus((barcode, "I" * 15), rev(changed, "!" + "I" * 14), 15),
                         (barcode, "merged_full"))
        self.assertEqual(barcode_consensus((barcode, "I" * 15), rev(changed), 15),
                         ("N" + barcode[1:], "merged_full"))
        # The true offset is retained even if a shifted alignment could match these repeats.
        self.assertEqual(barcode_consensus(("AC" * 7 + "A", "I" * 15), rev("CA" * 7 + "C"), 15),
                         ("", "unmerged_discordant"))
        self.assertEqual(barcode_consensus((barcode, "I" * 15), rev("N" + barcode[1:]), 15),
                         (barcode, "merged_full"))

    # Step 4: Reconcile raw, accepted and rejected observations before barcode/UMI deduplication.
    def test_qc_and_pairing(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fw, rv, umi = [root / f"{i}.gz" for i in range(3)]
            bar = "AGTGACTCTACGTGA"
            records = [("x", bar, bar, "AAAAA"), ("y", bar, bar, "AAA"),
                       ("z", bar, bar, "AAAN"), ("n", "N" + bar[1:], "N" + bar[1:], "GGGG"),
                       ("l", bar + "AA", bar + "AA", "TTTT"), ("p", bar[:7], bar[-8:], "CCCC")]
            fastq(fw, [(name + "/1", f, "I" * len(f)) for name, f, _, _ in records])
            fastq(rv, [(name + "/3", *rev(r)) for name, _, r, _ in records])
            fastq(umi, [(name + "/2", u, "I" * len(u)) for name, _, _, u in records])
            obs, qc = io.StringIO(), io.StringIO()
            run(fw, rv, umi, 15, 4, obs, qc)
            counts = {r["metric"]: int(r["count"]) for r in csv.DictReader(io.StringIO(qc.getvalue()), delimiter="\t")}
            expected = dict(raw_reads=6, merged_reads=5, merged_full=4, merged_legacy=1, unmerged_no_overlap=1,
                            wrong_barcode_length=1, ambiguous_barcode=1, short_umi=1, ambiguous_umi=1, valid_reads=1)
            self.assertEqual({key: value for key, value in counts.items() if value}, expected)
            self.assertEqual(obs.getvalue().splitlines()[0], f"{bar}\tAAAA")
            for records_umi, error in [([("different", "AAAA", "IIII")], "identifiers"),
                                       ([("x", "AAAA", "IIII")], "record count")]:
                fastq(umi, records_umi)
                with self.assertRaisesRegex(ValueError, error):
                    run(fw, rv, umi, 15, 4, io.StringIO(), io.StringIO())

    # Step 5: Verify inclusive minimum counts, DNA/RNA direction and replicate grouping through DSL2.
    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for the count workflow")
    def test_thresholds_and_conditions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            bars = ["AGTGACTCTACGTGA", "CCAGTTATCGAGCTA"]
            (root / "design.fa").write_text(">X\nACGT\n>Y\nTGCA\n")
            (root / "association.p").write_bytes(pickle.dumps({"X": {bars[0]}, "Y": {bars[1]}}))
            sheet = root / "samples.csv"
            with sheet.open("w", newline="") as file:
                writer = csv.writer(file)
                writer.writerow(["Condition", "Replicate", "DNA_BC_F", "DNA_BC_R", "RNA_BC_F", "RNA_BC_R"])
                # Barcode Y falls below the cutoff in two distinct fractions, in different samples.
                for cond, rep, dna, rna in [("A", "2", [2, 1], [4, 3]), ("B", "1", [4, 2], [2, 2]),
                                             ("A", "1", [3, 5], [2, 1])]:
                    names = [cond, rep]
                    for kind, multiplicity in [("DNA", dna), ("RNA", rna)]:
                        rows = [(f"i{i}_{j}", seq, "I" * len(seq)) for i, seq in enumerate(bars)
                                for j in range(multiplicity[i])]
                        names.extend([f"{cond}{rep}_{kind}_F.gz", f"{cond}{rep}_{kind}_R.gz"])
                        fastq(root / names[-2], rows)
                        fastq(root / names[-1], [(identifier, *rev(seq)) for identifier, seq, _ in rows])
                    writer.writerow(names)
            args = ["nextflow", "run", ROOT / "count.nf", "--experiment-file", sheet, "--dir", root,
                    "--no-umi", "--design", root / "design.fa", "--association", root / "association.p",
                    "--thresh", "1", "--min-dna-counts", "2", "--min-rna-counts", "2", "-ansi-log", "false"]
            for mode, optional in [("activity", []), ("matrices", ["--mpranalyze"])]:
                out = root / mode
                completed = subprocess.run([*args, "--outdir", out, *optional], cwd=root,
                                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                self.assertEqual(completed.returncode, 0, completed.stdout)
                for cond, rep, expected in [("A", "2", [(bars[0], "2", "4")]), ("A", "1", [(bars[0], "3", "2")]),
                                            ("B", "1", [(bars[0], "4", "2"), (bars[1], "2", "2")])]:
                    with gzip.open(out / cond / rep / f"{cond}_{rep}_counts.tsv.gz", "rt") as handle:
                        self.assertEqual(list(csv.reader(handle, delimiter="\t")), list(map(list, expected)))
                if mode == "activity":
                    with (out / "A" / "allreps.tsv").open() as f:
                        data = list(csv.DictReader(f, delimiter="\t"))
                    self.assertEqual([(row["replicate"], row["name"]) for row in data], [("1", "X"), ("2", "X")])
                    self.assertAlmostEqual(float(data[0]["log2"]), math.log2((2+1) / (3+1) * 3/2))
                    self.assertAlmostEqual(float(data[1]["log2"]), math.log2((4+1) / (2+1) * 2/4))
                else:
                    with (out / "A" / "dna_counts.tsv").open() as f:
                        table = list(csv.DictReader(f, delimiter="\t"))
                    self.assertEqual(table, [{"seq_id": "X", "DNA_A_1_1": "3", "DNA_A_2_1": "2"}])
                    self.assertTrue((out / "B" / "rna_annot.tsv").is_file())
