import csv
import math
import os
from pathlib import Path
import pickle
import subprocess
import sys
import tempfile
import unittest


SRC = Path(__file__).resolve().parents[1] / "src"


class ActivityTest(unittest.TestCase):
    # Step 1: Run the published CLI on a small two-library count fixture.
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "dna").write_text("6 AAA\n3 CCC\n2 GGG\n7 TTT\n3 ATC\n50 NAA\n99 AA\n")
        (self.root / "rna").write_text("3 AAA\n9 CCC\n3 GGG\n4 AAC\n3 ATC\n50 NAA\n99 AA\n")
        (self.root / "design").write_text(">A\nAA\n>B\nTT\n")
        with (self.root / "assoc").open("wb") as out:
            pickle.dump({"A": ["AAA", "CCC", "CCC", "ATC"], "B": ["GGG", "ATC"]}, out)

    # Step 2: Exercise the reversed control input and read the public TSV.
    def activity(self, *opts, success=True):
        result = subprocess.run([sys.executable, str(SRC / "merge_label.py"), "--control-type", "RNA",
            "--control", "rna", "--experiment", "dna", "--coord", "assoc", "--design", "design",
            "--bc-length", "3", "--output", "out.tsv", *opts], cwd=self.root, capture_output=True, text=True)
        if not success:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("zero-size library", result.stderr)
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        with (self.root / "out.tsv").open() as handle:
            return {row["name"]: row for row in csv.DictReader(handle, delimiter="\t")}

    # Step 3: Check independent hand-calculated totals and signed log fold changes.
    def test_union(self):
        rows = self.activity("--merge-intersect", "FALSE")
        self.assertEqual(set(rows), {"A", "B", "no_BC"})
        for name, n, dna, rna in [("A", 2, 9, 12), ("B", 1, 2, 3), ("no_BC", 3, 10, 7)]:
            row = rows[name]
            self.assertEqual(int(row["n_obs_bc"]), n)
            self.assertAlmostEqual(float(row["dna_count"]), (dna+1)/(n+1)/21*1e6)
            self.assertAlmostEqual(float(row["rna_count"]), (rna+1)/(n+1)/22*1e6)
            self.assertAlmostEqual(float(row["log2"]), math.log2((rna+1)/(dna+1)*21/22))

    # Step 4: Check inclusive minima, no assigned reads and empty denominators.
    def test_minima(self):
        rows = self.activity("--merge-intersect", "true", "--min-dna-counts", "3", "--min-rna-counts", "3")
        self.assertEqual(set(rows), {"A", "no_BC"})
        self.assertAlmostEqual(float(rows["A"]["ratio"]), 13/10*12/15)
        self.activity("--merge-intersect", "true", "--min-rna-counts", "10", success=False)

    # Step 5: Verify threshold equality, CRE eligibility and distinct replicate statistics.
    def test_replicates(self):
        header = "name\tdna_count\trna_count\tratio\tlog2\tn_obs_bc\n"
        (self.root / "rep1").write_text(header + "A\t1\t4\t4\t2\t10\nno_BC\t1\t1\t1\t0\t50\n")
        (self.root / "rep2").write_text(header + "A\t3\t3\t1\t0\t10\nB\t3\t1.5\t0.5\t-1\t9\n")
        subprocess.run([sys.executable, str(SRC / "summarize_replicates.py"), "--condition", "test",
            "--counts", "2", "rep2", "--counts", "1", "rep1"], cwd=self.root, check=True,
            env={**os.environ, "MPLCONFIGDIR": str(self.root/"mpl")})
        with (self.root / "average_per_cre.tsv").open() as handle:
            a, = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual((a["name"], a["n_replicates"]), ("A", "2"))
        self.assertEqual(float(a["mean_replicate_log2"]), 1)
        self.assertAlmostEqual(float(a["log2_mean_ratio"]), math.log2(2.5))

    # Step 6: Verify distinct numeric-looking FASTA identifiers survive a single-replicate summary.
    def test_numeric_fasta_ids(self):
        header = "name\tdna_count\trna_count\tratio\tlog2\tn_obs_bc\n"
        (self.root / "rep").write_text(header + "001\t1\t1\t1\t0\t10\n1\t1\t2\t2\t1\t10\n")
        subprocess.run([sys.executable, str(SRC / "summarize_replicates.py"), "--condition", "test",
                        "--counts", "01", "rep"], cwd=self.root, check=True,
                       env={**os.environ, "MPLCONFIGDIR": str(self.root/"mpl")})
        with (self.root / "allreps.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(r["name"], r["replicate"]) for r in rows], [("001", "01"), ("1", "01")])
