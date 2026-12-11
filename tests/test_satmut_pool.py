import gzip
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SRC = Path(__file__).resolve().parents[1] / "src" / "satMut"


class SaturationPoolTest(unittest.TestCase):
    # Step 1: Verify a pooled variant, an independent WT and unequal DNA/RNA totals.
    def test_pooled_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            assignment, counts = Path(tmp)/"assign.gz", Path(tmp)/"count.gz"
            with gzip.open(assignment, "wt") as f:
                f.write("BC1,BC2 CRE:31:A>T\nBC3\n")
            with gzip.open(counts, "wt") as f:
                f.write("BC1 8 2\nBC2 3 4\nBC3 1 9\n")
            for program in ["extractVariantMatrix.py", "extractVariantMatrixHandleIndels.py"]:
                args = [sys.executable, SRC/program, "-a", assignment, counts]
                lines = subprocess.check_output(args, text=True).splitlines()
                self.assertEqual(lines, ["#Barcode\tDNA\tRNA\t31_A.T", "BC1,BC2\t11\t6\t1", "BC3\t1\t9\t0"])
