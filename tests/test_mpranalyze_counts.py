import csv
import pickle
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SRC = Path(__file__).resolve().parents[1] / "src"


# Step 1: Run each script through its command-line interface.
def run_cli(work, script, *args):
    subprocess.run([sys.executable, SRC / script, *args], cwd=work, check=True)


# Step 2: Read headers and cell values as strings.
def table(path, delimiter="\t"):
    with path.open(newline="") as source:
        return list(csv.reader(source, delimiter=delimiter))


class MPRAnalyzeCountsTest(unittest.TestCase):
    # Step 3: Check replicate outputs from DNA/RNA merging through matrix generation.
    def test_count_chain(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "dna1").write_text("2 AAA\n3 CCC\n5 GGG\n7 TTT\n9 AC\n9 nAC\n")
            (work / "rna1").write_text("11 AAA\n13 GGG\n17 TTT\n")
            (work / "dna2").write_text("19 AAA\n23 CCC\n")
            (work / "rna2").write_text("29 CCC\n31 GGG\n")
            run_cli(work, "merge_counts.py", "RNA", "rna1", "dna1", "r1.csv")
            run_cli(work, "merge_counts.py", "DNA", "dna2", "rna2", "r2.csv")
            run_cli(work, "merge_counts.py", "RNA", "rna1", "dna1", "filtered.csv", "5", "13")
            self.assertEqual(table(work / "filtered.csv", ",")[1:], [["GGG", "5", "13"], ["TTT", "7", "17"]])
            run_cli(work, "merge_counts.py", "DNA", "dna2", "rna2", "rna_only.csv", "0", "31")
            self.assertEqual(table(work / "rna_only.csv", ",")[1:], [["GGG", "", "31"]])
            run_cli(work, "merge_counts.py", "RNA", "rna2", "dna2", "intersect.csv", "0", "29", "--merge-intersect")
            self.assertEqual(table(work / "intersect.csv", ",")[1:], [["CCC", "23", "29"]])
            run_cli(work, "merge_all.py", "--condition", "X", "--counts", "2", "r2.csv",
                    "--counts", "1", "r1.csv", "--output", "all.csv")
            self.assertEqual([row[0] for row in table(work / "all.csv", ",")], ["Barcode", "AAA", "AC", "CCC", "GGG", "TTT", "nAC"])
            (work / "design.fa").write_text(">A\nacgt\n>B\nctga\n")
            (work / "assoc.pkl").write_bytes(pickle.dumps({"A": ["AAA", "CCC", "TTT", "AC"], "B": ["GGG", "TTT"], "no_BC": ["TAC"], "empty": []}))
            run_cli(work, "label_final_count_mat.py", "all.csv", "assoc.pkl", "labeled.tsv", "design.fa", "3")
            self.assertEqual([row[:3] for row in table(work / "labeled.tsv")[1:]],
                             [["A", "ACGT", "AAA"], ["A", "ACGT", "CCC"], ["B", "CTGA", "GGG"], ["no_BC", "NA", "TTT"]])
            run_cli(work, "mpranalyze_compiler.py", "labeled.tsv")
            self.assertEqual(table(work / "dna_counts.tsv")[1:], [["A", "2", "19", "3", "23"], ["B", "5", "NA", "0", "0"]])
            self.assertEqual(table(work / "rna_counts.tsv")[1:], [["A", "11", "NA", "NA", "29"], ["B", "13", "31", "0", "0"]])
            self.assertEqual([row[0] for row in table(work / "rna_annot.tsv")[1:]], table(work / "rna_counts.tsv")[0][1:])
            (work / "design.fa").write_text(">A\nacgt\n")
            failed = subprocess.run([sys.executable, SRC / "label_final_count_mat.py", "all.csv", "assoc.pkl", "invalid.tsv",
                                     "design.fa", "3"], cwd=work, capture_output=True, text=True)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("assigned CRE IDs missing from design", failed.stderr)

    # Step 4: Check legacy headerless input and rejection of duplicate barcodes.
    def test_headerless_and_duplicate_inputs(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "legacy.csv").write_text("AAA,2,3\n")
            run_cli(work, "merge_all.py", "--condition", "X", "--counts", "1", "legacy.csv", "--output", "joined.csv")
            self.assertEqual(table(work / "joined.csv", ",")[1:], [["AAA", "2", "3"]])
            (work / "legacy.csv").write_text("AAA,2,3\nAAA,3,2\n")
            failed = subprocess.run([sys.executable, SRC / "merge_all.py", "--condition", "X", "--counts", "1", "legacy.csv",
                                     "--output", "joined.csv"], cwd=work, capture_output=True, text=True)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("Repeated barcode", failed.stderr)

    # Step 5: Verify that interleaved counts follow their column headers.
    def test_interleaved_compiler_columns(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "in.tsv").write_text("label\tSequence\tBarcode\tRNA(condition T, replicate 2)\tDNA(condition T, replicate 2)\n"
                                         "A\tTC\tAAA\t5\t8\nA\tTC\tAAC\t3\t\n")
            run_cli(work, "mpranalyze_compiler.py", "in.tsv")
            self.assertEqual(table(work / "dna_counts.tsv")[-1], ["A", "8", "NA"])
            self.assertEqual(table(work / "rna_counts.tsv")[-1], ["A", "5", "3"])

    # Step 6: Verify the workflow applies the intersection within each DNA/RNA pair.
    @unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required")
    def test_workflow_intersection(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "design.fa").write_text(">A\nACGT\n")
            (work / "assoc.pkl").write_bytes(pickle.dumps({"A": ["AAA", "CCC", "GGG", "TTT"]}))
            samples = [("X", "1", ["AAA", "CCC"], ["AAA", "AAA", "GGG"]),
                       ("X", "2", ["AAA", "CCC", "CCC"], ["CCC", "TTT"]),
                       ("Empty", "1", ["AAA"], ["CCC"])]
            with (work / "samples.csv").open("w", newline="") as sheet:
                writer = csv.writer(sheet)
                writer.writerow(["Condition", "Replicate", "DNA_BC_F", "DNA_BC_R", "RNA_BC_F", "RNA_BC_R"])
                for cond, rep, dna, rna in samples:
                    row = [cond, rep]
                    for fraction, reads in [("DNA", dna), ("RNA", rna)]:
                        for mate in (1, 2):
                            path = work / f"{cond}_{rep}_{fraction}_{mate}.fq"
                            with path.open("w") as stream:
                                for i, bc in enumerate(reads):
                                    seq = bc if mate == 1 else bc.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                                    stream.write(f"@read{i}/{mate}\n{seq}\n+\nIII\n")
                            row.append(path.name)
                    writer.writerow(row)
            result = subprocess.run(["nextflow", "run", SRC.parent / "count.nf", "-ansi-log", "false",
                                     "--dir", ".", "--e", "samples.csv", "--no-umi", "--bc-length", "3",
                                     "--design", "design.fa", "--association", "assoc.pkl", "--mpranalyze",
                                     "--merge_intersect", "true"], cwd=work, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            counts = work / "outs" / "X"
            self.assertEqual(table(counts / "1" / "X_1_counts.csv", ",")[1:], [["AAA", "1", "2"]])
            self.assertEqual(table(counts / "2" / "X_2_counts.csv", ",")[1:], [["CCC", "2", "1"]])
            self.assertEqual(table(counts / "dna_counts.tsv")[1:], [["A", "1", "NA", "NA", "2"]])
            self.assertEqual(table(counts / "rna_counts.tsv")[1:], [["A", "2", "NA", "NA", "1"]])
            for fraction in ("dna", "rna"):
                self.assertEqual(table(work / "outs" / "Empty" / f"{fraction}_counts.tsv"), [["seq_id"]])


if __name__ == "__main__":
    unittest.main()
