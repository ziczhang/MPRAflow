"""Check the combined saturation-mutagenesis model against a balanced factorial design."""
import itertools
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import t

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "satMut"))
from fitModelCombined import fit_model
from plotCorrelation import correlation_plot, paired_effects


class SaturationModelTest(unittest.TestCase):
    # Step 1: Check effects and their uncertainty with one, two, three and four replicates.
    def test_combined_effects(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            for r in range(1, 5):
                path = Path(tmp) / f"rep{r}.tsv.gz"
                rows = []
                for log_dna, a, b, error in itertools.product((1, 2), (0, 1), (0, 1), (-1, 1)):
                    log_rna = 5 + r * log_dna + 2*a - b + error
                    rows.append([str(len(rows)), 2**log_dna, 2**log_rna, a, b])
                table = pd.DataFrame(rows, columns=["#Barcode", "DNA", "RNA", "31_A.T", "42_G.d"])
                if r % 2 == 0:
                    table = table[["#Barcode", "DNA", "RNA", "42_G.d", "31_A.T"]]
                    table["75_A.C"] = 0
                table.to_csv(path, sep="\t", index=False)
                paths.append(path)
                names = [str(i) for i in range(1, r+1)]
                fit = fit_model(paths, names)
                self.assertEqual(list(fit.index), ["(Intercept)", *("isRep" + rep for rep in names), "X31_A.T", "X42_G.d"])
                np.testing.assert_allclose(fit.estimate, [5, *range(1, r+1), 2, -1], atol=1e-12)
                # Balanced predictors: centered sum of squares N/4, residual sum of squares N.
                n = len(rows) * r
                df = n - (r + 3)
                se = 2 / np.sqrt(df)
                np.testing.assert_allclose(fit.SE[-2:], [se, se])
                np.testing.assert_allclose(fit.t[-2:], [2/se, -1/se])
                np.testing.assert_allclose(fit.p[-2:], 2*t.sf(np.array([2, 1])/se, df))

    # Step 2: Check a single estimable variant, aliased/all-zero effects and no shared variants.
    def test_sparse_terms(self):
        data = {"#Barcode": ["WT", "ALT", "WT2", "ALT2"], "DNA": [2, 2, 4, 4],
                "RNA": [8, 16, 16, 32], "31_A.T": [0, 1, 0, 1]}
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp) / f"{r}.tsv" for r in (1, 2)]
            for path in paths:
                pd.DataFrame(data).to_csv(path, sep="\t", index=False)
            fit = fit_model(paths, ["1", "2"])
            self.assertEqual(list(fit.index), ["(Intercept)", "isRep1", "isRep2", "X31_A.T"])
            np.testing.assert_allclose(fit.estimate, [2, 1, 1, 1])
            for path in paths:
                table = pd.DataFrame(data)
                table["42_G.T"] = 0
                table["43_G.T"] = table["31_A.T"]
                table.to_csv(path, sep="\t", index=False)
            alias = fit_model(paths, ["1", "2"])
            self.assertEqual(list(alias.index), list(fit.index))
            np.testing.assert_allclose(alias.estimate, fit.estimate)
            pd.DataFrame(data).drop(columns=["31_A.T"]).to_csv(paths[0], sep="\t", index=False)
            only_slopes = fit_model(paths, ["1", "2"])
            self.assertEqual(list(only_slopes.index), ["(Intercept)", "isRep1", "isRep2"])

    # Step 3: Plot paired finite effects at the inclusive cutoff, even for sparse or constant data.
    def test_correlation(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp)/f"{r}.tsv" for r in (1, 2)]
            left = pd.DataFrame({"Position": ["31_A.T", "42_A.d", "51_T.A", "63_A.T", "76_T.A"],
                                 "Barcodes": [10, 12, 8, 11, 11], "Coefficient": [0., 2., 3., 1., np.nan]})
            right = pd.DataFrame({"Position": ["42_A.d", "31_A.T", "51_T.A", "76_T.A"],
                                  "Barcodes": [10, 11, 15, 11], "Coefficient": [3., 4., 5., 6.]})
            for frame, path in zip((left, right), paths):
                frame.to_csv(path, sep="\t", index=False)
            pairs = paired_effects(paths, 10)
            self.assertEqual(list(pairs.index), ["31_A.T", "42_A.-"])
            for data, expected in [(pairs, "-1.000 (n = 2)"), (pairs.head(1), "undefined (n = 1)"),
                                   (pairs.head(0), "undefined (n = 0)"),
                                   (pairs.assign(second=5.), "undefined (n = 2)")]:
                fig = correlation_plot(data, ("rep1", "rep2"))
                try:
                    self.assertIn(expected, fig.axes[0].get_title())
                finally:
                    plt.close(fig)

    # Step 4: Render nonempty position effects when only a subset of reference bases is present.
    @unittest.skipUnless(shutil.which("Rscript"), "The optional position plot uses the bundled R environment")
    def test_position_effect_plot(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "effects.tsv"
            path.write_text("Position\tBarcodes\tDNA\tRNA\tCoefficient\tStdError\ttValue\tpValue\n"
                            "31_A.T\t10\t20\t35\t0.5\t0.1\t5\t0.001\n"
                            "42_G.A\t12\t24\t22\t-0.2\t0.1\t-2\t0.05\n")
            plotter = Path(__file__).resolve().parents[1] / "src" / "satMut" / "plotElements.R"
            image = Path(tmp) / "effects.png"
            subprocess.run(["Rscript", plotter, path, "test", "10", "0.01", image],
                           cwd=tmp, check=True, capture_output=True)
            with image.open("rb") as png:
                self.assertEqual(png.read(8), b"\x89PNG\r\n\x1a\n")
