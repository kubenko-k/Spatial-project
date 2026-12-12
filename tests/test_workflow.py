"""Small offline regression checks. Optional integration check uses the pinned cache."""
from pathlib import Path
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from spatial.analysis import ora, profiles
from spatial.inputs import adult, combine, save_inputs, spots_to_counts
from spatial.reference import subset_reference

CACHE = Path(__file__).resolve().parents[1] / "data/cache"


class TestWorkflow(unittest.TestCase):
    def setUp(self):
        self.obs = pd.DataFrame({"sample_id": ["s1", "s1", "s2", "s1", "s2"],
                                 "label": ["L6a", "L6b", "L6", "WM", "WM"]},
                                index=list("abcde"))
        self.var = pd.DataFrame(index=["ENSG1", "ENSG2"])
        self.x = np.array([[1, 2], [4, 3], [3, 5], [6, 8], [1, 1]])
        self.donors = pd.Series({"s1": "d", "s2": "d"})

    def test_summed_counts_and_pooling(self):
        for x in (self.x, sparse.csr_matrix(self.x)):
            obj = ad.AnnData(X=self.x / 7, obs=self.obs, var=self.var, layers={"counts": x})
            mat, meta = spots_to_counts(obj, self.donors, "counts")
            np.testing.assert_array_equal(mat.iloc[:, 0], [5, 5])
            self.assertEqual(len(meta), 4)
            self.assertEqual(meta.spots.sum(), 5)
            with tempfile.TemporaryDirectory() as tmp:
                symbols = pd.Series(["a", "b"], index=self.var.index, name="symbol")
                save_inputs((mat, meta, symbols), Path(tmp))
                centered, cpm = profiles(Path(tmp))
                self.assertEqual(len(centered), 2)
                self.assertAlmostEqual(cpm.loc[("neonatal", "d", "L6"), "ENSG1"], 8e6/18)
                np.testing.assert_allclose(centered.mean(), 0, atol=1e-10)
            with self.assertRaisesRegex(ValueError, "integer"):
                spots_to_counts(obj, self.donors, "X")

    def test_reject_ambiguous_sections(self):
        obj = ad.AnnData(X=self.x, obs=self.obs, var=self.var)
        for donors in (self.donors.iloc[:1], pd.concat([self.donors]*2),
                       pd.Series({"s1": "d", "s2": "d "})):
            with self.assertRaises(ValueError):
                spots_to_counts(obj, donors, "X")
        obj.obs.loc["a", "label"] = "unknown"
        with self.assertRaisesRegex(ValueError, "unknown"):
            spots_to_counts(obj, self.donors, "X")

    def test_intersection_by_identifier(self):
        counts = pd.DataFrame({"a": [1, 2, 3]}, index=["x", "y", "z"])
        meta = pd.DataFrame({"donor_id": ["adult_1"]}, index=["a"])
        symbols = pd.Series(["X", "Y", "Z"], index=counts.index)
        local = pd.DataFrame({"b": [4, 5, 6]}, index=["z", "x", "v"])
        info = pd.DataFrame({"donor_id": ["test"]}, index=["b"])
        combined, _, names = combine((counts, meta, symbols), local, info)
        self.assertEqual(names.tolist(), ["X", "Z"])
        self.assertEqual(combined.b.tolist(), [5, 4])
        with self.assertRaisesRegex(ValueError, "across cohorts"):
            combine((counts, meta, symbols), local, meta)

    def test_both_reference_filters(self):
        obs = pd.DataFrame({"age_range": ["yes", "yes", "no"], "lineage": list("abc"),
                            "region_broad": ["FC", "other", "FC"]}, index=list("xyz"))
        ref = ad.AnnData(obs=obs)
        selected = subset_reference(ref, ["yes"], "FC", "lineage")
        self.assertEqual(selected.obs_names.tolist(), ["x"])
        self.assertEqual(ref.n_obs, 3)

    def test_ora_includes_zero_overlaps_and_skips_tiny_clusters(self):
        labels = pd.DataFrame({"symbol": list("abcdefg"), "cluster": [0]*3 + [1]*3 + [2]})
        table = ora(labels, {"term": set("abc"), "tiny": set("df")})
        self.assertEqual(table.cluster.tolist(), [0, 1])
        self.assertEqual(table.overlap.tolist(), [3, 0])
        self.assertAlmostEqual(table.FDR.iloc[0], 2/35)

    @unittest.skipUnless((CACHE / "sce_layer.Rdata").exists(), "Run adult first for integration check")
    def test_maynard_coverage(self):
        counts, meta, _ = adult(CACHE)
        self.assertEqual(counts.to_numpy().sum(), 134310439)
        self.assertTrue(meta.groupby("sample_id").donor_id.nunique().eq(1).all())
        self.assertEqual(len(meta.drop_duplicates(["donor_id", "layer"])), 19)
        self.assertEqual(meta.groupby("layer").donor_id.nunique().tolist(), [2, 2, 3, 3, 3, 3, 3])


if __name__ == "__main__":
    unittest.main()
