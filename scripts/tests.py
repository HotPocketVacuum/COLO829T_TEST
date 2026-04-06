# tests.py - unit and sanity tests for the cram_coverage pipeline

import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from cov import compute_stats, write_tsv, COLUMN_ORDER
from plots import _chrom_sort_key, _sort_df, _split_groups, render_all
from val import check_tool


class TestComputeStats(unittest.TestCase):

    def _write_depth(self, tmp: Path, chrom: str, depths: list[int]) -> Path:
        """Write a minimal samtools depth file and return the path."""
        p = tmp / f"{chrom}.depth.tsv"
        with open(p, "w") as fh:
            for i, d in enumerate(depths, start=1):
                fh.write(f"{chrom}\t{i}\t{d}\n")
        return p

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        import logging
        self.log = logging.getLogger("test")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_basic_stats(self):
        depths = [10, 20, 30, 0, 40]
        p = self._write_depth(self.tmp, "chr1", depths)
        stats = compute_stats(p, "chr1", self.log)
        self.assertEqual(stats["chromosome"], "chr1")
        self.assertEqual(stats["length_bp"], 5)
        self.assertAlmostEqual(stats["mean_depth"], np.mean(depths))
        self.assertEqual(stats["min_depth"], 0)
        self.assertEqual(stats["max_depth"], 40)

    def test_breadth_thresholds(self):
        depths = [0, 10, 20, 25]
        p = self._write_depth(self.tmp, "chr2", depths)
        stats = compute_stats(p, "chr2", self.log)
        self.assertAlmostEqual(stats["pct_covered_1x"],  75.0)
        self.assertAlmostEqual(stats["pct_covered_20x"], 50.0)
        self.assertAlmostEqual(stats["pct_covered_30x"],  0.0)

    def test_empty_file_returns_zeros(self):
        p = self.tmp / "empty.depth.tsv"
        p.write_text("")
        stats = compute_stats(p, "chrM", self.log)
        self.assertEqual(stats["length_bp"], 0)
        self.assertEqual(stats["mean_depth"], 0.0)

    def test_uniform_coverage(self):
        depths = [30] * 100
        p = self._write_depth(self.tmp, "chr3", depths)
        stats = compute_stats(p, "chr3", self.log)
        self.assertAlmostEqual(stats["mean_depth"], 30.0)
        self.assertAlmostEqual(stats["std_depth"], 0.0)
        self.assertAlmostEqual(stats["pct_covered_30x"], 100.0)

    def test_all_columns_present(self):
        depths = [5, 15, 25]
        p = self._write_depth(self.tmp, "chrX", depths)
        stats = compute_stats(p, "chrX", self.log)
        for col in COLUMN_ORDER:
            self.assertIn(col, stats)


class TestWriteTsv(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        import logging
        self.log = logging.getLogger("test")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_tsv_columns_and_rows(self):
        stats_list = [{"chromosome": "chr1", "length_bp": 100,
                       "mean_depth": 10.0, "median_depth": 10.0, "std_depth": 0.0,
                       "min_depth": 10, "max_depth": 10,
                       "pct_covered_1x": 100.0, "pct_covered_10x": 100.0,
                       "pct_covered_20x": 0.0, "pct_covered_30x": 0.0}]
        out = self.tmp / "summary.tsv"
        write_tsv(stats_list, out, self.log)
        read_back = pd.read_csv(out, sep="\t")
        self.assertEqual(list(read_back.columns), COLUMN_ORDER)
        self.assertEqual(len(read_back), 1)

    def test_returns_dataframe(self):
        stats_list = [{"chromosome": "chr1", "length_bp": 50,
                       "mean_depth": 5.0, "median_depth": 5.0, "std_depth": 1.0,
                       "min_depth": 3, "max_depth": 7,
                       "pct_covered_1x": 100.0, "pct_covered_10x": 0.0,
                       "pct_covered_20x": 0.0, "pct_covered_30x": 0.0}]
        df = write_tsv(stats_list, self.tmp / "out.tsv", self.log)
        self.assertIsInstance(df, pd.DataFrame)


class TestChromSort(unittest.TestCase):

    def test_numeric_order(self):
        chroms = ["chr10", "chr2", "chr1", "chr22"]
        df = pd.DataFrame({"chromosome": chroms, "length_bp": [0] * 4})
        result = list(_sort_df(df)["chromosome"])
        self.assertEqual(result, ["chr1", "chr2", "chr10", "chr22"])

    def test_sex_and_mito_at_end(self):
        chroms = ["chrM", "chrX", "chrY", "chr1"]
        df = pd.DataFrame({"chromosome": chroms, "length_bp": [0] * 4})
        result = list(_sort_df(df)["chromosome"])
        self.assertEqual(result[0], "chr1")

    def test_no_chr_prefix(self):
        self.assertEqual(_chrom_sort_key("1")[0], _chrom_sort_key("chr1")[0])


class TestSplitGroups(unittest.TestCase):

    def test_split_groups(self):
        chroms = ["chr1", "chr2", "chr1_KI270706v1_random", "chrUn_KI270302v1", "chrEBV"]
        df = pd.DataFrame({"chromosome": chroms, "length_bp": [0] * 5})
        canonical, random, other = _split_groups(df)
        self.assertIn("chr1", list(canonical["chromosome"]))
        self.assertIn("chr1_KI270706v1_random", list(random["chromosome"]))
        self.assertIn("chrUn_KI270302v1", list(other["chromosome"]))
        self.assertIn("chrEBV", list(other["chromosome"]))


class TestCheckTool(unittest.TestCase):

    def test_finds_python(self):
        path = check_tool("python3")
        self.assertIsNotNone(path)

    def test_missing_tool_raises(self):
        with self.assertRaises(RuntimeError):
            check_tool("this_tool_does_not_exist_xyz")


class TestRenderAll(unittest.TestCase):

    def test_plots_written(self):
        import logging
        log = logging.getLogger("test")
        df = pd.DataFrame([
            {"chromosome": "chr1",  "length_bp": 248956422,
             "mean_depth": 30.0, "median_depth": 29.5, "std_depth": 5.0,
             "min_depth": 0, "max_depth": 120,
             "pct_covered_1x": 99.0, "pct_covered_10x": 97.0,
             "pct_covered_20x": 95.0, "pct_covered_30x": 90.0},
            {"chromosome": "chr1_KI270706v1_random", "length_bp": 175055,
             "mean_depth": 31.0, "median_depth": 25.0, "std_depth": 21.0,
             "min_depth": 1, "max_depth": 358,
             "pct_covered_1x": 100.0, "pct_covered_10x": 99.0,
             "pct_covered_20x": 79.0, "pct_covered_30x": 35.0},
            {"chromosome": "chrUn_KI270302v1", "length_bp": 2274,
             "mean_depth": 9.6, "median_depth": 6.0, "std_depth": 9.4,
             "min_depth": 0, "max_depth": 39,
             "pct_covered_1x": 91.8, "pct_covered_10x": 27.2,
             "pct_covered_20x": 14.3, "pct_covered_30x": 8.4},
        ])
        with tempfile.TemporaryDirectory() as tmp:
            render_all(df, Path(tmp), log)
            pngs = list(Path(tmp).glob("*.png"))
            self.assertGreater(len(pngs), 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)