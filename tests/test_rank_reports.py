import unittest

import pandas as pd

from src.evaluation import TOP_K, rank_metrics
from src.rank_reports import frequency_report, top_k_curves


class FrequencyTest(unittest.TestCase):
    def test_limit_filters_patients_without_reranking(self):
        data = pd.DataFrame(
            {"gene": ["A", "A", "B"], "model": [1, 1, 16], "random": [3, 5, 4], "oracle": [1, 1, 1]}
        )
        report = frequency_report(data, [1, 2]).set_index(["max_patients_per_gene", "scores", "by"])
        self.assertAlmostEqual(report.loc[("all", "model", "patient"), "top15"], 2 / 3)
        self.assertEqual(report.loc[("all", "model", "gene"), "top15"], 0.5)
        self.assertEqual(report.loc[("1", "model", "patient"), "median_rank"], 16)
        self.assertEqual(report.loc[("1", "random", "gene"), "patients"], 1)
        self.assertEqual(report.loc[("2", "oracle", "gene"), "causal_genes"], 2)

    def test_empty_cohort_has_no_success_rate(self):
        data = pd.DataFrame(
            {"gene": ["A", "A"], "model": [1, 2], "random": [1, 2], "oracle": [1, 2]}
        )
        filtered = frequency_report(data, [1]).query("patients == 0")
        self.assertEqual(len(filtered), 6)
        self.assertTrue(filtered.top1.isna().all())


class CurveTest(unittest.TestCase):
    def test_curves_match_rank_metrics_with_ties(self):
        data = pd.DataFrame(
            {
                "gene": ["A", "A", "B"],
                "model": [1.5, 2, 101],
                "random": [3, 5, 4],
                "oracle": [1, 1, 1],
            }
        )
        curves = top_k_curves(data)
        for (source, by), group in curves.groupby(["scores", "by"]):
            rates = group.set_index("k").recovery
            self.assertTrue(rates.is_monotonic_increasing)
            expected = rank_metrics(data[source], data.gene, by)
            for k in TOP_K:
                self.assertAlmostEqual(rates[k], expected[f"top{k}"])
