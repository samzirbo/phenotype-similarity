import unittest

import pandas as pd

from src.evaluation import TOP_K, rank_metrics
from src.rank_reports import frequency_report, gene_report, threshold_report, top_k_curves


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


class GeneReportTest(unittest.TestCase):
    def test_hit_contribution_and_exclusion(self):
        data = pd.DataFrame(
            {
                "gene": ["A", "A", "B", "C"],
                "model": [1, 15.5, 15, 60],
                "random": [70, 80, 90, 100],
                "oracle": [1, 1, 1, 1],
            },
            index=["p3", "p2", "p4", "p1"],
        )
        report = gene_report(data)
        for source, rows in report.groupby("scores"):
            self.assertAlmostEqual(rows.patient_share.sum(), 1)
            for gene, row in rows.set_index("gene").iterrows():
                same = data.gene == gene
                expected = rank_metrics(data.loc[same, source], data.gene)
                for metric, value in expected.items():
                    self.assertAlmostEqual(row[metric], value)
                for k in TOP_K:
                    hits = data[source] <= k
                    self.assertEqual(row[f"top{k}_hits"], hits[same].sum())
                    self.assertAlmostEqual(row[f"top{k}_excluding_gene"], hits[~same].mean())
        model = report[report.scores == "model"].set_index("gene")
        self.assertEqual(model.loc["B", "top15_hit_share"], 0.5)
        self.assertTrue(report.loc[report.scores == "random", "top15_hit_share"].isna().all())

    def test_only_gene_has_no_exclusion_rate(self):
        data = pd.DataFrame({"gene": ["A"], "model": [1], "random": [1], "oracle": [1]})
        self.assertTrue(gene_report(data).top15_excluding_gene.isna().all())


class ThresholdTest(unittest.TestCase):
    def test_counts_weight_genes_equally_and_keep_boundary(self):
        # Q1=1, Q3=3. The raw fence is 6 and the log fence is 3**2.5.
        genes = [str(i) for i, n in enumerate([1, 1, 1, 2, 2, 3, 3, 6, 16]) for _ in range(n)]
        data = pd.DataFrame({"gene": genes, "model": 16, "random": 7, "oracle": 1})
        data.loc[data.gene == "7", "model"] = 1
        report = threshold_report(data)
        subset = report.query("scores == 'model' and by == 'patient' and multiplier == 1.5")
        raw, log = subset.set_index("scale").loc[["count", "log"]].to_dict("records")
        self.assertEqual(raw["max_patients_per_gene"], "6")
        self.assertEqual(log["max_patients_per_gene"], "15")
        self.assertEqual(raw["excluded_genes"], 1)
        self.assertAlmostEqual(raw["top15"], 6 / 19)
        self.assertAlmostEqual(raw["patient_fraction"], 19 / 35)

    def test_constant_counts_preserve_every_rule_and_full_cohort(self):
        data = pd.DataFrame({"gene": ["A", "B"] * 3, "model": 1, "random": 16, "oracle": 2})
        report = threshold_report(data)
        self.assertEqual(len(report), 9 * 3 * 2)
        self.assertTrue(report.excluded_genes.eq(0).all())
        self.assertTrue(report.patient_fraction.eq(1).all())
