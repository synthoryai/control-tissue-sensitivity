import unittest
import study


class ControlTissueTest(unittest.TestCase):
    def test_margins_use_distinct_rules(self):
        self.assertEqual(study.classify_liver(.35, .03, .7, .35), "higher")
        self.assertEqual(study.classify_liver(-.35, -.7, -.03, .35), "lower")
        self.assertEqual(study.classify_liver(-.36, -.7, .01, .35), "unresolved")
        self.assertEqual(study.classify_liver(.2, -.35, .35, .35), "stable")
        self.assertEqual(study.classify_skin(.5, .7), "unresolved")
        self.assertEqual(study.classify_skin(.50001, .7), "healthy_larger")
        self.assertEqual(study.classify_skin(-.8, -.52), "uninvolved_larger")
        self.assertEqual(study.classify_skin(-.5, .5), "similar")

    def test_only_resolved_labels_enter_denominator(self):
        results = {g: {"labels": {"0.35": label}} for g, label in zip("AB", ("lower", "unresolved"))}
        calls = {g: {"synthory": "abstain", "checklist": "lower"} for g in "AB"}
        summary = study.liver_scores(results, calls, "0.35")
        self.assertEqual(summary["decisive"], 1)
        self.assertEqual(summary["methods"]["checklist"]["called_all_panel"], 2)
        self.assertEqual(summary["methods"]["synthory"]["abstain"], 1)
        self.assertEqual(summary["checklist_only_correct"], 1)

    def test_repeated_sample_is_rejected(self):
        rows = [["!Sample_title", "a", "a"], ["!Sample_geo_accession", "x", "y"],
                ["!series_matrix_table_begin"]]
        with self.assertRaises(ValueError):
            study.metadata(iter(rows), "GPL14951", "liver", 2)

    def test_skin_panel_direction(self):
        self.assertEqual(len(set(study.UP+study.DOWN)), 19)
        self.assertIn("BTC", study.DOWN)
        self.assertIn("S100A9", study.UP)
