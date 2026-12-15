from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path

MODULE_PATH = Path(__file__).resolve().parents[1] / "validation" / "qsyq_pathway_annotation.py"
SPEC = importlib.util.spec_from_file_location("qsyq_pathway_test", MODULE_PATH)
if SPEC is None or SPEC.loader is None:
    raise ImportError(MODULE_PATH)
ANNOTATION = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ANNOTATION)


class QsyqPathwayAnnotationTest(unittest.TestCase):
    def test_known_and_exploratory_mechanisms_are_separate(self) -> None:
        self.assertIn(
            "il6_signaling",
            ANNOTATION.classify_literature_mechanisms("IL-6 JAK STAT3 signaling"),
        )
        self.assertIn(
            "oncostatin_m_jak_stat",
            ANNOTATION.classify_exploratory_mechanisms("Oncostatin M signaling"),
        )
        self.assertIn(
            "interferon_stat1",
            ANNOTATION.classify_exploratory_mechanisms("Interferon gamma response"),
        )
        self.assertIn(
            "age_rage",
            ANNOTATION.classify_exploratory_mechanisms("AGE RAGE pathway"),
        )
        self.assertEqual(
            ANNOTATION.classify_exploratory_mechanisms("Tryptophan metabolism"), []
        )

    def test_annotation_requires_significance_and_two_overlap_genes(self) -> None:
        self.assertEqual(
            ANNOTATION.pathway_annotation_class("HALLMARK_GLYCOLYSIS", 0.01, 1),
            "none",
        )
        self.assertEqual(
            ANNOTATION.pathway_annotation_class("IL-6 signaling", 0.01, 2),
            "literature",
        )
        self.assertEqual(
            ANNOTATION.pathway_annotation_class("Oncostatin M signaling", 0.01, 3),
            "exploratory",
        )


if __name__ == "__main__":
    unittest.main()
