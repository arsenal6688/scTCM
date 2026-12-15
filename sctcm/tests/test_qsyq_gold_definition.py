from __future__ import annotations

import csv
import importlib.util
import unittest
from pathlib import Path


VALIDATION_ROOT = Path(__file__).resolve().parents[1] / "validation"
MODULE_PATH = VALIDATION_ROOT / "qsyq_hfref_goldstandard.py"
SPEC = importlib.util.spec_from_file_location("qsyq_gold_definition_test", MODULE_PATH)
if SPEC is None or SPEC.loader is None:
    raise ImportError(MODULE_PATH)
GOLD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GOLD)


class QsyqGoldDefinitionTest(unittest.TestCase):
    def test_primary_cells_are_fixed_and_direction_is_exploratory(self) -> None:
        axes = GOLD.QSYQ_HFREF_PRIMARY_GOLDSTANDARD
        self.assertEqual(len(axes), 2)
        self.assertEqual(axes[0]["expected_cell_regex"], "^Macrophage$")
        self.assertIn("Mac-IL1", axes[1]["expected_cell_regex"])
        for axis in axes:
            self.assertEqual(axis["direction_role"], "exploratory_not_used_for_method_selection")
            self.assertIn("41548375", axis["references"])

    def test_five_primary_retrieval_tasks_use_direct_qsyq_evidence(self) -> None:
        pathway_axes = GOLD.QSYQ_HFREF_RETRIEVAL_PATHWAY_GOLDS
        self.assertEqual(len(pathway_axes), 3)
        self.assertEqual(
            {axis["axis"] for axis in pathway_axes},
            {
                "macrophage_pkm2_stat3",
                "macrophage_glycolysis",
                "mac_il1_il6_il1b_tnf",
            },
        )
        for axis in pathway_axes:
            self.assertEqual(axis["selection_role"], "primary")
            self.assertIn("41548375", axis["references"])
            self.assertNotIn("41147270", axis["references"])

    def test_polarization_is_supporting_only(self) -> None:
        evidence = GOLD.QSYQ_SUPPORTING_EVIDENCE
        self.assertEqual(len(evidence), 1)
        self.assertEqual(evidence[0]["axis"], "macrophage_polarization")
        self.assertEqual(evidence[0]["selection_role"], "supporting_not_used_for_method_selection")
        self.assertIn("41147270", evidence[0]["references"])

    def test_evidence_audit_contains_all_primary_gold_rows(self) -> None:
        path = VALIDATION_ROOT / "qsyq_primary_gold_evidence.csv"
        with path.open("r", encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        primary_ids = {row["gold_id"] for row in rows if row["role"] == "primary"}
        self.assertEqual(
            primary_ids,
            {
                "primary_cell_macrophage",
                "primary_subtype_mac_il1beta",
                "primary_mechanism_pkm2_stat3",
                "primary_pathway_glycolysis",
                "primary_inflammatory_axis",
            },
        )


if __name__ == "__main__":
    unittest.main()

