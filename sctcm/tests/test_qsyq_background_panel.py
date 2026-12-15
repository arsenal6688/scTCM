from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path


MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "validation"
    / "formula_benchmark_panel.py"
)
SPEC = importlib.util.spec_from_file_location("formula_benchmark_panel_test", MODULE_PATH)
if SPEC is None or SPEC.loader is None:
    raise ImportError(MODULE_PATH)
PANEL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PANEL)


class QsyqBackgroundPanelTest(unittest.TestCase):
    def test_committed_mixed_screen_is_complete_and_oral(self) -> None:
        rows = PANEL.load_qsyq_distant_screen()
        self.assertEqual(len(rows), 49)
        self.assertEqual(len(rows) + 1, 50)
        self.assertEqual(
            {
                category: sum(row["category"] == category for row in rows)
                for category in PANEL.SCREEN_BACKGROUND_CATEGORIES
            },
            PANEL.EXPECTED_SCREEN_CATEGORY_COUNTS,
        )
        self.assertTrue(
            all(
                len(row["herbs"]) == 4 and not row["qsyq_overlap_herbs"]
                for row in rows
                if row["category"] == "zero_overlap_background"
            )
        )

    def test_panel_contains_qsyq_once_and_deduplicates_herbs(self) -> None:
        panel = PANEL.build_distant_screen_panel_for_context(
            validation="qsyq_hfref_primary_macrophage",
            dataset="major",
            target_source="qsyq_local_ingredient_target",
        )
        self.assertEqual(len(panel), 50)
        self.assertEqual(panel[0]["formula_id"], "qsyq_local")
        herbs = PANEL.required_herbs(panel)
        self.assertEqual(len(herbs), len({PANEL.canonical_text(x) for x in herbs}))


if __name__ == "__main__":
    unittest.main()
