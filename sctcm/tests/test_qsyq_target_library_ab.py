from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd


MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "scripts"
    / "run_qsyq_target_library_ab.py"
)
HAS_SINGLE_CELL_DEPS = importlib.util.find_spec("anndata") is not None
RUNNER = None
if HAS_SINGLE_CELL_DEPS:
    SPEC = importlib.util.spec_from_file_location(
        "qsyq_target_library_ab_test", MODULE_PATH
    )
    if SPEC is None or SPEC.loader is None:
        raise ImportError(MODULE_PATH)
    RUNNER = importlib.util.module_from_spec(SPEC)
    SPEC.loader.exec_module(RUNNER)


@unittest.skipUnless(HAS_SINGLE_CELL_DEPS, "anndata/scanpy dependencies unavailable")
class WholeQsyqSubtypeTest(unittest.TestCase):
    def test_whole_formula_subtype_and_ab_contrasts_are_donor_paired(self) -> None:
        rows = []
        curated_scores = []
        batman_scores = []
        subtype_scores = {
            "Mac-IL1beta": (3.0, 2.0),
            "Mac-LYVE1": (1.0, 1.5),
            "Mac-undefined": (0.5, 1.2),
        }
        for donor_index in range(4):
            donor = f"D{donor_index + 1}"
            condition = "HF" if donor_index >= 2 else "CTRL"
            donor_offset = donor_index * 0.05
            for subtype, (curated, batman) in subtype_scores.items():
                for _ in range(2):
                    rows.append(
                        {
                            "batch": donor,
                            "Group": condition,
                            "celltype_manual": subtype,
                        }
                    )
                    curated_scores.append(curated + donor_offset)
                    batman_scores.append(batman + donor_offset)
        adata = SimpleNamespace(obs=pd.DataFrame(rows))
        score_matrix = np.vstack([curated_scores, batman_scores])
        cfg = {
            "celltype_col": "celltype_manual",
            "donor_col": "batch",
            "group_col": "Group",
            "target_cell_pattern": "Mac-IL1",
            "min_target_cells_per_donor": 2,
        }

        donor_table, summary, subtype_contrasts, ab_contrast = (
            RUNNER.summarize_whole_qsyq_subtypes(
                score_matrix,
                ["qsyq_curated", "qsyq_batman"],
                adata,
                cfg,
                min_donors_per_group=3,
            )
        )

        curated_gold = summary[
            summary["qsyq_target_source"].eq("qsyq_curated")
            & summary["prespecified_gold_subtype"]
        ].iloc[0]
        self.assertEqual(curated_gold["subtype_rank"], 1.0)
        self.assertTrue(
            subtype_contrasts.loc[
                subtype_contrasts["qsyq_target_source"].eq("qsyq_curated"),
                "mean_paired_difference",
            ].gt(0).all()
        )
        self.assertGreater(ab_contrast["mean_paired_difference"].iloc[0], 0)
        self.assertEqual(ab_contrast["n_paired_donors"].iloc[0], 4)
        self.assertEqual(donor_table["donor"].nunique(), 4)


if __name__ == "__main__":
    unittest.main()
