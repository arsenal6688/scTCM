from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path

import numpy as np


MODULE_PATH = (
    Path(__file__).resolve().parents[1]
    / "validation"
    / "qsyq_consensus_scoring.py"
)
SPEC = importlib.util.spec_from_file_location("qsyq_consensus_scoring_test", MODULE_PATH)
if SPEC is None or SPEC.loader is None:
    raise ImportError(MODULE_PATH)
SCORING = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SCORING)


class QsyqConsensusScoringTest(unittest.TestCase):
    def test_consensus_definition(self) -> None:
        matrix = np.asarray([[2.0, -1.0, 1.0], [-2.0, -1.0, 0.0]])
        result = SCORING.consensus_components(matrix)
        np.testing.assert_allclose(result["positive_mean"], [1.0, 0.0])
        np.testing.assert_allclose(result["active_fraction"], [2.0 / 3.0, 0.0])
        np.testing.assert_allclose(result["consensus"], [2.0 / 3.0, 0.0])

    def test_dose_weighted_formula_keeps_zero_herb_in_denominator(self) -> None:
        result = SCORING.dose_weighted_formula_vector(
            {"A": np.asarray([2.0, 4.0]), "B": np.asarray([0.0, 0.0])},
            ["A", "B"],
            [3.0, 1.0],
            2,
        )
        np.testing.assert_allclose(result, [1.5, 3.0])

    def test_confirmatory_rank_uses_average_ties_and_background_reference(self) -> None:
        tied = SCORING.rank_target_against_backgrounds(
            ["qsyq_curated", "b1", "b2"],
            [2.0, 2.0, 1.0],
            "qsyq_curated",
        )
        self.assertEqual(tied["target_rank"], 1.5)
        self.assertFalse(tied["unique_top1"])
        self.assertEqual(tied["empirical_percentile"], 0.75)

    def test_donor_equal_score_does_not_weight_large_donors_more(self) -> None:
        matrix = np.asarray(
            [
                [4.0, 4.0, 2.0, 6.0, 1.0, 1.0],
                [2.0, 2.0, 2.0, 2.0, 2.0, 2.0],
            ]
        )
        summary, donors = SCORING.donor_equal_formula_scores(
            matrix,
            ["qsyq_curated", "b1"],
            ["D1", "D1", "D1", "D2", "D3", "D3"],
            [True] * 6,
            min_cells_per_donor=2,
        )
        target = summary[summary["formula_id"] == "qsyq_curated"].iloc[0]
        self.assertEqual(target["n_donors"], 2)
        self.assertAlmostEqual(target["donor_equal_score"], 13.0 / 6.0)
        self.assertEqual(donors["donor"].nunique(), 2)


if __name__ == "__main__":
    unittest.main()
