# -*- coding: utf-8 -*-
"""Focused scoring and inference helpers for the QSYQ Consensus workflow."""
from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Dict, Mapping, Sequence, Tuple

import numpy as np
import pandas as pd


def consensus_components(
    score_mat: np.ndarray,
    active_threshold: float = 0.0,
) -> Dict[str, np.ndarray]:
    """Return positive mean, active fraction and their Consensus product."""
    scores = np.asarray(score_mat, dtype=float)
    if scores.ndim != 2:
        raise ValueError("score_mat must be a two-dimensional cell-by-ingredient matrix")
    if scores.shape[1] == 0:
        zeros = np.zeros(scores.shape[0], dtype=float)
        return {
            "positive_mean": zeros.copy(),
            "active_fraction": zeros.copy(),
            "consensus": zeros.copy(),
        }
    positive_mean = np.maximum(scores, 0.0).mean(axis=1)
    active_fraction = (scores > float(active_threshold)).mean(axis=1)
    return {
        "positive_mean": positive_mean,
        "active_fraction": active_fraction,
        "consensus": positive_mean * active_fraction,
    }


def dose_weighted_formula_vector(
    herb_scores: Mapping[str, np.ndarray],
    herbs: Sequence[str],
    weights: Sequence[float],
    n_cells: int,
) -> np.ndarray:
    """Aggregate complete HerbScore vectors while retaining zero-score herbs."""
    if len(herbs) != len(weights):
        raise ValueError("herbs and weights must have the same length")
    missing = [herb for herb in herbs if herb not in herb_scores]
    if missing:
        raise ValueError("Missing HerbScore vectors: " + ", ".join(missing))
    formula_weights = np.asarray(weights, dtype=float)
    if (
        formula_weights.size == 0
        or not np.isfinite(formula_weights).all()
        or (formula_weights < 0).any()
        or formula_weights.sum() <= 0
    ):
        raise ValueError(
            "formula weights must be finite, non-negative and sum to more than zero"
        )
    matrix = np.vstack(
        [np.asarray(herb_scores[herb], dtype=float) for herb in herbs]
    )
    if matrix.shape != (len(herbs), int(n_cells)):
        raise ValueError("HerbScore vector lengths do not match n_cells")
    return np.average(matrix, axis=0, weights=formula_weights)


def rank_target_against_backgrounds(
    formula_ids: Sequence[str],
    formula_scores: Sequence[float],
    target_formula_id: str,
) -> Dict[str, float | bool]:
    """Rank one target against fixed backgrounds using average ranks for ties."""
    ids = np.asarray(formula_ids, dtype=str)
    scores = np.asarray(formula_scores, dtype=float)
    if ids.ndim != 1 or scores.ndim != 1 or ids.shape != scores.shape:
        raise ValueError("formula_ids and formula_scores must be aligned vectors")
    hits = np.flatnonzero(ids == str(target_formula_id))
    if hits.size != 1:
        raise ValueError(
            f"Expected one target formula {target_formula_id!r}; found {hits.size}"
        )
    if not np.isfinite(scores).all():
        raise ValueError("All panel scores must be finite")
    target_score = float(scores[hits[0]])
    background = scores[ids != str(target_formula_id)]
    if background.size == 0:
        raise ValueError("At least one background formula is required")

    ranks = pd.Series(scores).rank(ascending=False, method="average").to_numpy()
    rank = float(ranks[hits[0]])
    n_panel = int(scores.size)
    background_mean = float(np.mean(background))
    background_sd = (
        float(np.std(background, ddof=1)) if background.size > 1 else 0.0
    )
    empirical_percentile = (
        float(np.sum(background < target_score))
        + 0.5 * float(np.sum(background == target_score))
    ) / float(background.size)
    return {
        "target_score": target_score,
        "target_rank": rank,
        "n_formulas": n_panel,
        "n_backgrounds": int(background.size),
        "n_tied_at_target_score": int(np.sum(scores == target_score)),
        "unique_top1": bool(target_score > float(np.max(background))),
        "empirical_percentile": empirical_percentile,
        "rank_normalized_tcm_activity_score": 1.0
        - ((rank - 1.0) / max(n_panel - 1, 1)),
        "background_mean": background_mean,
        "background_sd": background_sd,
        "background_z_score": (
            (target_score - background_mean) / background_sd
            if background_sd > 0
            else 0.0
        ),
    }


def donor_equal_formula_scores(
    score_matrix: np.ndarray,
    formula_ids: Sequence[str],
    donors: Sequence[object],
    target_mask: Sequence[bool],
    min_cells_per_donor: int = 10,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Average cells within donor, then weight every eligible donor equally."""
    matrix = np.asarray(score_matrix, dtype=float)
    ids = np.asarray(formula_ids, dtype=str)
    donor_values = np.asarray(donors).astype(str)
    focus = np.asarray(target_mask, dtype=bool)
    if matrix.ndim != 2 or matrix.shape[0] != ids.size:
        raise ValueError("score_matrix must be formula-by-cell")
    if matrix.shape[1] != donor_values.size or donor_values.size != focus.size:
        raise ValueError("Cell annotations must match the score-matrix cell axis")
    if min_cells_per_donor < 1:
        raise ValueError("min_cells_per_donor must be positive")

    donor_rows = []
    for donor in sorted(np.unique(donor_values[focus])):
        mask = focus & (donor_values == donor)
        n_cells = int(mask.sum())
        if n_cells < int(min_cells_per_donor):
            continue
        values = np.mean(matrix[:, mask], axis=1)
        donor_rows.extend(
            {
                "donor": donor,
                "formula_id": formula_id,
                "donor_mean_score": float(value),
                "n_target_cells": n_cells,
            }
            for formula_id, value in zip(ids, values)
        )
    donor_table = pd.DataFrame(donor_rows)
    if donor_table.empty:
        raise ValueError("No donors met the minimum target-cell requirement")
    summary = (
        donor_table.groupby("formula_id", observed=True)
        .agg(
            donor_equal_score=("donor_mean_score", "mean"),
            donor_sd=("donor_mean_score", "std"),
            n_donors=("donor", "nunique"),
            total_target_cells=("n_target_cells", "sum"),
        )
        .reset_index()
    )
    summary["donor_sem"] = summary["donor_sd"] / np.sqrt(summary["n_donors"])
    return summary, donor_table


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()
