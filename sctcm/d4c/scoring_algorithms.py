# -*- coding: utf-8 -*-
"""Shared TCMscore algorithms.

The default formula-level path follows the fixed gold-standard benchmark:
multi-ingredient consensus HerbScore followed by dose-weighted formula
aggregation. The older union-target path is kept as an explicit baseline.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Callable, Dict, Iterable, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


ScoreFunc = Callable[[object, Sequence[str]], np.ndarray]


def canonical_name(value: object) -> str:
    return re.sub(r"[^A-Z0-9]+", "", str(value).upper())


def unique_valid_genes(genes: Iterable[object], var_names: Iterable[object]) -> list:
    var = set(map(str, var_names))
    seen = set()
    out = []
    for gene in genes:
        g = str(gene).strip()
        if g and g in var and g not in seen:
            seen.add(g)
            out.append(g)
    return out


def flatten_targets(ingredient_dict: Mapping[object, Sequence[object]]) -> list:
    genes = []
    for targets in ingredient_dict.values():
        if isinstance(targets, (list, tuple, set)):
            genes.extend([str(g).strip() for g in targets if str(g).strip()])
    return genes


def consensus_scores(score_mat: np.ndarray, active_threshold: float = 0.0) -> np.ndarray:
    if score_mat.shape[1] == 0:
        return np.zeros(score_mat.shape[0], dtype=float)
    active_fraction = (score_mat > float(active_threshold)).mean(axis=1)
    positive_mean = np.maximum(score_mat, 0.0).mean(axis=1)
    return positive_mean * active_fraction


def consensus_herb_score(
    adata,
    ingredient_dict: Mapping[object, Sequence[object]],
    score_func: ScoreFunc,
    active_threshold: float = 0.0,
) -> Tuple[np.ndarray, int, int]:
    """Return consensus HerbScore, unique valid target count, valid ingredient count."""
    score_cols = []
    all_valid = []
    for targets in ingredient_dict.values():
        valid = unique_valid_genes(targets, adata.var.index)
        if not valid:
            continue
        score_cols.append(score_func(adata, valid))
        all_valid.extend(valid)
    if not score_cols:
        return np.zeros(adata.n_obs, dtype=float), 0, 0
    score_mat = np.vstack(score_cols).T
    return consensus_scores(score_mat, active_threshold), len(set(all_valid)), len(score_cols)


def formula_union_score(
    adata,
    formula_data: Mapping[object, Mapping[object, Sequence[object]]],
    score_func: ScoreFunc,
) -> Tuple[np.ndarray, int]:
    all_targets = []
    for ingredient_dict in formula_data.values():
        all_targets.extend(flatten_targets(ingredient_dict))
    valid = unique_valid_genes(all_targets, adata.var.index)
    if not valid:
        return np.zeros(adata.n_obs, dtype=float), 0
    return score_func(adata, valid), len(valid)


def dose_weighted_formula_score(
    herb_scores: Mapping[str, np.ndarray],
    herb_weights: Mapping[str, float],
    n_obs: int,
) -> Tuple[np.ndarray, float]:
    if not herb_scores:
        return np.zeros(n_obs, dtype=float), 0.0
    names = list(herb_scores.keys())
    weights = np.asarray([float(herb_weights.get(name, 1.0)) for name in names], dtype=float)
    ok = np.isfinite(weights) & (weights >= 0)
    if ok.sum() == 0 or weights[ok].sum() <= 0:
        weights = np.ones(len(names), dtype=float)
    else:
        weights = np.where(ok, weights, 0.0)
    total = float(weights.sum())
    norm = weights / total if total > 0 else np.ones(len(names), dtype=float) / len(names)
    mat = np.vstack([herb_scores[name] for name in names])
    return np.average(mat, axis=0, weights=norm), total


def load_formula_weight_lookup(formula_config_txt: Optional[str]) -> Dict[Tuple[str, str], float]:
    """Load formula/herb weights.

    Supported layouts:
    - Formula_name, Herb_name, JunChen_weight, Clinical_ratio
    - Formula_name, Herb_name, dose_g or Dose_g or dose
    - Formula_name, Herb_name, Weight
    Missing files or columns fall back to equal weights in callers.
    """
    if not formula_config_txt:
        return {}
    path = Path(formula_config_txt)
    if not path.exists():
        print(f"[WARN] Formula weight config not found, using equal herb weights: {path}")
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str)
    if not {"Formula_name", "Herb_name"}.issubset(df.columns):
        print("[WARN] Formula weight config lacks Formula_name/Herb_name; using equal herb weights.")
        return {}

    weight_col = None
    for candidate in ["dose_g", "Dose_g", "dose", "Dose", "Weight", "weight"]:
        if candidate in df.columns:
            weight_col = candidate
            break

    lookup: Dict[Tuple[str, str], float] = {}
    for _, row in df.iterrows():
        formula = canonical_name(row.get("Formula_name", ""))
        herb = canonical_name(row.get("Herb_name", ""))
        if not formula or not herb:
            continue
        if weight_col:
            weight = pd.to_numeric(row.get(weight_col), errors="coerce")
        elif {"JunChen_weight", "Clinical_ratio"}.issubset(df.columns):
            jc = pd.to_numeric(row.get("JunChen_weight"), errors="coerce")
            ratio = pd.to_numeric(row.get("Clinical_ratio"), errors="coerce")
            weight = jc * ratio
        else:
            weight = 1.0
        if pd.isna(weight) or float(weight) < 0:
            weight = 1.0
        lookup[(formula, herb)] = float(weight)
    return lookup


def herb_weight_for_formula(
    weight_lookup: Mapping[Tuple[str, str], float],
    formula_name: object,
    herb_name: object,
    default: float = 1.0,
) -> float:
    return float(weight_lookup.get((canonical_name(formula_name), canonical_name(herb_name)), default))
