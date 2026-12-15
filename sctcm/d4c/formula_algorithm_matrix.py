# -*- coding: utf-8 -*-
"""Formula-level algorithm matrix for primary scTCM gold-standard tests.

The formula layer is intentionally small and interpretable:

F1. formula_union_target: direct union of all formula herb targets.
F2. dose_weighted_mean: dose/proportion weighted aggregation of HerbScores.
F3. robust_herb: robust top-herb aggregation of HerbScores.
F4. formula_complementarity: HerbScore plus herb-herb mechanism coverage
    complementarity at the cell type/subtype level.

F2-F4 are crossed with each HerbScore method from herb_algorithm_matrix.py.
F1 is a baseline and does not depend on a HerbScore method.
"""
from __future__ import annotations

import contextlib
import io
import math
import pickle
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu

from .herb_algorithm_matrix import (
    METHODS as HERB_METHODS,
    bh_fdr,
    canonical_herb_name,
    flatten_targets,
    load_herb_target_library,
    read_gmt,
    resolve_key,
    top_modules_from_weights,
    unique_valid_genes,
)


FORMULA_ALGORITHMS = [
    "formula_union_target",
    "dose_weighted_mean",
    "robust_herb",
    "formula_complementarity",
]


@dataclass(frozen=True)
class FormulaSpec:
    formula_id: str
    formula_name: str
    target_source: str
    validation: str
    dataset: str
    herb_pkl: str
    herbs: Tuple[str, ...]
    weights: Tuple[float, ...]
    category: str = "target"
    evidence: str = ""

    def normalized_weights(self) -> Dict[str, float]:
        weights = np.asarray(self.weights, dtype=float)
        if weights.size != len(self.herbs) or not np.isfinite(weights).all() or weights.sum() <= 0:
            weights = np.ones(len(self.herbs), dtype=float)
        weights = weights / weights.sum()
        return {herb: float(weight) for herb, weight in zip(self.herbs, weights)}


def canonical_formula_name(value: object) -> str:
    return re.sub(r"[^A-Z0-9]+", "", str(value).upper())


def load_pickle(path: Union[str, Path]):
    with Path(path).open("rb") as handle:
        return pickle.load(handle)


def safe_read_csv(path: Union[str, Path]) -> pd.DataFrame:
    p = Path(path)
    if not p.exists():
        print(f"[WARN] Missing table and skipped: {p}")
        return pd.DataFrame()
    return pd.read_csv(p)


def load_formula_target_genes(formula: FormulaSpec) -> Tuple[List[str], Dict[str, int], List[str]]:
    """Load all targets for one formula and report matched/missing herbs."""
    herb_obj = load_herb_target_library(formula.herb_pkl)
    genes: List[str] = []
    per_herb_counts: Dict[str, int] = {}
    missing: List[str] = []
    for herb in formula.herbs:
        key = resolve_key(herb_obj, herb)
        if key is None:
            missing.append(herb)
            per_herb_counts[herb] = 0
            continue
        targets = flatten_targets(herb_obj[key])
        per_herb_counts[herb] = len(set(targets))
        genes.extend(targets)
    return sorted(set(genes)), per_herb_counts, missing


def summarize_vector_by_cell_group(
    adata,
    scores: np.ndarray,
    celltype_col: str,
    group_col: Optional[str],
    case_label: str,
    ctrl_label: str,
) -> pd.DataFrame:
    labels = adata.obs[celltype_col].astype(str)
    groups = adata.obs[group_col].astype(str) if group_col and group_col in adata.obs.columns else None
    rows: List[Dict[str, object]] = []
    for cell_group in labels.dropna().unique():
        mask = (labels == cell_group).to_numpy()
        score = float(np.nanmean(scores[mask])) if mask.sum() else math.nan
        case_mean = math.nan
        ctrl_mean = math.nan
        pval = math.nan
        if groups is not None:
            case_mask = mask & (groups == case_label).to_numpy()
            ctrl_mask = mask & (groups == ctrl_label).to_numpy()
            if case_mask.sum() > 0:
                case_mean = float(np.nanmean(scores[case_mask]))
            if ctrl_mask.sum() > 0:
                ctrl_mean = float(np.nanmean(scores[ctrl_mask]))
            if case_mask.sum() > 0 and ctrl_mask.sum() > 0:
                try:
                    pval = float(mannwhitneyu(scores[case_mask], scores[ctrl_mask], alternative="greater").pvalue)
                except ValueError:
                    pval = math.nan
        rows.append(
            {
                "cell_group": cell_group,
                "score": score,
                "case_mean": case_mean,
                "ctrl_mean": ctrl_mean,
                "case_minus_ctrl": (
                    case_mean - ctrl_mean if np.isfinite(case_mean) and np.isfinite(ctrl_mean) else math.nan
                ),
                "pval": pval,
            }
        )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["fdr"] = bh_fdr(out["pval"])
    return out


def compute_or_load_union_score_table(
    formula: FormulaSpec,
    adata_path: str,
    celltype_col: str,
    group_col: Optional[str],
    case_label: str,
    ctrl_label: str,
    cache_dir: Union[str, Path],
    quiet_score_genes: bool = True,
) -> pd.DataFrame:
    """Compute/cache F1 formula union-target scores for all cell groups."""
    cache_path = (
        Path(cache_dir)
        / "formula_union_cache"
        / formula.validation
        / formula.dataset
        / formula.target_source
        / f"{formula.formula_id}_union_target_scores.csv"
    )
    if cache_path.exists():
        return pd.read_csv(cache_path)

    genes, per_herb_counts, missing = load_formula_target_genes(formula)
    adata = sc.read_h5ad(adata_path)
    valid = unique_valid_genes(genes, adata.var_names)
    if not valid:
        print(
            f"[WARN] No valid target genes for formula {formula.formula_id} "
            f"in {adata_path}; skipped formula_union_target for this formula."
        )
        return pd.DataFrame()
    tmp = "_sctcm_formula_union_score"
    if quiet_score_genes:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            sc.tl.score_genes(adata, valid, score_name=tmp, copy=False)
    else:
        sc.tl.score_genes(adata, valid, score_name=tmp, copy=False)
    scores = adata.obs[tmp].to_numpy(dtype=float)
    table = summarize_vector_by_cell_group(adata, scores, celltype_col, group_col, case_label, ctrl_label)
    table.insert(0, "formula", formula.formula_name)
    table.insert(0, "formula_id", formula.formula_id)
    table["formula_category"] = formula.category
    table["validation"] = formula.validation
    table["dataset"] = formula.dataset
    table["target_source"] = formula.target_source
    table["herb_algorithm"] = "formula_union_target"
    table["formula_algorithm"] = "formula_union_target"
    table["n_formula_herbs"] = len(formula.herbs)
    table["n_matched_herbs"] = len(formula.herbs) - len(missing)
    table["missing_herbs"] = ";".join(missing)
    table["n_formula_targets"] = len(valid)
    table["per_herb_target_counts"] = ";".join(f"{k}:{v}" for k, v in per_herb_counts.items())
    table["top_modules"] = ""
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(cache_path, index=False)
    return table


def prepare_herb_result_for_formula(herb_result: pd.DataFrame, formula: FormulaSpec) -> pd.DataFrame:
    required = {"herb", "method", "cell_group", "score"}
    missing = sorted(required - set(herb_result.columns))
    if missing:
        raise ValueError(f"Herb result table missing columns: {missing}")
    weights = formula.normalized_weights()
    by_key = {canonical_herb_name(herb): herb for herb in herb_result["herb"].dropna().astype(str).unique()}
    rows = []
    missing_herbs = []
    for herb in formula.herbs:
        hit = by_key.get(canonical_herb_name(herb))
        if hit is None:
            missing_herbs.append(herb)
            continue
        sub = herb_result[herb_result["herb"].astype(str) == hit].copy()
        sub["formula_herb_name"] = herb
        sub["formula_herb_weight"] = weights.get(herb, 0.0)
        rows.append(sub)
    if not rows:
        print(f"[WARN] No formula herbs found in herb result: {formula.formula_id}")
        return pd.DataFrame()
    out = pd.concat(rows, ignore_index=True)
    out.attrs["missing_herbs"] = missing_herbs
    return out


def _weighted_mean(values: pd.Series, weights: pd.Series) -> float:
    vals = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    w = pd.to_numeric(weights, errors="coerce").to_numpy(dtype=float)
    ok = np.isfinite(vals) & np.isfinite(w) & (w >= 0)
    if ok.sum() == 0:
        return math.nan
    if w[ok].sum() <= 0:
        w[ok] = 1.0
    return float(np.average(vals[ok], weights=w[ok]))


def _robust_top_weighted(values: pd.Series, weights: pd.Series, top_fraction: float = 0.5) -> float:
    df = pd.DataFrame({"value": pd.to_numeric(values, errors="coerce"), "weight": pd.to_numeric(weights, errors="coerce")})
    df = df[np.isfinite(df["value"])].copy()
    if df.empty:
        return math.nan
    k = max(1, int(math.ceil(len(df) * float(top_fraction))))
    df = df.sort_values("value", ascending=False).head(k)
    return _weighted_mean(df["value"], df["weight"])


def parse_module_weight_text(value: object) -> Dict[str, float]:
    out: Dict[str, float] = {}
    for part in str(value or "").split(";"):
        if ":" not in part:
            continue
        name, weight = part.rsplit(":", 1)
        name = name.strip()
        try:
            score = float(weight)
        except ValueError:
            continue
        if name:
            out[name] = max(out.get(name, 0.0), score)
    return out


def formula_complementarity_score(group: pd.DataFrame) -> Tuple[float, str]:
    if len(group) < 2:
        return float(group["score"].mean()) if not group.empty else math.nan, ""
    scores = pd.to_numeric(group["score"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    weights = pd.to_numeric(group["formula_herb_weight"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    module_maps = [parse_module_weight_text(x) for x in group.get("top_modules", pd.Series([""] * len(group)))]
    pair_terms: List[float] = []
    module_terms: Dict[str, float] = {}
    for i in range(len(group)):
        mods_i = set(module_maps[i])
        if scores[i] <= 0:
            continue
        for j in range(i + 1, len(group)):
            mods_j = set(module_maps[j])
            if scores[j] <= 0:
                continue
            shared = mods_i & mods_j
            complementary = (mods_i | mods_j) - shared
            if not complementary:
                continue
            coactivity = math.sqrt(max(scores[i], 0.0) * max(scores[j], 0.0))
            pair_weight = math.sqrt(max(weights[i], 0.0) * max(weights[j], 0.0))
            module_bonus = len(complementary) / max(len(mods_i | mods_j), 1)
            term = coactivity * pair_weight * module_bonus
            pair_terms.append(term)
            for module in complementary:
                module_terms[module] = module_terms.get(module, 0.0) + term
    base = _weighted_mean(group["score"], group["formula_herb_weight"])
    comp = float(np.mean(pair_terms)) if pair_terms else 0.0
    return base + comp, top_modules_from_weights(module_terms)


def aggregate_formula_from_herb_scores(
    formula: FormulaSpec,
    herb_result: pd.DataFrame,
    robust_top_fraction: float = 0.5,
    require_complete_herbs: bool = False,
) -> pd.DataFrame:
    prepared = prepare_herb_result_for_formula(herb_result, formula)
    if prepared.empty:
        return pd.DataFrame()
    missing_herbs = prepared.attrs.get("missing_herbs", [])
    if require_complete_herbs and missing_herbs:
        raise ValueError(
            f"Formula {formula.formula_id} is missing HerbScore rows for: "
            + ", ".join(missing_herbs)
        )
    rows: List[Dict[str, object]] = []
    group_cols = ["method", "cell_group"]
    for (herb_method, cell_group), group in prepared.groupby(group_cols, sort=True):
        if "score_status" in group:
            scorable_mask = group["score_status"].astype(str).eq("ok")
            scorable_herbs = group.loc[scorable_mask, "formula_herb_name"].nunique()
            unscorable_herbs = sorted(
                group.loc[~scorable_mask, "formula_herb_name"].dropna().astype(str).unique()
            )
        else:
            scorable_herbs = group["formula_herb_name"].nunique()
            unscorable_herbs = []
        for formula_algorithm in ["dose_weighted_mean", "robust_herb", "formula_complementarity"]:
            if formula_algorithm == "dose_weighted_mean":
                score = _weighted_mean(group["score"], group["formula_herb_weight"])
                top_modules = ";".join(group.get("top_modules", pd.Series(dtype=str)).dropna().astype(str).head(5))
            elif formula_algorithm == "robust_herb":
                score = _robust_top_weighted(group["score"], group["formula_herb_weight"], robust_top_fraction)
                top_modules = ";".join(
                    group.sort_values("score", ascending=False).get("top_modules", pd.Series(dtype=str)).dropna().astype(str).head(3)
                )
            else:
                score, top_modules = formula_complementarity_score(group)

            case_mean = _weighted_mean(group["case_mean"], group["formula_herb_weight"]) if "case_mean" in group else math.nan
            ctrl_mean = _weighted_mean(group["ctrl_mean"], group["formula_herb_weight"]) if "ctrl_mean" in group else math.nan
            fdr = float(pd.to_numeric(group.get("fdr", pd.Series(dtype=float)), errors="coerce").min()) if "fdr" in group else math.nan
            rows.append(
                {
                    "formula_id": formula.formula_id,
                    "formula": formula.formula_name,
                    "formula_category": formula.category,
                    "validation": formula.validation,
                    "dataset": formula.dataset,
                    "target_source": formula.target_source,
                    "herb_algorithm": herb_method,
                    "formula_algorithm": formula_algorithm,
                    "cell_group": cell_group,
                    "score": score,
                    "case_mean": case_mean,
                    "ctrl_mean": ctrl_mean,
                    "case_minus_ctrl": (
                        case_mean - ctrl_mean if np.isfinite(case_mean) and np.isfinite(ctrl_mean) else math.nan
                    ),
                    "pval": math.nan,
                    "fdr": fdr,
                    "n_formula_herbs": len(formula.herbs),
                    "n_matched_herbs": prepared["formula_herb_name"].nunique(),
                    "missing_herbs": ";".join(missing_herbs),
                    "n_scorable_herbs": scorable_herbs,
                    "unscorable_herbs": ";".join(unscorable_herbs),
                    "n_formula_targets": math.nan,
                    "per_herb_target_counts": "",
                    "top_modules": top_modules,
                }
            )
    return pd.DataFrame(rows)


def rank_formula_results(results: pd.DataFrame) -> pd.DataFrame:
    if results.empty:
        return results
    out = results.copy()
    panel_cols = ["validation", "dataset", "target_source", "herb_algorithm", "formula_algorithm", "cell_group"]
    out["formula_rank_in_panel"] = out.groupby(
        panel_cols
    )["score"].rank(ascending=False, method="min")
    out["n_formulas_in_panel"] = out.groupby(
        panel_cols
    )["formula_id"].transform("nunique")
    out["formula_percentile_in_panel"] = 1.0 - (
        (out["formula_rank_in_panel"] - 1) / out["n_formulas_in_panel"].clip(lower=1)
    )
    out["rank_normalized_tcm_activity_score"] = out["formula_percentile_in_panel"]
    out["formula_score_mean_in_panel"] = out.groupby(panel_cols)["score"].transform("mean")
    out["formula_score_sd_in_panel"] = out.groupby(panel_cols)["score"].transform(lambda s: s.std(ddof=0))
    out["formula_z_score"] = np.where(
        out["formula_score_sd_in_panel"] > 0,
        (out["score"] - out["formula_score_mean_in_panel"]) / out["formula_score_sd_in_panel"],
        0.0,
    )
    out["gold_cell_rank_within_formula"] = out.groupby(
        ["validation", "dataset", "target_source", "herb_algorithm", "formula_algorithm", "formula_id"]
    )["score"].rank(ascending=False, method="min")
    return out


def run_formula_algorithm_matrix(
    formulas: Sequence[FormulaSpec],
    herb_result_paths: Mapping[Tuple[str, str, str], str],
    adata_configs: Mapping[str, Mapping[str, str]],
    output_dir: str,
    cache_dir: Optional[str] = None,
    robust_top_fraction: float = 0.5,
    quiet_score_genes: bool = True,
    skip_union_target: bool = False,
    require_complete_herbs: bool = False,
) -> pd.DataFrame:
    """Run formula matrix from cached HerbScore CSVs plus optional F1 baseline."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_root = Path(cache_dir) if cache_dir else out_dir
    all_rows: List[pd.DataFrame] = []

    for formula in formulas:
        herb_key = (formula.validation, formula.dataset, formula.target_source)
        herb_path = herb_result_paths.get(herb_key)
        herb_result = safe_read_csv(herb_path) if herb_path else pd.DataFrame()
        if herb_result.empty:
            print(f"[WARN] HerbScore table unavailable for {formula.formula_id}: {herb_key}")
        else:
            agg = aggregate_formula_from_herb_scores(
                formula,
                herb_result,
                robust_top_fraction=robust_top_fraction,
                require_complete_herbs=require_complete_herbs,
            )
            if not agg.empty:
                all_rows.append(agg)

        if not skip_union_target:
            cfg = adata_configs.get(formula.dataset)
            if not cfg:
                print(f"[WARN] Missing AnnData config for union-target baseline: {formula.dataset}")
            else:
                union = compute_or_load_union_score_table(
                    formula=formula,
                    adata_path=cfg["adata_path"],
                    celltype_col=cfg["celltype_col"],
                    group_col=cfg.get("group_col"),
                    case_label=cfg["case_label"],
                    ctrl_label=cfg["ctrl_label"],
                    cache_dir=cache_root,
                    quiet_score_genes=quiet_score_genes,
                )
                if not union.empty:
                    all_rows.append(union)

    if not all_rows:
        print("[WARN] No formula algorithm rows generated.")
        return pd.DataFrame()
    result = rank_formula_results(pd.concat(all_rows, ignore_index=True))
    result = result.sort_values(
        ["validation", "dataset", "target_source", "formula_algorithm", "herb_algorithm", "cell_group", "formula_rank_in_panel"]
    )
    result.to_csv(out_dir / "formula_algorithm_matrix_results.csv", index=False)

    print("\n=== Formula algorithm matrix summary ===")
    print(f"Formulas evaluated: {result['formula_id'].nunique()}")
    print(f"Validations: {', '.join(sorted(result['validation'].dropna().astype(str).unique()))}")
    print(f"Formula algorithms: {', '.join(FORMULA_ALGORITHMS)}")
    print(f"Rows: {len(result)}")
    print(f"[DONE] Saved: {out_dir / 'formula_algorithm_matrix_results.csv'}")
    return result
