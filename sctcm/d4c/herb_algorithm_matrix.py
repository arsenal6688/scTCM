# -*- coding: utf-8 -*-
"""Herb-level algorithm matrix for scTCM.

This module keeps ingredient scoring drug2cell-like and compares multiple
HerbScore strategies at the cell type/subtype level.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import math
import pickle
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu


METHODS = [
    "union",
    "mean_ingredient",
    "robust_ingredient",
    "module_convergence",
    "module_complementarity",
    "consensus",
    "hybrid",
]


def load_pkl(path):
    with open(path, "rb") as handle:
        return pickle.load(handle)


def canonical_herb_name(name: str) -> str:
    return "".join(ch for ch in str(name).lower() if ch.isalnum())


def normalize_herb_object(obj: Mapping) -> Dict[str, Dict[str, List[str]]]:
    """Normalize herb target libraries to herb -> ingredient -> targets.

    BATMAN-derived libraries usually already use nested ingredient dictionaries.
    QSYQ herb-level files can be herb -> target-list; those are wrapped as one
    pseudo-ingredient so union-style scoring still works, although multi-
    ingredient HerbScore methods should prefer QSYQ ingredient pkl files.
    """
    normalized: Dict[str, Dict[str, List[str]]] = {}
    for herb, value in obj.items():
        herb_name = str(herb).strip()
        if not herb_name:
            continue
        if isinstance(value, Mapping):
            normalized[herb_name] = {
                str(ingredient).strip(): [str(g).strip() for g in targets if str(g).strip()]
                for ingredient, targets in value.items()
                if str(ingredient).strip() and isinstance(targets, (list, tuple, set))
            }
        elif isinstance(value, (list, tuple, set)):
            targets = [str(g).strip() for g in value if str(g).strip()]
            normalized[herb_name] = {f"{herb_name}-union_targets": targets}
    return normalized


def load_herb_target_library(path: str) -> Dict[str, Dict[str, List[str]]]:
    """Load a HerbScore library from a pkl file or a directory of herb pkl files."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(
            f"Herb target library not found: {p}. "
            "Check that the local scTCM data files were uploaded with the scripts."
        )
    if p.is_dir():
        herb_obj: Dict[str, Dict[str, List[str]]] = {}
        for pkl_path in sorted(p.glob("*.pkl")):
            if pkl_path.name.endswith(".bak"):
                continue
            obj = load_pkl(pkl_path)
            if not isinstance(obj, Mapping):
                continue
            herb_name = pkl_path.stem
            herb_obj[herb_name] = {
                str(ingredient).strip(): [str(g).strip() for g in targets if str(g).strip()]
                for ingredient, targets in obj.items()
                if str(ingredient).strip() and isinstance(targets, (list, tuple, set))
            }
        return normalize_herb_object(herb_obj)
    obj = load_pkl(p)
    if not isinstance(obj, Mapping):
        raise TypeError(f"Herb target library must be a mapping or directory of pkl files: {path}")
    return normalize_herb_object(obj)


def merge_herb_target_libraries(
    primary: Mapping[str, Mapping[str, Sequence[str]]],
    override: Optional[Mapping[str, Mapping[str, Sequence[str]]]] = None,
) -> Dict[str, Dict[str, List[str]]]:
    merged = normalize_herb_object(primary)
    if override:
        for herb, ingredient_dict in normalize_herb_object(override).items():
            override_key = canonical_herb_name(herb)
            for existing in list(merged.keys()):
                if canonical_herb_name(existing) == override_key:
                    del merged[existing]
            merged[herb] = ingredient_dict
    return merged


def read_gmt(paths: Optional[Sequence[str]]) -> Dict[str, List[str]]:
    modules: Dict[str, List[str]] = {}
    if not paths:
        return modules
    for path in paths:
        if not path:
            continue
        p = Path(path)
        if not p.exists():
            print(f"[WARN] GMT not found and skipped: {p}")
            continue
        with p.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                name = parts[0].strip()
                genes = sorted({g.strip() for g in parts[2:] if g.strip()})
                if name and genes:
                    modules[name] = genes
    return modules


def bh_fdr(pvals: Iterable[float]) -> np.ndarray:
    p = np.asarray(list(pvals), dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return out
    vals = p[ok]
    order = np.argsort(vals)
    ranked = vals[order]
    n = len(ranked)
    adj = ranked * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0, 1)
    ok_idx = np.where(ok)[0]
    out[ok_idx[order]] = adj
    return out


class GeneScoreCache:
    def __init__(
        self,
        quiet: bool = True,
        use_raw: Optional[bool] = None,
        ctrl_size: int = 50,
        n_bins: int = 25,
        random_state: int = 0,
    ):
        self.cache: Dict[Tuple[str, ...], np.ndarray] = {}
        self.quiet = quiet
        self.use_raw = use_raw
        self.ctrl_size = int(ctrl_size)
        self.n_bins = int(n_bins)
        self.random_state = int(random_state)

    def score(self, adata, genes: Sequence[str]) -> Tuple[np.ndarray, List[str]]:
        valid = unique_valid_genes(genes, adata.var_names)
        if not valid:
            return np.zeros(adata.n_obs, dtype=float), []
        key = tuple(sorted(valid))
        if key not in self.cache:
            tmp = "_sctcm_tmp_score"
            if self.quiet:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    sc.tl.score_genes(
                        adata,
                        list(key),
                        score_name=tmp,
                        ctrl_size=self.ctrl_size,
                        n_bins=self.n_bins,
                        random_state=self.random_state,
                        ctrl_as_ref=True,
                        use_raw=self.use_raw,
                        copy=False,
                    )
            else:
                sc.tl.score_genes(
                    adata,
                    list(key),
                    score_name=tmp,
                    ctrl_size=self.ctrl_size,
                    n_bins=self.n_bins,
                    random_state=self.random_state,
                    ctrl_as_ref=True,
                    use_raw=self.use_raw,
                    copy=False,
                )
            self.cache[key] = adata.obs[tmp].to_numpy(dtype=float).copy()
            del adata.obs[tmp]
        return self.cache[key].copy(), list(key)


def unique_valid_genes(genes: Iterable[str], var_names: Iterable[str]) -> List[str]:
    var = set(map(str, var_names))
    seen = set()
    out = []
    for gene in genes:
        g = str(gene).strip()
        if g and g in var and g not in seen:
            seen.add(g)
            out.append(g)
    return out


def flatten_targets(ingredient_dict: Mapping[str, Sequence[str]]) -> List[str]:
    genes = []
    for targets in ingredient_dict.values():
        genes.extend([str(g).strip() for g in targets if str(g).strip()])
    return genes


def resolve_key(obj: Mapping, name: str):
    if name in obj:
        return name
    compact_target = canonical_herb_name(name)
    for key in obj.keys():
        if canonical_herb_name(key) == compact_target and obj.get(key):
            return key
    target = " ".join(str(name).strip().lower().replace("_", " ").split())
    for key in obj.keys():
        norm = " ".join(str(key).strip().lower().replace("_", " ").split())
        if norm == target and obj.get(key):
            return key
    return None


def module_hits_for_ingredient(
    targets: Sequence[str],
    modules: Mapping[str, Sequence[str]],
    min_overlap: int = 1,
) -> Dict[str, set]:
    target_set = {str(g).strip() for g in targets if str(g).strip()}
    out = {}
    for module_name, module_genes in modules.items():
        overlap = target_set & set(module_genes)
        if len(overlap) >= min_overlap:
            out[module_name] = overlap
    return out


def positive_mean(values: np.ndarray, mask: np.ndarray) -> float:
    if mask.sum() == 0:
        return np.nan
    vals = np.maximum(values[mask], 0.0)
    return float(np.nanmean(vals)) if vals.size else np.nan


def summarize_cell_scores(scores: np.ndarray, mask: np.ndarray) -> float:
    if mask.sum() == 0:
        return np.nan
    return float(np.nanmean(scores[mask]))


def print_obs_diagnostics(adata, celltype_col: str, group_col: Optional[str], case_label: str, ctrl_label: str) -> None:
    print("\n=== AnnData annotation diagnostics ===")
    print(f"obs columns: {', '.join(map(str, adata.obs.columns))}")
    if celltype_col in adata.obs.columns:
        print(f"\ncelltype_col='{celltype_col}' value counts:")
        print(adata.obs[celltype_col].astype(str).value_counts().head(30).to_string())
    if not group_col:
        print("\n[WARN] group_col was not provided; case/control statistics will be skipped.")
        return
    if group_col not in adata.obs.columns:
        print(f"\n[WARN] group_col='{group_col}' not found; case/control statistics will be skipped.")
        return
    counts = adata.obs[group_col].astype(str).value_counts()
    print(f"\ngroup_col='{group_col}' value counts:")
    print(counts.head(30).to_string())
    labels = set(counts.index.astype(str))
    missing = [x for x in [case_label, ctrl_label] if x not in labels]
    if missing:
        print(
            f"\n[WARN] case/control label(s) not found in group_col='{group_col}': {', '.join(missing)}. "
            f"Current case_label='{case_label}', ctrl_label='{ctrl_label}'. "
            "Pass --case_label/--ctrl_label using one of the printed values."
        )


def resolve_obs_column(adata, requested_col: Optional[str], candidates: Sequence[str], label: str) -> str:
    """Resolve an obs column with conservative fallbacks and clear diagnostics."""
    obs_cols = [str(col) for col in adata.obs.columns]
    if requested_col and requested_col in adata.obs.columns:
        return requested_col

    ordered_candidates: List[str] = []
    for col in [requested_col, *candidates]:
        if col and col not in ordered_candidates:
            ordered_candidates.append(col)
    for col in ordered_candidates:
        if col in adata.obs.columns:
            print(
                f"[WARN] {label}_col='{requested_col}' not found in adata.obs; "
                f"using fallback {label}_col='{col}'."
            )
            return col

    print("\n=== AnnData annotation diagnostics ===")
    print(f"obs columns: {', '.join(obs_cols)}")
    likely_tokens = ("cell", "type", "subtype", "anno", "cluster", "manual", "major")
    likely_cols = [col for col in obs_cols if any(token in col.lower() for token in likely_tokens)]
    if likely_cols:
        print(f"\nCandidate-looking obs columns for {label}: {', '.join(likely_cols)}")
        for col in likely_cols[:10]:
            print(f"\n{col} value counts:")
            print(adata.obs[col].astype(str).value_counts().head(15).to_string())
    raise ValueError(
        f"{label}_col not found in adata.obs: {requested_col}. "
        f"Tried candidates: {', '.join(ordered_candidates)}"
    )


def resolve_optional_obs_column(adata, requested_col: Optional[str], candidates: Sequence[str], label: str) -> Optional[str]:
    """Resolve an optional obs column; return None if no requested/candidate column exists."""
    if not requested_col:
        return None
    if requested_col in adata.obs.columns:
        return requested_col
    ordered_candidates: List[str] = []
    for col in [requested_col, *candidates]:
        if col and col not in ordered_candidates:
            ordered_candidates.append(col)
    for col in ordered_candidates:
        if col in adata.obs.columns:
            print(
                f"[WARN] {label}_col='{requested_col}' not found in adata.obs; "
                f"using fallback {label}_col='{col}'."
            )
            return col
    print(
        f"[WARN] {label}_col='{requested_col}' not found in adata.obs. "
        f"Tried candidates: {', '.join(ordered_candidates)}. "
        "Case/control statistics will be skipped."
    )
    return None


def top_modules_from_weights(module_weights: Mapping[str, float], top_n: int = 5) -> str:
    if not module_weights:
        return ""
    ranked = sorted(module_weights.items(), key=lambda x: x[1], reverse=True)
    return ";".join([f"{k}:{v:.4f}" for k, v in ranked[:top_n] if v > 0])


def parse_focus_cell_groups(focus_cell_groups: Optional[Union[Sequence[str], str]]) -> List[str]:
    if not focus_cell_groups:
        return []
    if isinstance(focus_cell_groups, str):
        values = focus_cell_groups.split(",")
    else:
        values = list(focus_cell_groups)
    return [str(x).strip() for x in values if str(x).strip()]


def ingredient_score_matrix(adata, ingredient_dict, cache: GeneScoreCache):
    rows = []
    score_cols = []
    for ingredient, targets in ingredient_dict.items():
        score, valid = cache.score(adata, targets)
        if not valid:
            continue
        rows.append(
            {
                "ingredient": str(ingredient),
                "targets": list(valid),
                "n_targets": len(valid),
            }
        )
        score_cols.append(score)
    if not rows:
        return pd.DataFrame(), np.zeros((adata.n_obs, 0), dtype=float)
    return pd.DataFrame(rows), np.vstack(score_cols).T


def robust_scores(score_mat: np.ndarray, top_fraction: float = 0.3, trim_fraction: float = 0.1):
    if score_mat.shape[1] == 0:
        return np.zeros(score_mat.shape[0], dtype=float)
    n = score_mat.shape[1]
    k = max(1, int(math.ceil(n * float(top_fraction))))
    ordered = np.sort(score_mat, axis=1)
    return ordered[:, -k:].mean(axis=1)


def consensus_scores(score_mat: np.ndarray, active_threshold: float = 0.0):
    if score_mat.shape[1] == 0:
        return np.zeros(score_mat.shape[0], dtype=float)
    active = score_mat > active_threshold
    active_fraction = active.mean(axis=1)
    positive_mean_cell = np.maximum(score_mat, 0.0).mean(axis=1)
    return positive_mean_cell * active_fraction


def module_convergence_scores(
    score_mat: np.ndarray,
    ingredient_meta: pd.DataFrame,
    modules: Mapping[str, Sequence[str]],
    min_module_ingredients: int = 2,
) -> Tuple[np.ndarray, Dict[str, float]]:
    if score_mat.shape[1] == 0 or not modules:
        return np.zeros(score_mat.shape[0], dtype=float), {}
    module_scores = []
    module_weights = {}
    for module_name, module_genes in modules.items():
        module_set = set(module_genes)
        hit_idx = []
        coverage = []
        for idx, targets in enumerate(ingredient_meta["targets"]):
            inter = set(targets) & module_set
            if inter:
                hit_idx.append(idx)
                coverage.append(len(inter) / max(len(module_set), 1))
        if len(hit_idx) < min_module_ingredients:
            continue
        convergence_weight = len(hit_idx) / max(score_mat.shape[1], 1)
        coverage_weight = float(np.mean(coverage)) if coverage else 0.0
        weight = convergence_weight * coverage_weight
        if weight <= 0:
            continue
        module_scores.append(score_mat[:, hit_idx].mean(axis=1) * weight)
        module_weights[module_name] = weight
    if not module_scores:
        return np.zeros(score_mat.shape[0], dtype=float), {}
    return np.vstack(module_scores).mean(axis=0), module_weights


def module_complementarity_group_score(
    score_mat: np.ndarray,
    ingredient_meta: pd.DataFrame,
    modules: Mapping[str, Sequence[str]],
    mask: np.ndarray,
    active_threshold: float = 0.0,
) -> Tuple[float, Dict[str, float]]:
    if score_mat.shape[1] < 2 or not modules or mask.sum() == 0:
        return 0.0, {}
    activities = np.array([positive_mean(score_mat[:, i], mask) for i in range(score_mat.shape[1])])
    activities = np.nan_to_num(activities, nan=0.0)
    module_weights: Dict[str, float] = {}
    pair_terms = []
    for i in range(score_mat.shape[1]):
        targets_i = set(ingredient_meta.iloc[i]["targets"])
        if activities[i] <= active_threshold:
            continue
        for j in range(i + 1, score_mat.shape[1]):
            if activities[j] <= active_threshold:
                continue
            targets_j = set(ingredient_meta.iloc[j]["targets"])
            coactivity = math.sqrt(max(activities[i], 0.0) * max(activities[j], 0.0))
            for module_name, module_genes in modules.items():
                mset = set(module_genes)
                if not mset:
                    continue
                cov_i = len(targets_i & mset) / len(mset)
                cov_j = len(targets_j & mset) / len(mset)
                cov_union = len((targets_i | targets_j) & mset) / len(mset)
                complementarity = max(cov_union - max(cov_i, cov_j), 0.0)
                if complementarity <= 0:
                    continue
                term = complementarity * coactivity
                pair_terms.append(term)
                module_weights[module_name] = module_weights.get(module_name, 0.0) + term
    if not pair_terms:
        return 0.0, {}
    return float(np.mean(pair_terms)), module_weights


def module_complementarity_cell_proxy_scores(
    score_mat: np.ndarray,
    ingredient_meta: pd.DataFrame,
    modules: Mapping[str, Sequence[str]],
    active_threshold: float = 0.0,
) -> np.ndarray:
    """Cell-level proxy for module complementarity significance testing.

    The main module_complementarity score is a cell-group level compatibility
    score. For Mann-Whitney testing we need a per-cell vector, so this proxy
    applies the same target-module complementarity weights to each cell's
    ingredient activity. It is used for p values only, while the reported score
    remains the original group-level complementarity score.
    """
    if score_mat.shape[1] < 2 or not modules:
        return np.zeros(score_mat.shape[0], dtype=float)
    out = np.zeros(score_mat.shape[0], dtype=float)
    n_terms = 0
    module_sets = {name: set(genes) for name, genes in modules.items() if genes}
    targets = [set(x) for x in ingredient_meta["targets"]]
    positive_scores = np.maximum(score_mat - float(active_threshold), 0.0)
    for i in range(score_mat.shape[1]):
        targets_i = targets[i]
        for j in range(i + 1, score_mat.shape[1]):
            targets_j = targets[j]
            pair_weight = 0.0
            for mset in module_sets.values():
                cov_i = len(targets_i & mset) / len(mset)
                cov_j = len(targets_j & mset) / len(mset)
                cov_union = len((targets_i | targets_j) & mset) / len(mset)
                pair_weight += max(cov_union - max(cov_i, cov_j), 0.0)
            if pair_weight <= 0:
                continue
            out += pair_weight * np.sqrt(positive_scores[:, i] * positive_scores[:, j])
            n_terms += 1
    if n_terms:
        out = out / n_terms
    return out


def method_cell_scores(method: str, union_score: np.ndarray, score_mat: np.ndarray, convergence_score: np.ndarray):
    if method == "union":
        return union_score
    if method == "mean_ingredient":
        return score_mat.mean(axis=1) if score_mat.shape[1] else np.zeros(len(union_score))
    if method == "robust_ingredient":
        return robust_scores(score_mat)
    if method == "consensus":
        return consensus_scores(score_mat)
    if method == "module_convergence":
        return convergence_score
    return None


def run_herb_algorithm_matrix(
    adata_path,
    herb_pkl,
    output_dir,
    celltype_col,
    group_col=None,
    case_label="CASE",
    ctrl_label="CTRL",
    module_gmt=None,
    selected_herbs=None,
    top_fraction=0.3,
    complementarity_lambda=0.5,
    consensus_lambda=0.2,
    active_threshold=0.0,
    min_module_ingredients=2,
    print_top_n=10,
    require_modules=True,
    override_herb_pkl=None,
    focus_cell_groups=None,
    quiet_score_genes=True,
):
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(adata_path)
    celltype_col = resolve_obs_column(
        adata,
        requested_col=celltype_col,
        candidates=[
            "celltype_manual",
            "major_celltype",
            "macrophage_subtypes",
            "fibroblast_subtypes",
            "cardiomyocyte_subtypes",
            "celltype",
            "cell_type",
            "cell_type_manual",
            "annotation",
            "manual_annotation",
            "cluster",
            "subtype",
            "subtypes",
        ],
        label="celltype",
    )
    group_col = resolve_optional_obs_column(
        adata,
        requested_col=group_col,
        candidates=["Group", "group", "condition", "Condition", "disease", "Disease", "status", "Status"],
        label="group",
    )
    labels = adata.obs[celltype_col].astype(str)
    groups = adata.obs[group_col].astype(str) if group_col and group_col in adata.obs.columns else None
    print_obs_diagnostics(adata, celltype_col=celltype_col, group_col=group_col, case_label=case_label, ctrl_label=ctrl_label)
    modules = read_gmt(module_gmt if isinstance(module_gmt, (list, tuple)) else ([module_gmt] if module_gmt else []))
    if modules:
        print(f"[INFO] Loaded {len(modules)} mechanism modules from GMT.")
    else:
        msg = "No mechanism modules loaded. Provide valid Hallmark/Reactome GMT files."
        if require_modules:
            raise FileNotFoundError(msg)
        print(f"[WARN] {msg} Module methods will return zero/empty module fields.")

    herb_obj = load_herb_target_library(herb_pkl)
    if override_herb_pkl:
        override_obj = load_herb_target_library(override_herb_pkl)
        before_n = len(herb_obj)
        herb_obj = merge_herb_target_libraries(herb_obj, override_obj)
        print(
            f"[INFO] Loaded override herb target library: {override_herb_pkl} "
            f"({len(override_obj)} herbs; total {before_n} -> {len(herb_obj)})"
        )
    cache = GeneScoreCache(quiet=quiet_score_genes)
    selected = None
    if selected_herbs:
        selected = set()
        missing_selected = []
        for name in [h.strip() for h in selected_herbs.split(",") if h.strip()]:
            key = resolve_key(herb_obj, name)
            if key is None:
                missing_selected.append(name)
            else:
                selected.add(str(key).strip())
        if selected:
            print(f"[INFO] Selected herbs matched in target library: {', '.join(sorted(selected))}")
        if missing_selected:
            print(f"[WARN] Selected herbs not found in target library: {', '.join(missing_selected)}")

    rows = []
    detail_rows = []
    for herb_name, ingredient_dict in herb_obj.items():
        herb_name = str(herb_name).strip()
        if selected and herb_name not in selected:
            continue
        ingredient_meta, score_mat = ingredient_score_matrix(adata, ingredient_dict, cache)
        if ingredient_meta.empty:
            for label in labels.dropna().unique():
                mask = (labels == label).to_numpy()
                case_mean = 0.0 if groups is not None else np.nan
                ctrl_mean = 0.0 if groups is not None else np.nan
                pval = 1.0 if groups is not None else np.nan
                for method in METHODS:
                    rows.append(
                        {
                            "herb": herb_name,
                            "method": method,
                            "cell_group": label,
                            "score": 0.0,
                            "score_status": "no_valid_targets",
                            "n_ingredients": 0,
                            "n_targets": 0,
                            "n_active_ingredients": 0,
                            "active_ingredient_fraction": 0.0,
                            "n_modules_hit": 0,
                            "top_modules": "",
                            "case_mean": case_mean,
                            "ctrl_mean": ctrl_mean,
                            "case_minus_ctrl": 0.0 if groups is not None else np.nan,
                            "pval": pval,
                        }
                    )
            continue
        union_score, union_valid = cache.score(adata, flatten_targets(ingredient_dict))
        convergence_score, convergence_modules = module_convergence_scores(
            score_mat,
            ingredient_meta,
            modules,
            min_module_ingredients=min_module_ingredients,
        )
        comp_cell_proxy = module_complementarity_cell_proxy_scores(
            score_mat,
            ingredient_meta,
            modules,
            active_threshold=active_threshold,
        )
        n_targets = len(set(union_valid))
        n_ingredients = int(score_mat.shape[1])

        for label in labels.dropna().unique():
            mask = (labels == label).to_numpy()
            comp_score, comp_modules = module_complementarity_group_score(
                score_mat,
                ingredient_meta,
                modules,
                mask,
                active_threshold=active_threshold,
            )
            base_scores = {
                "union": method_cell_scores("union", union_score, score_mat, convergence_score),
                "mean_ingredient": method_cell_scores("mean_ingredient", union_score, score_mat, convergence_score),
                "robust_ingredient": robust_scores(score_mat, top_fraction=top_fraction),
                "module_convergence": convergence_score,
                "consensus": consensus_scores(score_mat, active_threshold=active_threshold),
            }
            group_values = {m: summarize_cell_scores(v, mask) for m, v in base_scores.items()}
            group_values["module_complementarity"] = comp_score
            group_values["hybrid"] = (
                group_values["robust_ingredient"]
                + float(complementarity_lambda) * group_values["module_complementarity"]
                + float(consensus_lambda) * group_values["consensus"]
            )
            hybrid_cell_proxy = (
                base_scores["robust_ingredient"]
                + float(complementarity_lambda) * comp_cell_proxy
                + float(consensus_lambda) * base_scores["consensus"]
            )
            ingredient_activities = np.array([positive_mean(score_mat[:, i], mask) for i in range(score_mat.shape[1])])
            n_active = int(np.sum(np.nan_to_num(ingredient_activities, nan=0.0) > active_threshold))
            active_fraction = n_active / max(n_ingredients, 1)

            for method in METHODS:
                score = group_values.get(method, np.nan)
                case_mean = np.nan
                ctrl_mean = np.nan
                pval = np.nan
                if groups is not None:
                    case_mask = mask & (groups == case_label).to_numpy()
                    ctrl_mask = mask & (groups == ctrl_label).to_numpy()
                    if method in base_scores:
                        vals = base_scores[method]
                        case_mean = summarize_cell_scores(vals, case_mask)
                        ctrl_mean = summarize_cell_scores(vals, ctrl_mask)
                        if case_mask.sum() > 0 and ctrl_mask.sum() > 0:
                            try:
                                pval = float(mannwhitneyu(vals[case_mask], vals[ctrl_mask], alternative="greater").pvalue)
                            except ValueError:
                                pval = np.nan
                    elif method in ["module_complementarity", "hybrid"]:
                        comp_case, _ = module_complementarity_group_score(
                            score_mat, ingredient_meta, modules, case_mask, active_threshold=active_threshold
                        )
                        comp_ctrl, _ = module_complementarity_group_score(
                            score_mat, ingredient_meta, modules, ctrl_mask, active_threshold=active_threshold
                        )
                        if method == "module_complementarity":
                            case_mean = comp_case
                            ctrl_mean = comp_ctrl
                            vals = comp_cell_proxy
                        else:
                            case_base = summarize_cell_scores(base_scores["robust_ingredient"], case_mask)
                            ctrl_base = summarize_cell_scores(base_scores["robust_ingredient"], ctrl_mask)
                            case_cons = summarize_cell_scores(base_scores["consensus"], case_mask)
                            ctrl_cons = summarize_cell_scores(base_scores["consensus"], ctrl_mask)
                            case_mean = case_base + complementarity_lambda * comp_case + consensus_lambda * case_cons
                            ctrl_mean = ctrl_base + complementarity_lambda * comp_ctrl + consensus_lambda * ctrl_cons
                            vals = hybrid_cell_proxy
                        if case_mask.sum() > 0 and ctrl_mask.sum() > 0:
                            try:
                                pval = float(mannwhitneyu(vals[case_mask], vals[ctrl_mask], alternative="greater").pvalue)
                            except ValueError:
                                pval = np.nan
                module_weights = comp_modules if method in ["module_complementarity", "hybrid"] else convergence_modules
                rows.append(
                    {
                        "herb": herb_name,
                        "method": method,
                        "cell_group": label,
                        "score": score,
                        "score_status": "ok",
                        "n_ingredients": n_ingredients,
                        "n_targets": n_targets,
                        "n_active_ingredients": n_active,
                        "active_ingredient_fraction": active_fraction,
                        "n_modules_hit": len(module_weights),
                        "top_modules": top_modules_from_weights(module_weights),
                        "case_mean": case_mean,
                        "ctrl_mean": ctrl_mean,
                        "case_minus_ctrl": case_mean - ctrl_mean if np.isfinite(case_mean) and np.isfinite(ctrl_mean) else np.nan,
                        "pval": pval,
                    }
                )
        for _, meta_row in ingredient_meta.iterrows():
            detail_rows.append(
                {
                    "herb": herb_name,
                    "ingredient": meta_row["ingredient"],
                    "n_targets": meta_row["n_targets"],
                }
            )

    result = pd.DataFrame(rows)
    if result.empty:
        print("[WARN] No herb algorithm results generated.")
        return result
    result["fdr"] = bh_fdr(result["pval"])
    result["rank"] = result.groupby(["method", "cell_group"])["score"].rank(ascending=False, method="min")
    result["n_herbs_in_cell_group"] = result.groupby(["method", "cell_group"])["herb"].transform("nunique")
    result["rank_normalized_tcm_activity_score"] = 1.0 - (
        (result["rank"] - 1) / result["n_herbs_in_cell_group"].clip(lower=1)
    )
    result["herb_score_mean_in_background"] = result.groupby(["method", "cell_group"])["score"].transform("mean")
    result["herb_score_sd_in_background"] = result.groupby(["method", "cell_group"])["score"].transform(
        lambda s: s.std(ddof=0)
    )
    result["herb_z_score"] = np.where(
        result["herb_score_sd_in_background"] > 0,
        (result["score"] - result["herb_score_mean_in_background"]) / result["herb_score_sd_in_background"],
        0.0,
    )
    result["rank_within_herb_method"] = result.groupby(["herb", "method"])["score"].rank(ascending=False, method="min")
    result = result.sort_values(["method", "cell_group", "rank", "herb"])
    result.to_csv(out_dir / "herb_algorithm_matrix_results.csv", index=False)
    pd.DataFrame(detail_rows).to_csv(out_dir / "herb_algorithm_matrix_ingredient_detail.csv", index=False)

    print("\n=== Herb algorithm matrix summary ===")
    print(f"AnnData: {adata.n_obs} cells x {adata.n_vars} genes")
    print(f"Herbs evaluated: {result['herb'].nunique()}")
    print(f"Cell groups: {result['cell_group'].nunique()}")
    print(f"Methods: {', '.join(METHODS)}")
    print(f"Modules loaded: {len(modules)}")

    print("\n=== Top cell groups per method and herb ===")
    top_by_herb = result[result["rank_within_herb_method"] <= 3].copy()
    cols = ["method", "herb", "cell_group", "score", "rank_within_herb_method", "top_modules"]
    print(top_by_herb[cols].head(print_top_n * len(METHODS)).to_string(index=False))

    print("\n=== Top herbs per method and cell group ===")
    top_by_group = result[result["rank"] <= 5].copy()
    cols = ["method", "cell_group", "herb", "score", "rank", "case_minus_ctrl", "fdr"]
    print(top_by_group[cols].head(print_top_n * len(METHODS)).to_string(index=False))

    focus_groups = parse_focus_cell_groups(focus_cell_groups)
    if focus_groups:
        focus = result[result["cell_group"].isin(focus_groups)].copy()
        missing_focus = [group for group in focus_groups if group not in set(result["cell_group"].astype(str))]
        print("\n=== Focus cell groups across methods ===")
        print(f"Requested focus groups: {', '.join(focus_groups)}")
        if missing_focus:
            print(f"[WARN] Focus groups not found in results: {', '.join(missing_focus)}")
        if focus.empty:
            print("[WARN] No rows matched the requested focus groups.")
        else:
            focus_cols = [
                "method",
                "cell_group",
                "herb",
                "score",
                "rank",
                "rank_within_herb_method",
                "case_minus_ctrl",
                "fdr",
            ]
            focus = focus.sort_values(["cell_group", "method", "rank", "herb"])
            print(focus[focus_cols].to_string(index=False))

            method_summary = (
                focus.assign(
                    focus_cell_top3=focus["rank_within_herb_method"] <= 3,
                    focus_cell_top5=focus["rank_within_herb_method"] <= 5,
                    case_gt_ctrl=focus["case_minus_ctrl"] > 0,
                    directional_sig=(focus["case_minus_ctrl"] > 0) & (focus["fdr"] < 0.05),
                )
                .groupby("method")
                .agg(
                    mean_rank_among_herbs=("rank", "mean"),
                    mean_focus_cell_rank=("rank_within_herb_method", "mean"),
                    fraction_focus_cell_top3=("focus_cell_top3", "mean"),
                    fraction_focus_cell_top5=("focus_cell_top5", "mean"),
                    mean_focus_score=("score", "mean"),
                    mean_case_minus_ctrl=("case_minus_ctrl", "mean"),
                    fraction_case_gt_ctrl=("case_gt_ctrl", "mean"),
                    fraction_directional_fdr_lt_0_05=("directional_sig", "mean"),
                )
                .reset_index()
                .sort_values(
                    [
                        "fraction_directional_fdr_lt_0_05",
                        "fraction_focus_cell_top3",
                        "fraction_case_gt_ctrl",
                        "mean_focus_cell_rank",
                    ],
                    ascending=[False, False, False, True],
                )
            )
            print("\n=== Focus method summary ===")
            print(method_summary.to_string(index=False))

            formula_like_summary = (
                focus.assign(
                    case_gt_ctrl=focus["case_minus_ctrl"] > 0,
                    directional_sig=(focus["case_minus_ctrl"] > 0) & (focus["fdr"] < 0.05),
                )
                .groupby(["method", "cell_group"])
                .agg(
                    mean_herb_score=("score", "mean"),
                    best_herb_score=("score", "max"),
                    best_herb_rank_among_herbs=("rank", "min"),
                    mean_focus_cell_rank=("rank_within_herb_method", "mean"),
                    best_focus_cell_rank=("rank_within_herb_method", "min"),
                    n_case_gt_ctrl=("case_gt_ctrl", "sum"),
                    n_directional_fdr_lt_0_05=("directional_sig", "sum"),
                )
                .reset_index()
                .sort_values(["method", "mean_herb_score"], ascending=[True, False])
            )
            print("\n=== Focus formula-like summary by method and cell group ===")
            print(formula_like_summary.to_string(index=False))

    print(f"\n[DONE] Saved: {out_dir / 'herb_algorithm_matrix_results.csv'}")
    return result


def main():
    parser = argparse.ArgumentParser(description="Run Herb-level algorithm matrix for scTCM")
    parser.add_argument("--adata_path", required=True)
    parser.add_argument("--herb_pkl", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--celltype_col", required=True)
    parser.add_argument("--group_col", default=None)
    parser.add_argument("--case_label", default="CASE")
    parser.add_argument("--ctrl_label", default="CTRL")
    parser.add_argument("--module_gmt", action="append", default=None, help="GMT file. Can be supplied multiple times.")
    parser.add_argument("--selected_herbs", default=None, help="Comma-separated herb names to evaluate.")
    parser.add_argument("--override_herb_pkl", default=None, help="Optional pkl or directory whose herbs override the main library.")
    parser.add_argument("--top_fraction", type=float, default=0.3)
    parser.add_argument("--complementarity_lambda", type=float, default=0.5)
    parser.add_argument("--consensus_lambda", type=float, default=0.2)
    parser.add_argument("--active_threshold", type=float, default=0.0)
    parser.add_argument("--min_module_ingredients", type=int, default=2)
    parser.add_argument("--print_top_n", type=int, default=10)
    parser.add_argument("--allow_missing_modules", action="store_true")
    parser.add_argument("--focus_cell_groups", default=None, help="Comma-separated cell groups to print across all methods.")
    parser.add_argument("--verbose_score_genes", action="store_true", help="Show scanpy score_genes messages.")
    args = parser.parse_args()
    params = vars(args)
    params["require_modules"] = not params.pop("allow_missing_modules")
    params["quiet_score_genes"] = not params.pop("verbose_score_genes")
    run_herb_algorithm_matrix(**params)


if __name__ == "__main__":
    main()
