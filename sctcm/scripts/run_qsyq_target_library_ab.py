# -*- coding: utf-8 -*-
"""Donor-aware whole-QSYQ validation at major-cell and macrophage-subtype levels."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import platform
import re
import sys
from pathlib import Path
from typing import Dict, Mapping, Sequence, Tuple

import numpy as np
import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from sctcm.d4c.herb_algorithm_matrix import (
    GeneScoreCache,
    bh_fdr,
    load_herb_target_library,
    resolve_key,
    unique_valid_genes,
)
from sctcm.validation.formula_benchmark_panel import (
    DEFAULT_BATMAN_HERB_PKL,
    DEFAULT_DISTANT_SCREEN_MANIFEST,
    DEFAULT_QSYQ_TARGET_DIR,
    DEFAULT_RESULT_ROOT,
    QSYQ_HERB_WEIGHTS,
    SCREEN_BACKGROUND_CATEGORIES,
    SCREEN_BACKGROUND_COUNT,
    build_distant_screen_panel_for_context,
    canonical_text,
    required_herbs,
)
from sctcm.validation.qsyq_consensus_scoring import (
    consensus_components,
    donor_equal_formula_scores,
    dose_weighted_formula_vector,
    rank_target_against_backgrounds,
    sha256_file,
)
from sctcm.validation.batman_target_library import ensure_batman_herb_pkl


DEFAULT_OUTPUT_DIR = str(DEFAULT_RESULT_ROOT / "qsyq_target_library_ab")
PRIMARY_SOURCE_IDS = ("qsyq_curated",)
# BATMAN-QSYQ is retained only in the retrieval figure as a target-library
# sensitivity comparator. It is excluded from all primary validation outputs.
PLOT_SOURCE_IDS = ("qsyq_curated", "qsyq_batman")
DATASETS = {
    "major": {
        "adata_path": str(REPO_ROOT / "data" / "external" / "04.celltype_manual.h5ad"),
        "celltype_col": "major_celltype",
        "group_col": "group",
        "donor_col": "batch",
        "target_cell_pattern": "^Macrophage$",
        "gold_cell": "Macrophage",
        "min_target_cells_per_donor": 10,
    },
    "macrophage": {
        "adata_path": str(REPO_ROOT / "data" / "external" / "06-1.macrophage_subtypes_manual.h5ad"),
        "celltype_col": "celltype_manual",
        "group_col": "Group",
        "donor_col": "batch",
        "target_cell_pattern": "Mac-IL1",
        "gold_cell": "Mac-IL1beta",
        "min_target_cells_per_donor": 10,
    },
}


def obs_names_sha256(obs_names: Sequence[object]) -> str:
    digest = hashlib.sha256()
    for value in obs_names:
        digest.update(str(value).encode("utf-8"))
        digest.update(b"\0")
    return digest.hexdigest()


def score_herb_consensus(
    adata,
    library: Mapping[str, Mapping[str, Sequence[str]]],
    herb: str,
    cache: GeneScoreCache,
    active_threshold: float,
    require_scorable: bool = False,
) -> Tuple[np.ndarray, int, set[str]]:
    key = resolve_key(library, herb)
    if key is None:
        raise ValueError(f"Herb not found in target library: {herb}")
    columns = []
    expressed_targets: set[str] = set()
    for targets in library[key].values():
        valid = unique_valid_genes(targets, adata.var_names)
        if not valid:
            continue
        vector, expressed = cache.score(adata, valid)
        columns.append(vector)
        expressed_targets.update(expressed)
    if not columns:
        if require_scorable:
            raise ValueError(f"Required QSYQ herb has no scorable ingredients: {herb}")
        return np.zeros(adata.n_obs, dtype=float), 0, set()
    matrix = np.vstack(columns).T
    vector = consensus_components(matrix, active_threshold)["consensus"]
    return vector, int(matrix.shape[1]), expressed_targets


def build_formula_score_matrix(
    adata,
    panel: Sequence[Mapping[str, object]],
    batman: Mapping[str, Mapping[str, Sequence[str]]],
    curated: Mapping[str, Mapping[str, Sequence[str]]],
    active_threshold: float,
    quiet: bool,
) -> Tuple[np.ndarray, pd.DataFrame, pd.DataFrame]:
    cache = GeneScoreCache(quiet=quiet, use_raw=True)
    batman_vectors: Dict[str, np.ndarray] = {}
    herb_audit = []
    herbs = required_herbs(panel)
    qsyq_herb_keys = {canonical_text(herb) for herb in QSYQ_HERB_WEIGHTS}
    for index, herb in enumerate(herbs, start=1):
        is_qsyq_herb = canonical_text(herb) in qsyq_herb_keys
        vector, n_ingredients, targets = score_herb_consensus(
            adata,
            batman,
            herb,
            cache,
            active_threshold,
            require_scorable=is_qsyq_herb,
        )
        key = canonical_text(herb)
        batman_vectors[key] = vector
        herb_audit.append(
            {
                "target_source": "batman",
                "herb": herb,
                "herb_key": key,
                "n_scorable_ingredients": n_ingredients,
                "n_expressed_targets": len(targets),
                "scoring_status": (
                    "scored" if n_ingredients > 0 else "zero_no_h5ad_target_overlap"
                ),
            }
        )
        if n_ingredients == 0:
            print(
                f"[WARN] BATMAN herb {herb} has no expressed targets; "
                "its HerbScore is fixed at zero and its formula weight is retained"
            )
        print(f"[BATMAN] herb {index}/{len(herbs)} {herb} ingredients={n_ingredients}")

    curated_vectors: Dict[str, np.ndarray] = {}
    for herb in QSYQ_HERB_WEIGHTS:
        vector, n_ingredients, targets = score_herb_consensus(
            adata,
            curated,
            herb,
            cache,
            active_threshold,
            require_scorable=True,
        )
        key = canonical_text(herb)
        curated_vectors[key] = vector
        herb_audit.append(
            {
                "target_source": "qsyq_curated",
                "herb": herb,
                "herb_key": key,
                "n_scorable_ingredients": n_ingredients,
                "n_expressed_targets": len(targets),
                "scoring_status": "scored",
            }
        )
        print(f"[CURATED] herb={herb} ingredients={n_ingredients}")

    qsyq_keys = [canonical_text(herb) for herb in QSYQ_HERB_WEIGHTS]
    qsyq_weights = list(QSYQ_HERB_WEIGHTS.values())
    vectors = [
        dose_weighted_formula_vector(
            curated_vectors, qsyq_keys, qsyq_weights, adata.n_obs
        ),
        dose_weighted_formula_vector(
            batman_vectors, qsyq_keys, qsyq_weights, adata.n_obs
        ),
    ]
    metadata = [
        {
            "formula_id": "qsyq_curated",
            "formula": "Qishen Yiqi Dropping Pill (curated targets)",
            "formula_category": "target",
            "target_source": "curated",
        },
        {
            "formula_id": "qsyq_batman",
            "formula": "Qishen Yiqi Dropping Pill (BATMAN targets)",
            "formula_category": "target",
            "target_source": "batman",
        },
    ]
    for formula in panel[1:]:
        herb_keys = [canonical_text(herb) for herb in formula["herbs"]]
        vectors.append(
            dose_weighted_formula_vector(
                batman_vectors,
                herb_keys,
                formula["weights"],
                adata.n_obs,
            )
        )
        metadata.append(
            {
                "formula_id": str(formula["formula_id"]),
                "formula": str(formula["formula_name"]),
                "formula_category": str(formula["category"]),
                "target_source": "batman",
            }
        )
    matrix = np.vstack(vectors).astype(np.float32, copy=False)
    return matrix, pd.DataFrame(metadata), pd.DataFrame(herb_audit)


def donor_condition_map(adata, donor_col: str, group_col: str) -> Dict[str, str]:
    table = adata.obs[[donor_col, group_col]].astype(str).drop_duplicates()
    if table.groupby(donor_col)[group_col].nunique().max() != 1:
        raise ValueError("Each donor must map to exactly one condition")
    return dict(zip(table[donor_col], table[group_col]))


def make_formula_rank_tables(
    matrix: np.ndarray,
    metadata: pd.DataFrame,
    adata,
    cfg: Mapping[str, object],
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    formula_ids = metadata["formula_id"].astype(str).tolist()
    labels = adata.obs[str(cfg["celltype_col"])].astype(str)
    focus = labels.str.contains(
        str(cfg["target_cell_pattern"]), case=False, regex=True, na=False
    ).to_numpy()
    donors = adata.obs[str(cfg["donor_col"])].astype(str).to_numpy()
    summary, donor_table = donor_equal_formula_scores(
        matrix,
        formula_ids,
        donors,
        focus,
        min_cells_per_donor=int(cfg["min_target_cells_per_donor"]),
    )
    condition = donor_condition_map(
        adata, str(cfg["donor_col"]), str(cfg["group_col"])
    )
    donor_table["condition"] = donor_table["donor"].map(condition)
    score_lookup = summary.set_index("formula_id")["donor_equal_score"]
    name_lookup = metadata.set_index("formula_id")["formula"].to_dict()
    background_mask = metadata["formula_category"].isin(SCREEN_BACKGROUND_CATEGORIES)
    background_ids = metadata.loc[background_mask, "formula_id"].astype(str).tolist()
    if len(background_ids) != SCREEN_BACKGROUND_COUNT:
        raise ValueError(
            f"Expected {SCREEN_BACKGROUND_COUNT} fixed backgrounds; found {len(background_ids)}"
        )
    category_lookup = metadata.set_index("formula_id")["formula_category"].to_dict()

    panel_rows = []
    target_rows = []
    donor_context_rows = []
    for source in PLOT_SOURCE_IDS:
        panel_ids = [source, *background_ids]
        panel_scores = score_lookup.loc[panel_ids].to_numpy(dtype=float)
        metrics = rank_target_against_backgrounds(panel_ids, panel_scores, source)
        panel_ranks = pd.Series(panel_scores).rank(
            ascending=False, method="average"
        ).to_numpy()
        for formula_id, score, rank in zip(panel_ids, panel_scores, panel_ranks):
            panel_rows.append(
                {
                    "qsyq_target_source": source,
                    "formula_id": formula_id,
                    "formula": name_lookup[formula_id],
                    "formula_category": (
                        "target" if formula_id == source else category_lookup[formula_id]
                    ),
                    "donor_equal_score": score,
                    "formula_rank": float(rank),
                    "n_formulas": len(panel_ids),
                }
            )

        pivot = donor_table[donor_table["formula_id"].isin(panel_ids)].pivot(
            index="donor", columns="formula_id", values="donor_mean_score"
        )
        for donor, row in pivot.iterrows():
            background = row[background_ids].to_numpy(dtype=float)
            target_score = float(row[source])
            background_sd = float(np.std(background, ddof=1))
            donor_context_rows.append(
                {
                    "qsyq_target_source": source,
                    "donor": donor,
                    "condition": condition[str(donor)],
                    "n_target_cells": int(
                        donor_table[
                            donor_table["donor"].eq(donor)
                            & donor_table["formula_id"].eq(source)
                        ]["n_target_cells"].iloc[0]
                    ),
                    "qsyq_donor_score": target_score,
                    "donor_background_z_score": (
                        (target_score - float(np.mean(background))) / background_sd
                        if background_sd > 0
                        else 0.0
                    ),
                    "donor_empirical_percentile": (
                        float(np.sum(background < target_score))
                        + 0.5 * float(np.sum(background == target_score))
                    )
                    / len(background),
                }
            )
        if source not in PRIMARY_SOURCE_IDS:
            continue
        target_rows.append(
            {
                "qsyq_target_source": source,
                "gold_cell": str(cfg["gold_cell"]),
                "primary_metric": "donor_equal_consensus_activity",
                **metrics,
            }
        )

    return (
        pd.DataFrame(panel_rows),
        pd.DataFrame(target_rows),
        pd.DataFrame(donor_context_rows),
    )


def make_cell_group_table(
    matrix: np.ndarray,
    metadata: pd.DataFrame,
    adata,
    cfg: Mapping[str, object],
    min_donors_per_group: int,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    source_positions = [
        int(metadata.index[metadata["formula_id"].eq(source)][0])
        for source in PLOT_SOURCE_IDS
    ]
    source_matrix = matrix[source_positions]
    donors = adata.obs[str(cfg["donor_col"])].astype(str).to_numpy()
    labels = adata.obs[str(cfg["celltype_col"])].astype(str)
    rows = []
    for cell_group in sorted(labels.unique()):
        focus = labels.eq(cell_group).to_numpy()
        try:
            summary, donor_table = donor_equal_formula_scores(
                source_matrix,
                PLOT_SOURCE_IDS,
                donors,
                focus,
                min_cells_per_donor=int(cfg["min_target_cells_per_donor"]),
            )
        except ValueError:
            continue
        if int(summary["n_donors"].min()) < min_donors_per_group:
            continue
        for _, row in summary.iterrows():
            rows.append(
                {
                    "qsyq_target_source": row["formula_id"],
                    "cell_group": cell_group,
                    "donor_equal_score": row["donor_equal_score"],
                    "n_donors": int(row["n_donors"]),
                    "total_cells": int(row["total_target_cells"]),
                }
            )
    table = pd.DataFrame(rows)
    if table.empty:
        raise ValueError("No cell group had enough eligible donors")
    table["within_source_z_score"] = table.groupby("qsyq_target_source")[
        "donor_equal_score"
    ].transform(
        lambda values: (
            (values - values.mean()) / values.std(ddof=1)
            if len(values) > 1 and values.std(ddof=1) > 0
            else 0.0
        )
    )
    target_rows = []
    for source, group in table.groupby("qsyq_target_source"):
        target_mask = group["cell_group"].astype(str).str.contains(
            str(cfg["target_cell_pattern"]), case=False, regex=True, na=False
        )
        if int(target_mask.sum()) != 1:
            raise ValueError(f"Expected one gold cell group for {source}")
        target_id = str(group.loc[target_mask, "cell_group"].iloc[0])
        metrics = rank_target_against_backgrounds(
            group["cell_group"].astype(str),
            group["donor_equal_score"],
            target_id,
        )
        target_rows.append(
            {
                "qsyq_target_source": source,
                "gold_cell_group": target_id,
                **{f"cell_group_{key}": value for key, value in metrics.items()},
            }
        )
    return table, pd.DataFrame(target_rows)


def save_figure(fig, output_stem: Path) -> None:
    fig.savefig(output_stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".png"), dpi=300, bbox_inches="tight")


def plot_validation(
    panel: pd.DataFrame,
    cell_groups: pd.DataFrame,
    donor_context: pd.DataFrame,
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    colors = {"qsyq_curated": "#C43C39", "qsyq_batman": "#2368A2"}
    partial_color = "#E7A3A1"
    background_color = "#A8ADB3"
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=False)
    for axis, source in zip(axes, PLOT_SOURCE_IDS):
        data = panel[panel["qsyq_target_source"].eq(source)].sort_values(
            ["donor_equal_score", "formula_id"], ascending=[False, True]
        )
        x = np.arange(1, len(data) + 1)
        is_target = data["formula_id"].eq(source).to_numpy()
        is_partial = data["formula_category"].astype(str).str.startswith(
            "partial_overlap_"
        ).to_numpy()
        if source == "qsyq_curated":
            axis.scatter(
                x[~is_target & ~is_partial],
                data.loc[~is_target & ~is_partial, "donor_equal_score"],
                s=18,
                color=background_color,
                label="Zero-overlap background",
            )
            axis.scatter(
                x[is_partial],
                data.loc[is_partial, "donor_equal_score"],
                s=26,
                color=partial_color,
                edgecolor="#A94F4B",
                linewidth=0.4,
                label="Partial-overlap background",
            )
        else:
            axis.scatter(
                x[~is_target],
                data.loc[~is_target, "donor_equal_score"],
                s=18,
                color=background_color,
                label="Background formulas",
            )
        target_position = int(np.flatnonzero(is_target)[0])
        axis.scatter(
            x[target_position],
            data["donor_equal_score"].iloc[target_position],
            s=70,
            color=colors[source],
            edgecolor="black",
            linewidth=0.6,
            zorder=3,
            label=("QSYQ curated" if source == "qsyq_curated" else "QSYQ BATMAN"),
        )
        target = data.loc[is_target].iloc[0]
        axis.set_title(
            f"{source.replace('qsyq_', '').upper()}: rank {target['formula_rank']:g}/{int(target['n_formulas'])}"
        )
        axis.set_xlabel("Formula rank")
        axis.set_ylabel("Donor-equal Consensus activity")
        axis.grid(False)
        for spine in axis.spines.values():
            spine.set_visible(True)
            spine.set_color("black")
            spine.set_linewidth(1.0)
        axis.legend(frameon=False)
    fig.suptitle(f"QSYQ retrieval against {SCREEN_BACKGROUND_COUNT} fixed backgrounds")
    fig.tight_layout()
    save_figure(fig, output_dir / "figure_formula_retrieval_rank")
    plt.close(fig)

    heatmap = cell_groups.pivot(
        index="qsyq_target_source", columns="cell_group", values="donor_equal_score"
    ).reindex(PLOT_SOURCE_IDS)
    fig, axis = plt.subplots(figsize=(max(7, 0.72 * heatmap.shape[1]), 3.2))
    publication_cmap = LinearSegmentedColormap.from_list(
        "npg_cyan_blue", ["#F7F7F7", "#4DBBD5", "#3C5488"]
    )
    image = axis.imshow(
        heatmap.to_numpy(),
        aspect="auto",
        cmap=publication_cmap,
        interpolation="nearest",
        resample=False,
    )
    axis.set_yticks(range(len(heatmap.index)), [value.replace("qsyq_", "").upper() for value in heatmap.index])
    axis.set_xticks(range(len(heatmap.columns)), heatmap.columns, rotation=45, ha="right")
    axis.set_title("QSYQ cell-group Consensus score")
    axis.grid(False, which="both")
    axis.minorticks_off()
    fig.colorbar(image, ax=axis, label="Donor-equal Consensus score", shrink=0.8)
    fig.tight_layout()
    save_figure(fig, output_dir / "figure_cell_group_consensus_score")
    plt.close(fig)
    for suffix in (".pdf", ".svg", ".png"):
        (output_dir / f"figure_cell_group_specificity{suffix}").unlink(
            missing_ok=True
        )

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for axis, source in zip(axes, PLOT_SOURCE_IDS):
        data = donor_context[donor_context["qsyq_target_source"].eq(source)].copy()
        data = data.sort_values(["condition", "donor"])
        y = np.arange(len(data))
        point_colors = np.where(data["condition"].str.upper().eq("HF"), "#C43C39", "#2368A2")
        axis.scatter(data["donor_empirical_percentile"], y, c=point_colors, s=45)
        axis.axvline(0.95, color="#555555", linestyle="--", linewidth=1)
        axis.set_yticks(y, data["donor"])
        axis.set_xlim(-0.02, 1.02)
        axis.set_xlabel("Donor-specific empirical percentile")
        axis.set_title(source.replace("qsyq_", "").upper())
        axis.grid(False, which="both")
        axis.minorticks_off()
        axis.set_facecolor("white")
        for spine in axis.spines.values():
            spine.set_visible(True)
            spine.set_color("black")
            spine.set_linewidth(1.0)
    fig.suptitle("Donor consistency of QSYQ retrieval")
    fig.tight_layout()
    save_figure(fig, output_dir / "figure_donor_consistency")
    plt.close(fig)


def build_whole_qsyq_ab_scores(
    adata,
    curated: Mapping[str, Mapping[str, Sequence[str]]],
    batman: Mapping[str, Mapping[str, Sequence[str]]],
    active_threshold: float,
    quiet: bool,
) -> Tuple[np.ndarray, list[str], pd.DataFrame, np.ndarray, pd.DataFrame]:
    """Score complete four-herb QSYQ-A and QSYQ-B with identical formula weights."""
    cache = GeneScoreCache(quiet=quiet, use_raw=True)
    source_libraries = (("qsyq_curated", curated), ("qsyq_batman", batman))
    formula_vectors = []
    audit_rows = []
    curated_component_vectors = []
    curated_component_rows = []
    for source, library in source_libraries:
        herb_vectors: Dict[str, np.ndarray] = {}
        for herb in QSYQ_HERB_WEIGHTS:
            vector, n_ingredients, targets = score_herb_consensus(
                adata,
                library,
                herb,
                cache,
                active_threshold,
                require_scorable=True,
            )
            herb_vectors[canonical_text(herb)] = vector
            audit_rows.append(
                {
                    "target_source": source,
                    "herb": herb,
                    "herb_key": canonical_text(herb),
                    "formula_weight": float(QSYQ_HERB_WEIGHTS[herb]),
                    "n_scorable_ingredients": n_ingredients,
                    "n_expressed_targets": len(targets),
                    "scoring_status": "scored",
                }
            )
            print(
                f"[{source.replace('qsyq_', '').upper()}] "
                f"herb={herb} ingredients={n_ingredients}"
            )
            if source == "qsyq_curated":
                library_key = resolve_key(library, herb)
                if library_key is None:
                    raise ValueError(f"Curated QSYQ herb not found: {herb}")
                for ingredient, ingredient_targets in library[library_key].items():
                    valid = unique_valid_genes(ingredient_targets, adata.var_names)
                    if not valid:
                        continue
                    component_vector, expressed = cache.score(adata, valid)
                    ingredient_name = str(ingredient)
                    display_name = (
                        ingredient_name
                        if canonical_text(herb) in canonical_text(ingredient_name)
                        else f"{herb}-{ingredient_name}"
                    )
                    curated_component_vectors.append(component_vector)
                    curated_component_rows.append(
                        {
                            "component_id": f"{canonical_text(herb)}::{ingredient_name}",
                            "herb": herb,
                            "ingredient": ingredient_name,
                            "display_name": display_name,
                            "n_expressed_targets": len(expressed),
                            "expressed_targets": ";".join(sorted(expressed)),
                        }
                    )
        herb_keys = [canonical_text(herb) for herb in QSYQ_HERB_WEIGHTS]
        formula_vectors.append(
            dose_weighted_formula_vector(
                herb_vectors,
                herb_keys,
                list(QSYQ_HERB_WEIGHTS.values()),
                adata.n_obs,
            )
        )
    return (
        np.vstack(formula_vectors).astype(np.float32, copy=False),
        [source for source, _ in source_libraries],
        pd.DataFrame(audit_rows),
        np.vstack(curated_component_vectors).astype(np.float32, copy=False),
        pd.DataFrame(curated_component_rows),
    )


def summarize_whole_qsyq_subtypes(
    qsyq_scores: np.ndarray,
    source_ids: Sequence[str],
    adata,
    cfg: Mapping[str, object],
    min_donors_per_group: int,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compare whole-QSYQ scores across subtypes using donor-level summaries."""
    from scipy.stats import wilcoxon

    state_col = str(cfg["celltype_col"])
    donor_col = str(cfg["donor_col"])
    group_col = str(cfg["group_col"])
    min_cells = int(cfg["min_target_cells_per_donor"])
    states = sorted(adata.obs[state_col].astype(str).unique())
    labels = adata.obs[state_col].astype(str).to_numpy()
    donors = adata.obs[donor_col].astype(str).to_numpy()
    condition = donor_condition_map(adata, donor_col, group_col)
    donor_rows = []
    for source_index, source in enumerate(source_ids):
        for state in states:
            state_mask = labels == state
            counts = pd.Series(donors[state_mask]).value_counts()
            eligible = sorted(counts[counts >= min_cells].index.astype(str))
            for donor in eligible:
                mask = state_mask & (donors == donor)
                donor_rows.append(
                    {
                        "qsyq_target_source": source,
                        "subtype": state,
                        "donor": donor,
                        "condition": condition[donor],
                        "n_cells": int(mask.sum()),
                        "whole_qsyq_consensus_score": float(
                            qsyq_scores[source_index, mask].mean()
                        ),
                    }
                )
    donor_table = pd.DataFrame(donor_rows)
    if donor_table.empty:
        raise ValueError("No macrophage subtype had an eligible donor")

    summary = (
        donor_table.groupby(["qsyq_target_source", "subtype"], observed=True)
        .agg(
            donor_equal_consensus_score=("whole_qsyq_consensus_score", "mean"),
            donor_sd=("whole_qsyq_consensus_score", "std"),
            n_donors=("donor", "nunique"),
            total_cells=("n_cells", "sum"),
        )
        .reset_index()
    )
    summary = summary[summary["n_donors"] >= int(min_donors_per_group)].copy()
    if summary.empty:
        raise ValueError("No macrophage subtype had enough eligible donors")
    summary["donor_sem"] = summary["donor_sd"] / np.sqrt(summary["n_donors"])
    cell_rows = []
    for source_index, source in enumerate(source_ids):
        for state in states:
            state_mask = labels == state
            cell_rows.append(
                {
                    "qsyq_target_source": source,
                    "subtype": state,
                    "cell_equal_consensus_score": float(
                        qsyq_scores[source_index, state_mask].mean()
                    ),
                    "all_cells_in_subtype": int(state_mask.sum()),
                }
            )
    summary = summary.merge(
        pd.DataFrame(cell_rows),
        on=["qsyq_target_source", "subtype"],
        how="left",
        validate="one_to_one",
    )
    summary["cell_level_subtype_rank"] = summary.groupby("qsyq_target_source")[
        "cell_equal_consensus_score"
    ].rank(ascending=False, method="average")
    summary["within_source_cell_score_z"] = summary.groupby(
        "qsyq_target_source"
    )["cell_equal_consensus_score"].transform(
        lambda values: (
            (values - values.mean()) / values.std(ddof=0)
            if values.std(ddof=0) > 0
            else 0.0
        )
    )
    summary["subtype_rank"] = summary.groupby("qsyq_target_source")[
        "donor_equal_consensus_score"
    ].rank(ascending=False, method="average")
    summary["prespecified_gold_subtype"] = summary["subtype"].str.contains(
        str(cfg["target_cell_pattern"]), case=False, regex=True, na=False
    )
    gold = summary.loc[summary["prespecified_gold_subtype"], "subtype"].unique()
    if len(gold) != 1:
        raise ValueError(f"Expected one Mac-IL1beta gold subtype; found {gold.tolist()}")
    gold_subtype = str(gold[0])

    contrast_rows = []
    for source in source_ids:
        source_donors = donor_table[donor_table["qsyq_target_source"].eq(source)]
        pivot = source_donors.pivot(
            index="donor", columns="subtype", values="whole_qsyq_consensus_score"
        )
        comparators = summary.loc[
            summary["qsyq_target_source"].eq(source)
            & ~summary["prespecified_gold_subtype"],
            "subtype",
        ].astype(str)
        for comparator in comparators:
            paired = pivot[[gold_subtype, comparator]].dropna()
            delta = paired[gold_subtype] - paired[comparator]
            if len(delta) >= 2 and not np.allclose(delta.to_numpy(), 0.0):
                p_value = float(
                    wilcoxon(delta, alternative="greater", method="auto").pvalue
                )
            else:
                p_value = np.nan
            delta_sd = float(delta.std(ddof=1)) if len(delta) > 1 else np.nan
            contrast_rows.append(
                {
                    "qsyq_target_source": source,
                    "gold_subtype": gold_subtype,
                    "comparator_subtype": comparator,
                    "n_paired_donors": len(delta),
                    "mean_paired_difference": float(delta.mean()),
                    "median_paired_difference": float(delta.median()),
                    "paired_cohens_dz": (
                        float(delta.mean() / delta_sd)
                        if np.isfinite(delta_sd) and delta_sd > 0
                        else np.nan
                    ),
                    "gold_higher_donor_fraction": float((delta > 0).mean()),
                    "wilcoxon_p_one_sided": p_value,
                }
            )
    contrasts = pd.DataFrame(contrast_rows)
    if not contrasts.empty:
        contrasts["wilcoxon_fdr_bh"] = bh_fdr(
            contrasts["wilcoxon_p_one_sided"]
        )
    gold_donors = donor_table[donor_table["subtype"].eq(gold_subtype)]
    source_pivot = gold_donors.pivot(
        index="donor",
        columns="qsyq_target_source",
        values="whole_qsyq_consensus_score",
    )
    paired_ab = source_pivot[["qsyq_curated", "qsyq_batman"]].dropna()
    ab_delta = paired_ab["qsyq_curated"] - paired_ab["qsyq_batman"]
    if len(ab_delta) >= 2 and not np.allclose(ab_delta.to_numpy(), 0.0):
        ab_p_value = float(
            wilcoxon(ab_delta, alternative="greater", method="auto").pvalue
        )
    else:
        ab_p_value = np.nan
    ab_sd = float(ab_delta.std(ddof=1)) if len(ab_delta) > 1 else np.nan
    ab_contrast = pd.DataFrame(
        [
            {
                "subtype": gold_subtype,
                "primary_source": "qsyq_curated",
                "comparator_source": "qsyq_batman",
                "n_paired_donors": len(ab_delta),
                "mean_paired_difference": float(ab_delta.mean()),
                "median_paired_difference": float(ab_delta.median()),
                "paired_cohens_dz": (
                    float(ab_delta.mean() / ab_sd)
                    if np.isfinite(ab_sd) and ab_sd > 0
                    else np.nan
                ),
                "qsyq_a_higher_donor_fraction": float((ab_delta > 0).mean()),
                "wilcoxon_p_one_sided": ab_p_value,
            }
        ]
    )
    return donor_table, summary, contrasts, ab_contrast


def make_qsyq_a_ingredient_subtype_tables(
    component_matrix: np.ndarray,
    component_metadata: pd.DataFrame,
    adata,
    cfg: Mapping[str, object],
    active_threshold: float,
    fdr_threshold: float,
    minimum_relative_margin: float,
    top_n: int,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Select target-signature-unique ingredients higher in every comparator subtype."""
    from scipy.stats import mannwhitneyu

    labels = adata.obs[str(cfg["celltype_col"])].astype(str)
    gold_mask = labels.str.contains(
        str(cfg["target_cell_pattern"]), case=False, regex=True, na=False
    ).to_numpy()
    if not gold_mask.any() or gold_mask.all():
        raise ValueError("Ingredient subtype comparison requires gold and comparator cells")

    representatives = []
    for signature, group in component_metadata.groupby(
        "expressed_targets", sort=False, observed=True
    ):
        first = group.iloc[0]
        herbs = sorted(group["herb"].astype(str).unique())
        aliases = sorted(group["ingredient"].astype(str).unique())
        identifier = ""
        for alias in aliases:
            match = re.search(r"(?:^|-)(MOL\d+|ETCM\d+|C\d+)(?:-|$)", alias, re.I)
            if match:
                identifier = match.group(1)
                break
        if not identifier:
            identifier = aliases[0].split("-", 1)[0]
        representatives.append(
            {
                "component_id": f"TARGETSET::{hashlib.sha256(str(signature).encode('utf-8')).hexdigest()[:12]}",
                "component_index": int(group.index[0]),
                "herb": ";".join(herbs),
                "ingredient": ";".join(aliases),
                "display_name": f"{aliases[0]} [{'/'.join(herbs)}]",
                "plot_label": f"{herbs[0]}|{identifier}",
                "equivalent_component_count": len(group),
                "n_expressed_targets": int(first["n_expressed_targets"]),
                "expressed_targets": str(signature),
            }
        )
    representative_table = pd.DataFrame(representatives)
    gold_subtype = str(labels[gold_mask].iloc[0])
    comparator_subtypes = sorted(labels[~gold_mask].unique())
    comparison_rows = []
    for _, meta in representative_table.iterrows():
        component_index = int(meta["component_index"])
        gold_values = component_matrix[component_index, gold_mask]
        for comparator in comparator_subtypes:
            comparator_mask = labels.eq(comparator).to_numpy()
            comparator_values = component_matrix[component_index, comparator_mask]
            result = mannwhitneyu(
                gold_values,
                comparator_values,
                alternative="greater",
                method="auto",
            )
            rank_biserial = (
                2.0
                * float(result.statistic)
                / (len(gold_values) * len(comparator_values))
                - 1.0
            )
            comparison_rows.append(
                {
                    **meta.to_dict(),
                    "gold_subtype": gold_subtype,
                    "comparator_subtype": comparator,
                    "gold_cells": len(gold_values),
                    "comparator_cells": len(comparator_values),
                    "gold_mean_score": float(gold_values.mean()),
                    "comparator_mean_score": float(comparator_values.mean()),
                    "gold_minus_comparator": float(
                        gold_values.mean() - comparator_values.mean()
                    ),
                    "mann_whitney_u": float(result.statistic),
                    "rank_biserial_effect": rank_biserial,
                    "p_value_one_sided": float(result.pvalue),
                }
            )
    comparisons = pd.DataFrame(comparison_rows)
    comparisons["fdr_bh_within_comparator"] = comparisons.groupby(
        "comparator_subtype", observed=True
    )["p_value_one_sided"].transform(lambda values: bh_fdr(values))
    comparisons["passes_pairwise_rule"] = (
        comparisons["gold_minus_comparator"].gt(0)
        & comparisons["fdr_bh_within_comparator"].le(float(fdr_threshold))
    )
    differential = (
        comparisons.groupby("component_id", observed=True)
        .agg(
            herb=("herb", "first"),
            ingredient=("ingredient", "first"),
            display_name=("display_name", "first"),
            plot_label=("plot_label", "first"),
            component_index=("component_index", "first"),
            equivalent_component_count=("equivalent_component_count", "first"),
            n_expressed_targets=("n_expressed_targets", "first"),
            expressed_targets=("expressed_targets", "first"),
            gold_mean_score=("gold_mean_score", "first"),
            best_comparator_mean_score=("comparator_mean_score", "max"),
            gold_margin_over_best_comparator=("gold_minus_comparator", "min"),
            minimum_rank_biserial_effect=("rank_biserial_effect", "min"),
            maximum_pairwise_fdr=("fdr_bh_within_comparator", "max"),
            comparator_count=("comparator_subtype", "nunique"),
            passed_comparator_count=("passes_pairwise_rule", "sum"),
        )
        .reset_index()
    )
    differential["relative_margin_over_best_comparator"] = (
        differential["gold_margin_over_best_comparator"]
        / differential["gold_mean_score"].abs().clip(lower=1e-12)
    )
    differential["mac_il1b_mean_highest"] = (
        differential["gold_margin_over_best_comparator"].gt(0)
    )
    differential["stringent_pairwise_support"] = (
        differential["passed_comparator_count"].eq(
            differential["comparator_count"]
        )
        & differential["gold_mean_score"].gt(0)
        & differential["relative_margin_over_best_comparator"].ge(
            float(minimum_relative_margin)
        )
    )
    differential["mac_il1b_enriched"] = differential["mac_il1b_mean_highest"]
    differential = differential.sort_values(
        [
            "mac_il1b_mean_highest",
            "relative_margin_over_best_comparator",
            "minimum_rank_biserial_effect",
        ],
        ascending=[False, False, False],
    ).reset_index(drop=True)
    selected_ids = differential.loc[
        differential["mac_il1b_mean_highest"], "component_id"
    ].head(int(top_n)).tolist()
    if not selected_ids:
        raise ValueError(
            "No curated QSYQ-A ingredient had its highest mean in Mac-IL1beta"
        )
    differential["selected_for_dotplot"] = differential["component_id"].isin(
        selected_ids
    )
    selected = differential.set_index("component_id").loc[selected_ids]
    component_position = selected["component_index"].astype(int).to_dict()
    subtype_order = [
        *sorted(
            labels[labels.str.contains(
                str(cfg["target_cell_pattern"]), case=False, regex=True, na=False
            )].unique()
        ),
        *sorted(
            labels[~labels.str.contains(
                str(cfg["target_cell_pattern"]), case=False, regex=True, na=False
            )].unique()
        ),
    ]
    dot_rows = []
    for display_order, component_id in enumerate(selected_ids, start=1):
        component_index = component_position[component_id]
        for subtype_order_index, subtype in enumerate(subtype_order, start=1):
            mask = labels.eq(subtype).to_numpy()
            values = component_matrix[component_index, mask]
            dot_rows.append(
                {
                    "component_id": component_id,
                    "herb": selected.loc[component_id, "herb"],
                    "ingredient": selected.loc[component_id, "ingredient"],
                    "display_name": selected.loc[component_id, "display_name"],
                    "plot_label": selected.loc[component_id, "plot_label"],
                    "stringent_pairwise_support": bool(
                        selected.loc[component_id, "stringent_pairwise_support"]
                    ),
                    "ingredient_display_order": display_order,
                    "subtype": subtype,
                    "subtype_display_order": subtype_order_index,
                    "n_cells": int(mask.sum()),
                    "mean_ingredient_score": float(values.mean()),
                    "median_ingredient_score": float(np.median(values)),
                    "active_cell_fraction": float(
                        np.mean(values > float(active_threshold))
                    ),
                }
            )
    dot_table = pd.DataFrame(dot_rows)
    dot_table["within_ingredient_subtype_z"] = dot_table.groupby(
        "component_id", observed=True
    )["mean_ingredient_score"].transform(
        lambda values: (
            (values - values.mean()) / values.std(ddof=0)
            if values.std(ddof=0) > 0
            else 0.0
        )
    )
    dot_table["within_ingredient_relative_intensity"] = dot_table.groupby(
        "component_id", observed=True
    )["mean_ingredient_score"].transform(
        lambda values: (
            (values - values.min()) / (values.max() - values.min())
            if values.max() > values.min()
            else 0.0
        )
    )
    return differential, comparisons, dot_table


def plot_qsyq_a_ingredient_subtype_dotplot(
    dot_table: pd.DataFrame,
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

    ingredients = (
        dot_table[["plot_label", "ingredient_display_order"]]
        .drop_duplicates()
        .sort_values("ingredient_display_order")["plot_label"]
        .astype(str)
        .tolist()
    )
    subtypes = (
        dot_table[["subtype", "subtype_display_order"]]
        .drop_duplicates()
        .sort_values("subtype_display_order")["subtype"]
        .astype(str)
        .tolist()
    )
    ingredient_position = {value: index for index, value in enumerate(ingredients)}
    subtype_position = {value: index for index, value in enumerate(subtypes)}
    x = dot_table["plot_label"].map(ingredient_position).to_numpy(float)
    y = dot_table["subtype"].map(subtype_position).to_numpy(float)
    scores = dot_table["within_ingredient_subtype_z"].to_numpy(float)
    relative_intensity = dot_table[
        "within_ingredient_relative_intensity"
    ].to_numpy(float)
    limit = max(float(np.nanmax(np.abs(scores))), 1.0)
    cmap = LinearSegmentedColormap.from_list(
        "npg_blue_white_red", ["#3C5488", "#F7F7F7", "#E64B35"]
    )
    fig, axis = plt.subplots(
        figsize=(max(10.0, 0.58 * len(ingredients) + 4.0), 4.8)
    )
    points = axis.scatter(
        x,
        y,
        s=20.0 + 210.0 * relative_intensity,
        c=scores,
        cmap=cmap,
        norm=TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit),
        edgecolors="none",
    )
    axis.set_xticks(range(len(ingredients)), ingredients, rotation=45, ha="right")
    axis.set_yticks(range(len(subtypes)), subtypes)
    axis.invert_yaxis()
    axis.set_xlabel("QSYQ-A ingredient")
    axis.set_ylabel("Macrophage subtype")
    axis.set_title(
        f"QSYQ-A ingredients with highest mean activity in Mac-IL1beta (n={len(ingredients)})"
    )
    axis.grid(False, which="both")
    axis.minorticks_off()
    for spine in axis.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1.0)
    colorbar = fig.colorbar(points, ax=axis, pad=0.02)
    colorbar.set_label("Within-ingredient subtype z-score")
    handles = []
    for relative_value in (0.25, 0.50, 1.00):
        handles.append(
            axis.scatter(
                [],
                [],
                s=20.0 + 210.0 * relative_value,
                color="#D6DCE2",
                edgecolors="none",
                label=f"{relative_value:.0%}",
            )
        )
    axis.legend(
        handles=handles,
        title="Relative score",
        frameon=False,
        bbox_to_anchor=(1.18, 1.0),
        loc="upper left",
    )
    fig.tight_layout()
    save_figure(fig, output_dir / "figure_qsyq_a_ingredient_subtype_dotplot")
    plt.close(fig)


def plot_whole_qsyq_subtypes(
    donor_table: pd.DataFrame,
    summary: pd.DataFrame,
    ab_contrast: pd.DataFrame,
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt

    fig, axis = plt.subplots(figsize=(5.4, 4.4))
    gold = str(ab_contrast["subtype"].iloc[0])
    gold_donors = donor_table[donor_table["subtype"].eq(gold)]
    source_pivot = gold_donors.pivot(
        index="donor",
        columns="qsyq_target_source",
        values="whole_qsyq_consensus_score",
    )[["qsyq_curated", "qsyq_batman"]].dropna()
    for _, row in source_pivot.iterrows():
        axis.plot(
            [0, 1],
            [row["qsyq_curated"], row["qsyq_batman"]],
            color="#A8ADB3",
            linewidth=0.8,
            alpha=0.8,
        )
    axis.scatter(
        np.zeros(len(source_pivot)), source_pivot["qsyq_curated"], color="#C43C39", s=28
    )
    axis.scatter(
        np.ones(len(source_pivot)), source_pivot["qsyq_batman"], color="#2368A2", s=28
    )
    axis.set_xticks([0, 1], ["QSYQ-A", "QSYQ-B"])
    axis.set_ylabel("Sample mean Consensus score")
    p_value = float(ab_contrast["wilcoxon_p_one_sided"].iloc[0])
    axis.set_title(f"Mac-IL1beta sample-level A vs B\npaired P={p_value:.4g}")
    axis.grid(False, which="both")
    axis.minorticks_off()
    for spine in axis.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1.0)
    fig.tight_layout()
    save_figure(fig, output_dir / "figure_whole_qsyq_macrophage_subtype_consensus")
    plt.close(fig)


def run_whole_qsyq_macrophage_subtypes(
    adata,
    curated: Mapping[str, Mapping[str, Sequence[str]]],
    batman: Mapping[str, Mapping[str, Sequence[str]]],
    args,
    cfg: Mapping[str, object],
) -> None:
    output_dir = Path(args.output_dir) / "macrophage"
    output_dir.mkdir(parents=True, exist_ok=True)
    (
        qsyq_scores,
        source_ids,
        herb_audit,
        component_matrix,
        component_metadata,
    ) = build_whole_qsyq_ab_scores(
        adata,
        curated,
        batman,
        args.active_threshold,
        quiet=not args.verbose_score_genes,
    )
    donor_table, summary, contrasts, ab_contrast = summarize_whole_qsyq_subtypes(
        qsyq_scores, source_ids, adata, cfg, args.min_donors_per_cell_group
    )
    ingredient_differential, ingredient_pairwise, ingredient_dot_table = (
        make_qsyq_a_ingredient_subtype_tables(
            component_matrix,
            component_metadata,
            adata,
            cfg,
            args.active_threshold,
            args.ingredient_dotplot_fdr,
            args.ingredient_dotplot_min_relative_margin,
            args.ingredient_dotplot_top_n,
        )
    )
    herb_audit.to_csv(output_dir / "whole_qsyq_herb_target_coverage.csv", index=False)
    donor_table.to_csv(
        output_dir / "whole_qsyq_macrophage_subtype_donor_scores.csv", index=False
    )
    summary.to_csv(
        output_dir / "whole_qsyq_macrophage_subtype_consensus.csv", index=False
    )
    contrasts.to_csv(
        output_dir / "mac_il1b_vs_other_subtypes_paired_contrasts.csv", index=False
    )
    ab_contrast.to_csv(
        output_dir / "mac_il1b_qsyq_a_vs_b_paired_contrast.csv", index=False
    )
    ingredient_differential.to_csv(
        output_dir / "qsyq_a_ingredient_mac_il1b_differential.csv", index=False
    )
    ingredient_differential.loc[
        ingredient_differential["selected_for_dotplot"],
        [
            "plot_label",
            "display_name",
            "herb",
            "ingredient",
            "equivalent_component_count",
            "n_expressed_targets",
            "expressed_targets",
            "gold_mean_score",
            "best_comparator_mean_score",
            "gold_margin_over_best_comparator",
            "relative_margin_over_best_comparator",
            "minimum_rank_biserial_effect",
            "maximum_pairwise_fdr",
            "stringent_pairwise_support",
        ],
    ].to_csv(
        output_dir / "qsyq_a_ingredient_dotplot_annotation.csv", index=False
    )
    ingredient_pairwise.to_csv(
        output_dir / "qsyq_a_ingredient_mac_il1b_pairwise_comparisons.csv",
        index=False,
    )
    ingredient_dot_table.to_csv(
        output_dir / "qsyq_a_ingredient_subtype_dotplot_data.csv", index=False
    )
    np.savez_compressed(
        output_dir / "whole_qsyq_cell_scores.npz",
        score_matrix=qsyq_scores,
        source_ids=np.asarray(source_ids),
        obs_names_sha256=np.asarray([obs_names_sha256(adata.obs_names)]),
    )
    np.savez_compressed(
        output_dir / "qsyq_a_ingredient_cell_scores.npz",
        score_matrix=component_matrix,
        component_ids=component_metadata["component_id"].astype(str).to_numpy(),
        obs_names_sha256=np.asarray([obs_names_sha256(adata.obs_names)]),
    )
    run_metadata = {
        "analysis": "whole_qsyq_ab_macrophage_subtype_consensus",
        "formula_scope": "complete_four_herb_dose_weighted_qsyq",
        "background_formula_reranking": False,
        "target_library_sensitivity_comparator": "qsyq_batman",
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "pandas_version": pd.__version__,
        "scanpy_version": importlib.metadata.version("scanpy"),
        "anndata_version": importlib.metadata.version("anndata"),
        "adata_path": str(cfg["adata_path"]),
        "n_cells": int(adata.n_obs),
        "obs_names_sha256": obs_names_sha256(adata.obs_names),
        "active_threshold": args.active_threshold,
        "score_genes_use_raw": True,
        "score_genes_ctrl_size": 50,
        "score_genes_n_bins": 25,
        "score_genes_random_state": 0,
        "score_genes_ctrl_as_ref": True,
        "ingredient_target_filter": "adata.var_names",
        "ingredient_dotplot_fdr": args.ingredient_dotplot_fdr,
        "ingredient_dotplot_min_relative_margin": (
            args.ingredient_dotplot_min_relative_margin
        ),
        "ingredient_dotplot_top_n": args.ingredient_dotplot_top_n,
        "min_cells_per_donor_per_subtype": int(
            cfg["min_target_cells_per_donor"]
        ),
        "eligible_donors": sorted(donor_table["donor"].astype(str).unique()),
    }
    with (output_dir / "run_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(run_metadata, handle, indent=2, sort_keys=True)
    plot_whole_qsyq_subtypes(donor_table, summary, ab_contrast, output_dir)
    plot_qsyq_a_ingredient_subtype_dotplot(ingredient_dot_table, output_dir)
    print("\n=== Whole-QSYQ A/B Consensus across macrophage subtypes ===")
    print(
        summary.sort_values(["qsyq_target_source", "subtype_rank"]).to_string(
            index=False
        )
    )
    print("\n=== Paired Mac-IL1beta contrasts ===")
    print(contrasts.to_string(index=False))
    print("\n=== Mac-IL1beta QSYQ-A versus QSYQ-B ===")
    print(ab_contrast.to_string(index=False))
    print(
        "\n=== Mac-IL1beta-enriched QSYQ-A ingredients selected for dot plot ==="
    )
    print(
        ingredient_differential.loc[
            ingredient_differential["selected_for_dotplot"],
            [
                "display_name",
                "plot_label",
                "herb",
                "gold_margin_over_best_comparator",
                "relative_margin_over_best_comparator",
                "minimum_rank_biserial_effect",
                "maximum_pairwise_fdr",
            ],
        ].to_string(index=False)
    )
    print(f"[DONE] Saved whole-QSYQ subtype analysis: {output_dir}")



def main() -> None:
    parser = argparse.ArgumentParser(
        description="Donor-aware Consensus curated-QSYQ validation"
    )
    parser.add_argument("--dataset", required=True, choices=sorted(DATASETS))
    parser.add_argument("--adata_path", default=None)
    parser.add_argument("--celltype_col", default=None)
    parser.add_argument("--group_col", default=None)
    parser.add_argument("--donor_col", default=None)
    parser.add_argument("--target_cell_pattern", default=None)
    parser.add_argument("--curated_dir", default=DEFAULT_QSYQ_TARGET_DIR)
    parser.add_argument("--batman_herb_pkl", default=DEFAULT_BATMAN_HERB_PKL)
    parser.add_argument(
        "--screen_manifest", default=str(DEFAULT_DISTANT_SCREEN_MANIFEST)
    )
    parser.add_argument("--output_dir", default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--active_threshold", type=float, default=0.0)
    parser.add_argument("--ingredient_dotplot_fdr", type=float, default=0.05)
    parser.add_argument(
        "--ingredient_dotplot_min_relative_margin", type=float, default=0.10
    )
    parser.add_argument("--ingredient_dotplot_top_n", type=int, default=20)
    parser.add_argument("--min_target_cells_per_donor", type=int, default=None)
    parser.add_argument("--min_donors_per_cell_group", type=int, default=3)
    parser.add_argument("--verbose_score_genes", action="store_true")
    args = parser.parse_args()

    import scanpy as sc

    cfg = dict(DATASETS[args.dataset])
    for name in [
        "adata_path",
        "celltype_col",
        "group_col",
        "donor_col",
        "target_cell_pattern",
        "min_target_cells_per_donor",
    ]:
        value = getattr(args, name)
        if value is not None:
            cfg[name] = value
    adata = sc.read_h5ad(str(cfg["adata_path"]))
    for column in [cfg["celltype_col"], cfg["group_col"], cfg["donor_col"]]:
        if str(column) not in adata.obs:
            raise ValueError(f"Required obs column not found: {column}")

    ensure_batman_herb_pkl(args.batman_herb_pkl)
    batman = load_herb_target_library(args.batman_herb_pkl)
    curated = load_herb_target_library(args.curated_dir)
    if args.dataset == "macrophage":
        run_whole_qsyq_macrophage_subtypes(adata, curated, batman, args, cfg)
        return

    panel = build_distant_screen_panel_for_context(
        validation="qsyq_hfref_primary_macrophage",
        dataset=args.dataset,
        target_source="qsyq_local_ingredient_target",
        background_herb_pkl=args.batman_herb_pkl,
        screen_manifest=args.screen_manifest,
    )
    matrix, metadata, herb_audit = build_formula_score_matrix(
        adata,
        panel,
        batman,
        curated,
        args.active_threshold,
        quiet=not args.verbose_score_genes,
    )
    panel_scores, target_rows, donor_context = make_formula_rank_tables(
        matrix, metadata, adata, cfg
    )
    cell_groups, cell_target_rows = make_cell_group_table(
        matrix,
        metadata,
        adata,
        cfg,
        min_donors_per_group=args.min_donors_per_cell_group,
    )
    target_rows = target_rows.merge(
        cell_target_rows, on="qsyq_target_source", how="left"
    )
    ordered_sources = target_rows.sort_values(
        ["target_rank", "empirical_percentile", "background_z_score"],
        ascending=[True, False, False],
    ).index
    target_rows["cell_level_source_order"] = 0
    target_rows.loc[ordered_sources, "cell_level_source_order"] = np.arange(
        1, len(ordered_sources) + 1
    )

    output_dir = Path(args.output_dir) / args.dataset
    output_dir.mkdir(parents=True, exist_ok=True)
    metadata.to_csv(output_dir / "formula_score_matrix_metadata.csv", index=False)
    herb_audit.to_csv(output_dir / "herb_target_coverage.csv", index=False)
    panel_scores.to_csv(output_dir / "donor_equal_formula_ranking.csv", index=False)
    target_rows.to_csv(output_dir / "qsyq_target_library_ab.csv", index=False)
    donor_context.to_csv(output_dir / "qsyq_donor_context.csv", index=False)
    cell_groups.to_csv(
        output_dir / "qsyq_cell_group_consensus_score.csv", index=False
    )
    np.savez_compressed(
        output_dir / "consensus_formula_cell_scores.npz",
        score_matrix=matrix,
        formula_ids=metadata["formula_id"].astype(str).to_numpy(),
        formula_names=metadata["formula"].astype(str).to_numpy(),
        formula_categories=metadata["formula_category"].astype(str).to_numpy(),
        obs_names_sha256=np.asarray([obs_names_sha256(adata.obs_names)]),
    )
    run_metadata = {
        "analysis": "qsyq_donor_aware_consensus_curated_target_validation",
        "primary_target_source": "qsyq_curated",
        "plot_only_sensitivity_source": "qsyq_batman",
        "dataset": args.dataset,
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "pandas_version": pd.__version__,
        "scanpy_version": importlib.metadata.version("scanpy"),
        "anndata_version": importlib.metadata.version("anndata"),
        "adata_path": str(cfg["adata_path"]),
        "n_cells": int(adata.n_obs),
        "obs_names_sha256": obs_names_sha256(adata.obs_names),
        "screen_manifest": str(args.screen_manifest),
        "screen_manifest_sha256": sha256_file(args.screen_manifest),
        "active_threshold": args.active_threshold,
        "min_target_cells_per_donor": int(cfg["min_target_cells_per_donor"]),
        "score_genes_random_state": 0,
        "score_genes_use_raw": True,
        "score_genes_ctrl_size": 50,
        "score_genes_n_bins": 25,
        "score_genes_ctrl_as_ref": True,
        "ingredient_target_filter": "adata.var_names",
        "eligible_donors": sorted(donor_context["donor"].astype(str).unique()),
    }
    with (output_dir / "run_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(run_metadata, handle, indent=2, sort_keys=True)
    plot_validation(panel_scores, cell_groups, donor_context, output_dir)

    print("\n=== Donor-aware Consensus curated-QSYQ retrieval ===")
    print(
        target_rows.sort_values("cell_level_source_order")[
            [
                "qsyq_target_source",
                "target_rank",
                "n_formulas",
                "unique_top1",
                "empirical_percentile",
                "background_z_score",
                "cell_group_target_rank",
                "cell_group_unique_top1",
            ]
        ].to_string(index=False)
    )
    print(
        f"[DONORS] used={donor_context['donor'].nunique()} "
        f"minimum_target_cells={cfg['min_target_cells_per_donor']}"
    )
    print(f"[DONE] Saved donor-aware curated-QSYQ validation: {output_dir}")


if __name__ == "__main__":
    main()
