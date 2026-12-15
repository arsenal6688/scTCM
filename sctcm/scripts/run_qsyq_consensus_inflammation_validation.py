# -*- coding: utf-8 -*-
"""Broad enrichment of target-family-FDR HFrEF-up curated QSYQ targets."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import platform
import sys
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from sctcm.d4c.herb_algorithm_matrix import (
    bh_fdr,
    load_herb_target_library,
    read_gmt,
    resolve_key,
)
from sctcm.validation.formula_benchmark_panel import (
    DEFAULT_QSYQ_TARGET_DIR,
    DEFAULT_RESULT_ROOT,
    QSYQ_HERB_WEIGHTS,
)
from sctcm.validation.qsyq_consensus_scoring import sha256_file
from sctcm.validation.qsyq_pathway_annotation import (
    EXPLORATORY_MECHANISM_LABELS,
    LITERATURE_MECHANISM_LABELS,
    LITERATURE_MECHANISM_PATTERNS,
    classify_exploratory_mechanisms,
    classify_literature_mechanisms,
    pathway_annotation_class,
)


DEFAULT_OUTPUT_DIR = str(
    DEFAULT_RESULT_ROOT / "qsyq_broad_pathway_enrichment"
)
# External datasets are not shipped with the repository. Place them under
# data/external/ (or override the defaults via command-line arguments).
DEFAULT_MAJOR_ADATA = str(
    REPO_ROOT / "data" / "external" / "04.celltype_manual.h5ad"
)
DEFAULT_MACROPHAGE_ADATA = str(
    REPO_ROOT / "data" / "external" / "06-1.macrophage_subtypes_manual.h5ad"
)
DEFAULT_HALLMARK_GMT = str(
    REPO_ROOT / "data" / "external" / "pathways" / "h.all.latest.symbols.gmt"
)
DEFAULT_REACTOME_GMT = str(
    REPO_ROOT / "data" / "external" / "pathways" / "Reactome_Pathways_2024.gmt"
)
DEFAULT_WIKIPATHWAYS_GMT = str(
    REPO_ROOT / "data" / "external" / "pathways" / "WikiPathways_2024_Human.gmt"
)

ANALYSES = {
    "major_macrophage": {
        "celltype_col": "major_celltype",
        "target_pattern": r"^Macrophage$",
        "target_label": "Macrophage",
    },
    "mac_il1b": {
        "celltype_col": "celltype_manual",
        "target_pattern": r"Mac-IL1",
        "target_label": "Mac-IL1beta",
    },
}

def obs_names_sha256(obs_names: Sequence[object]) -> str:
    digest = hashlib.sha256()
    for value in obs_names:
        digest.update(str(value).encode("utf-8"))
        digest.update(b"\0")
    return digest.hexdigest()


def normalize_gene(value: object) -> str:
    return str(value).strip().upper()


def qsyq_formula_target_set(
    library: Mapping[str, Mapping[str, Sequence[str]]],
) -> set[str]:
    targets: set[str] = set()
    for herb in QSYQ_HERB_WEIGHTS:
        key = resolve_key(library, herb)
        if key is None:
            raise ValueError(f"Curated QSYQ herb not found: {herb}")
        for genes in library[key].values():
            targets.update(normalize_gene(gene) for gene in genes if str(gene).strip())
    return targets


def cell_level_hf_degs(
    adata,
    qsyq_targets: set[str],
    analysis_id: str,
    cfg: Mapping[str, str],
    donor_col: str,
    group_col: str,
    min_cells_per_group: int,
    marker_fdr: float,
    case_label: str,
    control_label: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run cell-level HF-vs-CTRL Wilcoxon DEG from the full raw gene matrix."""
    import scanpy as sc

    if adata.raw is None:
        raise ValueError(
            f"{analysis_id} has no adata.raw matrix; full-transcriptome DEG is required"
        )
    matrix_n_vars = int(adata.n_vars)
    raw_n_vars = int(adata.raw.n_vars)
    if raw_n_vars < matrix_n_vars:
        raise ValueError(
            f"{analysis_id} adata.raw has fewer genes than adata.X "
            f"({raw_n_vars} < {matrix_n_vars})"
        )

    labels = adata.obs[str(cfg["celltype_col"])].astype(str)
    target_mask = labels.str.contains(
        str(cfg["target_pattern"]), case=False, regex=True, na=False
    ).to_numpy()
    group_values = adata.obs[group_col].astype(str)
    selected_groups = group_values.str.upper().isin(
        {str(case_label).upper(), str(control_label).upper()}
    ).to_numpy()
    subset = adata[target_mask & selected_groups].copy()
    subset.obs["_qsyq_condition"] = np.where(
        subset.obs[group_col].astype(str).str.upper().eq(str(case_label).upper()),
        str(case_label),
        str(control_label),
    )
    raw_matrix = subset.raw.X
    if hasattr(raw_matrix, "getnnz"):
        raw_detected_mask = np.asarray(raw_matrix.getnnz(axis=0)).ravel() > 0
    else:
        raw_detected_mask = np.asarray(np.any(np.asarray(raw_matrix) != 0, axis=0)).ravel()
    raw_detected_genes = {
        normalize_gene(gene)
        for gene, detected in zip(subset.raw.var_names, raw_detected_mask)
        if bool(detected)
    }
    cell_counts = subset.obs["_qsyq_condition"].value_counts()
    if (
        int(cell_counts.get(str(case_label), 0)) < min_cells_per_group
        or int(cell_counts.get(str(control_label), 0)) < min_cells_per_group
    ):
        raise ValueError(
            f"{analysis_id} requires >= {min_cells_per_group} cells in each condition"
        )
    sc.tl.rank_genes_groups(
        subset,
        groupby="_qsyq_condition",
        groups=[str(case_label)],
        reference=str(control_label),
        method="wilcoxon",
        corr_method="benjamini-hochberg",
        pts=True,
        use_raw=True,
    )
    marker_table = sc.get.rank_genes_groups_df(subset, group=str(case_label))
    marker_table["analysis_id"] = analysis_id
    marker_table["target_cell_state"] = str(cfg["target_label"])
    marker_table["gene"] = marker_table["names"].map(normalize_gene)
    marker_table["expressed_in_target_state"] = marker_table["gene"].isin(
        raw_detected_genes
    )
    marker_table["genome_wide_fdr"] = marker_table["pvals_adj"]
    marker_table["hf_up_deg"] = (
        marker_table["scores"].fillna(0.0).gt(0)
        & marker_table["genome_wide_fdr"].fillna(1.0).le(marker_fdr)
    )
    marker_table["is_qsyq_curated_target"] = marker_table["gene"].isin(qsyq_targets)
    expressed_qsyq_mask = (
        marker_table["expressed_in_target_state"]
        & marker_table["is_qsyq_curated_target"]
    )
    marker_table["qsyq_target_fdr"] = np.nan
    marker_table.loc[expressed_qsyq_mask, "qsyq_target_fdr"] = bh_fdr(
        marker_table.loc[expressed_qsyq_mask, "pvals"].fillna(1.0).to_numpy(float)
    )
    marker_table["qsyq_target_hf_up"] = (
        expressed_qsyq_mask
        & marker_table["scores"].fillna(0.0).gt(0)
        & marker_table["qsyq_target_fdr"].fillna(1.0).le(marker_fdr)
    )
    marker_table["selected_for_ora"] = marker_table["qsyq_target_hf_up"]
    marker_table["selected_by_genome_wide_fdr"] = (
        marker_table["hf_up_deg"] & marker_table["is_qsyq_curated_target"]
    )
    marker_table["selection_rule"] = (
        f"target-state cell-level {case_label} > {control_label}; "
        "Scanpy Wilcoxon on adata.raw; score > 0; expressed curated QSYQ "
        f"targets with target-family BH-FDR <= {marker_fdr:g}"
    )
    marker_table = marker_table.sort_values(
        ["selected_for_ora", "qsyq_target_fdr", "genome_wide_fdr", "scores"],
        ascending=[False, True, True, False],
    )
    sample_counts = (
        subset.obs.groupby([donor_col, "_qsyq_condition"], observed=True)
        .size()
        .reset_index(name="n_target_state_cells")
        .rename(columns={donor_col: "sample", "_qsyq_condition": "condition"})
    )
    sample_counts.insert(0, "analysis_id", analysis_id)
    audit = pd.DataFrame(
        [
            {
                "analysis_id": analysis_id,
                "expression_source": "adata.raw",
                "adata_x_genes": matrix_n_vars,
                "adata_raw_genes": raw_n_vars,
                "adata_raw_genes_detected_in_target_state": len(raw_detected_genes),
                "de_genes_returned": int(len(marker_table)),
                "qsyq_targets_in_library": len(qsyq_targets),
                "transcriptome_genes_tested": int(
                    marker_table["expressed_in_target_state"].sum()
                ),
                "hf_up_degs": int(marker_table["hf_up_deg"].sum()),
                "qsyq_targets_expressed_in_target_state": int(
                    expressed_qsyq_mask.sum()
                ),
                "qsyq_target_hf_up_genome_wide_fdr": int(
                    marker_table["selected_by_genome_wide_fdr"].sum()
                ),
                "qsyq_target_hf_up_target_family_fdr": int(
                    marker_table["selected_for_ora"].sum()
                ),
                "hf_cells": int(cell_counts.get(str(case_label), 0)),
                "ctrl_cells": int(cell_counts.get(str(control_label), 0)),
                "hf_samples": int(
                    sample_counts.loc[
                        sample_counts["condition"].eq(str(case_label)), "sample"
                    ].nunique()
                ),
                "ctrl_samples": int(
                    sample_counts.loc[
                        sample_counts["condition"].eq(str(control_label)), "sample"
                    ].nunique()
                ),
            }
        ]
    )
    print(
        f"[RAW] {analysis_id}: adata.X genes={matrix_n_vars} "
        f"adata.raw genes={raw_n_vars} DEG rows={len(marker_table)}"
    )
    print(
        f"[TARGET-FDR] {analysis_id}: expressed_QSYQ_targets={int(expressed_qsyq_mask.sum())} "
        f"genome_wide_selected={int(marker_table['selected_by_genome_wide_fdr'].sum())} "
        f"target_family_selected={int(marker_table['selected_for_ora'].sum())}"
    )
    return sample_counts, marker_table, audit


def load_pathway_libraries(paths: Mapping[str, str]) -> dict[str, dict[str, set[str]]]:
    libraries = {}
    for source_db, path in paths.items():
        modules = read_gmt([path])
        if not modules:
            raise ValueError(f"No pathways loaded from {path}")
        libraries[source_db] = {
            str(term): {normalize_gene(gene) for gene in genes}
            for term, genes in modules.items()
        }
        print(f"[GMT] {source_db}: {len(modules)} terms")
    return libraries


def run_ora(
    analysis_id: str,
    query_genes: set[str],
    universe_genes: set[str],
    libraries: Mapping[str, Mapping[str, set[str]]],
    min_term_genes: int,
    max_term_genes: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    from scipy.stats import fisher_exact

    query = query_genes & universe_genes
    if len(query) < 2:
        print(
            f"[WARN] {analysis_id}: strict DEG-overlap ORA not estimable; "
            f"selected QSYQ targets={len(query)}"
        )
        return pd.DataFrame(), pd.DataFrame()
    rows = []
    filter_rows = []
    for source_db, modules in libraries.items():
        source_rows = []
        n_too_small = 0
        n_too_large = 0
        for term, genes in modules.items():
            module = genes & universe_genes
            if len(genes) < min_term_genes or len(module) < min_term_genes:
                n_too_small += 1
                continue
            if len(genes) > max_term_genes or len(module) > max_term_genes:
                n_too_large += 1
                continue
            overlap = query & module
            a = len(overlap)
            b = len(query - module)
            c = len(module - query)
            d = len(universe_genes - query - module)
            odds_ratio, p_value = fisher_exact(
                [[a, b], [c, d]], alternative="greater"
            )
            source_rows.append(
                {
                    "analysis_id": analysis_id,
                    "enrichment_method": "cell_level_qsyq_target_family_hf_up_ora",
                    "source_db": source_db,
                    "term": term,
                    "p_value": float(p_value),
                    "odds_ratio": float(odds_ratio),
                    "enrichment_effect": float(
                        np.log2(np.clip(odds_ratio, 1e-6, 1e6))
                    ),
                    "overlap_gene_count": a,
                    "query_gene_count": len(query),
                    "term_gene_count_raw": len(genes),
                    "term_gene_count_in_expression_universe": len(module),
                    "expression_universe_gene_count": len(universe_genes),
                    "gene_ratio": a / len(query),
                    "background_ratio": len(module) / len(universe_genes),
                    "overlap_genes": ";".join(sorted(overlap)),
                }
            )
        filter_rows.append(
            {
                "analysis_id": analysis_id,
                "source_db": source_db,
                "library_term_count": len(modules),
                "tested_term_count": len(source_rows),
                "excluded_too_small": n_too_small,
                "excluded_too_large": n_too_large,
                "min_term_genes_raw_and_expression_universe": min_term_genes,
                "max_term_genes_raw_and_expression_universe": max_term_genes,
                "expression_universe_gene_count": len(universe_genes),
            }
        )
        source_table = pd.DataFrame(source_rows)
        if source_table.empty:
            continue
        source_table["adjusted_p_value"] = bh_fdr(source_table["p_value"])
        source_table = source_table.sort_values(
            ["adjusted_p_value", "p_value", "odds_ratio"],
            ascending=[True, True, False],
        )
        source_table["rank_in_analysis_database"] = np.arange(
            1, len(source_table) + 1
        )
        rows.append(source_table)
    if not rows:
        return pd.DataFrame(), pd.DataFrame(filter_rows)
    return pd.concat(rows, ignore_index=True), pd.DataFrame(filter_rows)


def audit_known_mechanisms(enrichment: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    hit_rows = []
    for _, row in enrichment.iterrows():
        for mechanism in classify_literature_mechanisms(row["term"]):
            record = row.to_dict()
            record["mechanism"] = mechanism
            record["mechanism_label"] = LITERATURE_MECHANISM_LABELS[mechanism]
            record["match_scope"] = "pathway_name_only"
            hit_rows.append(record)
    hits = pd.DataFrame(hit_rows)
    if not hits.empty:
        hits["meets_minimum_overlap"] = hits["overlap_gene_count"].ge(2)
        hits = hits.sort_values(
            ["analysis_id", "mechanism", "adjusted_p_value", "rank_in_analysis_database"]
        )

    expected = pd.MultiIndex.from_product(
        [
            enrichment["analysis_id"].drop_duplicates().tolist(),
            list(LITERATURE_MECHANISM_PATTERNS),
        ],
        names=["analysis_id", "mechanism"],
    ).to_frame(index=False)
    expected["mechanism_label"] = expected["mechanism"].map(
        LITERATURE_MECHANISM_LABELS
    )
    if hits.empty:
        summary = expected.copy()
        summary["matched_term_count"] = 0
        summary["best_adjusted_p_value"] = np.nan
        summary["best_database_rank"] = pd.NA
        summary["best_source_db"] = pd.NA
        summary["best_term"] = pd.NA
        summary["best_overlap_genes"] = pd.NA
        summary["best_overlap_gene_count"] = pd.NA
    else:
        counts = (
            hits.groupby(["analysis_id", "mechanism"], observed=True)["term"]
            .nunique()
            .rename("matched_term_count")
            .reset_index()
        )
        best = (
            hits.sort_values(
                [
                    "analysis_id",
                    "mechanism",
                    "meets_minimum_overlap",
                    "adjusted_p_value",
                    "rank_in_analysis_database",
                ],
                ascending=[True, True, False, True, True],
            )
            .groupby(["analysis_id", "mechanism"], observed=True)
            .head(1)[
                [
                    "analysis_id",
                    "mechanism",
                    "adjusted_p_value",
                    "rank_in_analysis_database",
                    "source_db",
                    "term",
                    "overlap_gene_count",
                    "overlap_genes",
                ]
            ]
            .rename(
                columns={
                    "adjusted_p_value": "best_adjusted_p_value",
                    "rank_in_analysis_database": "best_database_rank",
                    "source_db": "best_source_db",
                    "term": "best_term",
                    "overlap_gene_count": "best_overlap_gene_count",
                    "overlap_genes": "best_overlap_genes",
                }
            )
        )
        summary = expected.merge(counts, on=["analysis_id", "mechanism"], how="left")
        summary = summary.merge(best, on=["analysis_id", "mechanism"], how="left")
        summary["matched_term_count"] = summary["matched_term_count"].fillna(0).astype(int)
    summary["recovered_at_fdr_0_05"] = (
        summary["best_adjusted_p_value"].le(0.05)
        & pd.to_numeric(summary["best_overlap_gene_count"], errors="coerce").ge(2)
    ).fillna(False)
    return hits, summary


def save_figure(fig, output_stem: Path) -> None:
    fig.savefig(output_stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".png"), dpi=300, bbox_inches="tight")


def build_broad_display_table(
    enrichment: pd.DataFrame,
    top_n: int,
    display_fdr: float,
    display_min_term_genes: int,
    display_max_term_genes: int,
) -> pd.DataFrame:
    """Blindly select significant Top-N terms per analysis and database."""
    display = enrichment[
        enrichment["adjusted_p_value"].le(display_fdr)
        & enrichment["term_gene_count_raw"].between(
            display_min_term_genes, display_max_term_genes
        )
        & enrichment["term_gene_count_in_expression_universe"].between(
            display_min_term_genes, display_max_term_genes
        )
    ].copy()
    if display.empty:
        display["display_rank_in_analysis_database"] = pd.Series(dtype="int64")
        display["literature_mechanisms"] = pd.Series(dtype="object")
        display["is_literature_related"] = pd.Series(dtype="bool")
        display["exploratory_mechanisms"] = pd.Series(dtype="object")
        display["annotation_class"] = pd.Series(dtype="object")
        display["is_exploratory_candidate"] = pd.Series(dtype="bool")
        return display
    display = display.sort_values(
        ["analysis_id", "source_db", "adjusted_p_value", "p_value", "odds_ratio"],
        ascending=[True, True, True, True, False],
    )
    display = (
        display.groupby(["analysis_id", "source_db"], observed=True)
        .head(top_n)
        .copy()
    )
    display["display_rank_in_analysis_database"] = (
        display.groupby(["analysis_id", "source_db"], observed=True).cumcount() + 1
    )
    display["literature_mechanisms"] = display["term"].map(
        lambda term: ";".join(classify_literature_mechanisms(term))
    )
    display["is_literature_related"] = (
        display["literature_mechanisms"].str.len().gt(0)
        & display["overlap_gene_count"].ge(2)
    )
    display["exploratory_mechanisms"] = display["term"].map(
        lambda term: ";".join(classify_exploratory_mechanisms(term))
    )
    display["annotation_class"] = display.apply(
        lambda row: pathway_annotation_class(
            row["term"], row["adjusted_p_value"], row["overlap_gene_count"]
        ),
        axis=1,
    )
    display["is_literature_related"] = display["annotation_class"].eq("literature")
    display["is_exploratory_candidate"] = display["annotation_class"].eq(
        "exploratory"
    )
    return display.reset_index(drop=True)


def plot_broad_enrichment(display: pd.DataFrame, output_dir: Path) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.cm import ScalarMappable
    from matplotlib.patches import Patch

    analysis_order = list(ANALYSES)
    db_order = ["MSIGDB_HALLMARK", "REACTOME_2024", "WIKIPATHWAYS_2024_HUMAN"]
    analysis_labels = {
        "major_macrophage": "Major Macrophage",
        "mac_il1b": "Mac-IL1beta",
    }
    database_labels = {
        "MSIGDB_HALLMARK": "MSigDB Hallmark",
        "REACTOME_2024": "Reactome 2024",
        "WIKIPATHWAYS_2024_HUMAN": "WikiPathways 2024 Human",
    }
    fig, axes = plt.subplots(2, 3, figsize=(20, 11))
    cmap = plt.get_cmap("RdYlBu_r")
    effects = display["enrichment_effect"].to_numpy(float)
    effect_min = float(np.nanmin(effects)) if effects.size else 0.0
    effect_max = float(np.nanmax(effects)) if effects.size else 1.0
    if effect_max <= effect_min:
        effect_max = effect_min + 1.0
    color_norm = Normalize(vmin=effect_min, vmax=effect_max)
    for row_index, analysis_id in enumerate(analysis_order):
        for column_index, source_db in enumerate(db_order):
            axis = axes[row_index, column_index]
            data = display[
                display["analysis_id"].eq(analysis_id)
                & display["source_db"].eq(source_db)
            ]
            data = data.sort_values("adjusted_p_value", ascending=False)
            if not data.empty:
                y = np.arange(len(data))
                fdr = np.clip(data["adjusted_p_value"].to_numpy(float), 1e-300, 1.0)
                axis.scatter(
                    -np.log10(fdr),
                    y,
                    s=25 + 18 * data["overlap_gene_count"].to_numpy(float),
                    c=data["enrichment_effect"].to_numpy(float),
                    cmap=cmap,
                    norm=color_norm,
                    edgecolor="black",
                    linewidth=0.4,
                )
                labels = [str(term)[:52] for term in data["term"]]
                axis.set_yticks(y, labels, fontsize=7)
                axis.axvline(-math.log10(0.05), color="#555555", linestyle="--")
                for tick_label, is_related, is_exploratory in zip(
                    axis.get_yticklabels(),
                    data["is_literature_related"],
                    data["is_exploratory_candidate"],
                ):
                    if bool(is_related):
                        tick_label.set_bbox(
                            {
                                "facecolor": "none",
                                "edgecolor": "#D62728",
                                "linewidth": 1.0,
                                "boxstyle": "round,pad=0.16",
                            }
                        )
                    elif bool(is_exploratory):
                        tick_label.set_bbox(
                            {
                                "facecolor": "none",
                                "edgecolor": "#2F6DAE",
                                "linewidth": 1.0,
                                "linestyle": "--",
                                "boxstyle": "round,pad=0.16",
                            }
                        )
            else:
                axis.text(
                    0.5,
                    0.5,
                    "No significant terms passed display filters",
                    ha="center",
                    va="center",
                    transform=axis.transAxes,
                    fontsize=8,
                    color="#555555",
                )
            axis.set_xlabel("-log10(BH-FDR)")
            axis.set_title(
                f"{analysis_labels[analysis_id]} | {database_labels[source_db]}"
            )
            axis.grid(False)
            for spine in axis.spines.values():
                spine.set_visible(True)
                spine.set_color("black")
    colorbar_axis = fig.add_axes([0.915, 0.39, 0.012, 0.24])
    colorbar = fig.colorbar(
        ScalarMappable(norm=color_norm, cmap=cmap), cax=colorbar_axis
    )
    colorbar.set_label("log2 odds ratio")
    fig.legend(
        handles=[
            Patch(
                facecolor="none",
                edgecolor="#D62728",
                linewidth=1.0,
                label="Prespecified literature-related term",
            ),
            Patch(
                facecolor="none",
                edgecolor="#2F6DAE",
                linewidth=1.0,
                linestyle="--",
                label="Exploratory extension; experimental validation required",
            ),
        ],
        loc="center left",
        bbox_to_anchor=(0.895, 0.84),
        frameon=False,
    )

    if not display.empty:
        overlap_values = sorted(set(display["overlap_gene_count"].astype(int)))
        size_values = sorted(
            set(
                [
                    overlap_values[0],
                    overlap_values[len(overlap_values) // 2],
                    overlap_values[-1],
                ]
            )
        )
        size_handles = [
            plt.scatter(
                [], [], s=25 + 18 * value, facecolor="white", edgecolor="black",
                linewidth=0.4, label=str(value)
            )
            for value in size_values
        ]
        fig.legend(
            handles=size_handles,
            title="Overlap genes",
            loc="center left",
            bbox_to_anchor=(0.895, 0.73),
            frameon=False,
        )
    fig.suptitle(
        "Blind Top 10 broad enrichment of cell-level HF-up QSYQ-A targets"
    )
    fig.subplots_adjust(
        left=0.24, right=0.87, top=0.93, bottom=0.08, wspace=0.86, hspace=0.44
    )
    save_figure(fig, output_dir / "figure_broad_pathway_enrichment")
    plt.close(fig)


def plot_known_mechanism_audit(hits: pd.DataFrame, output_dir: Path) -> None:
    import matplotlib.pyplot as plt

    if hits.empty:
        return
    display = (
        hits.sort_values(["analysis_id", "mechanism", "adjusted_p_value"])
        .groupby(["analysis_id", "mechanism"], observed=True)
        .head(3)
        .copy()
    )
    display["label"] = display["term"].astype(str).str.slice(0, 58)
    display["panel"] = display["analysis_id"] + " | " + display["mechanism_label"]
    panels = display["panel"].drop_duplicates().tolist()
    fig, axes = plt.subplots(
        len(panels), 1, figsize=(10, max(3.2, 2.3 * len(panels))), squeeze=False
    )
    for axis, panel in zip(axes.ravel(), panels):
        data = display[display["panel"].eq(panel)].sort_values(
            "adjusted_p_value", ascending=False
        )
        y = np.arange(len(data))
        axis.scatter(
            -np.log10(np.clip(data["adjusted_p_value"].to_numpy(float), 1e-300, 1.0)),
            y,
            s=35 + 15 * data["overlap_gene_count"].to_numpy(float),
            color="#C43C39",
            edgecolor="black",
            linewidth=0.4,
        )
        axis.set_yticks(y, data["label"], fontsize=8)
        axis.axvline(-math.log10(0.05), color="#555555", linestyle="--")
        axis.set_xlabel("-log10(BH-FDR)")
        axis.set_title(panel)
        axis.grid(False)
        for spine in axis.spines.values():
            spine.set_visible(True)
            spine.set_color("black")
    fig.tight_layout()
    save_figure(fig, output_dir / "figure_literature_mechanism_recovery")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Broad ORA of target-family-FDR HFrEF-up curated QSYQ targets"
    )
    parser.add_argument("--major_adata", default=DEFAULT_MAJOR_ADATA)
    parser.add_argument("--macrophage_adata", default=DEFAULT_MACROPHAGE_ADATA)
    parser.add_argument("--curated_dir", default=DEFAULT_QSYQ_TARGET_DIR)
    parser.add_argument("--hallmark_gmt", default=DEFAULT_HALLMARK_GMT)
    parser.add_argument("--reactome_gmt", default=DEFAULT_REACTOME_GMT)
    parser.add_argument("--wikipathways_gmt", default=DEFAULT_WIKIPATHWAYS_GMT)
    parser.add_argument("--output_dir", default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--donor_col", default="batch")
    parser.add_argument("--major_group_col", default="group")
    parser.add_argument("--macrophage_group_col", default="Group")
    parser.add_argument("--min_cells_per_group", type=int, default=20)
    parser.add_argument("--marker_fdr", type=float, default=0.05)
    parser.add_argument("--case_label", default="HF")
    parser.add_argument("--control_label", default="CTRL")
    parser.add_argument("--min_term_genes", type=int, default=10)
    parser.add_argument("--max_term_genes", type=int, default=500)
    parser.add_argument("--top_n", type=int, default=10)
    parser.add_argument("--display_fdr", type=float, default=0.05)
    parser.add_argument("--display_min_term_genes", type=int, default=10)
    parser.add_argument("--display_max_term_genes", type=int, default=300)
    args = parser.parse_args()
    if not 0 < args.display_fdr <= 1:
        raise ValueError("--display_fdr must be in (0, 1]")
    if not 2 <= args.min_term_genes <= args.max_term_genes:
        raise ValueError("ORA term-size bounds are invalid")
    if not 2 <= args.display_min_term_genes <= args.display_max_term_genes:
        raise ValueError("Display term-size bounds are invalid")
    if args.top_n < 1:
        raise ValueError("--top_n must be >= 1")

    import scanpy as sc

    curated = load_herb_target_library(args.curated_dir)
    qsyq_targets = qsyq_formula_target_set(curated)
    libraries = load_pathway_libraries(
        {
            "MSIGDB_HALLMARK": args.hallmark_gmt,
            "REACTOME_2024": args.reactome_gmt,
            "WIKIPATHWAYS_2024_HUMAN": args.wikipathways_gmt,
        }
    )
    dataset_specs = {
        "major_macrophage": (args.major_adata, args.major_group_col),
        "mac_il1b": (args.macrophage_adata, args.macrophage_group_col),
    }
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    sample_count_tables = []
    marker_tables = []
    audit_tables = []
    enrichment_tables = []
    pathway_filter_tables = []
    input_hashes = {}
    for analysis_id, (adata_path, group_col) in dataset_specs.items():
        adata = sc.read_h5ad(adata_path)
        print(
            f"[ADATA] {analysis_id}: cells={adata.n_obs} X_genes={adata.n_vars} "
            f"raw_genes={adata.raw.n_vars if adata.raw is not None else 'MISSING'}"
        )
        cfg = ANALYSES[analysis_id]
        for column in [cfg["celltype_col"], args.donor_col, group_col]:
            if str(column) not in adata.obs:
                raise ValueError(f"{analysis_id} missing obs column: {column}")
        sample_counts, markers, audit = cell_level_hf_degs(
            adata,
            qsyq_targets,
            analysis_id,
            cfg,
            args.donor_col,
            group_col,
            args.min_cells_per_group,
            args.marker_fdr,
            args.case_label,
            args.control_label,
        )
        query = set(markers.loc[markers["selected_for_ora"], "gene"].astype(str))
        universe = set(
            markers.loc[markers["expressed_in_target_state"], "gene"].astype(str)
        )
        analysis_dir = output_dir / analysis_id
        analysis_dir.mkdir(parents=True, exist_ok=True)
        sample_counts.to_csv(
            analysis_dir / "target_state_cell_counts_by_sample.csv", index=False
        )
        markers.to_csv(
            analysis_dir / "cell_level_hf_vs_ctrl_degs.csv", index=False
        )
        audit.to_csv(analysis_dir / "pathway_input_audit.csv", index=False)
        markers[markers["selected_for_ora"]].to_csv(
            analysis_dir / "qsyq_target_family_hf_up_genes.csv", index=False
        )
        (analysis_dir / "qsyq_target_family_hf_up_genes.txt").write_text(
            "\n".join(sorted(query)) + ("\n" if query else ""),
            encoding="utf-8",
        )
        print(
            f"[STATE] {analysis_id}: HF_cells={audit['hf_cells'].iloc[0]} "
            f"CTRL_cells={audit['ctrl_cells'].iloc[0]} overlap={len(query)}"
        )
        enrichment, pathway_filter_audit = run_ora(
            analysis_id,
            query,
            universe,
            libraries,
            args.min_term_genes,
            args.max_term_genes,
        )
        if enrichment.empty:
            raise ValueError(
                f"{analysis_id} produced fewer than two HF-up DEG/QSYQ-target "
                "overlap genes; cell-level ORA cannot be estimated"
            )
        sample_count_tables.append(sample_counts)
        marker_tables.append(markers)
        audit_tables.append(audit)
        enrichment_tables.append(enrichment)
        pathway_filter_tables.append(pathway_filter_audit)
        input_hashes[analysis_id] = {
            "adata_path": adata_path,
            "obs_names_sha256": obs_names_sha256(adata.obs_names),
            "n_cells": int(adata.n_obs),
            "adata_x_genes": int(adata.n_vars),
            "adata_raw_genes": int(adata.raw.n_vars),
            "raw_var_names_sha256": obs_names_sha256(adata.raw.var_names),
        }

    sample_count_table = pd.concat(sample_count_tables, ignore_index=True)
    marker_table = pd.concat(marker_tables, ignore_index=True)
    audit_table = pd.concat(audit_tables, ignore_index=True)
    enrichment = pd.concat(enrichment_tables, ignore_index=True)
    pathway_filter_audit = pd.concat(pathway_filter_tables, ignore_index=True)
    hits, mechanism_summary = audit_known_mechanisms(enrichment)
    exploratory_hits = enrichment[
        enrichment["term"].map(classify_exploratory_mechanisms).map(bool)
    ].copy()
    if not exploratory_hits.empty:
        exploratory_hits["exploratory_mechanisms"] = exploratory_hits["term"].map(
            lambda term: ";".join(classify_exploratory_mechanisms(term))
        )
        exploratory_hits["exploratory_labels"] = exploratory_hits[
            "exploratory_mechanisms"
        ].map(
            lambda value: ";".join(
                EXPLORATORY_MECHANISM_LABELS[item]
                for item in str(value).split(";")
                if item
            )
        )
        exploratory_hits["eligible_for_blue_dashed_frame"] = (
            exploratory_hits["adjusted_p_value"].le(0.05)
            & exploratory_hits["overlap_gene_count"].ge(2)
        )
    known_mask = pd.Series(False, index=enrichment.index)
    if not hits.empty:
        known_keys = set(
            zip(hits["analysis_id"], hits["source_db"], hits["term"])
        )
        known_mask = enrichment.apply(
            lambda row: (row["analysis_id"], row["source_db"], row["term"])
            in known_keys,
            axis=1,
        )
    novel = enrichment[
        enrichment["adjusted_p_value"].le(0.05) & ~known_mask
    ].sort_values(["analysis_id", "adjusted_p_value", "odds_ratio"], ascending=[True, True, False])
    broad_display = build_broad_display_table(
        enrichment,
        args.top_n,
        args.display_fdr,
        args.display_min_term_genes,
        args.display_max_term_genes,
    )

    sample_count_table.to_csv(
        output_dir / "target_state_cell_counts_by_sample.csv", index=False
    )
    marker_table.to_csv(output_dir / "target_state_cell_level_hf_vs_ctrl_degs.csv", index=False)
    audit_table.to_csv(output_dir / "qsyq_pathway_input_audit.csv", index=False)
    pathway_filter_audit.to_csv(
        output_dir / "qsyq_pathway_filter_audit.csv", index=False
    )
    enrichment.to_csv(output_dir / "qsyq_broad_pathway_enrichment.csv", index=False)
    broad_display.to_csv(
        output_dir / "qsyq_broad_pathway_enrichment_display_top10.csv", index=False
    )
    hits.to_csv(output_dir / "qsyq_literature_mechanism_hits.csv", index=False)
    exploratory_hits.to_csv(
        output_dir / "qsyq_exploratory_mechanism_hits.csv", index=False
    )
    mechanism_summary.to_csv(
        output_dir / "qsyq_literature_mechanism_recovery_summary.csv", index=False
    )
    novel.to_csv(output_dir / "qsyq_exploratory_novel_pathways.csv", index=False)
    run_metadata = {
        "analysis": "cell_level_qsyq_target_family_hf_up_broad_ora",
        "primary_target_source": "qsyq_curated",
        "known_mechanisms_used_for_selection": False,
        "enrichment_test": "one_sided_fisher_exact",
        "ora_background": "all_genes_expressed_in_the_target_cell_state",
        "marker_test": "scanpy_cell_level_wilcoxon_HF_vs_CTRL_on_adata_raw",
        "genome_wide_fdr_retained": True,
        "ora_gene_selection": "expressed_curated_qsyq_targets_score_gt_0",
        "ora_gene_selection_fdr_family": "expressed_curated_qsyq_targets",
        "ora_gene_selection_fdr_method": "benjamini_hochberg",
        "expression_source": "adata.raw",
        "statistical_unit": "cell",
        "sample_structure_reported_separately": True,
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "pandas_version": pd.__version__,
        "scanpy_version": importlib.metadata.version("scanpy"),
        "anndata_version": importlib.metadata.version("anndata"),
        "curated_dir": args.curated_dir,
        "hallmark_gmt": args.hallmark_gmt,
        "hallmark_gmt_sha256": sha256_file(args.hallmark_gmt),
        "reactome_gmt": args.reactome_gmt,
        "reactome_gmt_sha256": sha256_file(args.reactome_gmt),
        "wikipathways_gmt": args.wikipathways_gmt,
        "wikipathways_gmt_sha256": sha256_file(args.wikipathways_gmt),
        "marker_fdr": args.marker_fdr,
        "genome_wide_fdr_threshold_for_audit": args.marker_fdr,
        "qsyq_target_family_fdr_threshold_for_ora": args.marker_fdr,
        "case_label": args.case_label,
        "control_label": args.control_label,
        "min_cells_per_group": args.min_cells_per_group,
        "ora_min_term_genes_raw_and_expression_universe": args.min_term_genes,
        "ora_max_term_genes_raw_and_expression_universe": args.max_term_genes,
        "display_fdr": args.display_fdr,
        "display_min_term_genes_raw_and_expression_universe": args.display_min_term_genes,
        "display_max_term_genes_raw_and_expression_universe": args.display_max_term_genes,
        "display_top_n_per_analysis_database": args.top_n,
        "display_selection_uses_literature_mechanisms": False,
        "literature_annotation_match_scope": "pathway_name_only",
        "mechanism_recovery_min_overlap_genes": 2,
        "exploratory_annotation_match_scope": "pathway_name_only",
        "exploratory_annotation_min_overlap_genes": 2,
        "exploratory_candidates": EXPLORATORY_MECHANISM_LABELS,
        "ahr_tryptophan_kynurenine_excluded": True,
        "input_datasets": input_hashes,
    }
    with (output_dir / "run_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(run_metadata, handle, indent=2, sort_keys=True)
    plot_broad_enrichment(broad_display, output_dir)
    plot_known_mechanism_audit(hits, output_dir)

    print("\n=== Broad pathway input audit ===")
    print(audit_table.to_string(index=False))
    print("\n=== Pathway-size filter audit ===")
    print(pathway_filter_audit.to_string(index=False))
    print("\n=== Blind display Top-N terms ===")
    print(
        broad_display[
            [
                "analysis_id",
                "source_db",
                "display_rank_in_analysis_database",
                "term",
                "adjusted_p_value",
                "literature_mechanisms",
            ]
        ].to_string(index=False)
    )
    print("\n=== Literature-mechanism recovery after blind enrichment ===")
    print(mechanism_summary.to_string(index=False))
    print(f"[DONE] Saved broad QSYQ-A pathway enrichment: {output_dir}")


if __name__ == "__main__":
    main()
