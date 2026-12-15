# -*- coding: utf-8 -*-
from __future__ import annotations

import pickle
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from .scoring_algorithms import (
    canonical_name,
    consensus_herb_score,
    dose_weighted_formula_score,
    formula_union_score,
    herb_weight_for_formula,
    load_formula_weight_lookup,
    unique_valid_genes,
)

warnings.filterwarnings("ignore")
sc.settings.set_figure_params(dpi=300, fontsize=10, facecolor="white")


def jaccard_coeff(set1, set2):
    inter = len(set1 & set2)
    union = len(set1 | set2)
    return inter / union if union > 0 else 0.0


def calculate_synergy(gene_dict, adata, synergy_scale):
    valid_sets = []
    for genes in gene_dict.values():
        s = set(g for g in genes if g in adata.var.index)
        if s:
            valid_sets.append(s)
    if len(valid_sets) < 2:
        return 0.0
    vals = []
    for i in range(len(valid_sets)):
        for j in range(i + 1, len(valid_sets)):
            vals.append(jaccard_coeff(valid_sets[i], valid_sets[j]))
    return float(np.mean(vals)) * synergy_scale


def get_basal_score(adata, gene_list):
    genes = unique_valid_genes(gene_list, adata.var.index)
    if not genes:
        return np.zeros(adata.n_obs)
    sc.tl.score_genes(adata, genes, score_name="tmp_score", copy=False)
    score = adata.obs["tmp_score"].values.copy()
    del adata.obs["tmp_score"]
    return score


def load_pkl(pkl_path):
    try:
        with open(pkl_path, "rb") as f:
            return pickle.load(f)
    except Exception as exc:
        print(f"[ERROR] Failed to load PKL: {exc}")
        return {}


def resolve_key(obj, name):
    if name in obj:
        return name
    target = canonical_name(name)
    for key in obj.keys():
        if canonical_name(key) == target:
            return key
    return None


def print_adata_stats(adata):
    print("\n" + "-" * 60)
    print("AnnData summary")
    print(f"   - cells: {adata.n_obs:,}")
    print(f"   - genes: {adata.n_vars:,}")
    if "celltype_manual" in adata.obs.columns:
        print(f"   - cell types: {adata.obs['celltype_manual'].nunique()}")
    if "Group" in adata.obs.columns:
        print(f"   - groups: {adata.obs.Group.value_counts().to_dict()}")
    print("-" * 60 + "\n")


def plot_tcmscore_results(adata, score_keys, output_dir):
    output_dir = Path(output_dir)
    valid_keys = [k for k in score_keys if k in adata.obs.columns]
    if not valid_keys:
        print("[WARN] No TCMscore columns available for plotting.")
        return

    try:
        if "celltype_manual" in adata.obs.columns:
            sc.pl.dotplot(adata, valid_keys, groupby="celltype_manual", show=False)
            plt.savefig(output_dir / "d4c_TCMscore2cell-dotplot_celltype.pdf", bbox_inches="tight")
            plt.close()
    except Exception as exc:
        plt.close()
        print(f"[WARN] Dotplot failed: {exc}")

    try:
        if "Group" in adata.obs.columns:
            sc.pl.violin(adata, valid_keys, groupby="Group", show=False)
            plt.savefig(output_dir / "d4c_TCMscore2cell-violin_group.pdf", bbox_inches="tight")
            plt.close()
    except Exception as exc:
        plt.close()
        print(f"[WARN] Violin plot failed: {exc}")

    try:
        if "X_umap" in adata.obsm:
            sc.pl.umap(adata, color=valid_keys, cmap="OrRd", show=False)
            plt.savefig(output_dir / "d4c_TCMscore2cell-umap_TCMscore.pdf", bbox_inches="tight")
            plt.close()
    except Exception as exc:
        plt.close()
        print(f"[WARN] UMAP plot failed: {exc}")


def legacy_herb_score(adata, herb_data, layer, synergy_scale):
    all_genes = []
    for targets in herb_data.values():
        all_genes.extend(targets)
    valid = unique_valid_genes(all_genes, adata.var.index)
    if not valid:
        return np.zeros(adata.n_obs), 0, 0, 0.0
    basal = get_basal_score(adata, valid)
    syn_ing = calculate_synergy(herb_data, adata, synergy_scale)
    n_valid_ingredients = sum(1 for targets in herb_data.values() if unique_valid_genes(targets, adata.var.index))
    return basal * (1 + syn_ing) * (1 + layer), len(valid), n_valid_ingredients, syn_ing


def formula_herb_synergy(formula_data, adata):
    herb_sets = []
    for herb_content in formula_data.values():
        genes = []
        for targets in herb_content.values():
            genes.extend(targets)
        valid = set(unique_valid_genes(genes, adata.var.index))
        if valid:
            herb_sets.append(valid)
    if len(herb_sets) < 2:
        return 0.0
    vals = []
    for i in range(len(herb_sets)):
        for j in range(i + 1, len(herb_sets)):
            vals.append(jaccard_coeff(herb_sets[i], herb_sets[j]))
    return float(np.mean(vals)) if vals else 0.0


def TCMscore2cell(
    input_txt,
    sc_meta_txt,
    anno_h5ad,
    formula_config_txt,
    output_dir,
    synergy_scale=0.3,
    herb_algorithm="consensus",
    formula_algorithm="dose_weighted_mean",
    active_threshold=0.0,
):
    """Calculate TCMscore for selected ingredients, herbs, or formulas.

    Defaults:
    - HerbScore: multi-ingredient consensus
    - FormulaScore: dose-weighted mean of HerbScores

    Set formula_algorithm="formula_union_target" to run the mechanical
    formula union-target baseline, or formula_algorithm="legacy_synergy" to
    reproduce the earlier weighted-average-plus-synergy behavior.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading AnnData: {anno_h5ad}")
    adata = sc.read(anno_h5ad)
    print_adata_stats(adata)

    print(f"Reading TCMscore input: {input_txt}")
    df_input = pd.read_csv(input_txt, sep="\t", dtype=str)
    print(f"   - rows: {len(df_input)}")

    print(f"Reading formula herb weights: {formula_config_txt}")
    formula_weight_lookup = load_formula_weight_lookup(formula_config_txt)

    results = []
    score_keys = []

    for idx, row in df_input.iterrows():
        name = str(row["Name"]).strip()
        typ = str(row["Type"]).strip().lower()
        pkl_path = str(row["PKL_path"]).strip()
        params = str(row["Parameters"]).split(",") if pd.notna(row.get("Parameters")) else []
        layer = float(params[0]) if len(params) >= 1 and params[0] not in {"", "NA", "nan"} else 1.0

        print(f"\n{'=' * 60}")
        print(f"Processing {idx + 1}/{len(df_input)}: {name} ({typ})")
        print(f"{'=' * 60}")

        if typ == "ingredient":
            obj = load_pkl(pkl_path)
            target_genes = obj.get(name, [])
            valid = unique_valid_genes(target_genes, adata.var.index)
            print(f"   - valid targets: {len(valid)} / {len(target_genes)}")
            if not valid:
                continue
            basal = get_basal_score(adata, valid)
            score = basal * (1 + layer)
            key = f"TCMscore_{name}"
            adata.obs[key] = score
            score_keys.append(key)
            results.append(
                {
                    "name": name,
                    "type": "ingredient",
                    "ngenes": len(valid),
                    "layer_weight": layer,
                    "synergy": 0.0,
                    "final_weight": round(1 + layer, 2),
                    "score_mean": round(float(score.mean()), 4),
                    "score_std": round(float(score.std()), 4),
                }
            )

        elif typ == "herb":
            obj = load_pkl(pkl_path)
            key_name = resolve_key(obj, name)
            if key_name is None:
                print(f"[WARN] Herb not found in PKL: {name}")
                continue
            herb_data = obj[key_name]
            if herb_algorithm == "consensus":
                score, n_valid_targets, n_valid_ingredients = consensus_herb_score(
                    adata, herb_data, get_basal_score, active_threshold=active_threshold
                )
                syn_ing = 0.0
                final_weight = 1.0
            elif herb_algorithm == "legacy_synergy":
                score, n_valid_targets, n_valid_ingredients, syn_ing = legacy_herb_score(
                    adata, herb_data, layer, synergy_scale
                )
                final_weight = (1 + syn_ing) * (1 + layer)
            else:
                raise ValueError("herb_algorithm must be 'consensus' or 'legacy_synergy'")
            if n_valid_targets == 0:
                continue
            key = f"TCMscore_{name}"
            adata.obs[key] = score
            score_keys.append(key)
            print(
                f"   - HerbScore={herb_algorithm}; targets={n_valid_targets}; "
                f"ingredients={n_valid_ingredients}; mean={score.mean():.4f}"
            )
            results.append(
                {
                    "name": name,
                    "type": "herb",
                    "ngenes": n_valid_targets,
                    "algorithm": herb_algorithm,
                    "n_valid_ingredients": n_valid_ingredients,
                    "layer_weight": layer,
                    "synergy": round(syn_ing, 4),
                    "final_weight": round(final_weight, 4),
                    "score_mean": round(float(score.mean()), 4),
                    "score_std": round(float(score.std()), 4),
                }
            )

        elif typ == "formula":
            formula_obj = load_pkl(pkl_path)
            key_name = resolve_key(formula_obj, name)
            if key_name is None:
                print(f"[WARN] Formula not found in PKL: {name}")
                continue
            formula_data = formula_obj[key_name]

            if formula_algorithm == "formula_union_target":
                score, n_valid_targets = formula_union_score(adata, formula_data, get_basal_score)
                n_matched_herbs = len(formula_data) if n_valid_targets else 0
                syn_form = 0.0
                total_w = 0.0
            else:
                herb_scores = {}
                herb_weights = {}
                n_valid_targets = 0
                for herb_name, herb_content in formula_data.items():
                    if herb_algorithm == "legacy_synergy" or formula_algorithm == "legacy_synergy":
                        h_score, h_targets, _, _ = legacy_herb_score(adata, herb_content, layer, synergy_scale)
                    elif herb_algorithm == "consensus":
                        h_score, h_targets, _ = consensus_herb_score(
                            adata, herb_content, get_basal_score, active_threshold=active_threshold
                        )
                    else:
                        raise ValueError("herb_algorithm must be 'consensus' or 'legacy_synergy'")
                    if h_targets == 0:
                        continue
                    herb_scores[str(herb_name)] = h_score
                    herb_weights[str(herb_name)] = herb_weight_for_formula(
                        formula_weight_lookup, key_name, herb_name, default=1.0
                    )
                    n_valid_targets += h_targets

                if not herb_scores:
                    continue
                if formula_algorithm == "dose_weighted_mean":
                    score, total_w = dose_weighted_formula_score(herb_scores, herb_weights, adata.n_obs)
                    syn_form = 0.0
                elif formula_algorithm == "legacy_synergy":
                    weighted_avg, total_w = dose_weighted_formula_score(herb_scores, herb_weights, adata.n_obs)
                    syn_form = formula_herb_synergy(formula_data, adata)
                    score = weighted_avg * (1 + layer + syn_form)
                else:
                    raise ValueError(
                        "formula_algorithm must be 'dose_weighted_mean', "
                        "'formula_union_target', or 'legacy_synergy'"
                    )
                n_matched_herbs = len(herb_scores)

            if n_valid_targets == 0:
                continue
            key = f"TCMscore_{name}"
            adata.obs[key] = score
            score_keys.append(key)
            print(
                f"   - FormulaScore={formula_algorithm}; HerbScore="
                f"{'formula_union_target' if formula_algorithm == 'formula_union_target' else herb_algorithm}; "
                f"matched herbs={n_matched_herbs}; total weight={total_w:.4f}; mean={score.mean():.4f}"
            )
            results.append(
                {
                    "name": name,
                    "type": "formula",
                    "ngenes": n_valid_targets,
                    "herb_algorithm": "formula_union_target"
                    if formula_algorithm == "formula_union_target"
                    else herb_algorithm,
                    "formula_algorithm": formula_algorithm,
                    "n_matched_herbs": n_matched_herbs,
                    "total_herb_weight": round(total_w, 6),
                    "layer_weight": layer,
                    "synergy": round(syn_form, 4),
                    "final_weight": round(1 + layer + syn_form, 4)
                    if formula_algorithm == "legacy_synergy"
                    else 1.0,
                    "score_mean": round(float(score.mean()), 4),
                    "score_std": round(float(score.std()), 4),
                }
            )

    res_df = pd.DataFrame(results)
    print("\nFinal results:")
    if not res_df.empty:
        print(res_df.to_string(index=False))
    res_df.to_csv(output_dir / "d4c_TCMscore2cell-TCMscore_result.csv", index=False)
    adata.write(output_dir / "d4c_TCMscore2cell-TCMscore_annotated.h5ad")
    plot_tcmscore_results(adata, score_keys, output_dir)
    print(f"\nDone. Output directory: {output_dir}")
    return adata


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Calculate TCMscore for single-cell data")
    parser.add_argument("--input_txt", required=True, help="Input configuration file")
    parser.add_argument("--sc_meta_txt", required=True, help="Single-cell metadata file")
    parser.add_argument("--anno_h5ad", required=True, help="Annotated h5ad file")
    parser.add_argument("--formula_config_txt", required=True, help="Formula herb weight configuration file")
    parser.add_argument("--output_dir", required=True, help="Output directory")
    parser.add_argument("--synergy_scale", type=float, default=0.3, help="Legacy synergy scale factor")
    parser.add_argument("--herb_algorithm", default="consensus", choices=["consensus", "legacy_synergy"])
    parser.add_argument(
        "--formula_algorithm",
        default="dose_weighted_mean",
        choices=["dose_weighted_mean", "formula_union_target", "legacy_synergy"],
    )
    parser.add_argument("--active_threshold", type=float, default=0.0)
    args = parser.parse_args()

    TCMscore2cell(
        args.input_txt,
        args.sc_meta_txt,
        args.anno_h5ad,
        args.formula_config_txt,
        args.output_dir,
        args.synergy_scale,
        herb_algorithm=args.herb_algorithm,
        formula_algorithm=args.formula_algorithm,
        active_threshold=args.active_threshold,
    )
