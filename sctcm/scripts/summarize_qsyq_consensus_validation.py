# -*- coding: utf-8 -*-
"""Combine Major retrieval, whole-QSYQ subtype comparison and broad ORA outputs."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from sctcm.validation.formula_benchmark_panel import DEFAULT_RESULT_ROOT


DEFAULT_AB_ROOT = str(DEFAULT_RESULT_ROOT / "qsyq_target_library_ab")
DEFAULT_PATHWAY_ROOT = str(DEFAULT_RESULT_ROOT / "qsyq_broad_pathway_enrichment")
DEFAULT_OUTPUT_DIR = str(
    DEFAULT_RESULT_ROOT / "qsyq_consensus_validation_summary"
)


def require_table(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path)


def as_bool(value: object) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    return str(value).strip().lower() in {"true", "1", "yes"}


def build_integrated_summary(
    ab_root: Path, pathway_root: Path
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    major = require_table(ab_root / "major" / "qsyq_target_library_ab.csv")
    major = major[major["qsyq_target_source"].eq("qsyq_curated")].copy()
    if len(major) != 1:
        raise ValueError(f"Expected one primary Major QSYQ-A row; found {len(major)}")

    subtype = require_table(
        ab_root / "macrophage" / "whole_qsyq_macrophage_subtype_consensus.csv"
    )
    subtype_gold = subtype[subtype["prespecified_gold_subtype"]].copy()
    if set(subtype_gold["qsyq_target_source"].astype(str)) != {
        "qsyq_curated",
        "qsyq_batman",
    }:
        raise ValueError("Subtype summary must contain Mac-IL1beta rows for QSYQ-A/B")
    ab_contrast = require_table(
        ab_root / "macrophage" / "mac_il1b_qsyq_a_vs_b_paired_contrast.csv"
    )
    mechanism = require_table(
        pathway_root / "qsyq_literature_mechanism_recovery_summary.csv"
    )

    rows = []
    major_row = major.iloc[0]
    rows.append(
        {
            "validation_level": "major_formula_retrieval",
            "endpoint": "Macrophage",
            "qsyq_target_source": "qsyq_curated",
            "primary_metric": "formula_rank_among_50",
            "primary_value": major_row["target_rank"],
            "secondary_metric": "empirical_percentile",
            "secondary_value": major_row["empirical_percentile"],
            "fdr": np.nan,
            "supported": as_bool(major_row["unique_top1"]),
            "result_detail": (
                f"rank {major_row['target_rank']:g}/{int(major_row['n_formulas'])}; "
                f"unique_top1={bool(major_row['unique_top1'])}"
            ),
        }
    )
    for _, row in subtype_gold.iterrows():
        rows.append(
            {
                "validation_level": "whole_formula_subtype_localization",
                "endpoint": row["subtype"],
                "qsyq_target_source": row["qsyq_target_source"],
                "primary_metric": "subtype_rank_among_3",
                "primary_value": row["subtype_rank"],
                "secondary_metric": "donor_equal_consensus_score",
                "secondary_value": row["donor_equal_consensus_score"],
                "fdr": np.nan,
                "supported": bool(row["subtype_rank"] == 1),
                "result_detail": f"eligible_donors={int(row['n_donors'])}",
            }
        )
    contrast = ab_contrast.iloc[0]
    rows.append(
        {
            "validation_level": "target_library_ab_at_gold_subtype",
            "endpoint": contrast["subtype"],
            "qsyq_target_source": "qsyq_curated_vs_qsyq_batman",
            "primary_metric": "mean_paired_difference_A_minus_B",
            "primary_value": contrast["mean_paired_difference"],
            "secondary_metric": "A_higher_donor_fraction",
            "secondary_value": contrast["qsyq_a_higher_donor_fraction"],
            "fdr": contrast["wilcoxon_p_one_sided"],
            "supported": bool(
                contrast["wilcoxon_p_one_sided"] <= 0.05
                and contrast["mean_paired_difference"] > 0
            ),
            "result_detail": f"paired_donors={int(contrast['n_paired_donors'])}",
        }
    )
    for _, row in mechanism.iterrows():
        rows.append(
            {
                "validation_level": "post_hoc_literature_mechanism_audit",
                "endpoint": row["mechanism"],
                "qsyq_target_source": "qsyq_curated",
                "primary_metric": "best_database_rank",
                "primary_value": row["best_database_rank"],
                "secondary_metric": "best_adjusted_p_value",
                "secondary_value": row["best_adjusted_p_value"],
                "fdr": row["best_adjusted_p_value"],
                "supported": as_bool(row["recovered_at_fdr_0_05"]),
                "result_detail": (
                    f"{row['analysis_id']} | {row['best_source_db']} | "
                    f"{row['best_term']} | recovered="
                    f"{as_bool(row['recovered_at_fdr_0_05'])}"
                ),
            }
        )
    return pd.DataFrame(rows), major, subtype, mechanism


def save_figure(fig, output_stem: Path) -> None:
    fig.savefig(output_stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".png"), dpi=300, bbox_inches="tight")


def plot_integrated_summary(
    major: pd.DataFrame,
    subtype: pd.DataFrame,
    mechanism: pd.DataFrame,
    output_dir: Path,
) -> None:
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    major_row = major.iloc[0]
    axes[0].bar(
        ["QSYQ-A"],
        [major_row["empirical_percentile"]],
        color="#C43C39",
        edgecolor="black",
    )
    axes[0].set_ylim(0, 1.05)
    axes[0].set_ylabel("Empirical percentile")
    axes[0].set_title(
        f"Major Macrophage\nrank {major_row['target_rank']:g}/{int(major_row['n_formulas'])}"
    )

    gold = subtype[subtype["prespecified_gold_subtype"]].set_index(
        "qsyq_target_source"
    )
    sources = ["qsyq_curated", "qsyq_batman"]
    axes[1].bar(
        ["QSYQ-A", "QSYQ-B"],
        gold.loc[sources, "donor_equal_consensus_score"],
        yerr=gold.loc[sources, "donor_sem"].fillna(0.0),
        color=["#C43C39", "#2368A2"],
        edgecolor="black",
        capsize=3,
    )
    axes[1].set_ylabel("Donor-equal Consensus score")
    axes[1].set_title("Mac-IL1beta whole-QSYQ score")

    recovered = mechanism[
        mechanism["recovered_at_fdr_0_05"].map(as_bool)
    ]
    if not recovered.empty:
        display = recovered.sort_values("best_adjusted_p_value").copy()
        labels = (
            display["analysis_id"].str.replace("_", " ")
            + "\n"
            + display["mechanism"].str.replace("_", " ")
        )
        values = -np.log10(
            np.clip(display["best_adjusted_p_value"].to_numpy(float), 1e-300, 1.0)
        )
        y = np.arange(len(display))
        axes[2].barh(y, values, color="#C43C39")
        axes[2].set_yticks(y, labels, fontsize=7)
        axes[2].axvline(-np.log10(0.05), color="#555555", linestyle="--")
        axes[2].set_xlabel("-log10(BH-FDR)")
    axes[2].set_title("Recovered literature mechanisms")
    for axis in axes:
        axis.grid(False)
        for spine in axis.spines.values():
            spine.set_visible(True)
            spine.set_color("black")
    fig.tight_layout()
    save_figure(fig, output_dir / "figure_three_level_validation_summary")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Summarize three-level QSYQ validation")
    parser.add_argument("--ab_root", default=DEFAULT_AB_ROOT)
    parser.add_argument("--pathway_root", default=DEFAULT_PATHWAY_ROOT)
    parser.add_argument("--output_dir", default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    endpoints, major, subtype, mechanism = build_integrated_summary(
        Path(args.ab_root), Path(args.pathway_root)
    )
    endpoints.to_csv(output_dir / "three_level_validation_endpoints.csv", index=False)
    plot_integrated_summary(major, subtype, mechanism, output_dir)
    print("\n=== QSYQ three-level validation ===")
    print(endpoints.to_string(index=False))
    print(f"[DONE] Saved three-level summary: {output_dir}")


if __name__ == "__main__":
    main()
