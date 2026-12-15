# -*- coding: utf-8 -*-
"""Frozen score-independent background panel for the QSYQ validation."""
from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Dict, List, Mapping, Sequence


REPO_ROOT = Path(__file__).resolve().parents[2]
# All runtime outputs live under a repository-local directory so that no
# machine-specific absolute paths are needed.
DEFAULT_RESULT_ROOT = REPO_ROOT / "results"
DEFAULT_QSYQ_TARGET_DIR = str(
    REPO_ROOT / "sctcm" / "data" / "QSYQ" / "ingredient-target_dictionary"
)
DEFAULT_BATMAN_HERB_PKL = str(
    DEFAULT_RESULT_ROOT / "target_libraries" / "batman_herb_targets.pkl"
)
DEFAULT_DISTANT_SCREEN_MANIFEST = (
    REPO_ROOT / "sctcm" / "validation" / "qsyq_distant_candidate_screen.csv"
)
SCREEN_EXCLUSION_MANIFEST = (
    REPO_ROOT / "sctcm" / "validation" / "qsyq_distant_candidate_exclusions.csv"
)
SCREEN_PARTIAL_ADDITION_MANIFEST = (
    REPO_ROOT / "sctcm" / "validation" / "qsyq_partial_overlap_additions.csv"
)

QSYQ_HERB_WEIGHTS = {
    "HuangQi": 148.01,
    "DanShen": 70.35,
    "SanQi": 70.35,
    "JiangXiang": 11.97,
}
QSYQ_HERB_KEYS = {"HUANGQI", "DANSHEN", "SANQI", "JIANGXIANG"}
SCREEN_PANEL_VERSION = "dev_v6_mixed_50total"
SCREEN_PANEL_ROLE = "development_screen"
SCREEN_BACKGROUND_CATEGORIES = {
    "zero_overlap_background",
    "partial_overlap_1",
    "partial_overlap_2",
    "partial_overlap_3",
}
EXPECTED_SCREEN_CATEGORY_COUNTS = {
    "zero_overlap_background": 41,
    "partial_overlap_1": 3,
    "partial_overlap_2": 3,
    "partial_overlap_3": 2,
}
SCREEN_BACKGROUND_COUNT = sum(EXPECTED_SCREEN_CATEGORY_COUNTS.values())
REQUIRED_MANIFEST_COLUMNS = {
    "panel_version",
    "panel_role",
    "formula_id",
    "formula_name",
    "category",
    "herbs",
    "weights",
    "formula_target_count",
    "qsyq_reference_target_count",
    "target_count_delta",
    "target_jaccard",
    "qsyq_overlap_herbs",
    "selection_basis",
    "source_reference",
}


def canonical_text(value: object) -> str:
    return re.sub(r"[^A-Z0-9]+", "", str(value).upper())


def _split(value: object) -> List[str]:
    return [item.strip() for item in str(value or "").split("|") if item.strip()]


def _weights(value: object, n_herbs: int) -> List[float]:
    raw = _split(value)
    if not raw:
        return [1.0] * n_herbs
    try:
        parsed = [float(item) for item in raw]
    except ValueError as exc:
        raise ValueError(f"Invalid background weight list: {value}") from exc
    if len(parsed) != n_herbs or any(weight <= 0 for weight in parsed):
        raise ValueError(
            f"Background weights must be positive and match {n_herbs} herbs: {value}"
        )
    return parsed


def _read_manifest(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"QSYQ background manifest not found: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = REQUIRED_MANIFEST_COLUMNS - set(reader.fieldnames or [])
        if missing:
            raise ValueError(
                f"QSYQ background manifest missing columns: {sorted(missing)}"
            )
        return [
            dict(row)
            for row in reader
            if any(str(value).strip() for value in row.values())
        ]


def load_qsyq_distant_screen(
    manifest_path: str | Path = DEFAULT_DISTANT_SCREEN_MANIFEST,
    validation: str = "qsyq_hfref_primary_macrophage",
    dataset: str = "major",
    target_source: str = "qsyq_local_ingredient_target",
    herb_pkl: str = DEFAULT_BATMAN_HERB_PKL,
) -> List[Dict[str, object]]:
    """Load and strictly validate the frozen 49-formula background panel."""
    rows = _read_manifest(Path(manifest_path))
    errors: List[str] = []
    parsed: List[Dict[str, object]] = []
    seen_ids: set[str] = set()
    seen_names: set[str] = set()
    source_row_ids: set[int] = set()
    partial_source_row_ids: set[int] = set()
    category_counts = {category: 0 for category in SCREEN_BACKGROUND_CATEGORIES}

    for line_no, row in enumerate(rows, start=2):
        formula_id = row["formula_id"].strip()
        formula_name = row["formula_name"].strip()
        herbs = _split(row["herbs"])
        herb_keys = {canonical_text(herb) for herb in herbs}
        overlap = herb_keys & QSYQ_HERB_KEYS
        category = row["category"].strip()
        if row["panel_version"].strip() != SCREEN_PANEL_VERSION:
            errors.append(f"line {line_no}: invalid screen panel_version")
        if row["panel_role"].strip() != SCREEN_PANEL_ROLE:
            errors.append(f"line {line_no}: invalid screen panel_role")
        if category not in SCREEN_BACKGROUND_CATEGORIES:
            errors.append(f"line {line_no}: invalid screen category")
        else:
            category_counts[category] += 1
        if not formula_id or formula_id in seen_ids:
            errors.append(f"line {line_no}: missing or duplicate formula_id")
        if not formula_name or canonical_text(formula_name) in seen_names:
            errors.append(f"line {line_no}: missing or duplicate formula_name")
        if len(herbs) < 2 or len(herb_keys) != len(herbs):
            errors.append(f"line {line_no}: screen formula herbs must be unique")

        declared_overlap = {
            canonical_text(herb) for herb in _split(row["qsyq_overlap_herbs"])
        }
        if category == "zero_overlap_background" and (len(herbs) != 4 or overlap):
            errors.append(
                f"line {line_no}: zero-overlap background must have four herbs and no QSYQ herb"
            )
        if category.startswith("partial_overlap_"):
            expected_overlap = int(category.rsplit("_", 1)[1])
            if len(overlap) != expected_overlap:
                errors.append(
                    f"line {line_no}: {category} must contain exactly "
                    f"{expected_overlap} QSYQ herbs"
                )
        if declared_overlap != overlap:
            errors.append(
                f"line {line_no}: qsyq_overlap_herbs does not match formula herbs"
            )

        source_match = re.search(
            r"BATMAN-TCM formula_browse\.txt row (\d+)$",
            row["source_reference"].strip(),
        )
        if source_match is None:
            errors.append(f"line {line_no}: invalid BATMAN source_reference")
        else:
            source_row_id = int(source_match.group(1))
            if source_row_id in source_row_ids:
                errors.append(f"line {line_no}: duplicate BATMAN source row")
            source_row_ids.add(source_row_id)
            if category.startswith("partial_overlap_"):
                partial_source_row_ids.add(source_row_id)

        try:
            weights = _weights(row["weights"], len(herbs))
            formula_target_count = int(row["formula_target_count"])
            qsyq_reference_target_count = int(row["qsyq_reference_target_count"])
            target_count_delta = int(row["target_count_delta"])
            target_jaccard = float(row["target_jaccard"])
            if (
                abs(formula_target_count - qsyq_reference_target_count)
                != target_count_delta
            ):
                errors.append(f"line {line_no}: target_count_delta is inconsistent")
            if (
                category == "zero_overlap_background"
                and target_count_delta > round(qsyq_reference_target_count * 0.50)
            ):
                errors.append(
                    f"line {line_no}: target-count delta exceeds screen tolerance"
                )
            if not 0.0 <= target_jaccard <= 1.0:
                errors.append(
                    f"line {line_no}: target_jaccard must be between zero and one"
                )
        except ValueError:
            errors.append(f"line {line_no}: invalid numeric or weight field")
            weights = []
            formula_target_count = 0
            qsyq_reference_target_count = 0
            target_count_delta = 0
            target_jaccard = 0.0

        seen_ids.add(formula_id)
        seen_names.add(canonical_text(formula_name))
        parsed.append(
            {
                "formula_id": formula_id,
                "formula_name": formula_name,
                "panel_version": row["panel_version"].strip(),
                "panel_role": row["panel_role"].strip(),
                "target_source": target_source,
                "validation": validation,
                "dataset": dataset,
                "herb_pkl": herb_pkl,
                "herbs": herbs,
                "weights": weights,
                "category": category,
                "evidence": (
                    f"{row['selection_basis']} | {row['source_reference']}"
                ),
                "formula_target_count": formula_target_count,
                "qsyq_reference_target_count": qsyq_reference_target_count,
                "target_count_delta": target_count_delta,
                "target_jaccard": target_jaccard,
                "qsyq_overlap_herbs": row["qsyq_overlap_herbs"].strip(),
                "selection_basis": row["selection_basis"].strip(),
                "source_reference": row["source_reference"].strip(),
            }
        )

    if len(parsed) != SCREEN_BACKGROUND_COUNT:
        errors.append(
            f"screen manifest must contain exactly {SCREEN_BACKGROUND_COUNT} formulas; "
            f"found {len(parsed)}"
        )
    for category, expected in EXPECTED_SCREEN_CATEGORY_COUNTS.items():
        if category_counts[category] != expected:
            errors.append(
                f"{category} must contain exactly {expected} formulas; "
                f"found {category_counts[category]}"
            )

    with SCREEN_EXCLUSION_MANIFEST.open(
        "r", encoding="utf-8", newline=""
    ) as handle:
        excluded_source_row_ids = {
            int(row["source_row_id"])
            for row in csv.DictReader(handle)
            if str(row.get("source_row_id", "")).strip()
        }
    included_exclusions = source_row_ids & excluded_source_row_ids
    if included_exclusions:
        errors.append(
            f"screen contains frozen excluded BATMAN rows: {sorted(included_exclusions)}"
        )

    with SCREEN_PARTIAL_ADDITION_MANIFEST.open(
        "r", encoding="utf-8", newline=""
    ) as handle:
        partial_additions = [dict(row) for row in csv.DictReader(handle)]
    non_oral = [
        row["source_row_id"]
        for row in partial_additions
        if row["route"].strip().lower() != "oral"
    ]
    if non_oral:
        errors.append(
            f"partial-overlap route manifest contains non-oral rows: {non_oral}"
        )
    expected_partial_source_row_ids = {
        int(row["source_row_id"]) for row in partial_additions
    }
    if partial_source_row_ids != expected_partial_source_row_ids:
        errors.append(
            "partial-overlap BATMAN rows do not match the frozen oral addition manifest"
        )
    if errors:
        raise ValueError(
            "QSYQ mixed background panel is not runnable:\n- " + "\n- ".join(errors)
        )
    return parsed


def target_panel_entry(
    validation: str,
    dataset: str,
    target_source: str,
) -> Dict[str, object]:
    if validation != "qsyq_hfref_primary_macrophage":
        raise ValueError(f"Unsupported validation: {validation}")
    if target_source != "qsyq_local_ingredient_target":
        raise ValueError(f"Unsupported target source: {target_source}")
    return {
        "formula_id": "qsyq_local",
        "formula_name": "Qishen Yiqi Dropping Pill",
        "panel_version": SCREEN_PANEL_VERSION,
        "panel_role": "development_screen_target",
        "target_source": target_source,
        "validation": validation,
        "dataset": dataset,
        "herb_pkl": DEFAULT_QSYQ_TARGET_DIR,
        "herbs": list(QSYQ_HERB_WEIGHTS),
        "weights": list(QSYQ_HERB_WEIGHTS.values()),
        "category": "target",
        "evidence": "QSYQ primary macrophage gold; PubMed:41548375.",
    }


def build_distant_screen_panel_for_context(
    validation: str,
    dataset: str,
    target_source: str,
    background_herb_pkl: str = DEFAULT_BATMAN_HERB_PKL,
    screen_manifest: str | Path = DEFAULT_DISTANT_SCREEN_MANIFEST,
) -> List[Dict[str, object]]:
    return [
        target_panel_entry(validation, dataset, target_source),
        *load_qsyq_distant_screen(
            manifest_path=screen_manifest,
            validation=validation,
            dataset=dataset,
            target_source=target_source,
            herb_pkl=background_herb_pkl,
        ),
    ]


def required_herbs(panel: Sequence[Mapping[str, object]]) -> List[str]:
    herbs: List[str] = []
    seen: set[str] = set()
    for formula in panel:
        for herb in formula.get("herbs", []):
            value = str(herb).strip()
            key = canonical_text(value)
            if value and key not in seen:
                seen.add(key)
                herbs.append(value)
    return herbs
