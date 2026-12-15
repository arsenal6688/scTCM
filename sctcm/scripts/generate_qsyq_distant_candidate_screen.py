# -*- coding: utf-8 -*-
"""Generate the score-independent 49-formula mixed background for QSYQ."""
from __future__ import annotations

import argparse
import csv
import importlib.util
import pickle
import re
import sys
from pathlib import Path
from typing import Iterable, Mapping, Sequence

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

DEFAULT_OUTPUT = REPO_ROOT / "sctcm" / "validation" / "qsyq_distant_candidate_screen.csv"
HERB_BROWSE = REPO_ROOT / "sctcm" / "data" / "BATMAN-TCM" / "3-Herbs_information_and_their_ingredient_compounds" / "herb_browse.txt"
FORMULA_BROWSE = REPO_ROOT / "sctcm" / "data" / "BATMAN-TCM" / "4-Formulas_information_and_their_herbal_components" / "formula_browse.txt"
KNOWN_TARGETS = REPO_ROOT / "sctcm" / "data" / "BATMAN-TCM" / "1-TCM_ingredient_compounds_information_and_their_protein_targets" / "known_browse_by_ingredients.txt.gz"
QSYQ_TARGET_DIR = REPO_ROOT / "sctcm" / "data" / "QSYQ" / "ingredient-target_dictionary"
QSYQ_HERB_KEYS = {"HUANGQI", "DANSHEN", "SANQI", "JIANGXIANG"}
QSYQ_FORMULA_KEYS = {
    "QISHENYIQI",
    "QISHENYIQIDIWAN",
    "QISHENYIQIDROPPINGPILL",
    "QSYQ",
}
OUTPUT_COLUMNS = [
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
]


def load_batman_builder():
    module_path = REPO_ROOT / "sctcm" / "validation" / "batman_target_library.py"
    spec = importlib.util.spec_from_file_location("batman_target_library", module_path)
    if spec is None or spec.loader is None:
        raise ImportError(module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.build_herb_targets_from_raw
PANEL_VERSION = "dev_v6_mixed_50total"
PANEL_ROLE = "development_screen"
ORIGINAL_ZERO_OVERLAP_SCREEN_SIZE = 60
EXPECTED_ZERO_OVERLAP_COUNT = 41
EXPECTED_PARTIAL_COUNTS = {1: 3, 2: 3, 3: 2}
MAX_TARGET_DELTA_FRACTION = 0.50
EXCLUSION_MANIFEST = (
    REPO_ROOT / "sctcm" / "validation" / "qsyq_distant_candidate_exclusions.csv"
)
PARTIAL_ADDITION_MANIFEST = (
    REPO_ROOT / "sctcm" / "validation" / "qsyq_partial_overlap_additions.csv"
)


def load_excluded_source_row_ids() -> set[int]:
    with EXCLUSION_MANIFEST.open("r", encoding="utf-8", newline="") as handle:
        return {
            int(row["source_row_id"])
            for row in csv.DictReader(handle)
            if str(row.get("source_row_id", "")).strip()
        }


def load_partial_additions() -> list[dict[str, str]]:
    with PARTIAL_ADDITION_MANIFEST.open("r", encoding="utf-8", newline="") as handle:
        rows = [dict(row) for row in csv.DictReader(handle)]
    if len(rows) != sum(EXPECTED_PARTIAL_COUNTS.values()):
        raise ValueError(f"Expected 8 partial-overlap additions; found {len(rows)}")
    return rows


def canonical(value: object) -> str:
    return re.sub(r"[^A-Z0-9]+", "", str(value).upper())


def split_formula_herbs(value: object) -> list[str]:
    herbs: list[str] = []
    for item in str(value or "").split(","):
        item = " ".join(item.strip().upper().split())
        item = re.sub(r"\s+GE\s+DENG\s+FEN.*$", "", item).strip()
        if item and item not in herbs:
            herbs.append(item)
    return herbs


def load_qsyq_targets() -> set[str]:
    targets: set[str] = set()
    for path in sorted(QSYQ_TARGET_DIR.glob("*.pkl")):
        if path.name.endswith(".bak"):
            continue
        with path.open("rb") as handle:
            obj = pickle.load(handle)
        if not isinstance(obj, Mapping):
            continue
        for value in obj.values():
            if isinstance(value, Mapping):
                iterables: Iterable[Sequence[object]] = value.values()
            elif isinstance(value, (list, tuple, set)):
                iterables = [value]
            else:
                continue
            for genes in iterables:
                targets.update(
                    str(gene).strip() for gene in genes if str(gene).strip()
                )
    if not targets:
        raise ValueError(f"No QSYQ targets found under {QSYQ_TARGET_DIR}")
    return targets


def formula_rows() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with FORMULA_BROWSE.open(
        "r", encoding="utf-8", errors="ignore", newline=""
    ) as handle:
        for row_id, row in enumerate(csv.reader(handle, delimiter="\t")):
            if row_id == 0 or len(row) < 3:
                continue
            herbs = split_formula_herbs(row[2])
            if herbs:
                rows.append(
                    {
                        "row_id": row_id,
                        "formula_name": " ".join(row[0].strip().upper().split()),
                        "herbs": herbs,
                    }
                )
    return rows


def candidate_formulas(
    herb_targets: Mapping[str, Mapping[str, Sequence[str]]],
    qsyq_targets: set[str],
) -> list[dict[str, object]]:
    herb_by_key = {
        canonical(name): name for name in herb_targets if herb_targets[name]
    }
    candidates: list[dict[str, object]] = []
    seen_names: set[str] = set()
    seen_compositions: set[tuple[str, ...]] = set()
    for row in formula_rows():
        formula_key = canonical(row["formula_name"])
        herbs = list(row["herbs"])
        composition_key = tuple(sorted(canonical(herb) for herb in herbs))
        if (
            not formula_key
            or formula_key in seen_names
            or formula_key in QSYQ_FORMULA_KEYS
            or not 2 <= len(herbs) <= 18
            or any(re.search(r"[^A-Z0-9 ]", herb) for herb in herbs)
            or composition_key in seen_compositions
        ):
            continue
        resolved = [herb_by_key.get(canonical(herb)) for herb in herbs]
        if any(herb is None for herb in resolved):
            continue
        target_union = {
            str(gene).strip()
            for herb in resolved
            for genes in herb_targets[str(herb)].values()
            for gene in genes
            if str(gene).strip()
        }
        overlap_keys = {canonical(herb) for herb in herbs} & QSYQ_HERB_KEYS
        candidates.append(
            {
                **row,
                "n_herbs": len(herbs),
                "target_count": len(target_union),
                "target_delta": abs(len(target_union) - len(qsyq_targets)),
                "overlap_count": len(overlap_keys),
                "overlap_herbs": [
                    herb for herb in herbs if canonical(herb) in overlap_keys
                ],
                "target_jaccard": (
                    len(target_union & qsyq_targets)
                    / len(target_union | qsyq_targets)
                    if target_union or qsyq_targets
                    else 0.0
                ),
            }
        )
        seen_names.add(formula_key)
        seen_compositions.add(composition_key)
    return candidates


def _output_row(row, qsyq_target_count: int, category: str, basis: str):
    formula_name = str(row["formula_name"])
    herbs = list(row["herbs"])
    prefix = "screen_zero" if category == "zero_overlap_background" else "screen_partial"
    return {
        "panel_version": PANEL_VERSION,
        "panel_role": PANEL_ROLE,
        "formula_id": (
            f"{prefix}_{row['row_id']}_{canonical(formula_name).lower()[:30]}"
        ),
        "formula_name": formula_name,
        "category": category,
        "herbs": "|".join(herbs),
        "weights": "|".join("1" for _ in herbs),
        "formula_target_count": row["target_count"],
        "qsyq_reference_target_count": qsyq_target_count,
        "target_count_delta": row["target_delta"],
        "target_jaccard": f"{float(row['target_jaccard']):.8f}",
        "qsyq_overlap_herbs": "|".join(row["overlap_herbs"]),
        "selection_basis": basis,
        "source_reference": f"BATMAN-TCM formula_browse.txt row {row['row_id']}",
    }


def select_screen_rows(candidates, qsyq_target_count: int):
    maximum_delta = round(qsyq_target_count * MAX_TARGET_DELTA_FRACTION)
    excluded_source_row_ids = load_excluded_source_row_ids()
    zero_overlap = [
        row
        for row in candidates
        if row["n_herbs"] == 4
        and row["overlap_count"] == 0
        and row["target_delta"] <= maximum_delta
    ]
    zero_overlap.sort(
        key=lambda row: (
            row["target_delta"],
            float(row["target_jaccard"]),
            row["formula_name"],
            row["row_id"],
        )
    )
    original_screen = zero_overlap[:ORIGINAL_ZERO_OVERLAP_SCREEN_SIZE]
    retained_zero = [
        row for row in original_screen if int(row["row_id"]) not in excluded_source_row_ids
    ]
    if len(retained_zero) != EXPECTED_ZERO_OVERLAP_COUNT:
        raise ValueError(
            f"Expected {EXPECTED_ZERO_OVERLAP_COUNT} retained zero-overlap formulas; "
            f"found {len(retained_zero)}"
        )

    rows = [
        _output_row(
            row,
            qsyq_target_count,
            "zero_overlap_background",
            (
                "Retained from the original score-independent 60-formula screen after "
                "the frozen external/local-route and development exclusions; four herbs, "
                f"zero QSYQ-herb overlap and target-count delta <= {maximum_delta}."
            ),
        )
        for row in retained_zero
    ]

    candidate_by_row_id = {int(row["row_id"]): row for row in candidates}
    observed_partial_counts = {1: 0, 2: 0, 3: 0}
    for addition in load_partial_additions():
        row_id = int(addition["source_row_id"])
        row = candidate_by_row_id.get(row_id)
        if row is None:
            raise ValueError(f"Partial-overlap BATMAN row not found: {row_id}")
        expected_overlap = int(addition["expected_overlap_count"])
        if int(row["overlap_count"]) != expected_overlap:
            raise ValueError(
                f"Partial-overlap count changed for BATMAN row {row_id}: "
                f"expected {expected_overlap}, observed {row['overlap_count']}"
            )
        if addition["route"].strip().lower() != "oral":
            raise ValueError(f"Partial-overlap addition is not oral: BATMAN row {row_id}")
        observed_partial_counts[expected_overlap] += 1
        rows.append(
            _output_row(
                row,
                qsyq_target_count,
                f"partial_overlap_{expected_overlap}",
                (
                    f"Frozen oral challenge formula with {expected_overlap} QSYQ-herb overlap; "
                    "selected by a priori overlap-stratum and QSYQ-herb coverage without "
                    f"single-cell scores. Route evidence: {addition['route_evidence']} "
                    f"Selection note: {addition['selection_note']}"
                ),
            )
        )
    if observed_partial_counts != EXPECTED_PARTIAL_COUNTS:
        raise ValueError(
            f"Partial-overlap strata must be {EXPECTED_PARTIAL_COUNTS}; "
            f"found {observed_partial_counts}"
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate the QSYQ mixed background screen")
    parser.add_argument("--output", default=str(DEFAULT_OUTPUT))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    herb_targets = load_batman_builder()(HERB_BROWSE, KNOWN_TARGETS)
    qsyq_targets = load_qsyq_targets()
    candidates = candidate_formulas(herb_targets, qsyq_targets)
    rows = select_screen_rows(candidates, len(qsyq_targets))

    print(f"mixed background formulas: {len(rows)}")
    print(f"zero-overlap backgrounds: {sum(row['category'] == 'zero_overlap_background' for row in rows)}")
    for overlap in [1, 2, 3]:
        print(f"partial-overlap-{overlap} backgrounds: {sum(row['category'] == f'partial_overlap_{overlap}' for row in rows)}")
    print(f"maximum target-count delta: {max(int(row['target_count_delta']) for row in rows)}")
    print(f"unique herbs: {len({herb for row in rows for herb in row['herbs'].split('|')})}")
    if args.write:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS)
            writer.writeheader()
            writer.writerows(rows)
        print(f"[DONE] Wrote distant candidate screen: {output}")
    else:
        print("[DRY-RUN] Add --write to freeze the candidate screen.")


if __name__ == "__main__":
    main()
