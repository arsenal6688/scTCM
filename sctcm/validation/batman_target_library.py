# -*- coding: utf-8 -*-
"""Build the shared BATMAN herb-to-ingredient-target library."""
from __future__ import annotations

import re
import pickle
from pathlib import Path
from typing import Dict, List

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_HERB_BROWSE = (
    REPO_ROOT
    / "sctcm"
    / "data"
    / "BATMAN-TCM"
    / "3-Herbs_information_and_their_ingredient_compounds"
    / "herb_browse.txt"
)
DEFAULT_KNOWN_TARGETS = (
    REPO_ROOT
    / "sctcm"
    / "data"
    / "BATMAN-TCM"
    / "1-TCM_ingredient_compounds_information_and_their_protein_targets"
    / "known_browse_by_ingredients.txt.gz"
)


def _split_targets(value: object) -> List[str]:
    if pd.isna(value):
        return []
    return sorted(
        {
            target.strip()
            for target in str(value).split("|")
            if target.strip() and target.strip().upper() != "NA"
        }
    )


def _extract_cids(value: object) -> List[str]:
    if pd.isna(value):
        return []
    return re.findall(r"\((\d+)\)", str(value))


def _ingredient_targets(known_targets: Path) -> Dict[str, List[str]]:
    table = pd.read_csv(known_targets, sep="\t", compression="infer")
    required = {"PubChem_CID", "known_target_proteins"}
    if not required.issubset(table.columns):
        raise ValueError(f"Unexpected BATMAN target columns: {list(table.columns)}")
    table = table.dropna(subset=["PubChem_CID"]).copy()
    table["cid"] = table["PubChem_CID"].astype(str).str.replace(".0", "", regex=False).str.strip()
    out: Dict[str, List[str]] = {}
    for _, row in table.iterrows():
        cid = row["cid"]
        targets = _split_targets(row.get("known_target_proteins"))
        if cid.isdigit() and targets:
            out[cid] = targets
    return out


def build_herb_targets_from_raw(
    herb_browse: Path,
    known_targets: Path,
) -> Dict[str, Dict[str, List[str]]]:
    """Return herb -> ingredient CID -> target genes from bundled BATMAN tables."""
    try:
        herbs = pd.read_csv(
            herb_browse,
            sep="\t",
            encoding="utf-8",
            encoding_errors="ignore",
        )
    except TypeError:
        herbs = pd.read_csv(herb_browse, sep="\t", encoding="utf-8")
    required = {"Pinyin.Name", "Ingredients"}
    if not required.issubset(herbs.columns):
        raise ValueError(f"Unexpected BATMAN herb columns: {list(herbs.columns)}")

    cid_targets = _ingredient_targets(known_targets)
    out: Dict[str, Dict[str, List[str]]] = {}
    for _, row in herbs.dropna(subset=["Ingredients"]).iterrows():
        herb = str(row["Pinyin.Name"]).strip()
        ingredient_targets = {
            cid: cid_targets[cid]
            for cid in _extract_cids(row["Ingredients"])
            if cid in cid_targets
        }
        if herb and ingredient_targets:
            out[herb] = ingredient_targets
    return out


def ensure_batman_herb_pkl(
    output_path: str | Path,
    herb_browse: str | Path = DEFAULT_HERB_BROWSE,
    known_targets: str | Path = DEFAULT_KNOWN_TARGETS,
) -> str:
    """Build the shared BATMAN herb library from bundled tables when absent."""
    output = Path(output_path)
    if output.exists():
        return str(output)
    print(f"[INFO] BATMAN herb target pkl not found: {output}")
    print("[INFO] Building BATMAN herb target pkl from bundled raw tables")
    output.parent.mkdir(parents=True, exist_ok=True)
    herb_targets = build_herb_targets_from_raw(
        Path(herb_browse), Path(known_targets)
    )
    with output.open("wb") as handle:
        pickle.dump(herb_targets, handle)
    print(f"[INFO] Built BATMAN herb target pkl: {output} ({len(herb_targets)} herbs)")
    return str(output)
