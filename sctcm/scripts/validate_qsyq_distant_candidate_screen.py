# -*- coding: utf-8 -*-
"""Validate the score-independent QSYQ distant development screen."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[2]
PANEL_MODULE_PATH = REPO_ROOT / "sctcm" / "validation" / "formula_benchmark_panel.py"
spec = importlib.util.spec_from_file_location("formula_benchmark_panel", PANEL_MODULE_PATH)
if spec is None or spec.loader is None:
    raise ImportError(PANEL_MODULE_PATH)
panel_module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(panel_module)


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate the QSYQ distant candidate screen")
    parser.add_argument("--manifest", default=str(panel_module.DEFAULT_DISTANT_SCREEN_MANIFEST))
    args = parser.parse_args()
    rows = panel_module.load_qsyq_distant_screen(args.manifest)
    path = Path(args.manifest)
    print("=== QSYQ mixed development screen ===")
    print(f"candidate formulas: {len(rows)}")
    print(f"total screening panel: {len(rows) + 1} (QSYQ + candidates)")
    print(f"panel version: {rows[0]['panel_version']}")
    for category in sorted(panel_module.SCREEN_BACKGROUND_CATEGORIES):
        print(f"{category}: {sum(row['category'] == category for row in rows)}")
    print(f"unique candidate herbs: {len(panel_module.required_herbs(rows))}")
    print(f"maximum target-count delta: {max(row['target_count_delta'] for row in rows)}")
    print(f"manifest sha256: {hashlib.sha256(path.read_bytes()).hexdigest()}")
    print("[OK] The candidate screen is structural and contains no single-cell selection result.")


if __name__ == "__main__":
    main()
