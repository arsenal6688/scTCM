# -*- coding: utf-8 -*-
"""Evidence-locked gold definitions for the QSYQ/HFrEF validation."""
from __future__ import annotations


QSYQ_HFREF_PRIMARY_GOLDSTANDARD = [
    {
        "axis": "major_macrophage",
        "dataset": "major",
        "expected_cell_regex": "^Macrophage$",
        "direction_role": "exploratory_not_used_for_method_selection",
        "evidence_grade": "A_direct_qsyq_macrophage_mechanism",
        "model_scope": "QSYQ intervention in AMI/MI-R mapped to human HFrEF cardiac cells",
        "original_text": "macrophages from the ischemic zone were extracted",
        "references": "PubMed:41548375",
    },
    {
        "axis": "inflammatory_macrophage_subtype",
        "dataset": "macrophage",
        "expected_cell_regex": "Mac-IL1",
        "direction_role": "exploratory_not_used_for_method_selection",
        "evidence_grade": "A_direct_inflammatory_macrophage_with_operational_mapping",
        "model_scope": "Mac-IL1beta is the HFrEF annotation proxy for the reported IL-1beta inflammatory macrophage program",
        "original_text": "reduced expression of proinflammatory factors such as IL-6, IL-1β, and TNF-α",
        "references": "PubMed:41548375",
    },
]

QSYQ_HFREF_RETRIEVAL_PATHWAY_GOLDS = [
    {
        "axis": "macrophage_pkm2_stat3",
        "selection_role": "primary",
        "expected_module_regex": "PKM2|STAT3",
        "original_text": "a physical complex is formed by STAT3 with PKM2",
        "references": "PubMed:41548375",
    },
    {
        "axis": "macrophage_glycolysis",
        "selection_role": "primary",
        "expected_module_regex": "GLYCOLYSIS|GLYCOLYTIC|PYRUVATE|LACTATE",
        "original_text": "QSYQ hinders glycolysis by lowering STAT3 levels in macrophages",
        "references": "PubMed:41548375",
    },
    {
        "axis": "mac_il1_il6_il1b_tnf",
        "selection_role": "primary",
        "expected_module_regex": "IL6|IL1|TNF|NFKB|INFLAMMATORY",
        "original_text": "reduced expression of proinflammatory factors such as IL-6, IL-1β, and TNF-α",
        "references": "PubMed:41548375",
    },
]

QSYQ_SUPPORTING_EVIDENCE = [
    {
        "axis": "macrophage_polarization",
        "selection_role": "supporting_not_used_for_method_selection",
        "evidence_grade": "B_supporting_combination_study",
        "original_text": "the above protective effects were significantly weakened by the removal of macrophages",
        "references": "PubMed:41147270",
    }
]
