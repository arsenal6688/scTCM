# -*- coding: utf-8 -*-
"""Pathway-name annotations applied only after blind QSYQ enrichment."""
from __future__ import annotations

import re


LITERATURE_MECHANISM_PATTERNS = {
    "pkm2_component": (
        r"\bpkm\s*2\b",
        r"\bpyruvate kinase(?: muscle)?(?: isozyme)? m2\b",
    ),
    "stat3_signaling": (r"\bstat3\b",),
    "glycolysis": (
        r"\bglycolysis\b",
        r"\bglycolytic\b",
        r"\bglucose metabolism\b",
        r"\bpyruvate metabolism\b",
        r"\blactate\b",
    ),
    "il6_signaling": (r"\bil\s*6\b", r"\binterleukin\s*6\b"),
    "il1_signaling": (
        r"\bil\s*1(?:\s*(?:b|beta))?\b",
        r"\binterleukin\s*1(?:\s*(?:b|beta))?\b",
    ),
    "tnf_nfkb_signaling": (
        r"\btnf(?:\s*(?:a|alpha))?\b",
        r"\btumou?r necrosis factor\b",
        r"\bnf\s*kappa\s*b\b",
        r"\bnfkb\b",
    ),
    "general_inflammatory_response": (
        r"\binflammatory response\b",
        r"\bneuroinflammation\b",
        r"\binflammasomes?\b",
    ),
}

LITERATURE_MECHANISM_LABELS = {
    "pkm2_component": "PKM2 component",
    "stat3_signaling": "STAT3 signaling",
    "glycolysis": "Glycolysis",
    "il6_signaling": "IL-6 signaling",
    "il1_signaling": "IL-1/IL-1beta signaling",
    "tnf_nfkb_signaling": "TNF/NF-kappaB signaling",
    "general_inflammatory_response": "General inflammatory response",
}

EXPLORATORY_MECHANISM_PATTERNS = {
    "oncostatin_m_jak_stat": (r"\boncostatin\s*m\b",),
    "interferon_stat1": (
        r"\binterferon\b",
        r"\bifn\s*(?:alpha|beta|gamma|signaling|response)\b",
    ),
    "age_rage": (
        r"\bage\s*rage\b",
        r"\badvanced glycation end products?\b",
        r"\breceptor for advanced glycation end products?\b",
    ),
}

EXPLORATORY_MECHANISM_LABELS = {
    "oncostatin_m_jak_stat": "Oncostatin M-JAK/STAT",
    "interferon_stat1": "Interferon-STAT1",
    "age_rage": "AGE-RAGE",
}


def normalize_term_text(value: object) -> str:
    text = str(value).lower().replace("_", " ").replace("-", " ")
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def _classify(term: object, pattern_map: dict[str, tuple[str, ...]]) -> list[str]:
    term_text = normalize_term_text(term)
    return [
        mechanism
        for mechanism, patterns in pattern_map.items()
        if any(re.search(pattern, term_text) for pattern in patterns)
    ]


def classify_literature_mechanisms(term: object) -> list[str]:
    """Classify prespecified literature mechanisms by pathway name only."""
    return _classify(term, LITERATURE_MECHANISM_PATTERNS)


def classify_exploratory_mechanisms(term: object) -> list[str]:
    """Classify prespecified exploratory extensions by pathway name only."""
    return _classify(term, EXPLORATORY_MECHANISM_PATTERNS)


def pathway_annotation_class(
    term: object,
    adjusted_p_value: float,
    overlap_gene_count: int,
) -> str:
    """Return the post-enrichment figure annotation class for one pathway."""
    if float(adjusted_p_value) > 0.05 or int(overlap_gene_count) < 2:
        return "none"
    if classify_literature_mechanisms(term):
        return "literature"
    if classify_exploratory_mechanisms(term):
        return "exploratory"
    return "none"
