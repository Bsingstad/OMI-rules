"""Human-readable reports and a bibliography of all rule references."""
from __future__ import annotations

from typing import TYPE_CHECKING

from .rules import RULE_REGISTRY, Category, Status, load_all_rules

if TYPE_CHECKING:  # pragma: no cover
    from .engine import OMIAssessment

_LABEL = {
    "omi_likely": "OMI PATTERN DETECTED",
    "omi_possible": "POSSIBLE OMI (borderline findings)",
    "high_risk_ischemia": "HIGH-RISK ISCHAEMIA PATTERN (not a typical occlusion pattern)",
    "no_omi_pattern": "No OMI pattern detected by the rule set",
    "not_evaluable": "NOT EVALUABLE",
}

DISCLAIMER = ("Research tool - not a medical device. Rule-based pattern descriptions require "
              "clinical interpretation; absence of a detected pattern does not exclude OMI.")


def _flags(cs) -> str:
    names = [n for n in ("lbbb", "rbbb", "incomplete_rbbb", "lafb", "lpfb", "ivcd",
                         "ventricular_paced", "lvh") if getattr(cs, n)]
    if cs.bifascicular:
        names.append("bifascicular")
    return ", ".join(names) if names else "none"


def format_assessment(a: "OMIAssessment", verbose: bool = False) -> str:
    lines = [f"Record: {a.record_id or '-'}",
             f"Assessment: {_LABEL[a.classification.value]}  (confidence: {a.confidence}, "
             f"OMI score {a.omi_score:.2f})"]
    cs = a.conduction
    axis = "n/a" if cs.qrs_axis_deg is None else f"{cs.qrs_axis_deg:.0f} deg"
    qrs = "n/a" if cs.qrs_ms is None else f"{cs.qrs_ms:.0f} ms"
    lines.append(f"Conduction: {_flags(cs)}  (QRS {qrs}, axis {axis})")
    if a.territories:
        lines.append("Suggested territory/culprit: " + "; ".join(a.territories))

    def block(title: str, items) -> None:
        if not items:
            return
        lines.append(f"\n{title}:")
        for f in items:
            leads = f" [{', '.join(f.leads)}]" if f.leads else ""
            lines.append(f"  - {f.name}{leads} ({f.evidence_level.value}): {f.explanation}")
            for c in f.caveats:
                lines.append(f"      caveat: {c}")

    block("Detected OMI / STEMI patterns", a.detected)
    block("Borderline OMI findings", a.borderline)
    block("High-risk (non-occlusion) patterns", a.high_risk)
    block("Possible mimics", a.mimics)
    block("Supportive / modifying findings", a.modifiers)
    if verbose:
        rest = [f for f in a.findings if f.status in (Status.ABSENT, Status.NOT_APPLICABLE,
                                                       Status.NOT_EVALUABLE)]
        if rest:
            lines.append("\nOther rules:")
            for f in rest:
                lines.append(f"  - {f.name}: {f.status.value}" + (f" - {f.explanation}" if f.explanation else ""))
    if a.notes:
        lines.append("\nNotes:")
        lines.extend(f"  - {n}" for n in a.notes)
    lines.append("\n" + DISCLAIMER)
    return "\n".join(lines)


def bibliography() -> dict[str, str]:
    """{reference key: formatted citation} over all registered rules."""
    load_all_rules()
    refs: dict[str, str] = {}
    for cls in RULE_REGISTRY.values():
        for r in cls.references:
            cite = r.citation + (f" doi:{r.doi}" if r.doi else "") + (f" PMID:{r.pmid}" if r.pmid else "")
            refs.setdefault(r.key, cite)
    return dict(sorted(refs.items()))


def rule_catalogue_markdown() -> str:
    """Markdown table of all rules (used to generate docs/RULES.md)."""
    load_all_rules()
    order = [Category.STEMI, Category.OMI_EQUIVALENT, Category.HIGH_RISK, Category.MODIFIER,
             Category.MIMIC, Category.CONDUCTION]
    rows = ["| Rule id | Pattern | Category | Evidence | Territory | References |",
            "|---|---|---|---|---|---|"]
    for cat in order:
        for cls in sorted((c for c in RULE_REGISTRY.values() if c.category == cat), key=lambda c: c.id):
            rows.append(f"| `{cls.id}` | {cls.name} | {cat.value} | {cls.evidence_level.value} | "
                        f"{cls.territory or ''} | {', '.join(r.key for r in cls.references)} |")
    return "\n".join(rows)
