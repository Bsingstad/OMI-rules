"""Rule engine: runs all registered rules and aggregates them into an OMI assessment.

Aggregation is deliberately simple and transparent:

* ``OMI_LIKELY``          - >= 1 STEMI-criteria or OMI-equivalent rule is PRESENT.
* ``OMI_POSSIBLE``        - no PRESENT but >= 1 BORDERLINE STEMI/OMI rule.
* ``HIGH_RISK_ISCHEMIA``  - no OMI rule, but a high-risk non-occlusion pattern (e.g. diffuse
                            ST depression with ST elevation in aVR) is PRESENT.
* ``NO_OMI_PATTERN``      - none of the above.
* ``NOT_EVALUABLE``       - too few standard leads were measurable.

Confidence is "high" when a PRESENT finding is guideline-endorsed or validated in several
studies and no mimic was flagged, otherwise "moderate"; borderline-only results are "low".
This is a research tool: the output is a structured, referenced description of ECG
patterns, not a diagnosis.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from graphlib import TopologicalSorter
from typing import Any, Iterable, Optional

from .conduction import classify_conduction
from .models import ClinicalContext, ConductionStatus, ECGMeasurements
from .rules import (EVIDENCE_WEIGHT, Category, EvidenceLevel, Finding, Rule, RuleContext,
                    Status, load_all_rules)


class Classification(str, Enum):
    OMI_LIKELY = "omi_likely"
    OMI_POSSIBLE = "omi_possible"
    HIGH_RISK_ISCHEMIA = "high_risk_ischemia"
    NO_OMI_PATTERN = "no_omi_pattern"
    NOT_EVALUABLE = "not_evaluable"


@dataclass
class OMIAssessment:
    record_id: str
    classification: Classification
    confidence: str
    omi_score: float
    findings: list[Finding]
    conduction: ConductionStatus
    notes: list[str] = field(default_factory=list)

    # ---- convenience views ---------------------------------------------------------------
    def _filter(self, status: Status, categories: Iterable[Category]) -> list[Finding]:
        cats = set(categories)
        return [f for f in self.findings if f.status == status and f.category in cats]

    @property
    def detected(self) -> list[Finding]:
        """PRESENT STEMI / OMI-equivalent findings."""
        return self._filter(Status.PRESENT, (Category.STEMI, Category.OMI_EQUIVALENT))

    @property
    def borderline(self) -> list[Finding]:
        return self._filter(Status.BORDERLINE, (Category.STEMI, Category.OMI_EQUIVALENT))

    @property
    def high_risk(self) -> list[Finding]:
        return self._filter(Status.PRESENT, (Category.HIGH_RISK,))

    @property
    def mimics(self) -> list[Finding]:
        return self._filter(Status.PRESENT, (Category.MIMIC,))

    @property
    def modifiers(self) -> list[Finding]:
        return self._filter(Status.PRESENT, (Category.MODIFIER, Category.CONDUCTION))

    @property
    def territories(self) -> list[str]:
        return list(dict.fromkeys(f.territory for f in self.detected + self.borderline if f.territory))

    def finding(self, rule_id: str) -> Optional[Finding]:
        return next((f for f in self.findings if f.rule_id == rule_id), None)

    def to_dict(self) -> dict[str, Any]:
        return {
            "record_id": self.record_id,
            "classification": self.classification.value,
            "confidence": self.confidence,
            "omi_score": round(self.omi_score, 4),
            "detected": [f.rule_id for f in self.detected],
            "borderline": [f.rule_id for f in self.borderline],
            "high_risk": [f.rule_id for f in self.high_risk],
            "mimics": [f.rule_id for f in self.mimics],
            "territories": self.territories,
            "conduction": self.conduction.to_dict(),
            "notes": list(self.notes),
            "findings": [f.to_dict() for f in self.findings],
        }

    def to_text(self, verbose: bool = False) -> str:
        from .report import format_assessment
        return format_assessment(self, verbose=verbose)


class OMIEngine:
    """Evaluate a configurable set of rules on one ECG.

    Parameters
    ----------
    rules:
        Rule ids to run (default: all registered rules).
    exclude:
        Rule ids to skip.
    params:
        Per-rule parameter overrides, ``{"modified_sgarbossa": {"ratio_threshold": -0.2}}``.
    conduction_params:
        Overrides for :func:`omi_rules.conduction.classify_conduction`.
    min_standard_leads:
        Minimum number of measurable standard leads; below this the ECG is NOT_EVALUABLE.
    """

    def __init__(self, rules: Optional[Iterable[str]] = None, exclude: Iterable[str] = (),
                 params: Optional[dict[str, dict[str, Any]]] = None,
                 conduction_params: Optional[dict[str, Any]] = None,
                 min_standard_leads: int = 10) -> None:
        registry = load_all_rules()
        params = params or {}
        wanted = list(rules) if rules is not None else list(registry)
        unknown = [r for r in list(wanted) + list(params) if r not in registry]
        if unknown:
            raise KeyError(f"Unknown rule id(s): {sorted(set(unknown))}")
        wanted = [r for r in wanted if r not in set(exclude)]
        # pull in dependencies
        closure: list[str] = []

        def add(rid: str) -> None:
            if rid in closure:
                return
            for dep in registry[rid].requires:
                add(dep)
            closure.append(rid)

        for rid in wanted:
            add(rid)
        ts = TopologicalSorter({rid: set(registry[rid].requires) for rid in closure})
        order = list(ts.static_order())
        self.rules: list[Rule] = [registry[rid](**params.get(rid, {})) for rid in order]
        self.reported = set(wanted)
        self.conduction_params = conduction_params or {}
        self.min_standard_leads = min_standard_leads

    def evaluate(self, ecg: ECGMeasurements, clinical: Optional[ClinicalContext] = None,
                 prior: Optional[ECGMeasurements] = None) -> OMIAssessment:
        clinical = clinical or ClinicalContext()
        conduction = classify_conduction(ecg, clinical, **self.conduction_params)
        prior_clinical = ClinicalContext(sex=clinical.sex, age=clinical.age)
        prior_conduction = (classify_conduction(prior, prior_clinical, **self.conduction_params)
                            if prior else None)
        ctx = RuleContext(ecg=ecg, clinical=clinical, conduction=conduction, prior=prior,
                          prior_conduction=prior_conduction)
        notes: list[str] = list(ecg.quality_notes)
        for rule in self.rules:
            try:
                f = rule.evaluate(ctx)
            except Exception as exc:  # a buggy rule must not take the whole report down
                f = rule.result(Status.NOT_EVALUABLE, explanation=f"rule raised {type(exc).__name__}: {exc}",
                                score=0.0)
                notes.append(f"{rule.id}: internal error ({type(exc).__name__})")
            ctx.findings[rule.id] = f
        findings = [ctx.findings[r.id] for r in self.rules if r.id in self.reported]
        return self._aggregate(ecg, findings, conduction, notes)

    # ------------------------------------------------------------------------------------
    def _aggregate(self, ecg: ECGMeasurements, findings: list[Finding],
                   conduction: ConductionStatus, notes: list[str]) -> OMIAssessment:
        omi = [f for f in findings if f.is_omi_category]
        present = [f for f in omi if f.status == Status.PRESENT]
        borderline = [f for f in omi if f.status == Status.BORDERLINE]
        mimics = [f for f in findings if f.category == Category.MIMIC and f.status == Status.PRESENT]
        high_risk = [f for f in findings if f.category == Category.HIGH_RISK and f.status == Status.PRESENT]
        score = max([f.score * EVIDENCE_WEIGHT[f.evidence_level] for f in present + borderline], default=0.0)

        if ecg.n_standard_leads < self.min_standard_leads:
            cls, conf = Classification.NOT_EVALUABLE, "n/a"
            notes.append(f"only {ecg.n_standard_leads} standard leads measurable "
                         f"(< {self.min_standard_leads})")
        elif present:
            cls = Classification.OMI_LIKELY
            strong = any(f.evidence_level in (EvidenceLevel.GUIDELINE, EvidenceLevel.VALIDATED)
                         for f in present)
            conf = "high" if strong and not mimics else "moderate"
        elif borderline:
            cls, conf = Classification.OMI_POSSIBLE, "low"
        elif high_risk:
            cls, conf = Classification.HIGH_RISK_ISCHEMIA, "moderate"
        else:
            cls, conf = Classification.NO_OMI_PATTERN, "n/a"
        if mimics and cls in (Classification.OMI_LIKELY, Classification.OMI_POSSIBLE):
            notes.append("possible mimic(s) present: " + ", ".join(f.name for f in mimics)
                         + " - interpret OMI findings in that light")
        return OMIAssessment(record_id=ecg.record_id, classification=cls, confidence=conf,
                             omi_score=score, findings=findings, conduction=conduction, notes=notes)


def evaluate(ecg: ECGMeasurements, clinical: Optional[ClinicalContext] = None,
             prior: Optional[ECGMeasurements] = None, **engine_kwargs: Any) -> OMIAssessment:
    """Convenience wrapper: ``OMIEngine(**engine_kwargs).evaluate(...)``."""
    return OMIEngine(**engine_kwargs).evaluate(ecg, clinical, prior)
