"""Rule framework: result types, references, the Rule base class and the rule registry.

Writing a new rule
------------------
::

    from .base import Category, EvidenceLevel, Reference, Rule, RuleContext, Status, register
    from . import helpers as h

    @register
    class MyPattern(Rule):
        id = "my_pattern"
        name = "My pattern"
        category = Category.OMI_EQUIVALENT
        evidence_level = EvidenceLevel.SINGLE_STUDY
        territory = "proximal LAD"
        description = "One-paragraph definition with thresholds."
        references = (Reference(key="Doe2020", citation="Doe J, et al. Title. J. 2020;1:1-2.",
                                doi="10.xxxx/yyyy"),)
        default_params = {"ste_min_mv": 0.1}

        def evaluate(self, ctx: RuleContext):
            ...
            return self.result(Status.PRESENT, criteria, leads=[...], explanation="...")

Every module in ``omi_rules/rules`` is auto-imported by ``omi_rules.rules.load_all_rules``,
so registering with ``@register`` is enough.
"""
from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any, ClassVar, Iterable, Optional

from ..models import ClinicalContext, ConductionStatus, ECGMeasurements, Sex


class Status(str, Enum):
    PRESENT = "present"
    BORDERLINE = "borderline"          # partially met / near threshold / context missing
    ABSENT = "absent"
    NOT_APPLICABLE = "not_applicable"  # e.g. STEMI criteria in LBBB
    NOT_EVALUABLE = "not_evaluable"    # required measurements missing


class Category(str, Enum):
    STEMI = "stemi_criteria"            # guideline ST-elevation criteria
    OMI_EQUIVALENT = "omi_equivalent"   # STEMI-(negative) OMI pattern
    HIGH_RISK = "high_risk_non_omi"     # high-risk ischaemia that is not (usually) an occlusion
    CONDUCTION = "conduction"           # conduction context (BBB, pacing, fascicular block)
    MIMIC = "mimic"                     # non-ischaemic cause of ST/T abnormality
    MODIFIER = "modifier"               # supportive sign / differentiating rule


class EvidenceLevel(str, Enum):
    GUIDELINE = "guideline_endorsed"
    VALIDATED = "validated_multiple_studies"
    SINGLE_STUDY = "single_study"
    EXPERT = "case_series_or_expert_opinion"


EVIDENCE_WEIGHT = {
    EvidenceLevel.GUIDELINE: 1.0,
    EvidenceLevel.VALIDATED: 0.9,
    EvidenceLevel.SINGLE_STUDY: 0.75,
    EvidenceLevel.EXPERT: 0.6,
}


@dataclass(frozen=True)
class Reference:
    key: str
    citation: str
    doi: str = ""
    pmid: str = ""
    url: str = ""
    note: str = ""


@dataclass
class CriterionResult:
    id: str
    description: str
    met: Optional[bool]                       # None = could not be evaluated
    leads: list[str] = field(default_factory=list)
    values: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Finding:
    rule_id: str
    name: str
    category: Category
    status: Status
    evidence_level: EvidenceLevel
    score: float = 0.0                         # 0..1 strength of the match
    leads: list[str] = field(default_factory=list)
    territory: Optional[str] = None
    explanation: str = ""
    criteria: list[CriterionResult] = field(default_factory=list)
    caveats: list[str] = field(default_factory=list)
    references: list[str] = field(default_factory=list)   # Reference keys

    @property
    def present(self) -> bool:
        return self.status == Status.PRESENT

    @property
    def is_omi_category(self) -> bool:
        return self.category in (Category.STEMI, Category.OMI_EQUIVALENT)

    def to_dict(self) -> dict:
        return {
            "rule_id": self.rule_id, "name": self.name, "category": self.category.value,
            "status": self.status.value, "evidence_level": self.evidence_level.value,
            "score": round(float(self.score), 4), "leads": list(self.leads),
            "territory": self.territory, "explanation": self.explanation,
            "criteria": [c.to_dict() for c in self.criteria],
            "caveats": list(self.caveats), "references": list(self.references),
        }


@dataclass
class RuleContext:
    """Everything a rule may look at."""

    ecg: ECGMeasurements
    clinical: ClinicalContext
    conduction: ConductionStatus
    prior: Optional[ECGMeasurements] = None
    prior_conduction: Optional[ConductionStatus] = None
    #: Findings of rules already evaluated (rules listed in ``Rule.requires`` are guaranteed
    #: to be evaluated first).
    findings: dict[str, Finding] = field(default_factory=dict)

    @property
    def sex(self) -> Optional[Sex]:
        return self.clinical.sex

    @property
    def age(self) -> Optional[float]:
        return self.clinical.age


class Rule(ABC):
    """Base class of all pattern rules."""

    id: ClassVar[str]
    name: ClassVar[str]
    category: ClassVar[Category]
    evidence_level: ClassVar[EvidenceLevel]
    description: ClassVar[str] = ""
    territory: ClassVar[Optional[str]] = None
    references: ClassVar[tuple[Reference, ...]] = ()
    default_params: ClassVar[dict[str, Any]] = {}
    #: ids of rules whose findings this rule reads from ``ctx.findings``
    requires: ClassVar[tuple[str, ...]] = ()

    def __init__(self, **param_overrides: Any) -> None:
        unknown = set(param_overrides) - set(self.default_params)
        if unknown:
            raise KeyError(f"{self.id}: unknown parameter(s) {sorted(unknown)}")
        self.params: dict[str, Any] = {**self.default_params, **param_overrides}

    @abstractmethod
    def evaluate(self, ctx: RuleContext) -> Finding:
        """Evaluate the rule and return a Finding (never raise for missing data)."""

    # ---- helpers for subclasses -----------------------------------------------------------
    @staticmethod
    def crit(id: str, description: str, met: Optional[bool], leads: Iterable[str] = (),
             **values: Any) -> CriterionResult:
        return CriterionResult(id=id, description=description,
                               met=None if met is None else bool(met),
                               leads=list(leads), values=_clean(values))

    def result(self, status: Status, criteria: Iterable[CriterionResult] = (), *,
               leads: Iterable[str] = (), explanation: str = "",
               caveats: Iterable[str] = (), score: Optional[float] = None,
               territory: Optional[str] = None) -> Finding:
        if score is None:
            score = {Status.PRESENT: 1.0, Status.BORDERLINE: 0.5}.get(status, 0.0)
        return Finding(
            rule_id=self.id, name=self.name, category=self.category, status=status,
            evidence_level=self.evidence_level, score=float(max(0.0, min(1.0, score))),
            leads=list(dict.fromkeys(leads)), territory=territory or self.territory,
            explanation=explanation, criteria=list(criteria), caveats=list(caveats),
            references=[r.key for r in self.references],
        )

    def not_evaluable(self, reason: str, criteria: Iterable[CriterionResult] = ()) -> Finding:
        return self.result(Status.NOT_EVALUABLE, criteria, explanation=reason, score=0.0)

    def not_applicable(self, reason: str, criteria: Iterable[CriterionResult] = ()) -> Finding:
        return self.result(Status.NOT_APPLICABLE, criteria, explanation=reason, score=0.0)

    @classmethod
    def info(cls) -> dict:
        return {
            "id": cls.id, "name": cls.name, "category": cls.category.value,
            "evidence_level": cls.evidence_level.value, "territory": cls.territory,
            "description": cls.description, "default_params": dict(cls.default_params),
            "references": [asdict(r) for r in cls.references],
        }


def _clean(values: dict[str, Any]) -> dict[str, Any]:
    out = {}
    for k, v in values.items():
        if isinstance(v, float):
            v = round(v, 4)
        elif isinstance(v, dict):
            v = {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()}
        out[k] = v
    return out


# ---- registry ------------------------------------------------------------------------------
RULE_REGISTRY: dict[str, type[Rule]] = {}


def register(cls: type[Rule]) -> type[Rule]:
    """Class decorator adding a rule to the global registry."""
    for attr in ("id", "name", "category", "evidence_level"):
        if not hasattr(cls, attr):
            raise TypeError(f"Rule {cls.__name__} lacks class attribute {attr!r}")
    if cls.id in RULE_REGISTRY and RULE_REGISTRY[cls.id] is not cls:
        raise ValueError(f"Duplicate rule id {cls.id!r}")
    RULE_REGISTRY[cls.id] = cls
    return cls
