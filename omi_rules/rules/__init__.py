"""Pattern rules. Every submodule is imported automatically so ``@register`` suffices."""
from __future__ import annotations

import importlib
import pkgutil

from .base import (EVIDENCE_WEIGHT, RULE_REGISTRY, Category, CriterionResult, EvidenceLevel,
                   Finding, Reference, Rule, RuleContext, Status, register)

_SKIP = {"base", "helpers", "refs"}
_loaded = False


def load_all_rules() -> dict[str, type[Rule]]:
    """Import every rule module in this package (idempotent) and return the registry."""
    global _loaded
    if not _loaded:
        for mod in pkgutil.iter_modules(__path__):
            if mod.name not in _SKIP and not mod.name.startswith("_"):
                importlib.import_module(f"{__name__}.{mod.name}")
        _loaded = True
    return RULE_REGISTRY


__all__ = ["Category", "CriterionResult", "EvidenceLevel", "EVIDENCE_WEIGHT", "Finding",
           "Reference", "Rule", "RuleContext", "RULE_REGISTRY", "Status", "register",
           "load_all_rules"]
