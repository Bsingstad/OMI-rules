"""Shared helpers and ECG builders for the omi_rules test suite.

Conventions (see omi_rules/models.py): amplitudes in mV (1 mm = 0.1 mV), negative deflections
stored as negative numbers, times in ms. ``make_ecg`` returns a normal adult 12-lead measurement
set (sinus 70/min, QRS 90 ms, axis +50 deg); per-lead overrides build a pattern, and setting
``st_j`` shifts the whole ST segment (J..J+80) unless the later points are given explicitly.

Helpers are plain functions so test modules can ``from conftest import ...``; the most used ones
are also exposed as fixtures.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Iterable, Optional

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:          # make `omi_rules` importable without installation
    sys.path.insert(0, str(ROOT))

from omi_rules import (ClinicalContext, ECGMeasurements, OMIAssessment, OMIEngine, Sex,  # noqa: E402
                       Status)
from omi_rules.testing import make_ecg  # noqa: E402

#: statuses that mean "the rule did not fire"
NOT_FIRED = {Status.ABSENT, Status.NOT_APPLICABLE, Status.NOT_EVALUABLE}

#: default clinical context used throughout: 60-year-old man (V2-V3 STE threshold 2.0 mm)
DEFAULT_CLINICAL: dict[str, Any] = {"sex": Sex.MALE, "age": 60}


# ---- engine helpers -------------------------------------------------------------------------
def clinical(**kw: Any) -> ClinicalContext:
    """ClinicalContext with the default 60-year-old man, overridable per keyword."""
    return ClinicalContext(**{**DEFAULT_CLINICAL, **kw})


def evaluate(ecg: ECGMeasurements, *, prior: Optional[ECGMeasurements] = None,
             rules: Optional[Iterable[str]] = None, params: Optional[dict] = None,
             **clinical_kw: Any) -> OMIAssessment:
    """Run the engine (all rules unless ``rules`` given) with the default clinical context."""
    engine = OMIEngine(rules=rules, params=params)
    return engine.evaluate(ecg, clinical(**clinical_kw), prior=prior)


def finding(assessment: OMIAssessment, rule_id: str):
    f = assessment.finding(rule_id)
    if f is None:
        raise KeyError(f"rule {rule_id!r} not in assessment")
    return f


def status(assessment: OMIAssessment, rule_id: str) -> Status:
    """Status of one rule in an assessment."""
    return finding(assessment, rule_id).status


def rule_finding(rule_id: str, ecg: ECGMeasurements, *, prior: Optional[ECGMeasurements] = None,
                 params: Optional[dict] = None, **clinical_kw: Any):
    """Evaluate a single rule (its dependencies are evaluated too) and return its Finding."""
    a = evaluate(ecg, prior=prior, rules=[rule_id],
                 params={rule_id: params} if params else None, **clinical_kw)
    return finding(a, rule_id)


def rule_status(rule_id: str, ecg: ECGMeasurements, **kw: Any) -> Status:
    return rule_finding(rule_id, ecg, **kw).status


def crit(f, crit_id: str):
    """CriterionResult with the given id from a Finding."""
    return next(c for c in f.criteria if c.id == crit_id)


# ---- reusable ECG measurement builders -----------------------------------------------------
def anterior_stemi_ecg(**extra: dict) -> ECGMeasurements:
    """Anterior STEMI: STE 2-3.5 mm in V2-V4 with reciprocal inferior ST depression."""
    spec = {"V2": {"st_j": 0.30}, "V3": {"st_j": 0.35}, "V4": {"st_j": 0.20},
            "II": {"st_j": -0.10}, "III": {"st_j": -0.10}, "aVF": {"st_j": -0.10}}
    spec.update(extra)
    return make_ecg(spec)


def diffuse_std_ecg() -> ECGMeasurements:
    """Diffuse subendocardial ischaemia: horizontal STD >= 1.5 mm in 8 leads (maximal in V5-V6)
    with STE 1.5 mm in aVR; V1-V3 isoelectric so that no OMI-equivalent pattern is triggered."""
    def flat(v: float) -> dict:
        return {"st_j": v, "st_j20": v, "st_j40": v, "st_j60": v, "st_j80": v}
    spec = {ld: flat(-0.15) for ld in ("I", "II", "III", "aVL", "aVF", "V4")}
    spec.update({"V5": flat(-0.20), "V6": flat(-0.20), "aVR": {"st_j": 0.15},
                 "V1": {"st_j": 0.0}, "V2": {"st_j": 0.03}})
    return make_ecg(spec)


def lbbb_ecg(overrides: Optional[dict] = None, globals_: Optional[dict] = None) -> ECGMeasurements:
    """Measurement set meeting the AHA LBBB criteria *without* conduction overrides.

    QRS 150 ms, QS/rS in V1-V3, broad monophasic R without q in I/aVL/V5/V6 with R-peak time
    75 ms, and the expected *discordant* repolarisation: modest STE + upright T in V1-V3, STD +
    inverted T in I/aVL/V5/V6 (discordant changes all in high-voltage leads, so Barcelona and
    Sgarbossa criteria are not met).
    """
    lat = {"q_amp": 0.0, "s_amp": 0.0, "st_j": -0.10, "t_pos_amp": 0.0, "t_neg_amp": -0.25,
           "t_morphology": "inverted"}
    spec = {
        "V1": {"q_amp": 0.0, "r_amp": 0.10, "s_amp": -1.50, "st_j": 0.15, "t_pos_amp": 0.30},
        "V2": {"q_amp": 0.0, "r_amp": 0.10, "s_amp": -2.00, "st_j": 0.20, "t_pos_amp": 0.40},
        "V3": {"q_amp": 0.0, "r_amp": 0.20, "s_amp": -1.50, "st_j": 0.15, "t_pos_amp": 0.35},
        "I": {"r_amp": 1.00, **lat},
        "aVL": {"r_amp": 1.00, **lat},
        "V5": {"r_amp": 1.50, "r_peak_time_ms": 75.0, **lat},
        "V6": {"r_amp": 1.30, "r_peak_time_ms": 75.0, **lat},
    }
    for ld, s in (overrides or {}).items():
        spec[ld] = {**spec.get(ld, {}), **s}
    return make_ecg(spec, globals_={"qrs_ms": 150.0, **(globals_ or {})})


def paced_ecg(overrides: Optional[dict] = None) -> ECGMeasurements:
    """Right-ventricular paced rhythm: LBBB-like morphology with pacing flagged in the globals."""
    return lbbb_ecg(overrides, globals_={"qrs_ms": 160.0, "ventricular_paced": True})


def rbbb_ecg(overrides: Optional[dict] = None, globals_: Optional[dict] = None) -> ECGMeasurements:
    """Measurement set meeting the AHA RBBB criteria without overrides.

    QRS 140 ms, rsR' in V1 (R' 0.8 mV, R-peak time 100 ms) and V2, wide terminal S in I/V6,
    with the expected secondary ST depression / T inversion in V1-V2.
    """
    spec = {
        "V1": {"r_amp": 0.30, "s_amp": -0.40, "r_prime_amp": 0.80, "r_peak_time_ms": 100.0,
               "st_j": -0.05, "t_pos_amp": 0.0, "t_neg_amp": -0.20, "t_morphology": "inverted"},
        "V2": {"r_amp": 0.40, "s_amp": -0.80, "r_prime_amp": 0.40, "st_j": -0.03,
               "t_pos_amp": 0.0, "t_neg_amp": -0.10, "t_morphology": "inverted"},
        "I": {"s_amp": -0.30},
        "V6": {"s_amp": -0.30},
    }
    for ld, s in (overrides or {}).items():
        spec[ld] = {**spec.get(ld, {}), **s}
    return make_ecg(spec, globals_={"qrs_ms": 140.0, **(globals_ or {})})


def bifascicular_ecg(overrides: Optional[dict] = None) -> ECGMeasurements:
    """RBBB + LAFB (axis -60 deg, rS in II/III/aVF, qR in aVL) without overrides."""
    lafb = {"II": {"q_amp": 0.0, "r_amp": 0.50, "s_amp": -0.70},
            "III": {"q_amp": 0.0, "r_amp": 0.20, "s_amp": -0.90},
            "aVF": {"q_amp": 0.0, "r_amp": 0.30, "s_amp": -0.80},
            "aVL": {"q_amp": -0.10, "r_amp": 0.90, "s_amp": -0.10}}
    for ld, s in (overrides or {}).items():
        lafb[ld] = {**lafb.get(ld, {}), **s}
    return rbbb_ecg(lafb, globals_={"qrs_axis_deg": -60.0})


def lvh_ecg(overrides: Optional[dict] = None) -> ECGMeasurements:
    """LVH by Sokolow-Lyon voltage (SV1 2.0 mV + RV5 2.2 mV = 4.2 mV >= 3.5 mV)."""
    spec = {"V1": {"s_amp": -2.00}, "V5": {"r_amp": 2.20}}
    for ld, s in (overrides or {}).items():
        spec[ld] = {**spec.get(ld, {}), **s}
    return make_ecg(spec)


# ---- fixtures --------------------------------------------------------------------------------
@pytest.fixture
def normal_ecg() -> ECGMeasurements:
    return make_ecg()


@pytest.fixture
def male60() -> ClinicalContext:
    return clinical()
