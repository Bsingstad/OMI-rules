"""omi_rules - transparent, literature-based rule engine for OMI patterns on the 12-lead ECG.

Research use only; not a medical device.

Quick start::

    from omi_rules import OMIEngine, ClinicalContext, Sex
    from omi_rules.testing import make_ecg

    ecg = make_ecg({"V2": {"st_j": 0.3}, "V3": {"st_j": 0.3}})
    print(OMIEngine().evaluate(ecg, ClinicalContext(sex=Sex.MALE, age=60)).to_text())

From a signal (numpy array, shape (n_samples, n_leads), mV)::

    from omi_rules.signal import measure_ecg
    ecg = measure_ecg(signal, fs=500, lead_names=[...])
"""
from .engine import Classification, OMIAssessment, OMIEngine, evaluate
from .models import (ClinicalContext, ConductionStatus, ECGMeasurements, GlobalMeasurement,
                     LeadMeasurement, Sex, Symptoms, TMorphology)
from .rules import Category, EvidenceLevel, Finding, Status

__version__ = "0.1.0"

__all__ = ["Category", "Classification", "ClinicalContext", "ConductionStatus", "ECGMeasurements",
           "EvidenceLevel", "Finding", "GlobalMeasurement", "LeadMeasurement", "OMIAssessment",
           "OMIEngine", "Sex", "Status", "Symptoms", "TMorphology", "evaluate", "__version__"]
