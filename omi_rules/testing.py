"""Builders for synthetic *measurement* sets (unit tests, examples, documentation).

``make_ecg()`` returns a plausible normal adult 12-lead ECG (sinus 70/min, QRS 90 ms, axis
~+50 deg, normal R-wave progression, upright T except aVR). Pass per-lead overrides to build a
pattern, e.g.::

    ecg = make_ecg({"V2": {"st_j": 0.30, "st_j60": 0.35}, "V3": {"st_j": 0.30}})

Values are in mV / ms (see omi_rules.models). These numbers are illustrative, not
population reference values.
"""
from __future__ import annotations

import copy
from typing import Any, Iterable, Optional

from .models import ECGMeasurements, GlobalMeasurement, LeadMeasurement, TMorphology

# lead: (q, r, s, r', st_j, t_pos, t_neg, r_peak_time)
_NORMAL = {
    "I":   (-0.05, 0.80, -0.10, 0.0, 0.02, 0.25, 0.0, 35),
    "II":  (-0.05, 1.20, -0.15, 0.0, 0.03, 0.30, 0.0, 35),
    "III": (-0.03, 0.50, -0.20, 0.0, 0.00, 0.10, 0.0, 30),
    "aVR": (0.00, 0.10, -0.90, 0.0, -0.02, 0.0, -0.25, 15),
    "aVL": (-0.05, 0.40, -0.20, 0.0, 0.01, 0.10, 0.0, 30),
    "aVF": (-0.04, 0.80, -0.15, 0.0, 0.02, 0.20, 0.0, 33),
    "V1":  (0.00, 0.25, -1.00, 0.0, 0.05, 0.10, 0.0, 20),
    "V2":  (0.00, 0.50, -1.50, 0.0, 0.10, 0.50, 0.0, 25),
    "V3":  (0.00, 0.80, -1.00, 0.0, 0.08, 0.50, 0.0, 30),
    "V4":  (0.00, 1.40, -0.60, 0.0, 0.05, 0.45, 0.0, 35),
    "V5":  (-0.08, 1.60, -0.30, 0.0, 0.03, 0.35, 0.0, 38),
    "V6":  (-0.06, 1.20, -0.15, 0.0, 0.02, 0.25, 0.0, 38),
}


def normal_lead(lead: str) -> LeadMeasurement:
    q, r, s, rp, st, tp, tn, rpt = _NORMAL[lead]
    upright = tp >= abs(tn)
    return LeadMeasurement(
        lead=lead, q_amp=q, r_amp=r, s_amp=s, r_prime_amp=rp, s_prime_amp=0.0,
        q_duration_ms=20.0 if q < 0 else 0.0, r_peak_time_ms=float(rpt), s_duration_ms=30.0,
        qrs_area=(r + q + s) * 30.0, qrs_notched=False,
        st_j=st, st_j20=st + 0.01, st_j40=st + 0.02, st_j60=st + 0.03, st_j80=st + 0.05,
        j_wave=False, j_wave_amp=0.0,
        t_pos_amp=tp, t_neg_amp=tn,
        t_morphology=TMorphology.UPRIGHT if upright else TMorphology.INVERTED,
        t_peak_time_ms=200.0, t_peak_to_end_ms=100.0, t_pre_peak_dip=0.0, t_post_peak_dip=0.0,
        t_fwhm_ms=110.0, t_asc_desc_ratio=2.0,
        t_area=(tp if upright else tn) * 130.0,
        pr_deviation=0.0, u_amp=0.0,
    )


def normal_globals(**overrides: Any) -> GlobalMeasurement:
    g = GlobalMeasurement(heart_rate_bpm=70.0, rr_ms=857.0, rr_irregular=False, pr_ms=160.0,
                          qrs_ms=90.0, qt_ms=380.0, qtc_bazett_ms=410.0, qtc_fridericia_ms=400.0,
                          qrs_axis_deg=50.0, t_axis_deg=45.0, p_wave_present=True,
                          ventricular_paced=False, n_beats=11, signal_quality=1.0)
    for k, v in overrides.items():
        if not hasattr(g, k):
            raise KeyError(k)
        setattr(g, k, v)
    return g


def make_ecg(overrides: Optional[dict[str, dict[str, Any]]] = None,
             globals_: Optional[dict[str, Any]] = None, drop: Iterable[str] = (),
             extra_leads: Optional[dict[str, dict[str, Any]]] = None,
             record_id: str = "synthetic") -> ECGMeasurements:
    """Normal 12-lead measurement set with per-lead overrides.

    ``extra_leads`` adds non-standard leads (V7-V9, V3R/V4R) built from the V6/V1
    template respectively and then overridden.
    """
    leads = {ld: normal_lead(ld) for ld in _NORMAL if ld not in set(drop)}
    for ld, spec in (extra_leads or {}).items():
        base = normal_lead("V6" if ld.startswith("V") and not ld.endswith("R") else "V1")
        base.lead = ld
        leads[ld] = base
        _apply(base, spec)
    for ld, spec in (overrides or {}).items():
        if ld not in leads:
            raise KeyError(f"lead {ld} not in ECG (use extra_leads for V7-V9/V3R/V4R)")
        _apply(leads[ld], spec)
    return ECGMeasurements(leads=leads, globals=normal_globals(**(globals_ or {})),
                           record_id=record_id)


def _apply(lm: LeadMeasurement, spec: dict[str, Any]) -> None:
    spec = dict(spec)
    # convenience: shifting st_j shifts the whole ST segment unless points given explicitly
    if "st_j" in spec:
        delta = spec["st_j"] - (lm.st_j or 0.0)
        for k in ("st_j20", "st_j40", "st_j60", "st_j80"):
            if k not in spec and getattr(lm, k) is not None:
                setattr(lm, k, getattr(lm, k) + delta)
    if "t_morphology" in spec and isinstance(spec["t_morphology"], str):
        spec["t_morphology"] = TMorphology(spec["t_morphology"])
    for k, v in spec.items():
        if not hasattr(lm, k) or k in ("qrs_positive", "qrs_negative"):
            raise KeyError(f"unknown LeadMeasurement field {k!r}")
        setattr(lm, k, v)


def scale_copy(ecg: ECGMeasurements) -> ECGMeasurements:
    return copy.deepcopy(ecg)
