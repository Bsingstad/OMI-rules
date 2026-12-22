"""Data model: per-lead and global ECG measurements, clinical context, conduction status.

Conventions (single source of truth for every rule module)
----------------------------------------------------------
* All amplitudes are in **millivolts (mV)**, measured on the representative (median)
  beat relative to the **isoelectric PR segment / PQ junction** (AHA/ACCF/HRS 2009
  recommendations, Part IV; Rautaharju et al., Circulation 2009;119:e241-e250).
  At standard calibration 1 mm = 0.1 mV - use :func:`omi_rules.rules.helpers.mm`.
* Negative deflections are stored as **negative** numbers (``q_amp``, ``s_amp``,
  ``t_neg_amp`` <= 0); positive deflections as positive numbers (``r_amp``,
  ``r_prime_amp``, ``t_pos_amp`` >= 0). A deflection that is absent is ``0.0``.
* ``None`` means "not measured / not available"; rules must treat ``None`` as
  "not evaluable", never as zero.
* ST levels are sampled at the J point (end of QRS, global multi-lead QRS offset)
  and at J+20/40/60/80 ms.
* Times are in milliseconds.
"""
from __future__ import annotations

import copy
from dataclasses import asdict, dataclass, field, fields
from enum import Enum
from typing import Any, Iterable, Optional

from .leads import STANDARD_12, normalize_lead_name


class TMorphology(str, Enum):
    UPRIGHT = "upright"
    INVERTED = "inverted"
    BIPHASIC_POS_NEG = "biphasic_pos_neg"   # initial positive, terminal negative (Wellens A)
    BIPHASIC_NEG_POS = "biphasic_neg_pos"   # initial negative, terminal positive
    FLAT = "flat"
    UNKNOWN = "unknown"


class Sex(str, Enum):
    MALE = "male"
    FEMALE = "female"


class Symptoms(str, Enum):
    ONGOING = "ongoing"        # ongoing ischaemic chest pain at the time of the ECG
    PAIN_FREE = "pain_free"    # symptoms resolved (relevant e.g. for Wellens)
    UNKNOWN = "unknown"


@dataclass
class LeadMeasurement:
    """Measurements of one lead on the representative beat (see module conventions)."""

    lead: str
    # --- QRS complex -------------------------------------------------------------
    q_amp: Optional[float] = None          # initial negative deflection (<= 0); QS complex: full depth
    r_amp: Optional[float] = None          # first positive deflection (>= 0)
    s_amp: Optional[float] = None          # negative deflection after R (<= 0)
    r_prime_amp: Optional[float] = None    # second positive deflection R' (>= 0; 0 if absent)
    s_prime_amp: Optional[float] = None    # negative deflection after R' (<= 0; 0 if absent)
    q_duration_ms: Optional[float] = None
    r_peak_time_ms: Optional[float] = None  # QRS onset -> peak of last R (intrinsicoid deflection)
    s_duration_ms: Optional[float] = None
    qrs_area: Optional[float] = None       # net signed QRS area (mV*ms)
    qrs_notched: Optional[bool] = None     # mid-QRS notching/slurring (e.g. Strauss LBBB)
    # --- J point / ST segment ------------------------------------------------------
    st_j: Optional[float] = None
    st_j20: Optional[float] = None
    st_j40: Optional[float] = None
    st_j60: Optional[float] = None
    st_j80: Optional[float] = None
    j_wave: Optional[bool] = None          # terminal QRS notch or slur (J wave)
    j_wave_amp: Optional[float] = None     # J-wave peak amplitude (mV)
    # --- T wave ----------------------------------------------------------------------
    t_pos_amp: Optional[float] = None      # most positive T value (>= 0)
    t_neg_amp: Optional[float] = None      # most negative T value (<= 0)
    t_morphology: TMorphology = TMorphology.UNKNOWN
    t_peak_time_ms: Optional[float] = None  # J point -> dominant T peak
    t_peak_to_end_ms: Optional[float] = None  # dominant T peak -> T end
    #: lowest signal between J and the (positive) T peak, relative to the J-point level (<= 0)
    t_pre_peak_dip: Optional[float] = None
    #: lowest signal between the (positive) T peak and T end, relative to the T-end level (<= 0)
    t_post_peak_dip: Optional[float] = None
    t_fwhm_ms: Optional[float] = None      # full width at half maximum of the dominant T lobe
    t_asc_desc_ratio: Optional[float] = None  # ascending / descending limb duration of dominant lobe
    t_area: Optional[float] = None         # signed ST-T area from J to T end (mV*ms)
    # --- other ------------------------------------------------------------------------
    pr_deviation: Optional[float] = None   # PR-segment level relative to TP segment (mV)
    u_amp: Optional[float] = None          # signed U-wave amplitude (mV)

    # ---- derived quantities -------------------------------------------------------------
    @property
    def qrs_positive(self) -> Optional[float]:
        """Largest positive QRS deflection (max of R, R')."""
        if self.r_amp is None and self.r_prime_amp is None:
            return None
        return max(self.r_amp or 0.0, self.r_prime_amp or 0.0)

    @property
    def qrs_negative(self) -> Optional[float]:
        """Most negative QRS deflection (min of Q, S, S'); <= 0."""
        vals = [v for v in (self.q_amp, self.s_amp, self.s_prime_amp) if v is not None]
        if not vals:
            return None
        return min(0.0, *vals)

    @property
    def qrs_peak_to_peak(self) -> Optional[float]:
        if self.qrs_positive is None or self.qrs_negative is None:
            return None
        return self.qrs_positive - self.qrs_negative

    @property
    def qrs_net(self) -> Optional[float]:
        """Largest positive + most negative deflection (sign gives dominant polarity)."""
        if self.qrs_positive is None or self.qrs_negative is None:
            return None
        return self.qrs_positive + self.qrs_negative

    @property
    def qrs_polarity(self) -> Optional[int]:
        """+1 if the QRS is predominantly positive, -1 if predominantly negative."""
        net = self.qrs_net
        if net is None:
            return None
        return 1 if net >= 0 else -1

    @property
    def t_dominant_amp(self) -> Optional[float]:
        """T amplitude of the larger lobe (signed)."""
        if self.t_pos_amp is None and self.t_neg_amp is None:
            return None
        p, n = self.t_pos_amp or 0.0, self.t_neg_amp or 0.0
        return p if abs(p) >= abs(n) else n

    @property
    def st_slope(self) -> Optional[float]:
        """ST slope between J and J+80 ms in mV/s (positive = upsloping)."""
        if self.st_j is None or self.st_j80 is None:
            return None
        return (self.st_j80 - self.st_j) / 0.080

    def get(self, attr: str) -> Any:
        return getattr(self, attr)


@dataclass
class GlobalMeasurement:
    heart_rate_bpm: Optional[float] = None
    rr_ms: Optional[float] = None
    rr_irregular: Optional[bool] = None
    pr_ms: Optional[float] = None
    qrs_ms: Optional[float] = None
    qt_ms: Optional[float] = None
    qtc_bazett_ms: Optional[float] = None
    qtc_fridericia_ms: Optional[float] = None
    qrs_axis_deg: Optional[float] = None
    t_axis_deg: Optional[float] = None
    p_wave_present: Optional[bool] = None
    ventricular_paced: Optional[bool] = None
    n_beats: Optional[int] = None
    signal_quality: Optional[float] = None   # 0 (unusable) .. 1 (clean)


@dataclass
class ECGMeasurements:
    """A full set of measurements for one ECG."""

    leads: dict[str, LeadMeasurement] = field(default_factory=dict)
    globals: GlobalMeasurement = field(default_factory=GlobalMeasurement)
    record_id: str = ""
    quality_notes: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        normalized: dict[str, LeadMeasurement] = {}
        for name, lm in self.leads.items():
            canon = normalize_lead_name(name)
            lm.lead = canon
            normalized[canon] = lm
        self.leads = normalized

    def __getitem__(self, lead: str) -> Optional[LeadMeasurement]:
        return self.leads.get(lead)

    def __contains__(self, lead: str) -> bool:
        return lead in self.leads

    def lead(self, lead: str) -> Optional[LeadMeasurement]:
        return self.leads.get(lead)

    def value(self, lead: str, attr: str) -> Any:
        """Attribute of a lead, or None if the lead is missing."""
        lm = self.leads.get(lead)
        return None if lm is None else getattr(lm, attr)

    def values(self, leads: Iterable[str], attr: str) -> dict[str, Any]:
        """{lead: value} for leads that exist and whose value is not None."""
        out = {}
        for ld in leads:
            v = self.value(ld, attr)
            if v is not None:
                out[ld] = v
        return out

    @property
    def available_leads(self) -> list[str]:
        return list(self.leads)

    @property
    def n_standard_leads(self) -> int:
        return sum(1 for ld in STANDARD_12 if ld in self.leads)

    def copy(self) -> "ECGMeasurements":
        return copy.deepcopy(self)

    def to_dict(self) -> dict:
        return {
            "record_id": self.record_id,
            "globals": asdict(self.globals),
            "leads": {k: _lead_to_dict(v) for k, v in self.leads.items()},
            "quality_notes": list(self.quality_notes),
        }

    @classmethod
    def from_dict(cls, d: dict) -> "ECGMeasurements":
        leads = {}
        for name, ld in d.get("leads", {}).items():
            ld = dict(ld)
            ld.setdefault("lead", name)
            if "t_morphology" in ld and ld["t_morphology"] is not None:
                ld["t_morphology"] = TMorphology(ld["t_morphology"])
            known = {f.name for f in fields(LeadMeasurement)}
            leads[name] = LeadMeasurement(**{k: v for k, v in ld.items() if k in known})
        g_known = {f.name for f in fields(GlobalMeasurement)}
        g = GlobalMeasurement(**{k: v for k, v in d.get("globals", {}).items() if k in g_known})
        return cls(leads=leads, globals=g, record_id=d.get("record_id", ""),
                   quality_notes=list(d.get("quality_notes", [])))


def _lead_to_dict(lm: LeadMeasurement) -> dict:
    d = asdict(lm)
    d["t_morphology"] = lm.t_morphology.value
    return d


@dataclass
class ClinicalContext:
    """Optional clinical information that modifies thresholds or rule applicability."""

    sex: Optional[Sex] = None
    age: Optional[float] = None
    symptoms: Symptoms = Symptoms.UNKNOWN
    #: Override automatically derived conduction flags, e.g. {"ventricular_paced": True}.
    conduction_overrides: dict[str, bool] = field(default_factory=dict)


@dataclass
class ConductionStatus:
    """Conduction / voltage context derived from measurements (see omi_rules.conduction)."""

    qrs_ms: Optional[float] = None
    qrs_axis_deg: Optional[float] = None
    wide_qrs: Optional[bool] = None
    lbbb: Optional[bool] = None
    rbbb: Optional[bool] = None
    incomplete_rbbb: Optional[bool] = None
    lafb: Optional[bool] = None
    lpfb: Optional[bool] = None
    ivcd: Optional[bool] = None
    ventricular_paced: Optional[bool] = None
    lvh: Optional[bool] = None
    lvh_sokolow_lyon: Optional[bool] = None
    lvh_cornell: Optional[bool] = None
    reasons: dict[str, list[str]] = field(default_factory=dict)

    @property
    def bifascicular(self) -> Optional[bool]:
        if self.rbbb is None:
            return None
        return bool(self.rbbb and (self.lafb or self.lpfb))

    @property
    def abnormal_depolarization(self) -> bool:
        """True if LBBB, ventricular pacing or nonspecific wide-QRS IVCD confound ST analysis."""
        return bool(self.lbbb or self.ventricular_paced)

    def to_dict(self) -> dict:
        d = asdict(self)
        d["bifascicular"] = self.bifascicular
        return d
