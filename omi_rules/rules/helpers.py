"""Shared clinical helpers used by rule modules.

ESC / 4th-UDMI ST-elevation thresholds
--------------------------------------
New J-point ST elevation in >= 2 contiguous leads of
  * V2-V3: >= 2.5 mm in men < 40 y, >= 2.0 mm in men >= 40 y, >= 1.5 mm in women;
  * all other standard leads: >= 1 mm;
  * posterior V7-V9: >= 0.5 mm (>= 1 mm in men < 40 y);
  * right-sided V3R/V4R: >= 0.5 mm (>= 1 mm in men < 30 y)
(Thygesen K et al. Fourth Universal Definition of Myocardial Infarction (2018).
Eur Heart J 2019;40:237-269, Table 6; Byrne RA et al. 2023 ESC Guidelines for the
management of acute coronary syndromes. Eur Heart J 2023;44:3720-3826, section 5.1.2.)
"""
from __future__ import annotations

from typing import Callable, Iterable, Optional

from ..leads import POSTERIOR, RIGHT_SIDED, contiguous_pairs, leads_in_contiguous_pairs
from ..models import ECGMeasurements, LeadMeasurement, Sex

MV_PER_MM = 0.1

ST_POINTS = {"j": "st_j", "j20": "st_j20", "j40": "st_j40", "j60": "st_j60", "j80": "st_j80"}


def mm(x_mm: float) -> float:
    """Millimetres (at 10 mm/mV) -> millivolts."""
    return round(x_mm * MV_PER_MM, 12)


def to_mm(x_mv: Optional[float]) -> Optional[float]:
    return None if x_mv is None else x_mv / MV_PER_MM


def fmt_mm(x_mv: Optional[float]) -> str:
    return "n/a" if x_mv is None else f"{x_mv / MV_PER_MM:.1f} mm"


def st_at(lm: Optional[LeadMeasurement], point: str = "j") -> Optional[float]:
    """ST level (mV) of a lead at 'j', 'j20', 'j40', 'j60' or 'j80'."""
    if lm is None:
        return None
    return getattr(lm, ST_POINTS[point])


def esc_ste_threshold_mv(lead: str, sex: Optional[Sex], age: Optional[float],
                         unknown_sex_policy: str = "male_ge40") -> float:
    """ESC/4th-UDMI J-point ST-elevation threshold (mV) for ``lead``.

    ``unknown_sex_policy`` decides the V2-V3 threshold when sex is unknown:
    "male_ge40" (2.0 mm, default), "female" (1.5 mm, most sensitive) or
    "male_lt40" (2.5 mm, most specific). Unknown age in men -> >= 40 y assumed.
    """
    if lead in ("V2", "V3"):
        if sex is None:
            return {"male_ge40": mm(2.0), "female": mm(1.5), "male_lt40": mm(2.5)}[unknown_sex_policy]
        if sex == Sex.FEMALE:
            return mm(1.5)
        return mm(2.5) if (age is not None and age < 40) else mm(2.0)
    if lead in POSTERIOR:
        return mm(1.0) if (sex == Sex.MALE and age is not None and age < 40) else mm(0.5)
    if lead in RIGHT_SIDED:
        return mm(1.0) if (sex == Sex.MALE and age is not None and age < 30) else mm(0.5)
    return mm(1.0)


def leads_meeting(ecg: ECGMeasurements, leads: Iterable[str],
                  predicate: Callable[[LeadMeasurement], Optional[bool]]) -> list[str]:
    """Leads (present in ``ecg``) for which ``predicate`` is truthy. ``None`` counts as not met."""
    out = []
    for ld in leads:
        lm = ecg.lead(ld)
        if lm is None:
            continue
        try:
            ok = predicate(lm)
        except TypeError:       # comparisons with None
            ok = None
        if ok:
            out.append(ld)
    return out


def ste_leads(ecg: ECGMeasurements, leads: Iterable[str], threshold_mv: float,
              point: str = "j") -> list[str]:
    """Leads with ST elevation >= threshold at ``point``."""
    return leads_meeting(ecg, leads, lambda lm: (v := st_at(lm, point)) is not None and v >= threshold_mv)


def std_leads(ecg: ECGMeasurements, leads: Iterable[str], threshold_mv: float,
              point: str = "j") -> list[str]:
    """Leads with ST depression of at least ``threshold_mv`` (i.e. ST <= -threshold)."""
    return leads_meeting(ecg, leads, lambda lm: (v := st_at(lm, point)) is not None and v <= -threshold_mv)


def esc_ste_leads(ecg: ECGMeasurements, leads: Iterable[str], sex: Optional[Sex],
                  age: Optional[float], unknown_sex_policy: str = "male_ge40",
                  scale: float = 1.0) -> list[str]:
    """Leads meeting the lead-specific ESC STE threshold (optionally scaled, e.g. 0.5)."""
    out = []
    for ld in leads:
        v = st_at(ecg.lead(ld), "j")
        thr = round(scale * esc_ste_threshold_mv(ld, sex, age, unknown_sex_policy), 12)
        if v is not None and v >= thr:
            out.append(ld)
    return out


def contiguous_subset(leads: Iterable[str]) -> list[str]:
    """Leads that are part of at least one contiguous pair."""
    return leads_in_contiguous_pairs(leads)


def missing(ecg: ECGMeasurements, leads: Iterable[str], attrs: Iterable[str]) -> list[str]:
    """List of 'lead.attr' entries that are unavailable (lead missing or value None)."""
    out = []
    attrs = list(attrs)
    for ld in leads:
        lm = ecg.lead(ld)
        for a in attrs:
            if lm is None or getattr(lm, a) is None:
                out.append(f"{ld}.{a}")
    return out


def max_by(ecg: ECGMeasurements, leads: Iterable[str],
           key: Callable[[LeadMeasurement], Optional[float]]) -> tuple[Optional[str], Optional[float]]:
    """(lead, value) maximizing ``key`` among available leads (None values skipped)."""
    best_ld, best_v = None, None
    for ld in leads:
        lm = ecg.lead(ld)
        if lm is None:
            continue
        v = key(lm)
        if v is None:
            continue
        if best_v is None or v > best_v:
            best_ld, best_v = ld, v
    return best_ld, best_v


def min_by(ecg: ECGMeasurements, leads: Iterable[str],
           key: Callable[[LeadMeasurement], Optional[float]]) -> tuple[Optional[str], Optional[float]]:
    ld, v = max_by(ecg, leads, lambda lm: None if (k := key(lm)) is None else -k)
    return ld, (None if v is None else -v)


def r_s_ratio(lm: LeadMeasurement) -> Optional[float]:
    """R/S amplitude ratio (largest R or R' over |S|); inf if no S wave."""
    if lm.qrs_positive is None or lm.s_amp is None:
        return None
    s = abs(lm.s_amp)
    return float("inf") if s == 0 else lm.qrs_positive / s


def has_any_contiguous(leads: Iterable[str]) -> bool:
    return bool(contiguous_pairs(leads))


# ---- conduction confounders -----------------------------------------------------------------
def depolarization_confounders(conduction, *, rbbb: bool = True, lvh: bool = False,
                               wide_qrs: bool = True, lafb: bool = False) -> list[str]:
    """Names of conduction abnormalities that invalidate a narrow-QRS ST/T rule.

    LBBB and ventricular pacing are always included; RBBB, nonspecific wide QRS, LVH and
    LAFB only if requested.
    """
    out = []
    if conduction.lbbb:
        out.append("LBBB")
    if conduction.ventricular_paced:
        out.append("ventricular paced rhythm")
    if rbbb and conduction.rbbb:
        out.append("RBBB")
    if wide_qrs and conduction.wide_qrs and not (conduction.lbbb or conduction.rbbb
                                                 or conduction.ventricular_paced):
        out.append("wide QRS (IVCD)")
    if lvh and conduction.lvh:
        out.append("LVH voltage")
    if lafb and conduction.lafb:
        out.append("LAFB")
    return out


# ---- territories ----------------------------------------------------------------------------
INFERIOR = ("II", "III", "aVF")
HIGH_LATERAL = ("I", "aVL")
LOW_LATERAL = ("V5", "V6")
ANTERIOR = ("V1", "V2", "V3", "V4")
LATERAL = ("I", "aVL", "V5", "V6")


def territory_from_leads(leads: Iterable[str]) -> Optional[str]:
    """Rough culprit territory description from a set of ST-elevation leads."""
    s = set(leads)
    parts = []
    if s & set(ANTERIOR):
        parts.append("anterior (LAD)")
    if s & set(INFERIOR):
        parts.append("inferior (RCA/LCx)")
    if s & set(LATERAL):
        parts.append("lateral (LCx/diagonal)")
    if s & {"V7", "V8", "V9"}:
        parts.append("posterior (LCx/RCA)")
    if s & {"V3R", "V4R", "V5R", "V6R"}:
        parts.append("right ventricle (proximal RCA)")
    return " + ".join(parts) if parts else None


def concordant(lm: LeadMeasurement, st: Optional[float]) -> Optional[bool]:
    """True if ST deviation has the same direction as the dominant QRS deflection."""
    pol = lm.qrs_polarity
    if pol is None or st is None or st == 0:
        return None
    return (st > 0) == (pol > 0)
