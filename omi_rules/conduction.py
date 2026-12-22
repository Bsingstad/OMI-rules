"""Conduction / voltage context derived from measurements.

Criteria (adults) from the AHA/ACCF/HRS Recommendations for the Standardization and
Interpretation of the Electrocardiogram:
  * Part III - intraventricular conduction disturbances. Surawicz B, Childers R, Deal BJ,
    Gettes LS. Circulation 2009;119:e235-e240. doi:10.1161/CIRCULATIONAHA.108.191095
  * Part V - ECG changes associated with cardiac chamber hypertrophy. Hancock EW, et al.
    Circulation 2009;119:e251-e261. doi:10.1161/CIRCULATIONAHA.108.191097
  * Strict LBBB: Strauss DG, Selvester RH, Wagner GS. Am J Cardiol 2011;107:927-934.
    doi:10.1016/j.amjcard.2010.11.010
  * Sokolow M, Lyon TP. Am Heart J 1949;37:161-186; Casale PN et al. (Cornell voltage)
    Circulation 1987;75:565-572.

Operationalisation from median-beat measurements is necessarily approximate (e.g. "broad
notched/slurred R" -> predominantly positive QRS with prolonged R-peak time); every flag
carries the reasons it was set, and every flag can be overridden through
``ClinicalContext.conduction_overrides``.
"""
from __future__ import annotations

import math
from typing import Optional

from .models import ClinicalContext, ConductionStatus, ECGMeasurements, Sex

DEFAULTS = {
    "complete_bbb_qrs_ms": 120.0,
    "incomplete_rbbb_qrs_ms": 110.0,
    "ivcd_qrs_ms": 110.0,
    "lbbb_v56_r_peak_time_ms": 60.0,
    "rbbb_v1_r_peak_time_ms": 50.0,
    "lafb_axis_range": (-90.0, -45.0),
    "lpfb_axis_range": (90.0, 180.0),
    "lafb_avl_r_peak_time_ms": 45.0,
    "min_wave_mv": 0.05,            # smallest deflection regarded as a wave (0.5 mm)
    "sokolow_lyon_mv": 3.5,
    "cornell_male_mv": 2.8,
    "cornell_female_mv": 2.0,
}


def qrs_axis_from_leads(ecg: ECGMeasurements) -> Optional[float]:
    """Frontal QRS axis (deg) from net QRS area (preferred) or net amplitude of I and aVF."""
    i, avf = ecg.lead("I"), ecg.lead("aVF")
    if i is None or avf is None:
        return None
    x = i.qrs_area if i.qrs_area is not None else i.qrs_net
    y = avf.qrs_area if avf.qrs_area is not None else avf.qrs_net
    if x is None or y is None or (x == 0 and y == 0):
        return None
    return math.degrees(math.atan2(y, x))


def _in_range(v: Optional[float], lo: float, hi: float) -> Optional[bool]:
    return None if v is None else lo <= v <= hi


def classify_conduction(ecg: ECGMeasurements, clinical: Optional[ClinicalContext] = None,
                        **param_overrides) -> ConductionStatus:
    p = {**DEFAULTS, **param_overrides}
    clinical = clinical or ClinicalContext()
    g = ecg.globals
    w = p["min_wave_mv"]
    cs = ConductionStatus(qrs_ms=g.qrs_ms)
    reasons: dict[str, list[str]] = {}
    cs.qrs_axis_deg = g.qrs_axis_deg if g.qrs_axis_deg is not None else qrs_axis_from_leads(ecg)
    qrs = g.qrs_ms
    cs.wide_qrs = None if qrs is None else qrs >= p["complete_bbb_qrs_ms"]

    v1, v2, v5, v6 = (ecg.lead(x) for x in ("V1", "V2", "V5", "V6"))
    i_, avl = ecg.lead("I"), ecg.lead("aVL")

    # ---------------- RBBB -------------------------------------------------------------
    def rsr_prime(lm) -> Optional[bool]:
        if lm is None or lm.r_prime_amp is None:
            return None
        return lm.r_prime_amp >= w

    def late_dominant_r_v1(lm) -> Optional[bool]:
        if lm is None or lm.qrs_polarity is None:
            return None
        rpt = lm.r_peak_time_ms
        return lm.qrs_polarity > 0 and (rpt is None or rpt > p["rbbb_v1_r_peak_time_ms"])

    def terminal_s(lm) -> Optional[bool]:
        if lm is None or lm.s_amp is None:
            return None
        return lm.s_amp <= -w

    right_morph = any(x for x in (rsr_prime(v1), rsr_prime(v2), late_dominant_r_v1(v1)))
    lateral_s = any(x for x in (terminal_s(i_), terminal_s(v6)))
    if qrs is not None:
        if qrs >= p["complete_bbb_qrs_ms"] and right_morph and lateral_s:
            cs.rbbb = True
            reasons["rbbb"] = [f"QRS {qrs:.0f} ms >= {p['complete_bbb_qrs_ms']:.0f}",
                               "rsR'/late dominant R in V1-V2", "terminal S in I/V6"]
        else:
            cs.rbbb = False
        cs.incomplete_rbbb = bool(p["incomplete_rbbb_qrs_ms"] <= qrs < p["complete_bbb_qrs_ms"]
                                  and right_morph and lateral_s)

    # ---------------- LBBB -------------------------------------------------------------
    if qrs is not None:
        v1_neg = v1 is not None and v1.qrs_polarity is not None and v1.qrs_polarity < 0
        lat_pos = [lm for lm in (i_, v5, v6) if lm is not None and lm.qrs_polarity is not None]
        lat_pos_ok = len(lat_pos) >= 2 and all(lm.qrs_polarity > 0 for lm in lat_pos)
        no_lat_q = all((lm.q_amp is None) or lm.q_amp > -w for lm in (i_, v5, v6) if lm is not None)
        rpt = [lm.r_peak_time_ms for lm in (v5, v6) if lm is not None and lm.r_peak_time_ms is not None]
        rpt_ok = (not rpt) or max(rpt) > p["lbbb_v56_r_peak_time_ms"]
        no_rsr = not right_morph
        if qrs >= p["complete_bbb_qrs_ms"] and v1_neg and lat_pos_ok and no_lat_q and rpt_ok and no_rsr:
            cs.lbbb = True
            reasons["lbbb"] = [f"QRS {qrs:.0f} ms", "V1 predominantly negative (QS/rS)",
                               "I/V5/V6 predominantly positive without q",
                               "R-peak time V5-V6 > 60 ms" if rpt else "R-peak time unavailable"]
        else:
            cs.lbbb = False

    # ---------------- fascicular blocks -----------------------------------------------
    ax = cs.qrs_axis_deg
    inf_leads = [ecg.lead(x) for x in ("II", "III", "aVF")]
    rs_inferior = all(lm is not None and lm.qrs_polarity is not None and lm.qrs_polarity < 0
                      for lm in inf_leads[1:])  # III and aVF negative (II often too)
    qr_avl = (avl is not None and avl.q_amp is not None and avl.q_amp <= -w * 0.5
              and avl.qrs_polarity is not None and avl.qrs_polarity > 0)
    lafb_axis = _in_range(ax, *p["lafb_axis_range"])
    if lafb_axis is not None:
        cs.lafb = bool(lafb_axis and rs_inferior and (qr_avl or avl is None or avl.q_amp is None)
                       and not cs.lbbb)
        if cs.lafb:
            reasons["lafb"] = [f"QRS axis {ax:.0f} deg in [-90, -45]", "rS in III/aVF", "qR in aVL"]
    lpfb_axis = _in_range(ax, *p["lpfb_axis_range"])
    if lpfb_axis is not None:
        rs_lat = all(lm is not None and lm.qrs_polarity is not None and lm.qrs_polarity < 0
                     for lm in (i_, avl))
        iii, avf = ecg.lead("III"), ecg.lead("aVF")
        qr_inf = all(lm is not None and lm.qrs_polarity is not None and lm.qrs_polarity > 0
                     for lm in (iii, avf))
        cs.lpfb = bool(lpfb_axis and rs_lat and qr_inf and not cs.lbbb)
        if cs.lpfb:
            reasons["lpfb"] = [f"QRS axis {ax:.0f} deg in [90, 180]", "rS in I/aVL", "qR in III/aVF",
                               "exclude RVH/lateral MI clinically"]

    # ---------------- nonspecific IVCD ------------------------------------------------
    if qrs is not None:
        cs.ivcd = bool(qrs > p["ivcd_qrs_ms"] and not cs.lbbb and not cs.rbbb)

    # ---------------- LVH voltage -------------------------------------------------------
    sv1 = abs(v1.s_amp) if v1 is not None and v1.s_amp is not None else None
    rv56 = max([lm.qrs_positive for lm in (v5, v6) if lm is not None and lm.qrs_positive is not None],
               default=None)
    if sv1 is not None and rv56 is not None:
        cs.lvh_sokolow_lyon = (sv1 + rv56) >= p["sokolow_lyon_mv"]
    v3 = ecg.lead("V3")
    if avl is not None and v3 is not None and avl.r_amp is not None and v3.s_amp is not None:
        thr = p["cornell_female_mv"] if clinical.sex == Sex.FEMALE else p["cornell_male_mv"]
        cs.lvh_cornell = (avl.r_amp + abs(v3.s_amp)) > thr
    if cs.lvh_sokolow_lyon is not None or cs.lvh_cornell is not None:
        cs.lvh = bool(cs.lvh_sokolow_lyon or cs.lvh_cornell)
        if cs.lvh:
            reasons["lvh"] = [x for x, ok in (("Sokolow-Lyon SV1+RV5/6 >= 3.5 mV", cs.lvh_sokolow_lyon),
                                              ("Cornell RaVL+SV3 above sex threshold", cs.lvh_cornell)) if ok]

    # ---------------- pacing -----------------------------------------------------------------
    cs.ventricular_paced = g.ventricular_paced
    if cs.ventricular_paced:
        reasons["ventricular_paced"] = ["pacing detected/declared"]
        # a paced QRS is not a native BBB
        cs.lbbb, cs.rbbb = False, False

    # ---------------- overrides -----------------------------------------------------------
    for k, v in clinical.conduction_overrides.items():
        if not hasattr(cs, k) or k in ("reasons",):
            raise KeyError(f"Unknown conduction flag override: {k!r}")
        setattr(cs, k, v)
        reasons.setdefault(k, []).append("set by clinical override")
    cs.reasons = reasons
    return cs
