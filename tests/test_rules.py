"""Per-rule tests for every registered rule.

For each rule: (a) it must not fire on the normal ``make_ecg()`` (60-year-old man); (b) a
measurement set built from the rule's documented criteria must make it fire; plus near-miss /
exclusion tests where meaningful. Expected values come from each rule's ``description`` and the
cited literature, not from re-running the code.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Optional

import pytest

from conftest import (NOT_FIRED, anterior_stemi_ecg, bifascicular_ecg, crit, diffuse_std_ecg,
                      evaluate, finding, lbbb_ecg, lvh_ecg, paced_ecg, rbbb_ecg, rule_finding,
                      rule_status, status)
from omi_rules import ECGMeasurements, Sex, Status, Symptoms
from omi_rules.conduction import classify_conduction, qrs_axis_from_leads
from omi_rules.models import ClinicalContext
from omi_rules.rules import Category, EvidenceLevel, Rule, load_all_rules, register
from omi_rules.testing import make_ecg

PRESENT, BORDERLINE, ABSENT = Status.PRESENT, Status.BORDERLINE, Status.ABSENT
NA, NE = Status.NOT_APPLICABLE, Status.NOT_EVALUABLE

ALL_RULES = sorted(load_all_rules())


# =============================================================================================
# helpers for building patterns
# =============================================================================================
def flat_st(v: float) -> dict:
    """Horizontal ST segment at level v (J..J+80 ms)."""
    return {"st_j": v, "st_j20": v, "st_j40": v, "st_j60": v, "st_j80": v}


def inferior_ste(ii=0.15, iii=0.20, avf=0.15, **extra) -> dict:
    spec = {"II": {"st_j": ii}, "III": {"st_j": iii}, "aVF": {"st_j": avf}}
    spec.update(extra)
    return spec


def hatw_leads(*leads, area=150.0, t=1.1, ttp=150.0, pte=120.0) -> dict:
    """Broad, bulky, symmetric T waves (large J->T-end area relative to the QRS)."""
    return {ld: {"t_pos_amp": t, "t_area": area, "t_peak_time_ms": ttp, "t_peak_to_end_ms": pte}
            for ld in leads}


def subtle_lad_ecg(qtc: float = 450.0, **extra) -> ECGMeasurements:
    """Subtle anterior STE for the LAD formulas.

    QRS V2 = R 0.3 + |S| 0.7 = 10 mm; R V4 = 8 mm; V3 ST 2 mm at J and 3 mm at J+60 ms.
    No exclusion features (no STE >= 5 mm, no reciprocal/precordial STD, no TWI, no Q, S waves
    present in V2-V3)."""
    spec = {"V2": {"r_amp": 0.30, "s_amp": -0.70}, "V3": {"st_j": 0.20, "st_j60": 0.30},
            "V4": {"r_amp": 0.80}}
    spec.update(extra)
    return make_ecg(spec, globals_={"qtc_bazett_ms": qtc})


def lad4_by_hand(qtc_ms, qrsv2_mm, rv4_mm, ste60v3_mm) -> float:
    """Driver 2017 four-variable formula."""
    return 0.052 * qtc_ms - 0.151 * qrsv2_mm - 0.268 * rv4_mm + 1.062 * ste60v3_mm


def lad3_by_hand(qtc_ms, rv4_mm, ste60v3_mm) -> float:
    """Smith 2012 three-variable formula."""
    return 1.196 * ste60v3_mm + 0.059 * qtc_ms - 0.326 * rv4_mm


V14 = ("V1", "V2", "V3", "V4")
QS = {"q_amp": -1.0, "r_amp": 0.0, "s_amp": 0.0, "q_duration_ms": 40.0}
INVERTED_T = {"t_pos_amp": 0.0, "t_morphology": "inverted"}
UPRIGHT_T = {"t_neg_amp": 0.0, "t_morphology": "upright"}


# =============================================================================================
# positive cases: one or more per rule
# =============================================================================================
@dataclass
class Case:
    rule: str
    name: str
    ecg: Callable[[], ECGMeasurements]
    expected: Status = PRESENT
    clinical: dict = field(default_factory=dict)
    prior: Optional[Callable[[], ECGMeasurements]] = None


POSITIVE_CASES = [
    # ---- stemi.py --------------------------------------------------------------------------
    # anterior STEMI: STE 2-3.5 mm V2-V4 (>= 2 mm in V2-V3 for a man >= 40 y) + inferior STD
    Case("stemi_esc", "anterior", anterior_stemi_ecg),
    # inferior STEMI: STE 1.5-2 mm in II/III/aVF with reciprocal STD in aVL
    Case("stemi_esc", "inferior", lambda: make_ecg(inferior_ste(aVL={"st_j": -0.10}))),
    # posterior STEMI: STE 0.8-1 mm in V7-V9 (threshold 0.5 mm) with STD in V1-V2
    Case("posterior_leads_ste", "v7_v9", lambda: make_ecg(
        {"V1": {"st_j": -0.10}, "V2": {"st_j": -0.15}},
        extra_leads={"V7": {"st_j": 0.08}, "V8": {"st_j": 0.10}, "V9": {"st_j": 0.08}})),
    # RV infarction: inferior STEMI with STE 1.2 mm in V4R
    Case("right_ventricular_ste", "v4r", lambda: make_ecg(
        inferior_ste(), extra_leads={"V4R": {"st_j": 0.12}})),
    # subtle inferior STE 0.7-0.8 mm (below ESC 1 mm) with reciprocal STD 0.7 mm in aVL
    Case("subtle_ste_reciprocal", "inferior", lambda: make_ecg(
        inferior_ste(0.07, 0.08, 0.07, aVL={"st_j": -0.07}))),
    # horizontal STD 1 mm in V4-V6 (lateral subendocardial ischaemia)
    Case("ischemic_std_twi", "std", lambda: make_ecg({ld: flat_st(-0.10) for ld in ("V4", "V5", "V6")})),
    # TWI 2 mm in V5-V6 with prominent R waves
    Case("ischemic_std_twi", "twi", lambda: make_ecg(
        {ld: {**INVERTED_T, "t_neg_amp": -0.20} for ld in ("V5", "V6")})),
    # old inferior MI: Q 2-2.5 mm deep, 40 ms wide in II and aVF
    Case("pathological_q_waves", "inferior", lambda: make_ecg(
        {"II": {"q_amp": -0.20, "q_duration_ms": 40.0}, "aVF": {"q_amp": -0.25, "q_duration_ms": 40.0}})),
    # any Q >= 20 ms in V2 (4th UDMI V2-V3 criterion)
    Case("pathological_q_waves", "v2", lambda: make_ecg({"V2": {"q_amp": -0.10, "q_duration_ms": 25.0}})),
    # new STE 2 mm in V2-V3 compared with a normal prior ECG
    Case("dynamic_st_change", "new_ste", lambda: make_ecg({"V2": {"st_j": 0.30}, "V3": {"st_j": 0.30}}),
         prior=make_ecg),
    # ---- t_wave.py -------------------------------------------------------------------------
    # hyperacute T: bulky symmetric T waves in V2-V3 (HATW score ~0.95 each)
    Case("hyperacute_t_waves", "v2_v3", lambda: make_ecg(hatw_leads("V2", "V3"))),
    # de Winter: 1.5 mm up-sloping J-point STD into tall T (1.1 mV, >= 50% of the 1.8-2.0 mV QRS) in
    # V2-V4 + STE 1 mm in aVR
    Case("de_winter", "v2_v4", lambda: make_ecg({
        **{ld: {"st_j": -0.15, "st_j80": 0.05, "t_pos_amp": 1.10} for ld in ("V2", "V3", "V4")},
        "aVR": {"st_j": 0.10}})),
    # Wellens A: biphasic (+/-) T in V2-V3, ST < 1 mm, preserved R, no Q, pain-free patient
    Case("wellens_type_a", "pain_free", lambda: make_ecg(
        {ld: {"st_j": 0.05, "t_pos_amp": 0.30, "t_neg_amp": -0.15, "t_morphology": "biphasic_pos_neg"}
         for ld in ("V2", "V3")}), clinical={"symptoms": Symptoms.PAIN_FREE}),
    # Wellens B: deep symmetric TWI 3-4 mm in V2-V4, ST < 1 mm, pain-free patient
    Case("wellens_type_b", "pain_free", lambda: make_ecg(
        {"V2": {"st_j": 0.05, **INVERTED_T, "t_neg_amp": -0.40},
         "V3": {"st_j": 0.05, **INVERTED_T, "t_neg_amp": -0.40},
         "V4": {**INVERTED_T, "t_neg_amp": -0.30}}), clinical={"symptoms": Symptoms.PAIN_FREE}),
    # TWI 1.5 mm in aVL with an upright-dominant aVL QRS
    Case("avl_t_inversion", "avl", lambda: make_ecg({"aVL": {**INVERTED_T, "t_neg_amp": -0.15}})),
    # T V1 (4 mm) taller than T V6 (2 mm)
    Case("precordial_t_imbalance", "tv1_gt_tv6", lambda: make_ecg(
        {"V1": {"t_pos_amp": 0.40}, "V6": {"t_pos_amp": 0.20}})),
    # previously inverted T in V2-V4 now upright (normal current ECG)
    Case("t_pseudonormalization", "v2_v4", make_ecg, prior=lambda: make_ecg(
        {ld: {**INVERTED_T, "t_neg_amp": -0.30} for ld in ("V2", "V3", "V4")})),
    # negative U waves -0.8 mm in V3-V4
    Case("inverted_u_waves", "v3_v4", lambda: make_ecg({"V3": {"u_amp": -0.08}, "V4": {"u_amp": -0.08}})),
    # ---- anterior.py -----------------------------------------------------------------------
    # anterior STE with neither S wave nor J wave in V3 (Lee 2016)
    Case("terminal_qrs_distortion", "v3", lambda: make_ecg(
        {"V2": {"st_j": 0.25}, "V3": {"st_j": 0.30, "s_amp": 0.0}})),
    # grade-3 ischaemia: STE with disappearance of the S wave in V2-V3 (Rs configuration)
    Case("sclarovsky_birnbaum_grade3", "rs_leads", lambda: make_ecg(
        {"V2": {"st_j": 0.30, "s_amp": 0.0}, "V3": {"st_j": 0.35, "s_amp": 0.0}})),
    # subtle LAD OMI: formula value 22.93 >= 18.2
    Case("lad_formula_4var", "subtle_lad", subtle_lad_ecg),
    # 3-variable value 27.53 > 23.4
    Case("lad_formula_3var", "subtle_lad", subtle_lad_ecg),
    # swirl: STE V1-V2, STD V5-V6, T/S ratio V2 = 0.8/1.5 = 0.53 > 0.40
    Case("precordial_swirl", "with_t_s_ratio", lambda: make_ecg(
        {"V1": {"st_j": 0.15}, "V2": {"st_j": 0.20, "t_pos_amp": 0.80},
         "V5": {"st_j": -0.10}, "V6": {"st_j": -0.10}, "aVR": {"st_j": 0.05}})),
    # anterior STEMI with STE in aVR -> proximal LAD
    Case("anterior_culprit_localization", "proximal", lambda: anterior_stemi_ecg(aVR={"st_j": 0.10})),
    # ---- inferior_lateral.py ---------------------------------------------------------------
    # Aslanger: STE only in III, STD V5-V6 with upright T (not V2), ST V1 > V2
    Case("aslanger_pattern", "complete", lambda: make_ecg(
        {"III": {"st_j": 0.08}, "II": {"st_j": 0.0}, "aVF": {"st_j": 0.02},
         "V5": {"st_j": -0.08}, "V6": {"st_j": -0.06}, "V1": {"st_j": 0.05}, "V2": {"st_j": 0.0}})),
    # South African flag: STE I, aVL, V2 with STD in III (D1 occlusion)
    Case("south_african_flag", "complete", lambda: make_ecg(
        {"I": {"st_j": 0.10}, "aVL": {"st_j": 0.15}, "V2": {"st_j": 0.15}, "III": {"st_j": -0.10}})),
    # inferior STE with reciprocal STD 1 mm in aVL
    Case("avl_std_inferior_omi", "avl_std", lambda: make_ecg(
        inferior_ste(0.10, 0.15, 0.10, aVL={"st_j": -0.10}))),
    # inferior STE, III > II, STD in I/aVL -> RCA
    Case("inferior_culprit_localization", "rca", lambda: make_ecg(
        inferior_ste(0.10, 0.20, 0.15, I={"st_j": -0.05}, aVL={"st_j": -0.10}))),
    # inferior STE + STE 1.5 mm in V4R
    Case("rv_involvement", "v4r", lambda: make_ecg(inferior_ste(), extra_leads={"V4R": {"st_j": 0.15}})),
    # ---- posterior_global.py ---------------------------------------------------------------
    # posterior OMI: horizontal/down-sloping STD maximal in V2-V3 (1.5 mm) with upright T
    Case("posterior_omi", "v1_v4", lambda: make_ecg(
        {ld: {"st_j": v, "st_j60": v, "st_j80": v - 0.02}
         for ld, v in (("V1", -0.05), ("V2", -0.15), ("V3", -0.15), ("V4", -0.08))})),
    # Northern OMI: STE + negative T in aVR and aVL, STD with upright T inferior and V5-V6
    Case("northern_omi", "ricci", lambda: make_ecg(
        {"aVR": {"st_j": 0.10}, "aVL": {"st_j": 0.10, **INVERTED_T, "t_neg_amp": -0.10},
         **{ld: {"st_j": -0.10} for ld in ("II", "III", "aVF", "V5", "V6")}})),
    # diffuse STD >= 1 mm in 8 leads with STE in aVR
    Case("diffuse_std_avr_ste", "eight_leads", diffuse_std_ecg),
    # ---- conduction_omi.py -----------------------------------------------------------------
    # LBBB with concordant STE 1.5 mm in V5 (positive QRS) -> Sgarbossa score 5
    Case("sgarbossa_original", "concordant_ste", lambda: lbbb_ecg(
        {"V5": {"st_j": 0.15, "t_pos_amp": 0.30, **UPRIGHT_T}})),
    # LBBB with excessively discordant STE in V2: ST/S = 0.55 / -2.0 = -0.275 <= -0.25
    Case("modified_sgarbossa", "st_s_ratio", lambda: lbbb_ecg({"V2": {"st_j": 0.55}})),
    # LBBB with concordant STD 1.5 mm in V3 (negative QRS)
    Case("barcelona_criteria", "concordant_std", lambda: lbbb_ecg({"V3": {"st_j": -0.15}})),
    # LBBB + ongoing ischaemic symptoms (ESC 2023: manage like STEMI; reported as borderline
    # by design - this rule never returns PRESENT)
    Case("bbb_paced_ongoing_ischemia", "lbbb_ongoing", lbbb_ecg, expected=BORDERLINE,
         clinical={"symptoms": Symptoms.ONGOING}),
    # RBBB with STE 2-2.5 mm (persisting at J+40) in V2-V3 instead of the expected STD
    Case("rbbb_omi", "anterior_ste", lambda: rbbb_ecg(
        {"V2": {"st_j": 0.20, "t_pos_amp": 0.40, **UPRIGHT_T}, "V3": {"st_j": 0.25}})),
    # new RBBB + LAFB (prior normal) with STE 2.5 mm in V2-V3
    Case("new_bifascicular_block", "with_prior", lambda: bifascicular_ecg(
        {"V2": {"st_j": 0.25, "t_pos_amp": 0.40, **UPRIGHT_T}, "V3": {"st_j": 0.25}}), prior=make_ecg),
    # ---- mimics.py -------------------------------------------------------------------------
    # old anterior MI: QS + STE 1.5 mm in V1-V4 with small T (T/QRS 0.15)
    Case("lv_aneurysm_mimic", "low_t_qrs", lambda: make_ecg(
        {ld: {**QS, "st_j": 0.15, "t_pos_amp": 0.15} for ld in V14})),
    # LVH voltage with STE 2.5 mm in V2-V3 that is < 25% of the QRS (0.125, 0.139)
    Case("lvh_ste_mimic", "proportionate", lambda: lvh_ecg({"V2": {"st_j": 0.25}, "V3": {"st_j": 0.25}})),
    # LVH voltage with STE 6 mm in V2 = 30% of the 20 mm QRS
    Case("lvh_disproportionate_ste", "v2", lambda: lvh_ecg({"V2": {"st_j": 0.60}, "V3": {"st_j": 0.45}})),
    # J waves 1.5 mm with STE in II/III/aVF (inferior early repolarisation)
    Case("early_repolarization_pattern", "inferior", lambda: make_ecg(
        {ld: {"j_wave": True, "j_wave_amp": 0.15, "st_j": 0.10} for ld in ("II", "III", "aVF")})),
    # pericarditis: diffuse STE (9 leads, 3 territories), no reciprocal STD, PR depression
    Case("pericarditis_pattern", "diffuse", lambda: make_ecg({
        "I": {"st_j": 0.15, "pr_deviation": -0.08}, "II": {"st_j": 0.20, "pr_deviation": -0.08},
        "III": {"st_j": 0.10}, "aVF": {"st_j": 0.15, "pr_deviation": -0.08},
        "V2": {"st_j": 0.20}, "V3": {"st_j": 0.20}, "V4": {"st_j": 0.20},
        "V5": {"st_j": 0.20, "pr_deviation": -0.08}, "V6": {"st_j": 0.15}})),
    # Brugada type 1: coved STE 3 mm in V1 descending into a negative T
    Case("brugada_type1", "v1", lambda: make_ecg(
        {"V1": {"st_j": 0.30, "st_j80": 0.15, **INVERTED_T, "t_neg_amp": -0.20}})),
    # hyperkalaemia: tall (1 mV), narrow (FWHM 70 ms), symmetric T in V2-V4
    Case("hyperkalemia_t_waves", "peaked", lambda: make_ecg(
        {ld: {"t_pos_amp": 1.0, "t_fwhm_ms": 70.0, "t_asc_desc_ratio": 1.0} for ld in ("V2", "V3", "V4")})),
    # takotsubo: anterior STE V2-V5 with STD in aVR and no STE in V1 (Kosuge 2010)
    Case("takotsubo_pattern", "kosuge", lambda: make_ecg(
        {"V2": {"st_j": 0.20}, "V3": {"st_j": 0.25}, "V4": {"st_j": 0.20}, "V5": {"st_j": 0.15},
         "aVR": {"st_j": -0.10}, "V1": {"st_j": 0.0}})),
]

#: main positive builder per rule (used for the exclusion tests)
POSITIVE_BUILDER = {}
for _c in POSITIVE_CASES:
    POSITIVE_BUILDER.setdefault(_c.rule, _c)


# =============================================================================================
# registry-wide tests
# =============================================================================================
def test_registry_size_and_ids():
    reg = load_all_rules()
    assert len(reg) == 43
    for rid, cls in reg.items():
        assert cls.id == rid


@pytest.mark.parametrize("rule_id", ALL_RULES)
def test_rule_metadata(rule_id):
    cls = load_all_rules()[rule_id]
    info = cls.info()
    assert info["id"] == rule_id and cls.name
    assert isinstance(cls.category, Category) and isinstance(cls.evidence_level, EvidenceLevel)
    assert len(cls.description) > 40, "every rule documents its criteria"
    assert cls.references, "every rule cites literature"
    for dep in cls.requires:
        assert dep in load_all_rules()


@pytest.mark.parametrize("rule_id", ALL_RULES)
def test_rule_does_not_fire_on_normal_ecg(rule_id, normal_ecg):
    a = evaluate(normal_ecg)
    assert status(a, rule_id) in NOT_FIRED, finding(a, rule_id).explanation


def test_every_rule_has_a_positive_case():
    assert {c.rule for c in POSITIVE_CASES} == set(ALL_RULES)


@pytest.mark.parametrize("case", POSITIVE_CASES, ids=lambda c: f"{c.rule}-{c.name}")
def test_rule_positive(case):
    ecg = case.ecg()
    prior = case.prior() if case.prior else None
    a = evaluate(ecg, prior=prior, **case.clinical)
    f = finding(a, case.rule)
    assert f.status == case.expected, f"{f.explanation} | criteria: {[c.to_dict() for c in f.criteria]}"
    if case.expected == PRESENT:
        assert f.score > 0


def test_unknown_rule_parameter_raises():
    cls = load_all_rules()["stemi_esc"]
    with pytest.raises(KeyError):
        cls(no_such_param=1)


def test_register_rejects_duplicate_id_and_incomplete_rule():
    class Dup(Rule):
        id = "stemi_esc"
        name = "dup"
        category = Category.STEMI
        evidence_level = EvidenceLevel.EXPERT

        def evaluate(self, ctx):  # pragma: no cover
            raise NotImplementedError

    original = load_all_rules()["stemi_esc"]
    with pytest.raises(ValueError):
        register(Dup)
    assert load_all_rules()["stemi_esc"] is original

    class NoId(Rule):          # lacks id/name/category/evidence_level
        def evaluate(self, ctx):  # pragma: no cover
            raise NotImplementedError

    with pytest.raises(TypeError):
        register(NoId)


# =============================================================================================
# conduction-based exclusions: a positive pattern becomes NOT_APPLICABLE
# =============================================================================================
EXCLUSIONS = [
    ("stemi_esc", {"lbbb": True}), ("stemi_esc", {"ventricular_paced": True}),
    ("subtle_ste_reciprocal", {"rbbb": True}), ("subtle_ste_reciprocal", {"lvh": True}),
    ("ischemic_std_twi", {"lbbb": True}), ("ischemic_std_twi", {"rbbb": True}),
    ("pathological_q_waves", {"lbbb": True}),
    ("hyperacute_t_waves", {"rbbb": True}), ("hyperacute_t_waves", {"lbbb": True}),
    ("de_winter", {"rbbb": True}), ("de_winter", {"ventricular_paced": True}),
    ("wellens_type_a", {"rbbb": True}), ("wellens_type_b", {"lbbb": True}),
    ("avl_t_inversion", {"lvh": True}), ("avl_t_inversion", {"lbbb": True}),
    ("precordial_t_imbalance", {"lvh": True}), ("precordial_t_imbalance", {"rbbb": True}),
    ("terminal_qrs_distortion", {"lbbb": True}), ("terminal_qrs_distortion", {"rbbb": True}),
    ("terminal_qrs_distortion", {"lvh": True}),
    ("sclarovsky_birnbaum_grade3", {"lbbb": True}),
    ("lad_formula_4var", {"rbbb": True}), ("lad_formula_3var", {"lbbb": True}),
    ("precordial_swirl", {"lvh": True}), ("precordial_swirl", {"rbbb": True}),
    ("anterior_culprit_localization", {"lbbb": True}),
    ("aslanger_pattern", {"rbbb": True}), ("south_african_flag", {"lbbb": True}),
    ("avl_std_inferior_omi", {"lvh": True}), ("inferior_culprit_localization", {"ventricular_paced": True}),
    ("rv_involvement", {"rbbb": True}),
    ("posterior_omi", {"rbbb": True}), ("posterior_omi", {"lbbb": True}), ("posterior_omi", {"lvh": True}),
    ("northern_omi", {"rbbb": True}), ("diffuse_std_avr_ste", {"lbbb": True}),
    ("rbbb_omi", {"lvh": True}),
    ("lv_aneurysm_mimic", {"lbbb": True}),
    ("lvh_ste_mimic", {"lbbb": True}), ("lvh_disproportionate_ste", {"ventricular_paced": True}),
    ("early_repolarization_pattern", {"rbbb": True}),
    ("pericarditis_pattern", {"lvh": True}), ("pericarditis_pattern", {"lbbb": True}),
    ("brugada_type1", {"lbbb": True}), ("takotsubo_pattern", {"rbbb": True}),
]


@pytest.mark.parametrize("rule_id,override", EXCLUSIONS,
                         ids=[f"{r}-{'+'.join(o)}" for r, o in EXCLUSIONS])
def test_conduction_exclusion_makes_rule_not_applicable(rule_id, override):
    case = POSITIVE_BUILDER[rule_id]
    prior = case.prior() if case.prior else None
    f = rule_finding(rule_id, case.ecg(), prior=prior,
                     **{**case.clinical, "conduction_overrides": override})
    assert f.status == NA, f.explanation


# =============================================================================================
# stemi.py
# =============================================================================================
@pytest.mark.parametrize("sex,age,st,expected", [
    (Sex.MALE, 60, 0.22, PRESENT),       # >= 2.0 mm (men >= 40 y)
    (Sex.MALE, 60, 0.17, BORDERLINE),    # 1.7 mm: >= 75% of 2.0 mm
    (Sex.MALE, 60, 0.12, ABSENT),        # 1.2 mm: < 75%
    (Sex.MALE, 35, 0.22, BORDERLINE),    # men < 40 y need >= 2.5 mm
    (Sex.MALE, 35, 0.27, PRESENT),
    (Sex.FEMALE, 60, 0.17, PRESENT),     # women: >= 1.5 mm
    (Sex.FEMALE, 60, 0.12, BORDERLINE),  # >= 75% of 1.5 mm
])
def test_stemi_esc_sex_and_age_specific_v2_v3_thresholds(sex, age, st, expected):
    ecg = make_ecg({"V2": {"st_j": st}, "V3": {"st_j": st}})
    assert rule_status("stemi_esc", ecg, sex=sex, age=age) == expected


@pytest.mark.parametrize("sex,age,st", [
    (Sex.MALE, 60, 0.20),
    (Sex.MALE, 35, 0.25),
    (Sex.FEMALE, 60, 0.15),
])
def test_stemi_esc_exactly_at_threshold_is_present(sex, age, st):
    ecg = make_ecg({"V2": {"st_j": st}, "V3": {"st_j": st}})
    assert rule_status("stemi_esc", ecg, sex=sex, age=age) == PRESENT


def test_stemi_esc_exact_borderline_fraction_avoids_float_drift():
    # 75% of 2.0 mm = 1.5 mm (0.15 mV); 0.75 * 0.2 is 0.15000000000000002 in raw IEEE-754
    ecg = make_ecg({"V2": {"st_j": 0.15}, "V3": {"st_j": 0.15}})
    assert rule_status("stemi_esc", ecg, sex=Sex.MALE, age=60) == BORDERLINE
    # 75% of 1.5 mm = 1.125 mm (0.1125 mV) in women
    ecg_f = make_ecg({"V2": {"st_j": 0.1125}, "V3": {"st_j": 0.1125}})
    assert rule_status("stemi_esc", ecg_f, sex=Sex.FEMALE, age=60) == BORDERLINE


def test_stemi_esc_unknown_sex_policy():
    ecg = make_ecg({"V2": {"st_j": 0.22}, "V3": {"st_j": 0.22}})
    # default: unknown sex -> men >= 40 y threshold (2.0 mm)
    f = rule_finding("stemi_esc", ecg, sex=None, age=None)
    assert f.status == PRESENT and any("sex unknown" in c for c in f.caveats)
    # most specific policy: 2.5 mm -> only borderline
    assert rule_status("stemi_esc", ecg, sex=None, age=None,
                       params={"unknown_sex_policy": "male_lt40"}) == BORDERLINE


def test_stemi_esc_limb_leads_and_contiguity():
    # exactly 1 mm in I and aVL (contiguous) -> present
    assert rule_status("stemi_esc", make_ecg({"I": {"st_j": 0.10}, "aVL": {"st_j": 0.10}})) == PRESENT
    # 1.5 mm in II and V5 - not contiguous -> absent
    assert rule_status("stemi_esc", make_ecg({"II": {"st_j": 0.15}, "V5": {"st_j": 0.15}})) == ABSENT
    # STE in aVR alone is not a STEMI criterion
    assert rule_status("stemi_esc", make_ecg({"aVR": {"st_j": 0.30}})) == ABSENT


def test_stemi_esc_details_and_caveats():
    f = rule_finding("stemi_esc", anterior_stemi_ecg())
    assert {"V2", "V3", "V4"} <= set(f.leads)
    assert "anterior" in f.territory
    assert crit(f, "reciprocal_std").met is True
    # RBBB and LVH do not invalidate the ESC criteria but add caveats
    f = rule_finding("stemi_esc", anterior_stemi_ecg(), conduction_overrides={"rbbb": True, "lvh": True})
    assert f.status == PRESENT
    assert any("RBBB" in c for c in f.caveats) and any("LVH" in c for c in f.caveats)


def test_stemi_esc_too_few_measured_leads_not_evaluable():
    ecg = make_ecg(drop=("I", "II", "III", "aVL"))
    assert rule_status("stemi_esc", ecg) == NE


def test_posterior_leads_ste_near_misses():
    one = make_ecg(extra_leads={"V7": {"st_j": 0.02}, "V8": {"st_j": 0.08}, "V9": {"st_j": 0.02}})
    assert rule_status("posterior_leads_ste", one) == BORDERLINE
    # men < 40 y: threshold 1 mm -> 0.8 mm is not enough
    three = make_ecg(extra_leads={ld: {"st_j": 0.08} for ld in ("V7", "V8", "V9")})
    assert rule_status("posterior_leads_ste", three, age=35) == ABSENT
    assert rule_status("posterior_leads_ste", three, age=60) == PRESENT


def test_right_ventricular_ste_near_misses():
    v3r_only = make_ecg(inferior_ste(), extra_leads={"V3R": {"st_j": 0.08}, "V4R": {"st_j": 0.02}})
    assert rule_status("right_ventricular_ste", v3r_only) == BORDERLINE
    none = make_ecg(extra_leads={"V3R": {"st_j": 0.02}, "V4R": {"st_j": 0.02}})
    assert rule_status("right_ventricular_ste", none) == ABSENT


def test_subtle_ste_reciprocal_requires_reciprocity_and_subthreshold_ste():
    assert rule_status("subtle_ste_reciprocal", make_ecg(inferior_ste(0.07, 0.08, 0.07))) == ABSENT
    # full STEMI is not "subtle"
    assert rule_status("subtle_ste_reciprocal", make_ecg(inferior_ste(aVL={"st_j": -0.10}))) == ABSENT


def test_ischemic_std_twi_near_misses():
    # up-sloping STD (default make_ecg ST shape rises 0.5 mm over 80 ms = 0.625 mV/s) is not ischaemic
    up = make_ecg({ld: {"st_j": -0.10} for ld in ("V4", "V5", "V6")})
    assert rule_status("ischemic_std_twi", up) == ABSENT
    # TWI in a single lead
    one = make_ecg({"V5": {**INVERTED_T, "t_neg_amp": -0.20}})
    assert rule_status("ischemic_std_twi", one) == ABSENT


def test_ischemic_twi_exactly_1mm_is_not_enough():
    ecg = make_ecg({ld: {**INVERTED_T, "t_neg_amp": -0.10} for ld in ("V5", "V6")})
    assert rule_status("ischemic_std_twi", ecg) == ABSENT
    # strictly > 1 mm (4th UDMI) fires
    deeper = make_ecg({ld: {**INVERTED_T, "t_neg_amp": -0.105} for ld in ("V5", "V6")})
    assert rule_status("ischemic_std_twi", deeper) == PRESENT


def test_pathological_q_near_misses():
    # Q 25 ms (< 30 ms) in II/aVF
    short = make_ecg({"II": {"q_amp": -0.20, "q_duration_ms": 25.0}, "aVF": {"q_amp": -0.20, "q_duration_ms": 25.0}})
    assert rule_status("pathological_q_waves", short) == ABSENT
    # a single (non-contiguous) lead
    single = make_ecg({"aVF": {"q_amp": -0.25, "q_duration_ms": 40.0}})
    assert rule_status("pathological_q_waves", single) == ABSENT
    # QS complexes in V2-V3
    qs = make_ecg({"V2": QS, "V3": QS})
    assert rule_status("pathological_q_waves", qs) == PRESENT


def test_dynamic_st_change():
    now = make_ecg({"V5": {"st_j": -0.10}, "V6": {"st_j": -0.10}})
    assert rule_status("dynamic_st_change", now) == NE                       # no prior
    assert rule_status("dynamic_st_change", now, prior=make_ecg()) == PRESENT  # new STD 1.2-1.3 mm
    assert rule_status("dynamic_st_change", now, prior=now) == ABSENT         # unchanged


# =============================================================================================
# t_wave.py (HATW-specific tests are in test_hatw.py)
# =============================================================================================
def test_hyperacute_not_applicable_with_qrs_110():
    ecg = make_ecg(hatw_leads("V2", "V3"), globals_={"qrs_ms": 110.0})
    assert rule_status("hyperacute_t_waves", ecg) == NA


def test_de_winter_near_misses():
    def dw(std, st_j80, t=1.10):
        return make_ecg({ld: {"st_j": std, "st_j80": st_j80, "t_pos_amp": t} for ld in ("V2", "V3", "V4")})

    assert rule_status("de_winter", dw(-0.07, 0.05)) == BORDERLINE   # STD only 0.7 mm
    assert rule_status("de_winter", dw(-0.15, -0.15)) == ABSENT      # horizontal, not up-sloping
    assert rule_status("de_winter", dw(-0.15, 0.05, t=0.30)) == ABSENT  # T not tall (0.3 mV < 50% QRS)


def test_de_winter_std_above_3mm_is_not_de_winter():
    ecg = make_ecg({ld: {"st_j": -0.50, "st_j80": -0.10, "t_pos_amp": 1.10} for ld in ("V2", "V3", "V4")})
    assert rule_status("de_winter", ecg) == ABSENT
    # exact 1 mm and 3 mm boundaries match de Winter 2008 (1-3 mm)
    at_1mm = make_ecg({ld: {"st_j": -0.10, "st_j80": 0.05, "t_pos_amp": 1.10} for ld in ("V2", "V3", "V4")})
    at_3mm = make_ecg({ld: {"st_j": -0.30, "st_j80": -0.10, "t_pos_amp": 1.10} for ld in ("V2", "V3", "V4")})
    assert rule_status("de_winter", at_1mm) == PRESENT
    assert rule_status("de_winter", at_3mm) == PRESENT
    # configurable max_std_mv allows overriding the 3 mm cap when desired
    assert rule_status("de_winter", ecg, params={"max_std_mv": 0.6}) == PRESENT


WELLENS_A = POSITIVE_BUILDER["wellens_type_a"].ecg
WELLENS_B = POSITIVE_BUILDER["wellens_type_b"].ecg


@pytest.mark.parametrize("rule_id,builder", [("wellens_type_a", WELLENS_A), ("wellens_type_b", WELLENS_B)])
@pytest.mark.parametrize("symptoms,expected", [
    (Symptoms.PAIN_FREE, PRESENT), (Symptoms.UNKNOWN, BORDERLINE), (Symptoms.ONGOING, BORDERLINE)])
def test_wellens_present_only_when_pain_free(rule_id, builder, symptoms, expected):
    assert rule_status(rule_id, builder(), symptoms=symptoms) == expected


def test_wellens_incomplete_patterns_are_borderline():
    pain_free = {"symptoms": Symptoms.PAIN_FREE}
    # biphasic T only in V2
    only_v2 = make_ecg({"V2": {"st_j": 0.05, "t_pos_amp": 0.30, "t_neg_amp": -0.15,
                               "t_morphology": "biphasic_pos_neg"}})
    assert rule_status("wellens_type_a", only_v2, **pain_free) == BORDERLINE
    # ST elevation >= 1 mm in V2 (normal make_ecg V2 is exactly 1 mm) -> not Wellens, borderline
    st_up = make_ecg({ld: {"t_pos_amp": 0.30, "t_neg_amp": -0.15, "t_morphology": "biphasic_pos_neg"}
                      for ld in ("V2", "V3")})
    assert rule_status("wellens_type_a", st_up, **pain_free) == BORDERLINE
    # Q waves in V2 -> borderline
    q = make_ecg({"V2": {"st_j": 0.05, "q_amp": -0.20, **INVERTED_T, "t_neg_amp": -0.40},
                  "V3": {"st_j": 0.05, **INVERTED_T, "t_neg_amp": -0.40}})
    assert rule_status("wellens_type_b", q, **pain_free) == BORDERLINE
    # shallow TWI (1.5 mm) in V2-V3 -> borderline even when pain-free
    shallow = make_ecg({ld: {"st_j": 0.05, **INVERTED_T, "t_neg_amp": -0.15} for ld in ("V2", "V3")})
    assert rule_status("wellens_type_b", shallow, **pain_free) == BORDERLINE


def test_avl_t_inversion_requires_positive_qrs():
    ecg = make_ecg({"aVL": {"r_amp": 0.10, "s_amp": -0.60, **INVERTED_T, "t_neg_amp": -0.15}})
    assert rule_status("avl_t_inversion", ecg) == ABSENT


def test_precordial_t_imbalance_near_miss():
    assert rule_status("precordial_t_imbalance", make_ecg({"V1": {"t_pos_amp": 0.20}})) == ABSENT


def test_t_pseudonormalization_requires_prior():
    assert rule_status("t_pseudonormalization", make_ecg()) == NE


def test_inverted_u_waves_single_lead_absent():
    assert rule_status("inverted_u_waves", make_ecg({"V3": {"u_amp": -0.08}})) == ABSENT


# =============================================================================================
# anterior.py
# =============================================================================================
def test_terminal_qrs_distortion_near_misses():
    # J wave (terminal notch) present in V3 -> no TQRSD
    jw = make_ecg({"V2": {"st_j": 0.25}, "V3": {"st_j": 0.30, "s_amp": 0.0, "j_wave": True}})
    assert rule_status("terminal_qrs_distortion", jw) == ABSENT
    # S wave of 0.5 mm present
    s = make_ecg({"V2": {"st_j": 0.25}, "V3": {"st_j": 0.30, "s_amp": -0.05}})
    assert rule_status("terminal_qrs_distortion", s) == ABSENT
    # no anterior STE >= 1 mm
    flat = make_ecg({"V2": {"st_j": 0.05}, "V3": {"st_j": 0.05, "s_amp": 0.0}})
    assert rule_status("terminal_qrs_distortion", flat) == ABSENT


def test_sclarovsky_birnbaum_qr_leads():
    # inferior qR complexes: J point >= 50% of R -> grade 3
    def qr(st):
        return make_ecg({ld: {"q_amp": -0.10, "r_amp": 0.40, "s_amp": 0.0, "st_j": st}
                         for ld in ("II", "III", "aVF")})
    assert rule_status("sclarovsky_birnbaum_grade3", qr(0.25)) == PRESENT
    assert rule_status("sclarovsky_birnbaum_grade3", qr(0.15)) == ABSENT   # 0.15 < 0.5 * 0.40
    # Rs leads with STE but S wave preserved -> grade 2
    assert rule_status("sclarovsky_birnbaum_grade3", anterior_stemi_ecg()) == ABSENT


def test_lad_formula_4var_value_matches_hand_calculation():
    f = rule_finding("lad_formula_4var", subtle_lad_ecg(450.0))
    c = crit(f, "formula")
    # QTc 450 ms, QRS V2 = 10 mm, R V4 = 8 mm, STE60 V3 = 3 mm:
    # 0.052*450 - 0.151*10 - 0.268*8 + 1.062*3 = 23.4 - 1.51 - 2.144 + 3.186 = 22.932
    expected = lad4_by_hand(450.0, 10.0, 8.0, 3.0)
    assert expected == pytest.approx(22.932, abs=1e-9)
    assert c.values["value"] == pytest.approx(expected, abs=1e-3)
    assert c.values["QRSV2_mm"] == pytest.approx(10.0)
    assert c.values["RAV4_mm"] == pytest.approx(8.0)
    assert c.values["STE60V3_mm"] == pytest.approx(3.0)
    assert f.status == PRESENT


@pytest.mark.parametrize("qtc,expected", [
    (360.0, PRESENT),      # 18.252 >= 18.2
    (358.0, BORDERLINE),   # 18.148: just below the 18.2 cut-off, within 17.75-18.2
    (355.0, BORDERLINE),   # 17.992
    (346.0, ABSENT),       # 17.524 < 17.75
])
def test_lad_formula_4var_cutoff(qtc, expected):
    value = lad4_by_hand(qtc, 10.0, 8.0, 3.0)
    f = rule_finding("lad_formula_4var", subtle_lad_ecg(qtc))
    assert crit(f, "formula").values["value"] == pytest.approx(value, abs=1e-3)
    assert f.status == expected


@pytest.mark.parametrize("extra,why", [
    ({"II": {"st_j": -0.10}, "III": {"st_j": -0.10}}, "inferior reciprocal STD"),
    ({"V3": {"st_j": 0.55, "st_j60": 0.60}}, "STE >= 5 mm"),
    ({"V4": {"r_amp": 0.80, **INVERTED_T, "t_neg_amp": -0.20}}, "T inversion V2-V6"),
    ({"V2": {"r_amp": 0.30, "s_amp": -0.70, "q_amp": -0.15}}, "Q waves V2-V4"),
    ({"V3": {"st_j": 0.20, "st_j60": 0.30, "s_amp": 0.0}}, "terminal QRS distortion"),
])
def test_lad_formula_4var_exclusions(extra, why):
    f = rule_finding("lad_formula_4var", subtle_lad_ecg(450.0, **extra))
    assert f.status == NA and why in f.explanation


def test_lad_formulas_require_anterior_ste():
    ecg = make_ecg({"V2": {"st_j": 0.05}}, globals_={"qtc_bazett_ms": 450.0})
    assert rule_status("lad_formula_4var", ecg) == NA
    assert rule_status("lad_formula_3var", ecg) == NA


def test_lad_formula_3var_value_matches_hand_calculation():
    f = rule_finding("lad_formula_3var", subtle_lad_ecg(450.0))
    # 1.196*3 + 0.059*450 - 0.326*8 = 3.588 + 26.55 - 2.608 = 27.53 > 23.4
    assert crit(f, "formula").values["value"] == pytest.approx(lad3_by_hand(450.0, 8.0, 3.0), abs=1e-3)
    assert f.status == PRESENT
    # QTc 370: 22.81 <= 23.4
    assert rule_status("lad_formula_3var", subtle_lad_ecg(370.0)) == ABSENT


def test_precordial_swirl_without_t_s_ratio_is_borderline():
    # T/S V2 = 0.5 / 1.5 = 0.33 <= 0.40
    ecg = make_ecg({"V1": {"st_j": 0.15}, "V2": {"st_j": 0.20},
                    "V5": {"st_j": -0.10}, "V6": {"st_j": -0.10}})
    assert rule_status("precordial_swirl", ecg) == BORDERLINE


def test_anterior_culprit_localization_territories():
    prox = rule_finding("anterior_culprit_localization", anterior_stemi_ecg(aVR={"st_j": 0.10}))
    assert prox.status == PRESENT and prox.territory.startswith("proximal LAD")
    # anterior + inferior STE -> wrap-around (distal) LAD
    wrap = anterior_stemi_ecg(II={"st_j": 0.15}, III={"st_j": 0.15}, aVF={"st_j": 0.15})
    assert rule_finding("anterior_culprit_localization", wrap).territory == "distal (wrap-around) LAD"


# =============================================================================================
# inferior_lateral.py
# =============================================================================================
def test_aslanger_partial_and_absent():
    base = {"III": {"st_j": 0.08}, "II": {"st_j": 0.0}, "aVF": {"st_j": 0.02},
            "V5": {"st_j": -0.08}, "V6": {"st_j": -0.06}}
    # ST V1 not higher than V2 -> only 2 of 3 criteria
    partial = make_ecg({**base, "V1": {"st_j": 0.0}, "V2": {"st_j": 0.05}})
    assert rule_status("aslanger_pattern", partial) == BORDERLINE
    # STE also in II -> criterion 1 fails
    also_ii = make_ecg({**base, "II": {"st_j": 0.08}, "V1": {"st_j": 0.05}, "V2": {"st_j": 0.0}})
    assert rule_status("aslanger_pattern", also_ii) == ABSENT


def test_south_african_flag_partial():
    ecg = make_ecg({"I": {"st_j": 0.10}, "aVL": {"st_j": 0.15}, "V2": {"st_j": 0.0}, "III": {"st_j": -0.10}})
    assert rule_status("south_african_flag", ecg) == BORDERLINE


def test_avl_std_inferior_twi_instead_of_std_is_borderline():
    ecg = make_ecg(inferior_ste(0.10, 0.15, 0.10, aVL={"st_j": 0.0, **INVERTED_T, "t_neg_amp": -0.10}))
    assert rule_status("avl_std_inferior_omi", ecg) == BORDERLINE


def test_inferior_culprit_lcx():
    ecg = make_ecg(inferior_ste(0.20, 0.10, 0.15, V5={"st_j": 0.10}, V6={"st_j": 0.10}))
    f = rule_finding("inferior_culprit_localization", ecg)
    assert f.status == PRESENT and f.territory == "inferior - LCx"
    rca = rule_finding("inferior_culprit_localization", POSITIVE_BUILDER["inferior_culprit_localization"].ecg())
    assert rca.territory == "inferior - RCA"


def test_rv_involvement_surrogate_and_negative():
    # no right-sided leads: STE V1 1.5 mm > V2 -> borderline surrogate
    surrogate = make_ecg(inferior_ste(V1={"st_j": 0.15}))
    assert rule_status("rv_involvement", surrogate) == BORDERLINE
    low_v4r = make_ecg(inferior_ste(), extra_leads={"V4R": {"st_j": 0.02}})
    assert rule_status("rv_involvement", low_v4r) == ABSENT


# =============================================================================================
# posterior_global.py
# =============================================================================================
def test_posterior_omi_near_misses():
    # single lead 0.7 mm STD (< 1 mm) in V3 -> borderline
    single = make_ecg({"V3": {"st_j": -0.07, "st_j60": -0.06, "st_j80": -0.08}})
    assert rule_status("posterior_omi", single) == BORDERLINE
    # STD maximal in V5-V6 (lateral subendocardial ischaemia), not posterior
    lateral = make_ecg({**{ld: flat_st(-0.10) for ld in ("V2", "V3")},
                        **{ld: flat_st(-0.20) for ld in ("V5", "V6")}})
    assert rule_status("posterior_omi", lateral) == ABSENT
    # up-sloping STD into tall T = de Winter -> STD explained, posterior OMI absent
    dw = POSITIVE_BUILDER["de_winter"].ecg()
    f = rule_finding("posterior_omi", dw)
    assert f.status == ABSENT and "de Winter" in f.explanation


def test_northern_omi_modified_definition_borderline():
    # STE aVR + aVL with STD in II, III, aVF, but aVL T upright -> Ni 2026 modified definition only
    ecg = make_ecg({"aVR": {"st_j": 0.10}, "aVL": {"st_j": 0.10},
                    **{ld: {"st_j": -0.10} for ld in ("II", "III", "aVF")}})
    assert rule_status("northern_omi", ecg) == BORDERLINE


def test_diffuse_std_near_misses():
    def ecg(n_std, avr, v1=0.0):
        leads = ("I", "II", "III", "aVF", "V4", "V5", "V6", "aVL")[:n_std]
        return make_ecg({**{ld: flat_st(-0.15) for ld in leads}, "aVR": {"st_j": avr}, "V1": {"st_j": v1}})

    # ESC 2023 threshold: STD >= 1 mm in >= 6 surface leads with STE in aVR and/or V1
    assert rule_status("diffuse_std_avr_ste", ecg(8, 0.15)) == PRESENT
    assert rule_status("diffuse_std_avr_ste", ecg(6, 0.15)) == PRESENT
    assert rule_status("diffuse_std_avr_ste", ecg(5, 0.15)) == BORDERLINE
    assert rule_status("diffuse_std_avr_ste", ecg(4, 0.15)) == ABSENT
    assert rule_status("diffuse_std_avr_ste", ecg(6, -0.05)) == ABSENT     # no STE in aVR/V1
    assert rule_status("diffuse_std_avr_ste", ecg(6, -0.05, v1=0.10)) == PRESENT  # STE in V1 suffices
    # Knotts 2013 stricter > 7 leads criterion via params override
    assert rule_status("diffuse_std_avr_ste", ecg(6, 0.15),
                       params={"min_leads": 8, "borderline_min_leads": 6}) == BORDERLINE


def test_diffuse_std_is_high_risk_category():
    f = finding(evaluate(diffuse_std_ecg()), "diffuse_std_avr_ste")
    assert f.category == Category.HIGH_RISK


# =============================================================================================
# conduction_omi.py
# =============================================================================================
def test_lbbb_and_paced_rules_not_applicable_without_lbbb():
    for rid in ("sgarbossa_original", "modified_sgarbossa", "barcelona_criteria"):
        assert rule_status(rid, anterior_stemi_ecg()) == NA


def test_typical_lbbb_is_negative_for_all_lbbb_rules():
    ecg = lbbb_ecg()
    a = evaluate(ecg)
    assert a.conduction.lbbb
    assert status(a, "stemi_esc") == NA
    for rid in ("sgarbossa_original", "modified_sgarbossa", "barcelona_criteria"):
        assert status(a, rid) == ABSENT, rid


def test_sgarbossa_original_discordant_ste_only_scores_2():
    # discordant STE 5.5 mm in V2 only -> 2 points -> borderline
    f = rule_finding("sgarbossa_original", lbbb_ecg({"V2": {"st_j": 0.55}}))
    assert f.status == BORDERLINE
    # STD 1.5 mm in V2 -> 3 points -> present
    assert rule_status("sgarbossa_original", lbbb_ecg({"V2": {"st_j": -0.15}})) == PRESENT


@pytest.mark.parametrize("st_v2,expected", [
    (0.55, PRESENT),      # ST/S = 0.55 / -2.0 = -0.275 <= -0.25
    (0.52, PRESENT),      # -0.26
    (0.48, BORDERLINE),   # -0.24: just above -0.25, within the -0.20 borderline band
    (0.45, BORDERLINE),   # -0.225
    (0.35, ABSENT),       # -0.175
])
def test_modified_sgarbossa_st_s_ratio_in_lbbb(st_v2, expected):
    f = rule_finding("modified_sgarbossa", lbbb_ecg({"V2": {"st_j": st_v2}}))
    assert f.status == expected
    assert crit(f, "st_s_ratio").values["ratios"]["V2"] == pytest.approx(st_v2 / -2.0, abs=1e-3)


def test_modified_sgarbossa_other_criteria_and_paced_rhythm():
    # concordant STE >= 1 mm in a positive-QRS lead
    assert rule_status("modified_sgarbossa", lbbb_ecg({"V5": {"st_j": 0.15}})) == PRESENT
    # concordant STD >= 1 mm in V1-V3
    assert rule_status("modified_sgarbossa", lbbb_ecg({"V2": {"st_j": -0.15}})) == PRESENT
    # ventricular paced rhythm (Dodd 2021): rule applies, LBBB flag cleared
    a = evaluate(paced_ecg({"V2": {"st_j": 0.55}}), rules=["modified_sgarbossa", "barcelona_criteria"])
    assert a.conduction.ventricular_paced and not a.conduction.lbbb
    assert status(a, "modified_sgarbossa") == PRESENT
    assert status(a, "barcelona_criteria") == NA       # Barcelona not validated in paced rhythm


def test_barcelona_discordant_low_voltage_lead():
    # discordant STD 1.2 mm in aVL whose largest QRS wave is only 5 mm
    f = rule_finding("barcelona_criteria", lbbb_ecg({"aVL": {"r_amp": 0.50, "st_j": -0.12}}))
    assert f.status == PRESENT and "aVL" in f.leads and f.caveats


def test_bbb_paced_ongoing_ischemia_requires_ongoing_symptoms():
    assert rule_status("bbb_paced_ongoing_ischemia", lbbb_ecg()) == ABSENT
    assert rule_status("bbb_paced_ongoing_ischemia", rbbb_ecg(), symptoms=Symptoms.ONGOING) == BORDERLINE


def test_rbbb_omi_near_misses():
    assert rule_status("rbbb_omi", rbbb_ecg()) == ABSENT          # expected secondary STD/TWI
    weak = rbbb_ecg({"V1": {"st_j": 0.06}, "V2": {"st_j": 0.06}})
    assert rule_status("rbbb_omi", weak) == BORDERLINE
    # STE at J only (tail of R'), back to baseline at J+40 -> not counted
    tail = rbbb_ecg({"V1": {"st_j": 0.15, "st_j40": 0.0}, "V2": {"st_j": 0.15, "st_j40": 0.0}})
    assert rule_status("rbbb_omi", tail) == ABSENT


BIFASC_STE = POSITIVE_BUILDER["new_bifascicular_block"].ecg


def test_new_bifascicular_block_newness():
    # no prior ECG -> newness unknown -> borderline
    assert rule_status("new_bifascicular_block", BIFASC_STE()) == BORDERLINE
    # bifascicular block already on the prior ECG -> absent
    assert rule_status("new_bifascicular_block", BIFASC_STE(), prior=bifascicular_ecg()) == ABSENT
    # new block but no ischaemic ST change -> borderline
    assert rule_status("new_bifascicular_block", bifascicular_ecg(), prior=make_ecg()) == BORDERLINE
    # RBBB alone is not bifascicular
    assert rule_status("new_bifascicular_block", rbbb_ecg(), prior=make_ecg()) == NA


def test_new_bifascicular_block_with_overridden_flags_and_normal_prior():
    ecg = make_ecg({"V2": {"st_j": 0.25}, "V3": {"st_j": 0.25}})
    f = rule_finding("new_bifascicular_block", ecg, prior=make_ecg(),
                     conduction_overrides={"rbbb": True, "lafb": True})
    assert f.status == PRESENT, f.explanation


def test_prior_ecg_does_not_inherit_current_conduction_overrides():
    # Even if current ECG overrides lvh=True or lbbb=True, prior ECG is classified from its own
    # measurements (preserving patient sex/age for Cornell LVH).
    ecg = make_ecg({"V2": {"st_j": 0.25}, "V3": {"st_j": 0.25}})
    prior = make_ecg({"aVL": {"r_amp": 1.2}})  # Cornell LVH in women only (2.2 > 2.0)
    f = rule_finding("new_bifascicular_block", ecg, prior=prior, sex=Sex.FEMALE,
                     conduction_overrides={"rbbb": True, "lafb": True})
    assert f.status == PRESENT
    assert classify_conduction(prior, ClinicalContext(sex=Sex.FEMALE)).lvh_cornell is True


# =============================================================================================
# mimics.py
# =============================================================================================
def test_lv_aneurysm_high_t_qrs_favours_acute_mi():
    # T/QRS 0.6 in V1-V4 -> acute anterior MI, not aneurysm
    ecg = make_ecg({ld: {**QS, "st_j": 0.15, "t_pos_amp": 0.60} for ld in V14})
    f = rule_finding("lv_aneurysm_mimic", ecg)
    assert f.status == ABSENT
    assert crit(f, "sum_ratio").values["sum_ratio"] == pytest.approx(0.6)


def test_lvh_proportionality_rules_are_complementary():
    prop = lvh_ecg({"V2": {"st_j": 0.25}, "V3": {"st_j": 0.25}})
    disp = lvh_ecg({"V2": {"st_j": 0.60}, "V3": {"st_j": 0.45}})
    a, b = evaluate(prop), evaluate(disp)
    assert a.conduction.lvh and a.conduction.lvh_sokolow_lyon
    assert (status(a, "lvh_ste_mimic"), status(a, "lvh_disproportionate_ste")) == (PRESENT, ABSENT)
    assert (status(b, "lvh_ste_mimic"), status(b, "lvh_disproportionate_ste")) == (ABSENT, PRESENT)
    ratios = crit(finding(b, "lvh_disproportionate_ste"), "disproportionate").values["ratios"]
    assert ratios["V2"] == pytest.approx(0.60 / 2.0)     # STE / (R - S) = 6 mm / 20 mm


def test_early_repolarization_near_misses():
    single = make_ecg({"II": {"j_wave": True, "j_wave_amp": 0.15}})
    assert rule_status("early_repolarization_pattern", single) == ABSENT
    small = make_ecg({ld: {"j_wave": True, "j_wave_amp": 0.08} for ld in ("II", "III", "aVF")})
    assert rule_status("early_repolarization_pattern", small) == ABSENT
    unknown = make_ecg({ld: {"j_wave": None} for ld in ("I", "aVL", "II", "III", "aVF", "V4", "V5", "V6")})
    assert rule_status("early_repolarization_pattern", unknown) == NE


def test_pericarditis_std_in_avl_argues_against():
    ecg = POSITIVE_BUILDER["pericarditis_pattern"].ecg()
    ecg.leads["aVL"].st_j = -0.10
    assert rule_status("pericarditis_pattern", ecg) == ABSENT


def test_brugada_near_misses():
    low = make_ecg({"V1": {"st_j": 0.15, "st_j80": 0.08, **INVERTED_T, "t_neg_amp": -0.20}})
    assert rule_status("brugada_type1", low) == ABSENT          # < 2 mm
    saddle = make_ecg({"V1": {"st_j": 0.30, "st_j80": 0.35, "t_pos_amp": 0.30}})
    assert rule_status("brugada_type1", saddle) == ABSENT       # not coved / T positive


def test_hyperkalemia_broad_t_is_not_peaked():
    ecg = make_ecg({ld: {"t_pos_amp": 1.0, "t_fwhm_ms": 120.0} for ld in ("V2", "V3", "V4")})
    assert rule_status("hyperkalemia_t_waves", ecg) == ABSENT


def test_takotsubo_near_misses():
    base = {"V2": {"st_j": 0.20}, "V3": {"st_j": 0.25}, "V4": {"st_j": 0.20}}
    assert rule_status("takotsubo_pattern", make_ecg({**base, "aVR": {"st_j": 0.0}, "V1": {"st_j": 0.0}})) == ABSENT
    assert rule_status("takotsubo_pattern", make_ecg({**base, "aVR": {"st_j": -0.10}, "V1": {"st_j": 0.10}})) == ABSENT


# =============================================================================================
# conduction context (omi_rules/conduction.py)
# =============================================================================================
def test_conduction_lbbb_detected_from_measurements():
    cs = classify_conduction(lbbb_ecg(), ClinicalContext())
    assert cs.lbbb and not cs.rbbb and not cs.lafb
    assert cs.wide_qrs and cs.abnormal_depolarization and "lbbb" in cs.reasons


def test_conduction_rbbb_and_bifascicular_detected_from_measurements():
    cs = classify_conduction(rbbb_ecg(), ClinicalContext())
    assert cs.rbbb and not cs.lbbb and not cs.lafb and cs.bifascicular is False
    cs = classify_conduction(bifascicular_ecg(), ClinicalContext())
    assert cs.rbbb and cs.lafb and cs.bifascicular


def test_conduction_incomplete_rbbb_and_ivcd():
    ecg = rbbb_ecg(globals_={"qrs_ms": 115.0})
    cs = classify_conduction(ecg, ClinicalContext())
    assert cs.incomplete_rbbb and not cs.rbbb
    cs = classify_conduction(make_ecg(globals_={"qrs_ms": 125.0}), ClinicalContext())
    assert cs.ivcd and cs.wide_qrs and not cs.lbbb and not cs.rbbb


def test_conduction_lvh_cornell_is_sex_specific():
    # RaVL 1.2 + SV3 1.0 = 2.2 mV: > 2.0 (women) but not > 2.8 (men)
    ecg = make_ecg({"aVL": {"r_amp": 1.2}})
    assert classify_conduction(ecg, ClinicalContext(sex=Sex.FEMALE)).lvh_cornell is True
    assert classify_conduction(ecg, ClinicalContext(sex=Sex.MALE)).lvh_cornell is False
    assert classify_conduction(lvh_ecg(), ClinicalContext()).lvh_sokolow_lyon is True


def test_conduction_pacing_clears_bundle_branch_flags():
    cs = classify_conduction(paced_ecg(), ClinicalContext())
    assert cs.ventricular_paced and not cs.lbbb and not cs.rbbb


def test_conduction_overrides():
    cs = classify_conduction(make_ecg(), ClinicalContext(conduction_overrides={"lbbb": True}))
    assert cs.lbbb and "set by clinical override" in cs.reasons["lbbb"]
    with pytest.raises(KeyError):
        classify_conduction(make_ecg(), ClinicalContext(conduction_overrides={"no_such_flag": True}))


def test_qrs_axis_from_leads():
    ecg = make_ecg(globals_={"qrs_axis_deg": None})
    # I area (0.8-0.05-0.1)*30 = 19.5, aVF area (0.8-0.04-0.15)*30 = 18.3 -> atan2 = 43.2 deg
    assert qrs_axis_from_leads(ecg) == pytest.approx(43.18, abs=0.1)
    assert classify_conduction(ecg).qrs_axis_deg == pytest.approx(43.18, abs=0.1)


def test_all_bibliography_references_have_verified_identifier():
    from omi_rules.rules import refs
    from omi_rules.rules.base import Reference

    all_refs = [v for v in vars(refs).values() if isinstance(v, Reference)]
    assert len(all_refs) >= 40
    for ref in all_refs:
        assert ref.doi or ref.pmid, f"Reference {ref.key} lacks both DOI and PMID"
    assert "Talebi S" in refs.HASSEN2014.citation
    assert "1326.e3" in refs.DURANT2015.citation
    assert "Bracey A" in refs.GOSS2025.citation and "2025;91:153931" in refs.GOSS2025.citation
