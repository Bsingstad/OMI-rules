"""T-wave based OMI patterns.

* ``hyperacute_t_waves``   - HATW score, Meyers et al. JACC Adv 2025 (published equations).
* ``de_winter``            - de Winter pattern (de Winter 2008; Verouden 2009).
* ``wellens_type_a`` / ``wellens_type_b`` - Wellens syndrome (de Zwaan 1982/1989; Rhinehardt 2002).
* ``avl_t_inversion``      - T inversion in aVL as early sign of inferior OMI (Hassen 2014).
* ``precordial_t_imbalance`` - upright T in V1 taller than in V6 (Manno 1983).
* ``t_pseudonormalization``- previously inverted T waves now upright (needs prior ECG).
* ``inverted_u_waves``     - negative U waves in V2-V5 (Gerson 1979).
"""
from __future__ import annotations

import math
from typing import Optional

from ..leads import contiguous_pairs
from ..models import LeadMeasurement, Symptoms, TMorphology
from . import helpers as h
from . import refs
from .base import Category, EvidenceLevel, Rule, RuleContext, Status, register

# =============================================================================================
# Hyperacute T waves - HATW score (Meyers HP et al. JACC Adv 2025;4:102120, Figure 2)
# =============================================================================================
#: lead group -> (intercept, w_magnitude, w_symmetry,
#:                (a_area, b_qrs, c) for magnitude, (d_peak_to_end, e_time_to_peak, f) for symmetry)
HATW_MODELS = {
    "limb": (-10.529, 9.940, 5.913, (0.069, -1.103, -0.509), (0.046, -0.022, -0.952)),
    "V2-V3": (-6.610, 7.439, 2.869, (0.049, -2.067, -0.043), (0.069, -0.046, 0.313)),
    "V4-V6": (-8.012, 8.288, 3.723, (0.083, -2.216, 0.047), (0.157, -0.034, -10.362)),
}
HATW_LEAD_GROUP = {"I": "limb", "II": "limb", "III": "limb", "aVL": "limb", "aVF": "limb",
                   "V2": "V2-V3", "V3": "V2-V3", "V4": "V4-V6", "V5": "V4-V6", "V6": "V4-V6"}
# aVR and V1 are not scored (aVR: not applicable; V1: too few HATW annotations in derivation).


def _sigmoid(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-x)) if x > -700 else 0.0


def hatw_score(group: str, t_area_mv_ms: float, qrs_amp_mv: float, t_peak_to_end_ms: float,
               t_time_to_peak_ms: float) -> float:
    """Per-lead HATW score in [0, 1].

    Inputs as defined by Meyers et al. 2025: T-wave area from the J point to T end (mV*ms),
    total QRS amplitude (maximum to minimum, mV), T peak-to-end time and J-to-T-peak time (ms).
    """
    b0, wm, ws, (a, b, c), (d, e, f) = HATW_MODELS[group]
    magnitude = _sigmoid(a * t_area_mv_ms + b * qrs_amp_mv + c)
    symmetry = _sigmoid(d * t_peak_to_end_ms + e * t_time_to_peak_ms + f)
    return _sigmoid(b0 + wm * magnitude + ws * symmetry)


def hatw_lead_eligibility(lm: LeadMeasurement) -> tuple[Optional[bool], str]:
    """Per-lead eligibility (Meyers 2025, criteria 1 and 3-5; QRS width checked globally)."""
    if lm.lead not in HATW_LEAD_GROUP:
        return False, "lead not scored (aVR/V1/non-standard)"
    need = (lm.t_area, lm.qrs_peak_to_peak, lm.t_peak_to_end_ms, lm.t_peak_time_ms, lm.t_pos_amp)
    if any(v is None for v in need):
        return None, "measurements missing"
    if lm.qrs_peak_to_peak < 0.1:
        return False, "total QRS amplitude < 1 mm"
    if lm.t_pos_amp < 0.1:
        return False, "positive T amplitude < 1 mm"
    if lm.t_peak_time_ms < 40 or lm.t_peak_to_end_ms < 40:
        return False, "T start-to-peak or peak-to-end < 40 ms"
    if lm.t_pre_peak_dip is not None and lm.t_post_peak_dip is not None:
        if lm.t_pre_peak_dip < -0.05 or lm.t_post_peak_dip < -0.10:
            return False, "T wave inverted/biphasic (dip criteria)"
    elif lm.t_morphology not in (TMorphology.UPRIGHT,):
        return False, "T wave not upright"
    return True, ""


@register
class HyperacuteTWaves(Rule):
    id = "hyperacute_t_waves"
    name = "Hyperacute T waves (HATW score)"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    description = ("Per-lead HATW score (Meyers et al. 2025) from T-wave magnitude (area J->T end relative "
                   "to total QRS amplitude) and symmetry (T peak-to-end vs J-to-peak) with lead-group "
                   "specific published coefficients; positive if 2 contiguous eligible leads have a mean "
                   "score >= 0.7 (validation: specificity 98.4%, sensitivity 20.7% for OMI without STEMI "
                   "criteria). Not applicable if QRS >= 110 ms. Borderline: mean >= 0.5.")
    references = (refs.MEYERS2025_HATW, refs.SMITH_MEYERS2023, refs.ACC2022, refs.RICCI2025)
    default_params = {"threshold": 0.7, "borderline_threshold": 0.5, "max_qrs_ms": 110.0}

    def evaluate(self, ctx: RuleContext):
        ecg, cs = ctx.ecg, ctx.conduction
        conf = h.depolarization_confounders(cs, rbbb=True)
        qrs = ecg.globals.qrs_ms
        if conf or (qrs is not None and qrs >= self.params["max_qrs_ms"]):
            return self.not_applicable("QRS >= 110 ms / bundle branch block / pacing (HATW score derived "
                                       "on narrow-QRS ECGs only)")
        scores, reasons = {}, {}
        for ld in HATW_LEAD_GROUP:
            lm = ecg.lead(ld)
            if lm is None:
                continue
            ok, why = hatw_lead_eligibility(lm)
            if ok:
                scores[ld] = hatw_score(HATW_LEAD_GROUP[ld], lm.t_area, lm.qrs_peak_to_peak,
                                        lm.t_peak_to_end_ms, lm.t_peak_time_ms)
            else:
                reasons[ld] = why
        if not scores and all(r == "measurements missing" for r in reasons.values()):
            return self.not_evaluable("T-wave area / timing measurements unavailable")
        pairs = [(a, b, (scores[a] + scores[b]) / 2) for a, b in contiguous_pairs(scores)]
        best = max(pairs, key=lambda x: x[2], default=None)
        crit = [self.crit("hatw_pair", "2 contiguous leads with mean HATW score >= threshold",
                          best is not None and best[2] >= self.params["threshold"],
                          leads=[best[0], best[1]] if best else [],
                          lead_scores={k: round(v, 3) for k, v in scores.items()},
                          best_pair_mean=round(best[2], 3) if best else None,
                          ineligible=reasons)]
        score = best[2] if best else 0.0
        if best and best[2] >= self.params["threshold"]:
            pos = sorted({x for a, b, m in pairs if m >= self.params["threshold"] for x in (a, b)},
                         key=list(HATW_LEAD_GROUP).index)
            caveats = ["differential: hyperkalaemia, LVH, early repolarisation, pericarditis, LV aneurysm"]
            return self.result(Status.PRESENT, crit, leads=pos, score=score,
                               territory=h.territory_from_leads(pos), caveats=caveats,
                               explanation=f"HATW score pair mean {best[2]:.2f} in {best[0]}-{best[1]}")
        if best and best[2] >= self.params["borderline_threshold"]:
            return self.result(Status.BORDERLINE, crit, leads=[best[0], best[1]], score=score * 0.5,
                               territory=h.territory_from_leads([best[0], best[1]]),
                               explanation=f"HATW score pair mean {best[2]:.2f} ({best[0]}-{best[1]}) "
                                           f"below 0.7")
        return self.result(Status.ABSENT, crit, score=0.0,
                           explanation="no contiguous leads with hyperacute T-wave score")


# =============================================================================================
@register
class DeWinter(Rule):
    id = "de_winter"
    name = "de Winter pattern"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.VALIDATED
    territory = "proximal LAD"
    description = ("1-3 mm up-sloping J-point ST depression in precordial leads continuing into tall, "
                   "positive, symmetrical T waves (>= 2 contiguous precordial leads), usually with 1-2 mm "
                   "STE in aVR and without precordial STE. ~2% of anterior MI; proximal LAD occlusion. "
                   "'Tall' is operationalised as T >= 0.5 mV and >= 50% of the QRS amplitude.")
    references = (refs.DEWINTER2008, refs.VEROUDEN2009, refs.RICCI2025)
    default_params = {"std_mv": 0.1, "max_std_mv": 0.3, "borderline_std_mv": 0.05, "tall_t_mv": 0.5,
                      "tall_t_ratio": 0.5, "min_upslope_mv_per_s": 0.5, "avr_ste_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg, cs = ctx.ecg, ctx.conduction
        conf = h.depolarization_confounders(cs, rbbb=True)
        if conf:
            return self.not_applicable(f"{', '.join(conf)}")
        p = self.params
        prec = ("V1", "V2", "V3", "V4", "V5", "V6")

        def tall_t(lm):
            # tall AND disproportionate to the QRS (normal V2-V3 T waves are often 5-8 mm)
            if lm.t_pos_amp is None or not lm.qrs_peak_to_peak:
                return None
            return (lm.t_pos_amp >= p["tall_t_mv"]
                    and lm.t_pos_amp >= p["tall_t_ratio"] * lm.qrs_peak_to_peak)

        def dw(lm, std):
            return (lm.st_j is not None and -p["max_std_mv"] <= lm.st_j <= -std
                    and lm.st_slope is not None
                    and lm.st_slope >= p["min_upslope_mv_per_s"] and tall_t(lm)
                    and lm.t_morphology in (TMorphology.UPRIGHT, TMorphology.BIPHASIC_NEG_POS))

        full = h.contiguous_subset(h.leads_meeting(ecg, prec, lambda lm: dw(lm, p["std_mv"])))
        weak = h.leads_meeting(ecg, prec, lambda lm: dw(lm, p["borderline_std_mv"]))
        prec_ste = h.ste_leads(ecg, prec, 0.1)
        avr = ecg.value("aVR", "st_j")
        crit = [self.crit("upsloping_std_tall_t", "up-sloping STD 1-3 mm into tall T in >= 2 contiguous "
                          "precordial leads", bool(full), full),
                self.crit("avr_ste", "STE in aVR (supportive)", None if avr is None else avr >= p["avr_ste_mv"],
                          ["aVR"], st_mm=h.to_mm(avr)),
                self.crit("no_precordial_ste", "no precordial STE >= 1 mm", not prec_ste, prec_ste)]
        if full:
            return self.result(Status.PRESENT, crit, leads=full,
                               explanation=f"up-sloping ST depression into tall T waves in {', '.join(full)}")
        if weak:
            return self.result(Status.BORDERLINE, crit, leads=weak,
                               explanation=f"de Winter-like morphology (incomplete) in {', '.join(weak)}")
        return self.result(Status.ABSENT, crit, explanation="no de Winter morphology")


# =============================================================================================
class _WellensBase(Rule):
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.VALIDATED
    territory = "proximal LAD (reperfused occlusion / critical stenosis)"
    references = (refs.DEZWAAN1982, refs.DEZWAAN1989, refs.RHINEHARDT2002, refs.RICCI2025)
    default_params = {"max_st_mv": 0.1, "min_r_mv": 0.1, "q_mv": -0.1}

    def _common(self, ctx: RuleContext):
        ecg = ctx.ecg
        p = self.params
        st_ok = all((ecg.value(ld, "st_j") or 0) < p["max_st_mv"] for ld in ("V2", "V3"))
        no_q = all((lm := ecg.lead(ld)) is None or ((lm.q_amp or 0) > p["q_mv"] and (lm.r_amp or 0) > 0.025)
                   for ld in ("V1", "V2", "V3", "V4"))
        r_ok = all((ecg.value(ld, "r_amp") or 0) >= p["min_r_mv"] for ld in ("V2", "V3"))
        crit = [self.crit("st_isoelectric", "ST in V2-V3 isoelectric or minimally elevated (< 1 mm)", st_ok,
                          ["V2", "V3"]),
                self.crit("no_q", "no precordial Q/QS waves", no_q, ["V1", "V2", "V3", "V4"]),
                self.crit("r_progression", "preserved R waves in V2-V3", r_ok, ["V2", "V3"])]
        caveats = []
        s = ctx.clinical.symptoms
        if s == Symptoms.ONGOING:
            caveats.append("Wellens is defined in the pain-free state; with ongoing pain an inverted/biphasic "
                           "T may pseudo-normalise on re-occlusion - repeat ECG")
        elif s == Symptoms.UNKNOWN:
            caveats.append("symptom status unknown (Wellens requires recently resolved chest pain)")
        caveats.append("differential: LVH strain, PE (TWI V1-V4 + III), Takotsubo, CNS events, "
                       "persistent juvenile T waves")
        return crit, st_ok and no_q and r_ok, caveats

    def _conf(self, ctx):
        return h.depolarization_confounders(ctx.conduction, rbbb=True)

    @staticmethod
    def _status_for_symptoms(ctx) -> Status:
        """Wellens syndrome is defined in a patient whose angina has resolved (pain-free).
        Without that context the ECG finding alone is reported as borderline ('Wellens-like')."""
        return Status.PRESENT if ctx.clinical.symptoms == Symptoms.PAIN_FREE else Status.BORDERLINE


@register
class WellensA(_WellensBase):
    id = "wellens_type_a"
    name = "Wellens syndrome - type A (biphasic T)"
    description = ("Biphasic T waves with initial positivity and terminal negativity in V2 and V3, "
                   "isoelectric or minimally elevated ST (< 1 mm), no precordial Q waves, preserved R "
                   "progression, in a patient with recently resolved angina. Present only when the "
                   "clinical context is 'pain_free'; otherwise borderline ('Wellens-like').")
    default_params = {**_WellensBase.default_params, "terminal_neg_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        if self._conf(ctx):
            return self.not_applicable(", ".join(self._conf(ctx)))
        ecg = ctx.ecg
        bip = h.leads_meeting(ecg, ("V1", "V2", "V3", "V4"),
                              lambda lm: lm.t_morphology == TMorphology.BIPHASIC_POS_NEG
                              and (lm.t_neg_amp or 0) <= -self.params["terminal_neg_mv"])
        core = [x for x in bip if x in ("V2", "V3")]
        crit, common_ok, caveats = self._common(ctx)
        crit.insert(0, self.crit("biphasic_t", "biphasic (+/-) T in V2 and V3", len(core) == 2, bip))
        if len(core) == 2 and common_ok:
            status = self._status_for_symptoms(ctx)
            return self.result(status, crit, leads=bip, caveats=caveats,
                               explanation=f"biphasic (+/-) T waves in {', '.join(bip)}"
                                           + ("" if status == Status.PRESENT else " (symptom context not pain-free)"))
        if core:
            return self.result(Status.BORDERLINE, crit, leads=bip, caveats=caveats,
                               explanation=f"biphasic T in {', '.join(core)} but not all Wellens criteria met")
        return self.result(Status.ABSENT, crit, explanation="no Wellens A T waves")


@register
class WellensB(_WellensBase):
    id = "wellens_type_b"
    name = "Wellens syndrome - type B (deep T inversion)"
    description = ("Deep, symmetric T-wave inversion in V2-V3 (operationalised as >= 2 mm; 1-2 mm "
                   "borderline), isoelectric or minimally elevated ST (< 1 mm), no precordial Q waves, "
                   "preserved R progression, in a patient with recently resolved angina. Present only "
                   "when the clinical context is 'pain_free'; otherwise borderline ('Wellens-like').")
    default_params = {**_WellensBase.default_params, "deep_twi_mv": 0.2, "twi_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        if self._conf(ctx):
            return self.not_applicable(", ".join(self._conf(ctx)))
        ecg, p = ctx.ecg, self.params

        def inv(thr):
            return h.leads_meeting(ecg, ("V1", "V2", "V3", "V4"),
                                   lambda lm: lm.t_morphology == TMorphology.INVERTED
                                   and lm.t_neg_amp is not None and lm.t_neg_amp <= -thr)

        deep, mod = inv(p["deep_twi_mv"]), inv(p["twi_mv"])
        crit, common_ok, caveats = self._common(ctx)
        crit.insert(0, self.crit("deep_twi", "T inversion >= 2 mm in V2 and V3", {"V2", "V3"} <= set(deep), deep,
                                 t_neg_mm={ld: h.to_mm(ecg.value(ld, "t_neg_amp")) for ld in ("V2", "V3")}))
        if {"V2", "V3"} <= set(deep) and common_ok:
            status = self._status_for_symptoms(ctx)
            return self.result(status, crit, leads=deep, caveats=caveats,
                               explanation=f"deep T inversion in {', '.join(deep)}"
                                           + ("" if status == Status.PRESENT else " (symptom context not pain-free)"))
        if {"V2", "V3"} & set(mod) and len(h.contiguous_subset(mod)) >= 2:
            return self.result(Status.BORDERLINE, crit, leads=mod, caveats=caveats,
                               explanation=f"T inversion in {', '.join(mod)} (depth/criteria incomplete)")
        return self.result(Status.ABSENT, crit, explanation="no Wellens B T inversion")


# =============================================================================================
@register
class AVLTInversion(Rule):
    id = "avl_t_inversion"
    name = "T inversion in aVL (early inferior OMI sign)"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.EXPERT
    territory = "inferior (RCA/LCx)"
    description = ("New T-wave inversion in aVL with an upright-dominant aVL QRS may be the earliest "
                   "reciprocal sign of inferior OMI (Hassen 2014; Bischof 2016). Supportive only.")
    references = (refs.HASSEN2014, refs.BISCHOF2016)
    default_params = {"twi_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        lm = ctx.ecg.lead("aVL")
        if lm is None or lm.t_neg_amp is None or lm.qrs_polarity is None:
            return self.not_evaluable("aVL not measured")
        if h.depolarization_confounders(ctx.conduction, rbbb=False, lvh=True):
            return self.not_applicable("LBBB / pacing / LVH")
        inv = lm.t_morphology in (TMorphology.INVERTED, TMorphology.BIPHASIC_POS_NEG) and \
            lm.t_neg_amp <= -self.params["twi_mv"]
        crit = [self.crit("avl_twi", "T inversion in aVL with positive-dominant QRS", inv and lm.qrs_polarity > 0,
                          ["aVL"])]
        if inv and lm.qrs_polarity > 0:
            return self.result(Status.PRESENT, crit, leads=["aVL"],
                               explanation="T inversion in aVL despite positive QRS")
        return self.result(Status.ABSENT, crit)


@register
class PrecordialTImbalance(Rule):
    id = "precordial_t_imbalance"
    name = "Loss of precordial T-wave balance (T V1 > T V6)"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.SINGLE_STUDY
    description = ("Upright T wave in V1 taller than the T wave in V6 - associated with coronary artery "
                   "disease (Manno 1983). Non-specific supportive sign.")
    references = (refs.MANNO1983,)
    default_params = {"min_tv1_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        v1, v6 = ctx.ecg.lead("V1"), ctx.ecg.lead("V6")
        if v1 is None or v6 is None or v1.t_pos_amp is None or v6.t_dominant_amp is None:
            return self.not_evaluable("V1/V6 T amplitude unavailable")
        if h.depolarization_confounders(ctx.conduction, rbbb=True, lvh=True):
            return self.not_applicable("bundle branch block / pacing / LVH")
        ok = (v1.t_morphology == TMorphology.UPRIGHT and v1.t_pos_amp >= self.params["min_tv1_mv"]
              and v1.t_pos_amp > v6.t_dominant_amp)
        crit = [self.crit("tv1_gt_tv6", "upright T V1 > T V6", ok, ["V1", "V6"],
                          tv1_mm=h.to_mm(v1.t_pos_amp), tv6_mm=h.to_mm(v6.t_dominant_amp))]
        return self.result(Status.PRESENT if ok else Status.ABSENT, crit, leads=["V1", "V6"] if ok else [],
                           explanation="T in V1 taller than in V6" if ok else "")


@register
class TPseudonormalization(Rule):
    id = "t_pseudonormalization"
    name = "T-wave pseudo-normalisation (vs prior ECG)"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.EXPERT
    description = ("T waves that were inverted on a prior ECG (e.g. reperfusion/Wellens T waves) and are "
                   "now upright in >= 2 contiguous leads - suggests re-occlusion in the right clinical "
                   "context. Requires a prior ECG.")
    references = (refs.RICCI2025, refs.RHINEHARDT2002)
    default_params = {"prior_twi_mv": 0.1, "now_upright_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        if ctx.prior is None:
            return self.not_evaluable("no prior ECG supplied")
        p = self.params
        leads = []
        for ld, lm in ctx.ecg.leads.items():
            old = ctx.prior.lead(ld)
            if ld == "aVR" or old is None or old.t_neg_amp is None or lm.t_pos_amp is None:
                continue
            was_inv = old.t_morphology in (TMorphology.INVERTED, TMorphology.BIPHASIC_POS_NEG) and \
                old.t_neg_amp <= -p["prior_twi_mv"]
            now_up = lm.t_morphology == TMorphology.UPRIGHT and lm.t_pos_amp >= p["now_upright_mv"]
            if was_inv and now_up:
                leads.append(ld)
        leads = h.contiguous_subset(leads)
        crit = [self.crit("pseudonormalized", "inverted -> upright T in >= 2 contiguous leads", bool(leads), leads)]
        if leads:
            return self.result(Status.PRESENT, crit, leads=leads, territory=h.territory_from_leads(leads),
                               caveats=["interpret with symptoms: re-occlusion vs resolution of old changes"],
                               explanation=f"T waves pseudo-normalised in {', '.join(leads)}")
        return self.result(Status.ABSENT, crit)


@register
class InvertedUWaves(Rule):
    id = "inverted_u_waves"
    name = "Inverted U waves (V2-V5)"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.EXPERT
    territory = "LAD"
    description = ("Negative U waves in >= 2 contiguous leads of V2-V5 - described as a marker of LAD "
                   "ischaemia/stenosis (Gerson 1979). Low-amplitude, measurement-sensitive sign.")
    references = (refs.GERSON1979,)
    default_params = {"u_neg_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        vals = ctx.ecg.values(("V2", "V3", "V4", "V5"), "u_amp")
        if not vals:
            return self.not_evaluable("U waves not measured")
        leads = h.contiguous_subset([ld for ld, v in vals.items() if v <= -self.params["u_neg_mv"]])
        crit = [self.crit("neg_u", "U wave <= -0.5 mm in >= 2 contiguous of V2-V5", bool(leads), leads)]
        return self.result(Status.PRESENT if leads else Status.ABSENT, crit, leads=leads,
                           explanation=f"inverted U waves in {', '.join(leads)}" if leads else "")
