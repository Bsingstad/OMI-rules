"""STEMI/OMI mimics and differentiating rules.

* ``lv_aneurysm_mimic``      - T/QRS rules (Smith 2005; Klein 2015).
* ``lvh_ste_mimic`` / ``lvh_disproportionate_ste`` - STE/QRS proportionality in LVH (Armstrong 2012).
* ``early_repolarization_pattern`` - J-wave consensus (Macfarlane 2015).
* ``pericarditis_pattern``   - diffuse STE without reciprocity, PR depression, II >= III (Bischof 2016).
* ``brugada_type1``          - coved STE >= 2 mm in V1/V2 (ESC 2022 VA guidelines).
* ``hyperkalemia_t_waves``   - narrow-based peaked T waves (inferred operationalisation).
* ``takotsubo_pattern``      - STD in aVR without STE in V1 (Kosuge 2010).
"""
from __future__ import annotations

from ..models import TMorphology
from . import helpers as h
from . import refs
from .base import Category, EvidenceLevel, Rule, RuleContext, Status, register

V1_V4 = ("V1", "V2", "V3", "V4")


def _largest_qrs_wave(lm) -> float | None:
    if lm.qrs_positive is None or lm.qrs_negative is None:
        return None
    return max(lm.qrs_positive, abs(lm.qrs_negative))


@register
class LVAneurysmMimic(Rule):
    id = "lv_aneurysm_mimic"
    name = "LV aneurysm morphology (persistent STE with Q waves)"
    category = Category.MIMIC
    evidence_level = EvidenceLevel.VALIDATED
    description = ("Anterior STE with Q/QS waves in V1-V4: acute MI is favoured if sum(T V1-V4)/sum(QRS "
                   "V1-V4) > 0.22 or any single lead T/QRS >= 0.36 (Smith 2005; Klein 2015); otherwise "
                   "the ECG is consistent with LV aneurysm (old infarct). QRS amplitude = largest single "
                   "QRS deflection (operationalisation).")
    references = (refs.KLEIN2015, refs.SMITH2005)
    default_params = {"sum_ratio": 0.22, "lead_ratio": 0.36, "ste_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        if h.depolarization_confounders(ctx.conduction, rbbb=False):
            return self.not_applicable("LBBB / pacing / wide QRS")
        ste = h.ste_leads(ecg, V1_V4, self.params["ste_mv"])
        q = h.leads_meeting(ecg, V1_V4, lambda lm: (lm.q_amp or 0) <= -0.1
                            or ((lm.q_amp or 0) < 0 and (lm.r_amp or 0) < 0.025))
        if not ste or not q:
            return self.not_applicable("requires anterior STE with Q/QS waves in V1-V4")
        t_sum = qrs_sum = 0.0
        lead_ratios = {}
        for ld in V1_V4:
            lm = ecg.lead(ld)
            qa = _largest_qrs_wave(lm) if lm is not None else None
            if lm is None or qa is None or lm.t_pos_amp is None or qa <= 0:
                continue
            t_sum += lm.t_pos_amp
            qrs_sum += qa
            lead_ratios[ld] = lm.t_pos_amp / qa
        if not lead_ratios:
            return self.not_evaluable("T/QRS amplitudes unavailable")
        sum_ratio = t_sum / qrs_sum
        acute = sum_ratio > self.params["sum_ratio"] or max(lead_ratios.values()) >= self.params["lead_ratio"]
        crit = [self.crit("sum_ratio", "sum T/QRS V1-V4 > 0.22 (favours acute MI)",
                          sum_ratio > self.params["sum_ratio"], list(lead_ratios), sum_ratio=sum_ratio),
                self.crit("lead_ratio", "any lead T/QRS >= 0.36 (favours acute MI)",
                          max(lead_ratios.values()) >= self.params["lead_ratio"], list(lead_ratios),
                          ratios={k: round(v, 3) for k, v in lead_ratios.items()})]
        if not acute:
            return self.result(Status.PRESENT, crit, leads=ste + q,
                               explanation=f"low T/QRS ratios (sum {sum_ratio:.2f}) - consistent with LV "
                                           "aneurysm rather than acute anterior OMI")
        return self.result(Status.ABSENT, crit, explanation=f"T/QRS ratios favour acute MI (sum {sum_ratio:.2f})")


class _LVHBase(Rule):
    references = (refs.ARMSTRONG2012, refs.HANCOCK2009)
    default_params = {"ratio": 0.25, "ste_mv": 0.1, "denominator": "qrs_peak_to_peak"}

    def _ratios(self, ctx: RuleContext):
        ecg, p = ctx.ecg, self.params
        out = {}
        for ld in ("V1", "V2", "V3"):
            lm = ecg.lead(ld)
            if lm is None or lm.st_j is None or lm.st_j < p["ste_mv"]:
                continue
            den = lm.qrs_peak_to_peak if p["denominator"] == "qrs_peak_to_peak" else abs(lm.s_amp or 0)
            if den:
                out[ld] = lm.st_j / den
        return out

    def _applicable(self, ctx: RuleContext):
        cs = ctx.conduction
        if not cs.lvh:
            return "no LVH voltage criteria"
        if cs.lbbb or cs.ventricular_paced:
            return "LBBB / pacing"
        return None


@register
class LVHSTEMimic(_LVHBase):
    id = "lvh_ste_mimic"
    name = "LVH with proportionate anterior ST elevation"
    category = Category.MIMIC
    evidence_level = EvidenceLevel.SINGLE_STUDY
    description = ("LVH by voltage with STE >= 1 mm in V1-V3 that is < 25% of the QRS (R-S) magnitude in "
                   "every such lead - STE proportionate to the QRS, consistent with LVH repolarisation "
                   "(Armstrong 2012).")

    def evaluate(self, ctx: RuleContext):
        why = self._applicable(ctx)
        if why:
            return self.not_applicable(why)
        r = self._ratios(ctx)
        if not r:
            return self.not_applicable("no STE >= 1 mm in V1-V3")
        prop = all(v < self.params["ratio"] for v in r.values())
        crit = [self.crit("proportionate", "STE/QRS < 25% in all STE leads V1-V3", prop, list(r),
                          ratios={k: round(v, 3) for k, v in r.items()})]
        if prop:
            return self.result(Status.PRESENT, crit, leads=list(r),
                               explanation="anterior STE proportionate to large QRS (LVH)")
        return self.result(Status.ABSENT, crit)


@register
class LVHDisproportionateSTE(_LVHBase):
    id = "lvh_disproportionate_ste"
    name = "LVH with disproportionate anterior ST elevation"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    territory = "LAD"
    description = ("In LVH by voltage, STE >= 25% of the QRS (R-S) magnitude in any of V1-V3 suggests "
                   "STEMI/OMI (Armstrong 2012: median ratio 25% in culprit vs 9.2% without; single "
                   "registry, n=79).")

    def evaluate(self, ctx: RuleContext):
        why = self._applicable(ctx)
        if why:
            return self.not_applicable(why)
        r = self._ratios(ctx)
        if not r:
            return self.not_applicable("no STE >= 1 mm in V1-V3")
        hit = [ld for ld, v in r.items() if v >= self.params["ratio"]]
        crit = [self.crit("disproportionate", "STE/QRS >= 25% in any of V1-V3", bool(hit), hit,
                          ratios={k: round(v, 3) for k, v in r.items()})]
        if hit:
            return self.result(Status.PRESENT, crit, leads=hit,
                               explanation=f"STE disproportionate to QRS in {', '.join(hit)} despite LVH")
        return self.result(Status.ABSENT, crit)


@register
class EarlyRepolarizationPattern(Rule):
    id = "early_repolarization_pattern"
    name = "Early repolarisation pattern (J waves)"
    category = Category.MIMIC
    evidence_level = EvidenceLevel.GUIDELINE
    description = ("J-point elevation >= 0.1 mV with terminal QRS notching or slurring in >= 2 contiguous "
                   "inferior and/or lateral leads (excluding V1-V3), QRS < 120 ms (Macfarlane 2015 "
                   "consensus). Benign variant - does NOT exclude superimposed OMI.")
    references = (refs.MACFARLANE2015,)
    default_params = {"j_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        if h.depolarization_confounders(ctx.conduction, rbbb=True):
            return self.not_applicable("QRS >= 120 ms / conduction abnormality")
        leads = ("I", "aVL", "II", "III", "aVF", "V4", "V5", "V6")
        if all(ecg.value(ld, "j_wave") is None for ld in leads):
            return self.not_evaluable("J-wave detection unavailable")

        def er(lm):
            amp = lm.j_wave_amp if lm.j_wave_amp is not None else lm.st_j
            return bool(lm.j_wave) and amp is not None and amp >= self.params["j_mv"]

        hit = h.contiguous_subset(h.leads_meeting(ecg, leads, er) + [])
        # V4-V6 are contiguous with each other; I/aVL and inferior leads by group
        crit = [self.crit("j_waves", "J wave >= 0.1 mV in >= 2 contiguous inferior/lateral leads", bool(hit), hit)]
        if hit:
            return self.result(Status.PRESENT, crit, leads=hit, caveats=["does not exclude OMI"],
                               explanation=f"J-point notching/slurring in {', '.join(hit)}")
        return self.result(Status.ABSENT, crit)


@register
class PericarditisPattern(Rule):
    id = "pericarditis_pattern"
    name = "Acute pericarditis pattern"
    category = Category.MIMIC
    evidence_level = EvidenceLevel.EXPERT
    description = ("Diffuse ST elevation (>= 1 mm in >= 5 leads across >= 2 territories) without "
                   "reciprocal ST depression (except aVR/V1), no ST depression in aVL, STE in II >= III, "
                   "and PR-segment depression (>= 0.5 mm in >= 2 leads) or STE II >= III (Adler 2015; "
                   "Bischof 2016). ST depression in aVL argues strongly against pericarditis.")
    references = (refs.ADLER2015, refs.BISCHOF2016)
    default_params = {"ste_mv": 0.1, "min_ste_leads": 5, "pr_dep_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg, p = ctx.ecg, self.params
        if h.depolarization_confounders(ctx.conduction, rbbb=True, lvh=True):
            return self.not_applicable("conduction abnormality / LVH")
        leads = [ld for ld in ecg.leads if ld not in ("aVR", "V1") and ld in
                 ("I", "II", "III", "aVL", "aVF", "V2", "V3", "V4", "V5", "V6")]
        ste = h.ste_leads(ecg, leads, p["ste_mv"])
        terrs = {t for t in ("inferior", "lateral", "anterior") if set(ste) & set(
            {"inferior": h.INFERIOR, "lateral": h.LATERAL, "anterior": ("V2", "V3", "V4")}[t])}
        std = h.std_leads(ecg, leads, 0.05)
        pr = h.leads_meeting(ecg, leads, lambda lm: lm.pr_deviation is not None and lm.pr_deviation <= -p["pr_dep_mv"])
        s2, s3 = ecg.value("II", "st_j"), ecg.value("III", "st_j")
        ii_ge_iii = s2 is not None and s3 is not None and s2 >= s3
        diffuse = len(ste) >= p["min_ste_leads"] and len(terrs) >= 2
        crit = [self.crit("diffuse_ste", "STE >= 1 mm in >= 5 leads, >= 2 territories", diffuse, ste),
                self.crit("no_reciprocal", "no STD outside aVR/V1", not std, std),
                self.crit("pr_depression", "PR depression in >= 2 leads", len(pr) >= 2, pr),
                self.crit("ii_ge_iii", "STE II >= III", ii_ge_iii, ["II", "III"])]
        if diffuse and not std and (len(pr) >= 2 or ii_ge_iii):
            return self.result(Status.PRESENT, crit, leads=ste,
                               caveats=["pericarditis is a diagnosis of exclusion in suspected ACS"],
                               explanation="diffuse STE without reciprocal STD"
                                           + (", PR depression" if len(pr) >= 2 else ""))
        return self.result(Status.ABSENT, crit)


@register
class BrugadaType1(Rule):
    id = "brugada_type1"
    name = "Brugada type 1 pattern"
    category = Category.MIMIC
    evidence_level = EvidenceLevel.GUIDELINE
    description = ("Coved ST elevation >= 2 mm at the J point in V1 and/or V2 descending into a negative "
                   "T wave (ESC 2022 ventricular arrhythmia guidelines). Mimics anterior STEMI.")
    references = (refs.ZEPPENFELD2022,)
    default_params = {"j_mv": 0.2}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        if ctx.conduction.lbbb or ctx.conduction.ventricular_paced:
            return self.not_applicable("LBBB / pacing")

        def coved(lm):
            return (lm.st_j is not None and lm.st_j >= self.params["j_mv"] and lm.st_j80 is not None
                    and lm.st_j80 < lm.st_j and lm.t_neg_amp is not None and lm.t_neg_amp < -0.05
                    and lm.t_morphology in (TMorphology.INVERTED, TMorphology.BIPHASIC_POS_NEG))

        hit = h.leads_meeting(ecg, ("V1", "V2"), coved)
        crit = [self.crit("coved", "coved STE >= 2 mm with negative T in V1/V2", bool(hit), hit)]
        if hit:
            return self.result(Status.PRESENT, crit, leads=hit, explanation=f"coved STE in {', '.join(hit)}",
                               caveats=["anterior OMI with RBBB can mimic; correlate clinically"])
        return self.result(Status.ABSENT, crit)


@register
class HyperkalemiaTWaves(Rule):
    id = "hyperkalemia_t_waves"
    name = "Hyperkalaemia-type peaked T waves"
    category = Category.MIMIC
    evidence_level = EvidenceLevel.EXPERT
    description = ("Tall, narrow-based, symmetric ('tented') T waves in >= 2 precordial leads: T >= 0.5 mV "
                   "(or >= R amplitude), full width at half maximum <= 90 ms and ascending/descending "
                   "ratio <= 1.3. Inferred operationalisation of the classic description (narrow base "
                   "distinguishes them from broad hyperacute T waves). Check potassium.")
    references = (refs.LEVIS2013, refs.SMITH_MEYERS2023)
    default_params = {"t_mv": 0.5, "max_fwhm_ms": 90.0, "max_asym": 1.3}

    def evaluate(self, ctx: RuleContext):
        ecg, p = ctx.ecg, self.params

        def peaked(lm):
            if lm.t_pos_amp is None or lm.t_fwhm_ms is None:
                return None
            tall = lm.t_pos_amp >= p["t_mv"] or (lm.r_amp is not None and lm.t_pos_amp >= lm.r_amp > 0)
            sym = lm.t_asc_desc_ratio is None or lm.t_asc_desc_ratio <= p["max_asym"]
            return tall and lm.t_fwhm_ms <= p["max_fwhm_ms"] and sym

        hit = h.leads_meeting(ecg, ("V2", "V3", "V4", "V5", "V6"), peaked)
        if all(ecg.value(ld, "t_fwhm_ms") is None for ld in ("V2", "V3", "V4", "V5", "V6")):
            return self.not_evaluable("T-wave width not measured")
        crit = [self.crit("peaked_t", "tall narrow symmetric T in >= 2 precordial leads", len(hit) >= 2, hit)]
        if len(hit) >= 2:
            cav = ["QRS widening present"] if ctx.conduction.wide_qrs else []
            return self.result(Status.PRESENT, crit, leads=hit, caveats=cav + ["check serum potassium"],
                               explanation=f"narrow-based peaked T waves in {', '.join(hit)}")
        return self.result(Status.ABSENT, crit)


@register
class TakotsuboPattern(Rule):
    id = "takotsubo_pattern"
    name = "Takotsubo-favouring ECG (vs anterior STEMI)"
    category = Category.MIMIC
    evidence_level = EvidenceLevel.SINGLE_STUDY
    description = ("In patients with anterior ST elevation: ST depression in aVR together with absence of "
                   "ST elevation in V1 favours takotsubo syndrome over anterior STEMI (Kosuge 2010: "
                   "sensitivity 91%, specificity 96%; Japanese single-centre cohort).")
    references = (refs.KOSUGE2010,)
    default_params = {"anterior_ste_mv": 0.1, "avr_std_mv": 0.05, "v1_ste_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg, p = ctx.ecg, self.params
        if h.depolarization_confounders(ctx.conduction, rbbb=True):
            return self.not_applicable("conduction abnormality")
        ant = h.contiguous_subset(h.ste_leads(ecg, ("V2", "V3", "V4", "V5"), p["anterior_ste_mv"]))
        if not ant:
            return self.not_applicable("no anterior ST elevation")
        avr, v1 = ecg.value("aVR", "st_j"), ecg.value("V1", "st_j")
        if avr is None or v1 is None:
            return self.not_evaluable("aVR/V1 not measured")
        hit = avr <= -p["avr_std_mv"] and v1 < p["v1_ste_mv"]
        crit = [self.crit("avr_std", "STD in aVR", avr <= -p["avr_std_mv"], ["aVR"], st_mm=h.to_mm(avr)),
                self.crit("no_v1_ste", "no STE in V1", v1 < p["v1_ste_mv"], ["V1"], st_mm=h.to_mm(v1))]
        if hit:
            return self.result(Status.PRESENT, crit, leads=["aVR", "V1"] + ant,
                               caveats=["Kosuge criteria favour but do not prove takotsubo; angiography decides"],
                               explanation="anterior STE with aVR STD and no V1 STE")
        return self.result(Status.ABSENT, crit)
