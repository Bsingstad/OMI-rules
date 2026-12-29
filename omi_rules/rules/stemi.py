"""Guideline ST-elevation criteria and related guideline ECG signs.

* ``stemi_esc``            - ESC 2023 / 4th UDMI J-point STE in >= 2 contiguous leads.
* ``posterior_leads_ste``  - STE in V7-V9 (only if posterior leads were recorded).
* ``right_ventricular_ste``- STE in V3R/V4R (only if right-sided leads were recorded).
* ``subtle_ste_reciprocal``- sub-threshold STE with reciprocal ST depression (OMI paradigm).
* ``ischemic_std_twi``     - ESC/UDMI ischaemic ST depression / T-wave inversion (NSTE ischaemia).
* ``pathological_q_waves`` - 4th UDMI Q-wave criteria.
* ``dynamic_st_change``    - new ST deviation versus a prior ECG.
"""
from __future__ import annotations

from ..leads import POSTERIOR, RIGHT_SIDED, STANDARD_12, contiguous_pairs
from . import helpers as h
from . import refs
from .base import Category, EvidenceLevel, Rule, RuleContext, Status, register

#: leads in which STE is assessed for STEMI criteria (aVR is assessed separately)
STE_LEADS = tuple(ld for ld in STANDARD_12 if ld != "aVR")

#: ST-elevation territory -> leads where reciprocal ST depression is expected
RECIPROCAL = {
    "inferior": (("II", "III", "aVF"), ("I", "aVL")),
    "high_lateral": (("I", "aVL"), ("II", "III", "aVF")),
    "anterior": (("V1", "V2", "V3", "V4"), ("II", "III", "aVF")),
    "low_lateral": (("V5", "V6"), ("V1", "V2", "V3")),
}


def reciprocal_std(ecg, ste_leads, threshold_mv: float) -> dict[str, list[str]]:
    """{territory: [leads with reciprocal STD]} for territories that contain STE leads."""
    out = {}
    for terr, (members, recip) in RECIPROCAL.items():
        if set(ste_leads) & set(members):
            std = h.std_leads(ecg, recip, threshold_mv)
            if std:
                out[terr] = std
    return out


@register
class StemiESC(Rule):
    id = "stemi_esc"
    name = "STEMI criteria (ESC 2023 / 4th UDMI)"
    category = Category.STEMI
    evidence_level = EvidenceLevel.GUIDELINE
    description = ("New J-point ST elevation in >= 2 contiguous leads: >= 1 mm in all leads other than "
                   "V2-V3; in V2-V3 >= 2.5 mm (men < 40 y), >= 2 mm (men >= 40 y), >= 1.5 mm (women). "
                   "Not applicable in LBBB or ventricular pacing (use Sgarbossa-type rules). "
                   "Borderline: a contiguous pair reaching >= 75% of the thresholds, or one lead at "
                   "threshold with a contiguous lead >= 75%.")
    references = (refs.ESC2023, refs.UDMI4)
    default_params = {"unknown_sex_policy": "male_ge40", "borderline_fraction": 0.75,
                      "reciprocal_std_mv": 0.05, "min_measured_leads": 8}

    def evaluate(self, ctx: RuleContext):
        ecg, cs = ctx.ecg, ctx.conduction
        conf = h.depolarization_confounders(cs, rbbb=False, wide_qrs=False)
        if conf:
            return self.not_applicable(f"{', '.join(conf)} - STEMI millimetre criteria are not valid; "
                                       "see Sgarbossa / Barcelona rules")
        measured = [ld for ld in STE_LEADS if ecg.value(ld, "st_j") is not None]
        if len(measured) < self.params["min_measured_leads"]:
            return self.not_evaluable(f"J-point ST measured in only {len(measured)} leads")
        pol = self.params["unknown_sex_policy"]
        full = h.esc_ste_leads(ecg, measured, ctx.sex, ctx.age, pol)
        frac = h.esc_ste_leads(ecg, measured, ctx.sex, ctx.age, pol, scale=self.params["borderline_fraction"])
        pairs = contiguous_pairs(full)
        values = {ld: round(h.to_mm(ecg.value(ld, "st_j")), 2) for ld in measured}
        thresholds = {ld: round(h.to_mm(h.esc_ste_threshold_mv(ld, ctx.sex, ctx.age, pol)), 2)
                      for ld in measured}
        crit = [self.crit("ste_contiguous", "ESC threshold met in >= 2 contiguous leads", bool(pairs),
                          leads=h.contiguous_subset(full), st_mm=values, threshold_mm=thresholds)]
        caveats = []
        if ctx.sex is None:
            caveats.append(f"sex unknown - V2-V3 threshold policy '{pol}' used")
        if cs.lvh:
            caveats.append("LVH voltage present - STE may be secondary (ESC criteria assume no LVH); "
                           "see lvh_ste_proportionality")
        if cs.rbbb:
            caveats.append("RBBB present - STE in V1-V3 is abnormal in RBBB (secondary change is STD)")
        if pairs:
            ste_leads = h.contiguous_subset(full)
            recip = reciprocal_std(ecg, ste_leads, self.params["reciprocal_std_mv"])
            crit.append(self.crit("reciprocal_std", "reciprocal ST depression (supports OMI over mimics)",
                                  bool(recip), leads=[x for v in recip.values() for x in v]))
            expl = (f"ST elevation meeting ESC thresholds in {', '.join(ste_leads)}"
                    + ("; reciprocal ST depression in " + ", ".join(x for v in recip.values() for x in v)
                       if recip else "; no reciprocal ST depression"))
            return self.result(Status.PRESENT, crit, leads=ste_leads, explanation=expl, caveats=caveats,
                               territory=h.territory_from_leads(ste_leads))
        near_pairs = contiguous_pairs(frac)   # both leads of a contiguous pair >= 75% of threshold
        if near_pairs:
            leads = sorted({x for p in near_pairs for x in p}, key=STANDARD_12.index)
            return self.result(Status.BORDERLINE, crit, leads=leads, caveats=caveats,
                               explanation=f"ST elevation near (>= {self.params['borderline_fraction']:.0%}) "
                                           f"ESC thresholds in contiguous leads {', '.join(leads)}",
                               territory=h.territory_from_leads(leads))
        return self.result(Status.ABSENT, crit, explanation="ESC ST-elevation criteria not met",
                           caveats=caveats)


@register
class PosteriorLeadsSTE(Rule):
    id = "posterior_leads_ste"
    name = "Posterior-lead ST elevation (V7-V9)"
    category = Category.STEMI
    evidence_level = EvidenceLevel.GUIDELINE
    territory = "posterior (LCx / RCA)"
    description = ("ST elevation >= 0.5 mm (>= 1 mm in men < 40 y) in posterior leads V7-V9 "
                   "(>= 2 leads present; borderline if one lead). Requires recorded posterior leads.")
    references = (refs.ESC2023, refs.UDMI4)

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        avail = [ld for ld in POSTERIOR if ecg.value(ld, "st_j") is not None]
        if not avail:
            return self.not_evaluable("posterior leads V7-V9 not recorded")
        ste = h.esc_ste_leads(ecg, avail, ctx.sex, ctx.age)
        vals = {ld: round(h.to_mm(ecg.value(ld, "st_j")), 2) for ld in avail}
        crit = [self.crit("posterior_ste", "STE >= threshold in V7-V9", len(ste) >= 2, leads=ste, st_mm=vals)]
        if len(ste) >= 2:
            return self.result(Status.PRESENT, crit, leads=ste,
                               explanation=f"posterior ST elevation in {', '.join(ste)}")
        if len(ste) == 1:
            return self.result(Status.BORDERLINE, crit, leads=ste,
                               explanation=f"posterior ST elevation in a single lead ({ste[0]})")
        return self.result(Status.ABSENT, crit, explanation="no posterior-lead ST elevation")


@register
class RightVentricularSTE(Rule):
    id = "right_ventricular_ste"
    name = "Right-sided lead ST elevation (V3R/V4R)"
    category = Category.STEMI
    evidence_level = EvidenceLevel.GUIDELINE
    territory = "right ventricle (proximal RCA)"
    description = ("ST elevation >= 0.5 mm (>= 1 mm in men < 30 y) in V3R/V4R (ESC); V4R >= 1 mm "
                   "predicts RV infarction in inferior MI (Zehender 1993). Requires right-sided leads.")
    references = (refs.ESC2023, refs.UDMI4, refs.ZEHENDER1993)

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        avail = [ld for ld in RIGHT_SIDED if ecg.value(ld, "st_j") is not None]
        if not avail:
            return self.not_evaluable("right-sided leads not recorded")
        ste = h.esc_ste_leads(ecg, avail, ctx.sex, ctx.age)
        crit = [self.crit("right_ste", "STE >= threshold in V3R/V4R", bool(ste), leads=ste,
                          st_mm={ld: round(h.to_mm(ecg.value(ld, "st_j")), 2) for ld in avail})]
        if "V4R" in ste or len(ste) >= 2:
            return self.result(Status.PRESENT, crit, leads=ste,
                               explanation=f"right-sided ST elevation in {', '.join(ste)}")
        if ste:
            return self.result(Status.BORDERLINE, crit, leads=ste,
                               explanation=f"right-sided ST elevation only in {', '.join(ste)}")
        return self.result(Status.ABSENT, crit, explanation="no right-sided ST elevation")


@register
class SubtleSTEReciprocal(Rule):
    id = "subtle_ste_reciprocal"
    name = "Subtle ST elevation with reciprocal ST depression"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.EXPERT
    description = ("ST elevation >= 0.5 mm in >= 2 contiguous leads not reaching ESC thresholds, "
                   "together with reciprocal ST depression >= 0.5 mm in the opposite territory "
                   "(inferior<->I/aVL, anterior->inferior, V5-V6->V1-V3). Reciprocity supports OMI "
                   "(Meyers 2021; Ricci 2025: reciprocal change in ~82% of OMI). This is an "
                   "operationalisation of a general principle rather than a published named pattern, so "
                   "it is reported as a supportive modifier.")
    references = (refs.MEYERS2021_IJC, refs.RICCI2025, refs.BISCHOF2016)
    default_params = {"ste_min_mv": 0.05, "std_min_mv": 0.05}
    requires = ("stemi_esc",)

    def evaluate(self, ctx: RuleContext):
        ecg, cs = ctx.ecg, ctx.conduction
        conf = h.depolarization_confounders(cs, rbbb=True, lvh=True)
        if conf:
            return self.not_applicable(f"{', '.join(conf)} - secondary ST changes confound reciprocity")
        stemi = ctx.findings.get("stemi_esc")
        if stemi is not None and stemi.status == Status.PRESENT:
            return self.result(Status.ABSENT, explanation="STEMI criteria already met (not subtle)")
        ste = h.contiguous_subset(h.ste_leads(ecg, STE_LEADS, self.params["ste_min_mv"]))
        crit = [self.crit("subtle_ste", "STE >= 0.5 mm in >= 2 contiguous leads", bool(ste), leads=ste)]
        if not ste:
            return self.result(Status.ABSENT, crit, explanation="no contiguous sub-threshold STE")
        recip = reciprocal_std(ecg, ste, self.params["std_min_mv"])
        rleads = [x for v in recip.values() for x in v]
        crit.append(self.crit("reciprocal_std", "reciprocal STD >= 0.5 mm", bool(recip), leads=rleads,
                              territories=list(recip)))
        if recip:
            terr_leads = [ld for ld in ste if any(ld in RECIPROCAL[t][0] for t in recip)]
            return self.result(Status.PRESENT, crit, leads=terr_leads + rleads,
                               territory=h.territory_from_leads(terr_leads),
                               explanation=f"subtle STE in {', '.join(terr_leads)} with reciprocal STD in "
                                           f"{', '.join(rleads)}")
        return self.result(Status.ABSENT, crit, explanation="sub-threshold STE without reciprocal STD")


@register
class IschemicSTDTWI(Rule):
    id = "ischemic_std_twi"
    name = "Ischaemic ST depression / T-wave inversion (ESC/UDMI)"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.GUIDELINE
    description = ("New horizontal or down-sloping ST depression >= 0.5 mm in >= 2 contiguous leads "
                   "and/or T-wave inversion > 1 mm in >= 2 contiguous leads with prominent R wave or "
                   "R/S > 1 (4th UDMI). Indicates ischaemia; not by itself an occlusion pattern.")
    references = (refs.UDMI4, refs.ESC2023)
    default_params = {"std_mv": 0.05, "twi_mv": 0.1, "max_upslope_mv_per_s": 0.5, "prominent_r_mv": 0.5}

    def evaluate(self, ctx: RuleContext):
        ecg, cs = ctx.ecg, ctx.conduction
        conf = h.depolarization_confounders(cs, rbbb=True)
        if conf:
            return self.not_applicable(f"{', '.join(conf)} - secondary repolarisation changes")
        p = self.params

        def isch_std(lm):
            return (lm.st_j is not None and lm.st_j <= -p["std_mv"]
                    and (lm.st_slope is None or lm.st_slope <= p["max_upslope_mv_per_s"]))

        def twi(lm):
            rs = h.r_s_ratio(lm)
            prominent = (lm.qrs_positive or 0) >= p["prominent_r_mv"] or (rs is not None and rs > 1)
            return lm.t_neg_amp is not None and lm.t_neg_amp <= -p["twi_mv"] and prominent

        std = h.contiguous_subset(h.leads_meeting(ecg, STE_LEADS, isch_std))
        tw = h.contiguous_subset(h.leads_meeting(ecg, STE_LEADS, twi))
        crit = [self.crit("std", "horizontal/down-sloping STD >= 0.5 mm in >= 2 contiguous leads", bool(std), std),
                self.crit("twi", "TWI > 1 mm in >= 2 contiguous leads with prominent R", bool(tw), tw)]
        caveats = ["LVH present - ST-T changes may be secondary (strain)"] if cs.lvh else []
        if std or tw:
            parts = ([f"ST depression in {', '.join(std)}"] if std else []) + \
                    ([f"T inversion in {', '.join(tw)}"] if tw else [])
            return self.result(Status.PRESENT, crit, leads=std + tw, caveats=caveats,
                               explanation="; ".join(parts))
        return self.result(Status.ABSENT, crit, explanation="no ESC ischaemic ST depression/T inversion")


@register
class PathologicalQWaves(Rule):
    id = "pathological_q_waves"
    name = "Pathological Q waves (4th UDMI)"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.GUIDELINE
    description = ("Any Q wave > 20 ms or QS complex in V2-V3; or Q >= 30 ms and >= 1 mm deep (or QS) "
                   "in I, II, aVL, aVF or V4-V6 in any two contiguous leads. Indicates prior or evolving "
                   "infarction (with STE: consider LV aneurysm vs subacute OMI). Not applicable in LVH or LBBB.")
    references = (refs.UDMI4,)
    default_params = {"qs_r_max_mv": 0.025}

    def evaluate(self, ctx: RuleContext):
        ecg, cs = ctx.ecg, ctx.conduction
        conf = h.depolarization_confounders(cs, rbbb=False, lvh=True)
        if conf:
            return self.not_applicable(f"{', '.join(conf)}")
        p = self.params

        def qs(lm):
            # A known positive deflection above the tolerance rules out QS.
            # None means unmeasured, not a zero-amplitude R (or R prime).
            if lm is None or lm.q_amp is None:
                return None
            if lm.q_amp >= 0:
                return False
            positive = (lm.r_amp, lm.r_prime_amp)
            if any(v is not None and v > p["qs_r_max_mv"] for v in positive):
                return False
            if any(v is None for v in positive):
                return None
            return True

        def q_wave(lm, *, v23):
            if lm is None or lm.q_amp is None:
                return None
            if lm.q_amp >= 0 or (not v23 and lm.q_amp > -0.1):
                return False
            if lm.q_duration_ms is None:
                return None
            return lm.q_duration_ms > 20 if v23 else lm.q_duration_ms >= 30

        def qualifies(lm, *, v23):
            results = (qs(lm), q_wave(lm, v23=v23))
            if True in results:
                return True
            return None if None in results else False

        v23 = {ld: qualifies(ecg.lead(ld), v23=True) for ld in ("V2", "V3")}
        other = {ld: qualifies(ecg.lead(ld), v23=False)
                 for ld in ("I", "II", "aVL", "aVF", "V4", "V5", "V6")}
        a = [ld for ld, result in v23.items() if result is True]
        b = h.contiguous_subset(ld for ld, result in other.items() if result is True)
        # A missing input is only decisive if it could change a negative result.
        possible_pair = h.has_any_contiguous(ld for ld, result in other.items() if result is not False)
        a_met = True if a else None if None in v23.values() else False
        b_met = True if b else None if possible_pair else False
        crit = [self.crit("q_v2v3", "Q > 20 ms or QS in V2-V3", a_met, a),
                self.crit("q_contiguous", "Q >= 30 ms & >= 1 mm or QS in 2 contiguous leads", b_met, b)]
        if a or b:
            return self.result(Status.PRESENT, crit, leads=a + b,
                               explanation=f"pathological Q waves in {', '.join(a + b)}")
        if a_met is None or b_met is None:
            return self.not_evaluable("missing measurements could change Q/QS criteria", crit)
        return self.result(Status.ABSENT, crit, explanation="no pathological Q waves")


@register
class DynamicSTChange(Rule):
    id = "dynamic_st_change"
    name = "Dynamic ST change versus prior ECG"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.GUIDELINE
    description = ("New J-point ST elevation >= 1 mm or new ST depression >= 0.5 mm in >= 2 contiguous "
                   "leads compared with a prior ECG (requires the prior ECG). Serial ECGs are "
                   "recommended by ESC 2023 when the first ECG is non-diagnostic.")
    references = (refs.ESC2023, refs.UDMI4)
    default_params = {"ste_change_mv": 0.1, "std_change_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        if ctx.prior is None:
            return self.not_evaluable("no prior ECG supplied")
        up, down = [], []
        for ld in STE_LEADS:
            now, then = ctx.ecg.value(ld, "st_j"), ctx.prior.value(ld, "st_j")
            if now is None or then is None:
                continue
            if now - then >= self.params["ste_change_mv"] and now > 0:
                up.append(ld)
            if then - now >= self.params["std_change_mv"] and now < 0:
                down.append(ld)
        up, down = h.contiguous_subset(up), h.contiguous_subset(down)
        crit = [self.crit("new_ste", "new STE >= 1 mm in >= 2 contiguous leads", bool(up), up),
                self.crit("new_std", "new STD >= 0.5 mm in >= 2 contiguous leads", bool(down), down)]
        if up or down:
            return self.result(Status.PRESENT, crit, leads=up + down,
                               territory=h.territory_from_leads(up) if up else None,
                               explanation="; ".join(([f"new STE in {', '.join(up)}"] if up else [])
                                                     + ([f"new STD in {', '.join(down)}"] if down else [])))
        return self.result(Status.ABSENT, crit, explanation="no significant ST change versus prior ECG")
