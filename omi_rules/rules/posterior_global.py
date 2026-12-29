"""Posterior OMI, Northern OMI and diffuse subendocardial ischaemia (aVR) patterns.

* ``posterior_omi``        - ischaemic STD maximal in V1-V4 (Meyers 2021; 4th UDMI; ACC 2022).
* ``northern_omi``         - STE in aVR and aVL with inferior/lateral STD (Ricci 2025; Ni 2026).
* ``diffuse_std_avr_ste``  - STD >= 1 mm in >= 6 leads with STE in aVR/V1 (ESC 2023) - high-risk,
                             usually NOT an acute occlusion.
"""
from __future__ import annotations

from ..leads import STANDARD_12
from ..models import TMorphology
from . import helpers as h
from . import refs
from .base import Category, EvidenceLevel, Rule, RuleContext, Status, register

PRECORDIAL = ("V1", "V2", "V3", "V4", "V5", "V6")


@register
class PosteriorOMI(Rule):
    id = "posterior_omi"
    name = "Posterior OMI (ST depression maximal in V1-V4)"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.VALIDATED
    territory = "posterior (LCx / RCA or branches)"
    description = ("Ischaemic ST depression in V1-V4 that is maximal in V1-V4 (rather than V5-V6), not "
                   "explained by an abnormal QRS (RBBB, LBBB, LVH, pacing). Meyers 2021: specificity "
                   "96-97% for OMI (sensitivity 37%). 'Ischaemic' is operationalised as STD persisting at "
                   "J+60 ms. Present: >= 0.5 mm in >= 2 contiguous of V1-V4 (4th UDMI posterior "
                   "criterion) or >= 1 mm in one of V2-V4; borderline: >= 0.5 mm in a single lead of "
                   "V2-V4 (Meyers: 'of any amplitude'; isolated V1 STD is not counted). Supportive: tall "
                   "R (R/S > 1 in V2), upright T, posterior-lead STE.")
    references = (refs.MEYERS2021_JAHA, refs.UDMI4, refs.ESC2023, refs.ACC2022, refs.RICCI2025)
    default_params = {"std_mv": 0.05, "single_lead_std_mv": 0.1, "persist_j60_mv": 0.025}
    requires = ("de_winter", "posterior_leads_ste")

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=True, lvh=True)
        if conf:
            return self.not_applicable(f"{', '.join(conf)} - ST depression may be secondary to QRS")
        dw = ctx.findings.get("de_winter")
        if dw is not None and dw.status == Status.PRESENT:
            return self.result(Status.ABSENT, explanation="precordial STD explained by de Winter pattern")
        st = ecg.values(PRECORDIAL, "st_j")
        if len(st) < 5:
            return self.not_evaluable("precordial ST levels missing")
        p = self.params
        max_lead = min(st, key=st.get)
        max_in_v14 = max_lead in ("V1", "V2", "V3", "V4") and st[max_lead] < 0

        def persistent(thr):
            return lambda lm: (lm.st_j is not None and lm.st_j <= -thr and lm.st_j60 is not None
                               and lm.st_j60 <= -p["persist_j60_mv"])

        std = h.leads_meeting(ecg, ("V1", "V2", "V3", "V4"), persistent(p["std_mv"]))
        cont = h.contiguous_subset(std)
        single = h.leads_meeting(ecg, ("V2", "V3", "V4"), persistent(p["single_lead_std_mv"]))
        weak = [ld for ld in std if ld != "V1"]
        v2 = ecg.lead("V2")
        rs = h.r_s_ratio(v2) if v2 is not None else None
        upright = h.leads_meeting(ecg, std, lambda lm: lm.t_morphology in (TMorphology.UPRIGHT,
                                                                             TMorphology.BIPHASIC_NEG_POS))
        post = ctx.findings.get("posterior_leads_ste")
        post_ste = None if post is None or post.status in (Status.NOT_EVALUABLE, Status.NOT_APPLICABLE) \
            else post.status == Status.PRESENT
        crit = [self.crit("std_v1v4", ">= 0.5 mm STD in >= 2 contiguous V1-V4 or >= 1 mm in one",
                          bool(cont or single), cont or single, st_mm={k: h.to_mm(v) for k, v in st.items()}),
                self.crit("max_in_v1v4", "precordial STD maximal in V1-V4", max_in_v14, [max_lead]),
                self.crit("tall_r_v2", "R/S > 1 in V2 (supportive)", None if rs is None else rs > 1, ["V2"]),
                self.crit("upright_t", "upright/terminally upright T in STD leads (supportive)",
                          bool(upright), upright),
                self.crit("posterior_lead_ste", "STE in V7-V9 (supportive; if recorded)", post_ste,
                          ["V7", "V8", "V9"])]
        caveats = []
        if not any(ld in ecg for ld in ("V7", "V8", "V9")):
            caveats.append("posterior leads V7-V9 not recorded - consider recording them")
        if max_in_v14 and (cont or single):
            leads = sorted(set(cont) | set(single), key=PRECORDIAL.index)
            return self.result(Status.PRESENT, crit, leads=leads, caveats=caveats,
                               explanation=f"ST depression maximal in {max_lead} "
                                           f"({h.fmt_mm(st[max_lead])}), present in {', '.join(leads)}")
        if max_in_v14 and weak:
            return self.result(Status.BORDERLINE, crit, leads=weak, caveats=caveats,
                               explanation=f"ST depression >= 0.5 mm in {', '.join(weak)} only, maximal in "
                                           f"{max_lead} ({h.fmt_mm(st[max_lead])})")
        return self.result(Status.ABSENT, crit,
                           explanation="no precordial STD maximal in V1-V4" if not max_in_v14 else
                           "STD in V1-V4 below threshold")


@register
class NorthernOMI(Rule):
    id = "northern_omi"
    name = "Northern OMI"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.EXPERT
    territory = "LAD / first-diagonal bifurcation in multivessel disease (proposed)"
    description = ("Ricci 2025: any ST elevation in aVR and aVL with negative T waves, and any ST "
                   "depression in inferior and lateral precordial leads with positive or biphasic T "
                   "waves (present). Ni 2026 modified definition: STE in aVR and aVL with reciprocal "
                   "STD in at least II, III and aVF (borderline). Newly described; not yet validated.")
    references = (refs.RICCI2025, refs.NI2026)
    default_params = {"ste_mv": 0.05, "std_mv": 0.05, "t_neg_mv": 0.0}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=True)
        if conf:
            return self.not_applicable(", ".join(conf))
        p = self.params
        if any(ecg.value(ld, "st_j") is None for ld in ("aVR", "aVL", "II", "III", "aVF")):
            return self.not_evaluable("ST levels missing")
        ste = h.ste_leads(ecg, ("aVR", "aVL"), p["ste_mv"])
        neg_t = h.leads_meeting(ecg, ("aVR", "aVL"),
                                lambda lm: lm.t_morphology in (TMorphology.INVERTED, TMorphology.BIPHASIC_POS_NEG)
                                and (lm.t_neg_amp or 0) < -p["t_neg_mv"])
        pos_t = (TMorphology.UPRIGHT, TMorphology.BIPHASIC_POS_NEG, TMorphology.BIPHASIC_NEG_POS)
        inf_std = h.leads_meeting(ecg, h.INFERIOR, lambda lm: lm.st_j is not None and lm.st_j <= -p["std_mv"]
                                  and lm.t_morphology in pos_t)
        lat_std = h.leads_meeting(ecg, ("V4", "V5", "V6"), lambda lm: lm.st_j is not None
                                  and lm.st_j <= -p["std_mv"] and lm.t_morphology in pos_t)
        all_inf = h.std_leads(ecg, h.INFERIOR, p["std_mv"])
        c_ste = set(ste) == {"aVR", "aVL"}
        crit = [self.crit("ste_avr_avl", "STE in aVR and aVL", c_ste, ste),
                self.crit("neg_t_avr_avl", "negative T in aVR and aVL", set(neg_t) == {"aVR", "aVL"}, neg_t),
                self.crit("inferior_std", "STD with positive/biphasic T in inferior leads", bool(inf_std), inf_std),
                self.crit("lateral_precordial_std", "STD with positive/biphasic T in V4-V6", bool(lat_std), lat_std),
                self.crit("ni2026", "STD in all of II, III, aVF (modified definition)", len(all_inf) == 3, all_inf)]
        caveats = ["newly proposed pattern; Ni 2026 found few cases meeting the original criteria",
                   "differs from diffuse subendocardial ischaemia (aVR STE with aVL STD)"]
        if c_ste and set(neg_t) == {"aVR", "aVL"} and inf_std and lat_std:
            return self.result(Status.PRESENT, crit, leads=["aVR", "aVL"] + inf_std + lat_std, caveats=caveats,
                               explanation="STE with negative T in aVR/aVL, reciprocal STD inferior and V4-V6")
        if c_ste and len(all_inf) == 3:
            return self.result(Status.BORDERLINE, crit, leads=["aVR", "aVL"] + all_inf, caveats=caveats,
                               explanation="STE in aVR and aVL with STD in II, III, aVF (modified definition)")
        return self.result(Status.ABSENT, crit)


@register
class DiffuseSTDavrSTE(Rule):
    id = "diffuse_std_avr_ste"
    name = "Diffuse ST depression with ST elevation in aVR/V1"
    category = Category.HIGH_RISK
    evidence_level = EvidenceLevel.GUIDELINE
    territory = "left main / three-vessel subendocardial ischaemia"
    description = ("ST depression >= 1 mm in >= 6 surface leads with ST elevation in aVR and/or V1 "
                   "(ESC 2023; Knotts 2013 evaluated > 7 leads): suggests left-main / LM-equivalent or "
                   "multivessel subendocardial ischaemia. Usually NOT an acute occlusion (Knotts 2013) "
                   "but very high risk. STE aVR > V1 favours left main (Yamaji 2001).")
    references = (refs.ESC2023, refs.YAMAJI2001, refs.KNOTTS2013)
    default_params = {"std_mv": 0.1, "min_leads": 6, "borderline_min_leads": 5, "ste_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=False)
        if conf:
            return self.not_applicable(", ".join(conf))
        p = self.params
        leads = [ld for ld in STANDARD_12 if ld != "aVR"]
        if sum(ecg.value(ld, "st_j") is not None for ld in leads) < 9:
            return self.not_evaluable("too few ST measurements")
        std = h.std_leads(ecg, leads, p["std_mv"])
        avr, v1 = ecg.value("aVR", "st_j"), ecg.value("V1", "st_j")
        ste = [ld for ld, v in (("aVR", avr), ("V1", v1)) if v is not None and v >= p["ste_mv"]]
        lm_sign = avr is not None and v1 is not None and avr > v1
        crit = [self.crit("diffuse_std", f"STD >= 1 mm in >= {p['min_leads']} leads", len(std) >= p["min_leads"],
                          std, n=len(std)),
                self.crit("ste_avr_v1", "STE in aVR and/or V1", bool(ste), ste),
                self.crit("avr_gt_v1", "STE aVR > V1 (left main, supportive)", lm_sign, ["aVR", "V1"])]
        caveats = ["RBBB present"] if ctx.conduction.rbbb else []
        if ste and len(std) >= p["min_leads"]:
            return self.result(Status.PRESENT, crit, leads=ste + std, caveats=caveats,
                               explanation=f"STD >= 1 mm in {len(std)} leads with STE in {', '.join(ste)}")
        if ste and len(std) >= p["borderline_min_leads"]:
            return self.result(Status.BORDERLINE, crit, leads=ste + std, caveats=caveats,
                               explanation=f"STD >= 1 mm in {len(std)} leads with STE in {', '.join(ste)}")
        return self.result(Status.ABSENT, crit)
