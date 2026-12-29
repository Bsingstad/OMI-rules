"""Anterior / LAD occlusion patterns.

* ``terminal_qrs_distortion``  - absence of both S wave and J wave in V2 or V3 (Lee 2016).
* ``sclarovsky_birnbaum_grade3`` - ischaemia grade 3 (Birnbaum & Drew 2003).
* ``lad_formula_4var``         - Driver 2017 4-variable formula (subtle LAD OMI vs early repol.).
* ``lad_formula_3var``         - Smith 2012 3-variable formula (superseded; reported as modifier).
* ``precordial_swirl``         - Goss 2025 precordial swirl sign.
* ``anterior_culprit_localization`` - proximal vs distal LAD signs (Engelen 1999).
"""
from __future__ import annotations

from ..models import LeadMeasurement, TMorphology
from . import helpers as h
from . import refs
from .base import Category, EvidenceLevel, Rule, RuleContext, Status, register


def _s_absent(lm: LeadMeasurement, tol_mv: float) -> bool:
    return lm.s_amp is not None and lm.s_amp > -tol_mv and (lm.r_amp or 0) > 0.05


@register
class TerminalQRSDistortion(Rule):
    id = "terminal_qrs_distortion"
    name = "Terminal QRS distortion (V2-V3)"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    territory = "LAD"
    description = ("In the presence of anterior ST elevation, absence of BOTH an S wave and a J wave "
                   "(terminal notch) in V2 or V3. Found in 0/171 benign early-repolarisation ECGs "
                   "(Lee 2016); highly specific for LAD occlusion. S wave regarded as absent if the "
                   "terminal QRS does not go more than 0.2 mm below the PR baseline. Not applicable in "
                   "bundle branch block, pacing or LVH (outside the derivation population).")
    references = (refs.LEE2016, refs.RICCI2025)
    default_params = {"min_anterior_ste_mv": 0.1, "s_absent_tol_mv": 0.02}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=True, lvh=True)
        if conf:
            return self.not_applicable(f"{', '.join(conf)} - terminal QRS altered / outside derivation population")
        ste = h.ste_leads(ecg, ("V2", "V3", "V4"), self.params["min_anterior_ste_mv"])
        crit = [self.crit("anterior_ste", "STE >= 1 mm in V2-V4", bool(ste), ste)]
        if not ste:
            return self.result(Status.ABSENT, crit, explanation="no anterior ST elevation")
        hits, unknown = [], []
        for ld in ("V2", "V3"):
            lm = ecg.lead(ld)
            if lm is None or lm.s_amp is None or lm.j_wave is None:
                unknown.append(ld)
                continue
            if _s_absent(lm, self.params["s_absent_tol_mv"]) and not lm.j_wave:
                hits.append(ld)
        crit.append(self.crit("tqrsd", "no S wave and no J wave in V2 or V3", bool(hits) if hits or not unknown
                              else None, hits,
                              s_mm={ld: h.to_mm(ecg.value(ld, "s_amp")) for ld in ("V2", "V3")}))
        if hits:
            return self.result(Status.PRESENT, crit, leads=hits + ste,
                               explanation=f"terminal QRS distortion in {', '.join(hits)} with anterior STE")
        if len(unknown) == 2:
            return self.not_evaluable("S-wave / J-wave measurements unavailable in V2-V3", crit)
        return self.result(Status.ABSENT, crit, explanation="S wave or J wave present in V2 and V3")


@register
class SclarovskyBirnbaumGrade3(Rule):
    id = "sclarovsky_birnbaum_grade3"
    name = "Sclarovsky-Birnbaum ischaemia grade 3"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.VALIDATED
    description = ("Grade 3 ischaemia: in leads with ST elevation, disappearance of the S wave in leads "
                   "with an Rs configuration, or J point >= 50% of the R-wave amplitude in leads with a qR "
                   "configuration, in >= 2 contiguous leads. Marks severe transmural ischaemia / poor "
                   "prognosis in STEMI.")
    references = (refs.BIRNBAUM_DREW2003,)
    default_params = {"min_ste_mv": 0.1, "j_to_r": 0.5, "s_absent_tol_mv": 0.02}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        if h.depolarization_confounders(ctx.conduction, rbbb=True):
            return self.not_applicable("conduction abnormality")
        p = self.params

        def g3(lm: LeadMeasurement):
            if lm.st_j is None or lm.st_j < p["min_ste_mv"] or lm.r_amp is None:
                return False
            qr = (lm.q_amp or 0) < -0.02 and lm.r_amp > abs(lm.s_amp or 0)
            if qr:
                return lm.r_amp > 0 and lm.st_j >= p["j_to_r"] * lm.r_amp
            return _s_absent(lm, p["s_absent_tol_mv"])

        leads = h.contiguous_subset(h.leads_meeting(ecg, [x for x in ecg.leads if x != "aVR"], g3))
        crit = [self.crit("grade3", "grade-3 ischaemia in >= 2 contiguous STE leads", bool(leads), leads)]
        if leads:
            return self.result(Status.PRESENT, crit, leads=leads, territory=h.territory_from_leads(leads),
                               explanation=f"grade-3 ischaemia (terminal QRS distortion) in {', '.join(leads)}")
        return self.result(Status.ABSENT, crit)


class _LADFormulaBase(Rule):
    territory = "LAD"
    default_params = {"min_ste_mv": 0.1, "max_ste_mv": 0.5}

    def _inputs(self, ctx: RuleContext):
        ecg = ctx.ecg
        v2, v3, v4 = ecg.lead("V2"), ecg.lead("V3"), ecg.lead("V4")
        qtc = ecg.globals.qtc_bazett_ms
        vals = dict(
            QTc_ms=qtc,
            STE60V3_mm=h.to_mm(v3.st_j60) if v3 else None,
            RAV4_mm=h.to_mm(v4.r_amp) if v4 else None,
            QRSV2_mm=(h.to_mm((v2.r_amp or 0) + abs(v2.s_amp or 0))
                      if v2 and v2.r_amp is not None and v2.s_amp is not None else None),
        )
        return vals

    def _gate(self, ctx: RuleContext):
        """Return (applicable, reason). Approximate the study exclusions; see LITERATURE.md."""
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=True)
        if conf:
            return False, f"{', '.join(conf)}"
        p = self.params
        ste = h.ste_leads(ecg, ("V2", "V3", "V4"), p["min_ste_mv"])
        if not ste:
            return False, "no STE >= 1 mm in V2-V4 (formula only for anterior STE)"
        obvious = []
        if h.leads_meeting(ecg, ("V1", "V2", "V3", "V4", "V5", "V6"),
                           lambda lm: lm.st_j is not None and lm.st_j > p["max_ste_mv"]):
            obvious.append("STE > 5 mm")
        if h.std_leads(ecg, ("II", "III", "aVF"), 0.05):
            obvious.append("inferior reciprocal STD")
        if h.std_leads(ecg, ("V1", "V2", "V3", "V4", "V5", "V6"), 0.05):
            obvious.append("precordial STD")
        if h.leads_meeting(ecg, ("V2", "V3", "V4", "V5", "V6"),
                           lambda lm: lm.t_morphology == TMorphology.INVERTED):
            obvious.append("T inversion V2-V6")
        if h.leads_meeting(ecg, ("V2", "V3", "V4"),
                           lambda lm: lm.q_amp is not None and lm.q_amp < 0):
            obvious.append("Q waves V2-V4")
        tq = ctx.findings.get("terminal_qrs_distortion")
        if tq is not None and tq.status == Status.PRESENT:
            obvious.append("terminal QRS distortion")
        if obvious:
            return False, ("features outside the derivation population (obvious OMI or other diagnosis): "
                           + ", ".join(obvious))
        return True, ""


@register
class LADFormula4Var(_LADFormulaBase):
    id = "lad_formula_4var"
    name = "Subtle LAD occlusion vs early repolarisation - 4-variable formula"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.VALIDATED
    description = ("Driver 2017: 0.052*QTc(Bazett, ms) - 0.151*QRSV2(mm, R+S) - 0.268*RV4(mm) + "
                   "1.062*STE60V3(mm, ST 60 ms after J in V3); >= 18.2 favours LAD occlusion. Only for "
                   "STE >= 1 mm in V2-V4 without obvious OMI features. Externally validated by "
                   "Bozbeyoglu 2018 (sens 83%, spec 88%). Borderline 17.75-18.2 is a local policy using "
                   "Driver's alternative sensitivity-oriented cutpoint, not a published category. "
                   "The ECG eligibility gate approximates the study exclusions.")
    references = (refs.DRIVER2017, refs.BOZBEYOGLU2018, refs.SMITH2012_FORMULA, refs.RICCI2025)
    requires = ("terminal_qrs_distortion",)
    default_params = {**_LADFormulaBase.default_params, "cutoff": 18.2, "borderline": 17.75}

    def evaluate(self, ctx: RuleContext):
        ok, why = self._gate(ctx)
        if not ok:
            return self.not_applicable(why)
        v = self._inputs(ctx)
        if any(x is None for x in v.values()):
            return self.not_evaluable("missing " + ", ".join(k for k, x in v.items() if x is None))
        value = 0.052 * v["QTc_ms"] - 0.151 * v["QRSV2_mm"] - 0.268 * v["RAV4_mm"] + 1.062 * v["STE60V3_mm"]
        crit = [self.crit("formula", f"4-variable value >= {self.params['cutoff']}",
                          value >= self.params["cutoff"], ["V2", "V3", "V4"], value=value, **v)]
        if value >= self.params["cutoff"]:
            return self.result(Status.PRESENT, crit, leads=["V2", "V3", "V4"],
                               explanation=f"4-variable LAD formula = {value:.2f} (>= {self.params['cutoff']})")
        if value >= self.params["borderline"]:
            return self.result(Status.BORDERLINE, crit, leads=["V2", "V3", "V4"],
                               explanation=f"4-variable LAD formula = {value:.2f} (borderline)")
        return self.result(Status.ABSENT, crit, explanation=f"4-variable LAD formula = {value:.2f} "
                                                            "(favours early repolarisation)")


@register
class LADFormula3Var(_LADFormulaBase):
    id = "lad_formula_3var"
    name = "Subtle LAD occlusion vs early repolarisation - 3-variable formula"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.VALIDATED
    description = ("Smith 2012: 1.196*STE60V3(mm) + 0.059*QTc(ms) - 0.326*RV4(mm); > 23.4 favours LAD "
                   "occlusion. Superseded by the 4-variable formula; reported for comparison only. "
                   "The ECG eligibility gate approximates the study exclusions.")
    references = (refs.SMITH2012_FORMULA, refs.BOZBEYOGLU2018)
    requires = ("terminal_qrs_distortion",)
    default_params = {**_LADFormulaBase.default_params, "cutoff": 23.4}

    def evaluate(self, ctx: RuleContext):
        ok, why = self._gate(ctx)
        if not ok:
            return self.not_applicable(why)
        v = self._inputs(ctx)
        need = {k: v[k] for k in ("QTc_ms", "STE60V3_mm", "RAV4_mm")}
        if any(x is None for x in need.values()):
            return self.not_evaluable("missing " + ", ".join(k for k, x in need.items() if x is None))
        value = 1.196 * v["STE60V3_mm"] + 0.059 * v["QTc_ms"] - 0.326 * v["RAV4_mm"]
        hit = value > self.params["cutoff"]
        crit = [self.crit("formula", f"3-variable value > {self.params['cutoff']}", hit,
                          ["V3", "V4"], value=value, **need)]
        return self.result(Status.PRESENT if hit else Status.ABSENT, crit, leads=["V3", "V4"] if hit else [],
                           explanation=f"3-variable LAD formula = {value:.2f}")


@register
class PrecordialSwirl(Rule):
    id = "precordial_swirl"
    name = "Precordial swirl sign"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    territory = "LAD proximal to the first septal perforator"
    description = ("Narrow QRS with ST depression in V5 and/or V6 and ST elevation in V1 and/or V2 "
                   "(often with STE in aVR). Goss 2025: this broad definition PPV 42% / spec 92% "
                   "(borderline); adding T/S amplitude ratio > 0.40 in V2 gave PPV 70% / spec 98% "
                   "(present).")
    references = (refs.GOSS2025, refs.RICCI2025)
    default_params = {"ste_mv": 0.05, "std_mv": 0.05, "t_to_s_v2": 0.40}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=True, lvh=True)
        if conf:
            return self.not_applicable(f"{', '.join(conf)} (requires normal QRS; LVH is the main mimic)")
        p = self.params
        ste = h.ste_leads(ecg, ("V1", "V2"), p["ste_mv"])
        std = h.std_leads(ecg, ("V5", "V6"), p["std_mv"])
        v2 = ecg.lead("V2")
        ratio = None
        if v2 is not None and v2.t_pos_amp is not None and v2.s_amp is not None:
            ratio = float("inf") if v2.s_amp == 0 else v2.t_pos_amp / abs(v2.s_amp)
        avr = ecg.value("aVR", "st_j")
        crit = [self.crit("ste_v1v2", "STE in V1 and/or V2", bool(ste), ste),
                self.crit("std_v5v6", "STD in V5 and/or V6", bool(std), std),
                self.crit("t_to_s_v2", "T/S amplitude ratio in V2 > 0.40", None if ratio is None
                          else ratio > p["t_to_s_v2"], ["V2"], ratio=None if ratio in (None, float("inf"))
                          else ratio),
                self.crit("avr_ste", "STE in aVR (supportive)", None if avr is None else avr > 0, ["aVR"])]
        caveats = ["differential: LVH, LBBB, subendocardial ischaemia pattern"]
        if ctx.conduction.lvh:
            caveats.insert(0, "LVH voltage present - swirl-like ST deviation can be secondary")
        if ste and std:
            if ratio is not None and ratio > p["t_to_s_v2"]:
                return self.result(Status.PRESENT, crit, leads=ste + std, caveats=caveats,
                                   explanation=f"STE in {', '.join(ste)}, STD in {', '.join(std)}, "
                                               f"T/S ratio V2 {('inf' if ratio == float('inf') else f'{ratio:.2f}')}")
            return self.result(Status.BORDERLINE, crit, leads=ste + std, caveats=caveats,
                               explanation=f"STE in {', '.join(ste)} with STD in {', '.join(std)} "
                                           "(T/S ratio criterion not met)")
        return self.result(Status.ABSENT, crit)


@register
class AnteriorCulpritLocalization(Rule):
    id = "anterior_culprit_localization"
    name = "LAD occlusion site (proximal vs distal)"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.SINGLE_STUDY
    description = ("With anterior STE: STE in aVR, ST depression in V5, RBBB or STE in V1 > 2.5 mm "
                   "suggest occlusion proximal to the first septal branch; inferior ST depression "
                   "suggests proximal to D1; inferior ST elevation suggests distal ('wrap-around') LAD "
                   "(Engelen 1999).")
    references = (refs.ENGELEN1999, refs.BIRNBAUM_DREW2003)
    default_params = {"anterior_ste_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        if h.depolarization_confounders(ctx.conduction, rbbb=False):
            return self.not_applicable("LBBB / pacing / wide QRS")
        ant = h.contiguous_subset(h.ste_leads(ecg, ("V1", "V2", "V3", "V4"), self.params["anterior_ste_mv"]))
        if not ant:
            return self.result(Status.NOT_APPLICABLE, explanation="no anterior STE")
        prox = []
        if (ecg.value("aVR", "st_j") or 0) > 0.05:
            prox.append("STE aVR")
        if (ecg.value("V5", "st_j") or 0) <= -0.05:
            prox.append("STD V5")
        if ctx.conduction.rbbb:
            prox.append("RBBB")
        if (ecg.value("V1", "st_j") or 0) > 0.25:
            prox.append("STE V1 > 2.5 mm")
        inf_std = h.std_leads(ecg, ("II", "III", "aVF"), 0.1)
        inf_ste = h.ste_leads(ecg, ("II", "III", "aVF"), 0.1)
        crit = [self.crit("proximal_s1", "signs of occlusion proximal to S1", bool(prox), signs=prox),
                self.crit("proximal_d1", "inferior STD >= 1 mm (proximal to D1)", bool(inf_std), inf_std),
                self.crit("wraparound", "inferior STE (distal/wrap-around LAD)", bool(inf_ste), inf_ste)]
        if prox or inf_std:
            terr = "proximal LAD" + (f" ({', '.join(prox + (['inferior STD'] if inf_std else []))})")
        elif inf_ste:
            terr = "distal (wrap-around) LAD"
        else:
            terr = "mid LAD (no proximal signs)"
        return self.result(Status.PRESENT, crit, leads=ant, territory=terr, explanation=terr)
