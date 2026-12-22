"""Inferior, lateral and high-lateral occlusion patterns.

* ``aslanger_pattern``      - Aslanger 2020.
* ``south_african_flag``    - Littmann 2016 (first diagonal / high lateral OMI).
* ``avl_std_inferior_omi``  - inferior STE with ST depression in aVL (Bischof 2016).
* ``inferior_culprit_localization`` - RCA vs LCx (Zimetbaum & Josephson 2003).
* ``rv_involvement``        - RV involvement in inferior OMI (V4R or V1 surrogate).
"""
from __future__ import annotations

from ..models import TMorphology
from . import helpers as h
from . import refs
from .base import Category, EvidenceLevel, Rule, RuleContext, Status, register


@register
class AslangerPattern(Rule):
    id = "aslanger_pattern"
    name = "Aslanger pattern"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    territory = "inferior OMI (LCx > RCA) with multivessel disease"
    description = ("(1) ST elevation in III but not in other inferior leads; (2) ST depression in any of "
                   "V4-V6 (but not V2) with a positive or terminally positive T wave; (3) ST in V1 higher "
                   "than in V2. All three -> present; (1) plus one other -> borderline.")
    references = (refs.ASLANGER2020, refs.RICCI2025)
    default_params = {"ste_mv": 0.05, "std_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=True)
        if conf:
            return self.not_applicable(", ".join(conf))
        p = self.params
        st = {ld: ecg.value(ld, "st_j") for ld in ("III", "II", "aVF", "V1", "V2")}
        if any(v is None for v in st.values()):
            return self.not_evaluable("ST levels missing in III/II/aVF/V1/V2")
        c1 = st["III"] >= p["ste_mv"] and st["II"] < p["ste_mv"] and st["aVF"] < p["ste_mv"]
        lat = h.leads_meeting(ecg, ("V4", "V5", "V6"),
                              lambda lm: lm.st_j is not None and lm.st_j <= -p["std_mv"]
                              and lm.t_morphology in (TMorphology.UPRIGHT, TMorphology.BIPHASIC_NEG_POS))
        c2 = bool(lat) and st["V2"] > -p["std_mv"]
        c3 = st["V1"] > st["V2"]
        crit = [self.crit("ste_iii_only", "STE in III only (not II/aVF)", c1, ["III"],
                          st_mm={k: h.to_mm(v) for k, v in st.items()}),
                self.crit("lateral_std", "STD in V4-V6 (not V2) with positive/terminally positive T", c2, lat),
                self.crit("v1_gt_v2", "ST V1 > ST V2", c3, ["V1", "V2"])]
        if c1 and c2 and c3:
            return self.result(Status.PRESENT, crit, leads=["III", *lat, "V1"],
                               explanation=f"isolated STE in III, STD in {', '.join(lat)}, ST V1 > V2")
        if c1 and (c2 or c3):
            return self.result(Status.BORDERLINE, crit, leads=["III"] + lat,
                               explanation="partial Aslanger pattern")
        return self.result(Status.ABSENT, crit)


@register
class SouthAfricanFlag(Rule):
    id = "south_african_flag"
    name = "South African flag sign"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.EXPERT
    territory = "first diagonal (D1) / high lateral"
    description = ("ST elevation (often subtle) in I, aVL and V2 with ST depression in III - high "
                   "lateral OMI, typically first diagonal occlusion (Littmann 2016; Durant & Singh 2015). "
                   "Borderline if STE in I/aVL with STD in III but without V2, or aVL+V2 with STD in III.")
    references = (refs.LITTMANN2016, refs.DURANT2015, refs.RICCI2025)
    default_params = {"ste_mv": 0.05, "std_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=False)
        if conf:
            return self.not_applicable(", ".join(conf))
        p = self.params
        if any(ecg.value(ld, "st_j") is None for ld in ("I", "aVL", "V2", "III")):
            return self.not_evaluable("ST levels missing")
        ste = set(h.ste_leads(ecg, ("I", "aVL", "V2"), p["ste_mv"]))
        std3 = bool(h.std_leads(ecg, ("III",), p["std_mv"]))
        crit = [self.crit("ste_i_avl_v2", "STE in I, aVL and V2", ste == {"I", "aVL", "V2"}, sorted(ste)),
                self.crit("std_iii", "STD in III", std3, ["III"])]
        if ste == {"I", "aVL", "V2"} and std3:
            return self.result(Status.PRESENT, crit, leads=["I", "aVL", "V2", "III"],
                               explanation="STE in I, aVL and V2 with STD in III")
        if std3 and ({"I", "aVL"} <= ste or {"aVL", "V2"} <= ste):
            return self.result(Status.BORDERLINE, crit, leads=sorted(ste) + ["III"],
                               explanation=f"partial South African flag (STE {', '.join(sorted(ste))}, STD III)")
        return self.result(Status.ABSENT, crit)


@register
class AVLSTDInferiorOMI(Rule):
    id = "avl_std_inferior_omi"
    name = "Inferior ST elevation with ST depression in aVL"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    territory = "inferior (RCA/LCx)"
    description = ("Any ST elevation in >= 2 inferior leads together with ST depression in aVL: aVL STD "
                   "is a reciprocal change that distinguishes inferior OMI from pericarditis (Bischof "
                   "2016); present in ~50% of STEMI-negative OMI (Ricci 2025). T inversion in aVL instead "
                   "of STD -> borderline.")
    references = (refs.BISCHOF2016, refs.RICCI2025, refs.HASSEN2014)
    default_params = {"inferior_ste_mv": 0.05, "avl_std_mv": 0.05, "avl_twi_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        conf = h.depolarization_confounders(ctx.conduction, rbbb=False, lvh=True)
        if conf:
            return self.not_applicable(", ".join(conf))
        p = self.params
        avl = ecg.lead("aVL")
        if avl is None or avl.st_j is None:
            return self.not_evaluable("aVL not measured")
        inf = h.contiguous_subset(h.ste_leads(ecg, h.INFERIOR, p["inferior_ste_mv"]))
        std = avl.st_j <= -p["avl_std_mv"]
        twi = avl.t_neg_amp is not None and avl.t_neg_amp <= -p["avl_twi_mv"] and \
            avl.t_morphology in (TMorphology.INVERTED, TMorphology.BIPHASIC_POS_NEG)
        crit = [self.crit("inferior_ste", "STE in >= 2 inferior leads", bool(inf), inf),
                self.crit("avl_std", "ST depression in aVL", std, ["aVL"], st_mm=h.to_mm(avl.st_j)),
                self.crit("avl_twi", "T inversion in aVL", twi, ["aVL"])]
        if inf and std:
            return self.result(Status.PRESENT, crit, leads=inf + ["aVL"],
                               explanation=f"inferior STE ({', '.join(inf)}) with reciprocal STD in aVL")
        if inf and twi:
            return self.result(Status.BORDERLINE, crit, leads=inf + ["aVL"],
                               explanation=f"inferior STE ({', '.join(inf)}) with T inversion in aVL")
        return self.result(Status.ABSENT, crit)


@register
class InferiorCulpritLocalization(Rule):
    id = "inferior_culprit_localization"
    name = "Inferior OMI culprit (RCA vs LCx)"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.VALIDATED
    description = ("With inferior STE: STE III > II plus STD in I/aVL favours RCA (STE in V1/V4R: "
                   "proximal RCA with RV involvement); STE II >= III without STD in I, with STE in "
                   "I/aVL/V5-V6 or STD in V1-V3, favours LCx (Zimetbaum & Josephson 2003).")
    references = (refs.ZIMETBAUM2003, refs.BIRNBAUM_DREW2003)
    default_params = {"inferior_ste_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        ecg = ctx.ecg
        if h.depolarization_confounders(ctx.conduction, rbbb=False):
            return self.not_applicable("LBBB / pacing / wide QRS")
        inf = h.contiguous_subset(h.ste_leads(ecg, h.INFERIOR, self.params["inferior_ste_mv"]))
        if not inf:
            return self.result(Status.NOT_APPLICABLE, explanation="no inferior STE")
        s2, s3 = ecg.value("II", "st_j"), ecg.value("III", "st_j")
        std_i = h.std_leads(ecg, ("I", "aVL"), 0.05)
        lat_ste = h.ste_leads(ecg, ("I", "aVL", "V5", "V6"), 0.05)
        ant_std = h.std_leads(ecg, ("V1", "V2", "V3"), 0.05)
        rca = s2 is not None and s3 is not None and s3 > s2 and bool(std_i)
        lcx = (s2 is not None and s3 is not None and s2 >= s3 and not h.std_leads(ecg, ("I",), 0.05)
               and bool(lat_ste or ant_std))
        crit = [self.crit("rca", "STE III > II with STD in I/aVL", rca, ["II", "III"] + std_i),
                self.crit("lcx", "STE II >= III, no STD in I, lateral STE or V1-V3 STD", lcx, lat_ste + ant_std)]
        terr = "RCA" if rca and not lcx else "LCx" if lcx and not rca else "RCA or LCx (indeterminate)"
        return self.result(Status.PRESENT, crit, leads=inf, territory=f"inferior - {terr}",
                           explanation=f"inferior STE; culprit pattern suggests {terr}")


@register
class RVInvolvement(Rule):
    id = "rv_involvement"
    name = "Right-ventricular involvement in inferior OMI"
    category = Category.MODIFIER
    evidence_level = EvidenceLevel.VALIDATED
    territory = "proximal RCA (RV branch)"
    description = ("Inferior STE with STE >= 1 mm in V4R (Zehender 1993) or, if right-sided leads are not "
                   "recorded, STE >= 1 mm in V1 exceeding that in V2 (surrogate; borderline).")
    references = (refs.ZEHENDER1993, refs.ZIMETBAUM2003, refs.ESC2023)
    default_params = {"inferior_ste_mv": 0.05, "v4r_ste_mv": 0.1, "v1_ste_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        ecg, p = ctx.ecg, self.params
        if h.depolarization_confounders(ctx.conduction, rbbb=True):
            return self.not_applicable("conduction abnormality")
        inf = h.contiguous_subset(h.ste_leads(ecg, h.INFERIOR, p["inferior_ste_mv"]))
        if not inf:
            return self.result(Status.NOT_APPLICABLE, explanation="no inferior STE")
        v4r = ecg.value("V4R", "st_j")
        if v4r is not None:
            hit = v4r >= p["v4r_ste_mv"]
            crit = [self.crit("v4r", "STE >= 1 mm in V4R", hit, ["V4R"], st_mm=h.to_mm(v4r))]
            return self.result(Status.PRESENT if hit else Status.ABSENT, crit, leads=inf + ["V4R"] if hit else [],
                               explanation="STE in V4R with inferior STE" if hit else "")
        v1, v2 = ecg.value("V1", "st_j"), ecg.value("V2", "st_j")
        hit = v1 is not None and v2 is not None and v1 >= p["v1_ste_mv"] and v1 > v2
        crit = [self.crit("v1_surrogate", "STE >= 1 mm in V1 > V2 (V4R not recorded)", hit, ["V1", "V2"])]
        if hit:
            return self.result(Status.BORDERLINE, crit, leads=inf + ["V1"],
                               explanation="STE in V1 > V2 with inferior STE - record V4R",
                               caveats=["surrogate sign; confirm with right-sided leads"])
        return self.result(Status.ABSENT, crit)
