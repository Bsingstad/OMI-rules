"""OMI detection in the presence of conduction abnormalities.

* ``sgarbossa_original``  - Sgarbossa 1996 weighted criteria (LBBB / paced).
* ``modified_sgarbossa``  - Smith 2012 modified Sgarbossa (ST/S ratio), validated in LBBB (Meyers
                            2015) and ventricular paced rhythm (Dodd 2021).
* ``barcelona_criteria``  - Di Marco 2020 (LBBB).
* ``bbb_paced_ongoing_ischemia`` - ESC 2023: BBB/paced rhythm with ongoing ischaemic symptoms.
* ``rbbb_omi``            - anterior ST elevation in RBBB.
* ``new_bifascicular_block`` - new RBBB + LAFB with ischaemic ST changes (proximal LAD).
"""
from __future__ import annotations

from ..leads import STANDARD_12
from ..models import Symptoms
from . import helpers as h
from . import refs
from .base import Category, EvidenceLevel, Rule, RuleContext, Status, register

LEADS = tuple(ld for ld in STANDARD_12)


def _lbbb_or_paced(ctx: RuleContext) -> bool:
    return bool(ctx.conduction.lbbb or ctx.conduction.ventricular_paced)


@register
class SgarbossaOriginal(Rule):
    id = "sgarbossa_original"
    name = "Sgarbossa criteria (original, weighted)"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.VALIDATED
    description = ("In LBBB / ventricular pacing: concordant STE >= 1 mm in any lead (5 points), STD "
                   ">= 1 mm in V1-V3 (3 points), discordant STE >= 5 mm (2 points); score >= 3 positive "
                   "(specificity ~90-98%, low sensitivity). Score 2 -> borderline.")
    references = (refs.SGARBOSSA1996, refs.ESC2023, refs.DODD2021)

    def evaluate(self, ctx: RuleContext):
        if not _lbbb_or_paced(ctx):
            return self.not_applicable("no LBBB or ventricular pacing")
        ecg = ctx.ecg
        conc = h.leads_meeting(ecg, LEADS, lambda lm: lm.qrs_polarity == 1 and lm.st_j >= 0.1)
        std13 = h.leads_meeting(ecg, ("V1", "V2", "V3"), lambda lm: lm.st_j <= -0.1)
        disc5 = h.leads_meeting(ecg, LEADS, lambda lm: lm.qrs_polarity == -1 and lm.st_j >= 0.5)
        score = 5 * bool(conc) + 3 * bool(std13) + 2 * bool(disc5)
        crit = [self.crit("concordant_ste", "concordant STE >= 1 mm (5)", bool(conc), conc),
                self.crit("std_v1v3", "STD >= 1 mm in V1-V3 (3)", bool(std13), std13),
                self.crit("discordant_ste5", "discordant STE >= 5 mm (2)", bool(disc5), disc5, score=score)]
        leads = conc + std13 + disc5
        if score >= 3:
            return self.result(Status.PRESENT, crit, leads=leads, explanation=f"Sgarbossa score {score}")
        if score == 2:
            return self.result(Status.BORDERLINE, crit, leads=leads, explanation="Sgarbossa score 2")
        return self.result(Status.ABSENT, crit, explanation=f"Sgarbossa score {score}")


@register
class ModifiedSgarbossa(Rule):
    id = "modified_sgarbossa"
    name = "Smith-modified Sgarbossa criteria"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.VALIDATED
    description = ("In LBBB or ventricular paced rhythm, any of: (1) concordant STE >= 1 mm in >= 1 lead; "
                   "(2) concordant STD >= 1 mm in >= 1 of V1-V3; (3) STE >= 1 mm with ST/S ratio <= -0.25 "
                   "(STE >= 25% of the preceding S-wave depth) in >= 1 lead. Validated: LBBB sens 80%/spec "
                   "99% (Meyers 2015); paced sens 81%/spec 96% (Dodd 2021). Borderline: ST/S <= -0.20, or "
                   "concordant STD in V4-V6 (Dodd 2021 extension).")
    references = (refs.SMITH2012_SGARBOSSA, refs.MEYERS2015, refs.DODD2021, refs.RICCI2025)
    default_params = {"st_mv": 0.1, "ratio": -0.25, "borderline_ratio": -0.20}

    def evaluate(self, ctx: RuleContext):
        if not _lbbb_or_paced(ctx):
            return self.not_applicable("no LBBB or ventricular pacing")
        ecg, p = ctx.ecg, self.params
        c1 = h.leads_meeting(ecg, LEADS, lambda lm: lm.qrs_polarity == 1 and lm.st_j >= p["st_mv"])
        c2 = h.leads_meeting(ecg, ("V1", "V2", "V3"), lambda lm: lm.qrs_polarity == -1 and lm.st_j <= -p["st_mv"])
        ratios = {}
        for ld in LEADS:
            lm = ecg.lead(ld)
            if lm is None or lm.st_j is None or lm.qrs_polarity != -1 or not lm.qrs_negative:
                continue
            if lm.st_j >= p["st_mv"]:
                ratios[ld] = lm.st_j / lm.qrs_negative      # negative number
        c3 = [ld for ld, r in ratios.items() if r <= p["ratio"]]
        c3b = [ld for ld, r in ratios.items() if p["ratio"] < r <= p["borderline_ratio"]]
        v46 = h.leads_meeting(ecg, ("V4", "V5", "V6"),
                              lambda lm: lm.qrs_polarity == -1 and lm.st_j <= -p["st_mv"])
        crit = [self.crit("concordant_ste", "concordant STE >= 1 mm", bool(c1), c1),
                self.crit("concordant_std_v1v3", "concordant STD >= 1 mm in V1-V3", bool(c2), c2),
                self.crit("st_s_ratio", "ST/S <= -0.25 with STE >= 1 mm", bool(c3), c3,
                          ratios={k: round(v, 3) for k, v in ratios.items()}),
                self.crit("concordant_std_v4v6", "concordant STD >= 1 mm in V4-V6 (Dodd 2021)", bool(v46), v46)]
        caveats = ["ventricular paced rhythm: validated by Dodd 2021"] if ctx.conduction.ventricular_paced else []
        if c1 or c2 or c3:
            parts = (["concordant STE " + ", ".join(c1)] if c1 else []) + \
                    (["concordant STD " + ", ".join(c2)] if c2 else []) + \
                    (["excessively discordant STE " + ", ".join(c3)] if c3 else [])
            return self.result(Status.PRESENT, crit, leads=c1 + c2 + c3, explanation="; ".join(parts),
                               caveats=caveats)
        if c3b or v46:
            return self.result(Status.BORDERLINE, crit, leads=c3b + v46, caveats=caveats,
                               explanation="; ".join((["ST/S between -0.20 and -0.25 in " + ", ".join(c3b)] if c3b
                                                      else []) + (["concordant STD in " + ", ".join(v46)]
                                                                  if v46 else [])))
        return self.result(Status.ABSENT, crit, caveats=caveats)


@register
class BarcelonaCriteria(Rule):
    id = "barcelona_criteria"
    name = "Barcelona criteria (LBBB)"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    description = ("In LBBB: ST deviation >= 1 mm concordant with the QRS polarity in any lead, or ST "
                   "deviation >= 1 mm discordant with the QRS in any lead with max(R|S) voltage <= 6 mm. "
                   "Di Marco 2020: sensitivity 93-95%, specificity 89-94% for acute MI (outcome: AMI, "
                   "not specifically occlusion). Not validated for paced rhythm.")
    references = (refs.DIMARCO2020,)
    default_params = {"st_mv": 0.1, "low_voltage_mv": 0.6}

    def evaluate(self, ctx: RuleContext):
        if ctx.conduction.ventricular_paced:
            return self.not_applicable("ventricular pacing is outside the Barcelona study population")
        if not ctx.conduction.lbbb:
            return self.not_applicable("no LBBB")
        ecg, p = ctx.ecg, self.params
        conc, disc_lv = [], []
        for ld in LEADS:
            lm = ecg.lead(ld)
            if lm is None or lm.st_j is None or lm.qrs_polarity is None or abs(lm.st_j) < p["st_mv"]:
                continue
            same = (lm.st_j > 0) == (lm.qrs_polarity > 0)
            if same:
                conc.append(ld)
            else:
                vmax = max(lm.qrs_positive or 0, abs(lm.qrs_negative or 0))
                if vmax <= p["low_voltage_mv"]:
                    disc_lv.append(ld)
        crit = [self.crit("concordant_deviation", "concordant ST deviation >= 1 mm", bool(conc), conc),
                self.crit("discordant_low_voltage", "discordant ST deviation >= 1 mm with max(R|S) <= 6 mm",
                          bool(disc_lv), disc_lv)]
        if conc or disc_lv:
            return self.result(Status.PRESENT, crit, leads=conc + disc_lv,
                               caveats=["discordant STD in low-voltage leads may occur without AMI "
                                        "(Macfarlane editorial)"] if disc_lv and not conc else [],
                               explanation="; ".join((["concordant ST deviation " + ", ".join(conc)] if conc else [])
                                                     + (["discordant deviation in low-voltage "
                                                         + ", ".join(disc_lv)] if disc_lv else [])))
        return self.result(Status.ABSENT, crit)


@register
class BBBPacedOngoingIschemia(Rule):
    id = "bbb_paced_ongoing_ischemia"
    name = "Bundle branch block / paced rhythm with ongoing ischaemic symptoms"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.GUIDELINE
    description = ("ESC 2023 lists LBBB, RBBB and ventricular paced rhythm among atypical ECG "
                   "presentations: with ongoing ischaemic symptoms these patients should be managed "
                   "similarly to STEMI (primary PCI strategy), whether or not the BBB is known. Reported "
                   "as borderline (clinical, not ECG-specific).")
    references = (refs.ESC2023,)

    def evaluate(self, ctx: RuleContext):
        cs = ctx.conduction
        kinds = [n for n, v in (("LBBB", cs.lbbb), ("RBBB", cs.rbbb), ("ventricular pacing", cs.ventricular_paced)) if v]
        if not kinds:
            return self.not_applicable("no bundle branch block or pacing")
        ongoing = ctx.clinical.symptoms == Symptoms.ONGOING
        crit = [self.crit("bbb_or_paced", "LBBB, RBBB or ventricular paced rhythm", True, kinds=kinds),
                self.crit("ongoing_symptoms", "ongoing ischaemic symptoms", ongoing)]
        if ongoing:
            return self.result(Status.BORDERLINE, crit,
                               explanation=f"{', '.join(kinds)} with ongoing ischaemic symptoms - ESC 2023: "
                                           "manage similarly to STEMI")
        return self.result(Status.ABSENT, crit, explanation=f"{', '.join(kinds)}; symptoms not ongoing/unknown")


@register
class RBBBOMI(Rule):
    id = "rbbb_omi"
    name = "Anterior ST elevation in RBBB"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.SINGLE_STUDY
    territory = "LAD"
    description = ("In RBBB the expected secondary change in V1-V3 is ST depression / T inversion; ST "
                   "elevation >= 1 mm in >= 2 contiguous of V1-V4 is therefore abnormal and suggests "
                   "(proximal) LAD occlusion (Widimsky 2012; STEMI mm-criteria only ~40% sensitive in RBBB, "
                   "Neumann 2019). Borderline: >= 0.5 mm.")
    references = (refs.WIDIMSKY2012, refs.NEUMANN2019, refs.ESC2023, refs.RICCI2025)
    default_params = {"ste_mv": 0.1, "borderline_ste_mv": 0.05}

    def evaluate(self, ctx: RuleContext):
        if not ctx.conduction.rbbb:
            return self.not_applicable("no RBBB")
        if ctx.conduction.lvh:
            return self.not_applicable("RBBB with LVH voltage - anterior STE may be secondary")
        ecg, p = ctx.ecg, self.params

        def persistent(thr, leads):   # STE at J and J+40 ms (avoid counting the tail of R')
            return [ld for ld in h.ste_leads(ecg, leads, thr) if ld in h.ste_leads(ecg, leads, thr, point="j40")]

        ste = h.contiguous_subset(persistent(p["ste_mv"], ("V1", "V2", "V3", "V4")))
        weak = h.contiguous_subset(persistent(p["borderline_ste_mv"], ("V1", "V2", "V3")))
        crit = [self.crit("anterior_ste", "STE >= 1 mm in >= 2 contiguous V1-V4", bool(ste), ste),
                self.crit("weak_ste", "STE >= 0.5 mm in >= 2 contiguous V1-V3", bool(weak), weak)]
        if ste:
            return self.result(Status.PRESENT, crit, leads=ste,
                               explanation=f"ST elevation in {', '.join(ste)} despite RBBB")
        if weak:
            return self.result(Status.BORDERLINE, crit, leads=weak,
                               explanation=f"small ST elevation in {', '.join(weak)} despite RBBB")
        return self.result(Status.ABSENT, crit)


@register
class NewBifascicularBlock(Rule):
    id = "new_bifascicular_block"
    name = "New bifascicular block (RBBB + LAFB) with ischaemic changes"
    category = Category.OMI_EQUIVALENT
    evidence_level = EvidenceLevel.EXPERT
    territory = "proximal LAD (septal perforators)"
    description = ("New RBBB plus new LAFB with concordant ST elevation in anterior and/or lateral leads "
                   "or concordant ST depression in inferior leads (Ricci 2025; Widimsky 2012). 'New' "
                   "requires a prior ECG; without one, the finding is borderline.")
    references = (refs.RICCI2025, refs.WIDIMSKY2012, refs.SURAWICZ2009)
    default_params = {"st_mv": 0.1}

    def evaluate(self, ctx: RuleContext):
        cs = ctx.conduction
        if not (cs.rbbb and cs.lafb):
            return self.not_applicable("RBBB + LAFB not present")
        ecg, p = ctx.ecg, self.params
        ste = h.ste_leads(ecg, ("V1", "V2", "V3", "V4", "I", "aVL"), p["st_mv"])
        inf_std = h.leads_meeting(ecg, h.INFERIOR, lambda lm: lm.st_j <= -p["st_mv"] and lm.qrs_polarity == -1)
        ischemic = bool(ste or inf_std)
        if ctx.prior is not None and ctx.prior_conduction is not None:
            pc = ctx.prior_conduction
            new = not (pc.rbbb and pc.lafb)
        else:
            new = None
        crit = [self.crit("rbbb_lafb", "RBBB + LAFB", True),
                self.crit("new", "new compared with prior ECG", new),
                self.crit("ischemic", "STE >= 1 mm in V1-V4/I/aVL or concordant inferior STD", ischemic,
                          ste + inf_std)]
        if new is False:
            return self.result(Status.ABSENT, crit, explanation="bifascicular block present on prior ECG")
        if new and ischemic:
            return self.result(Status.PRESENT, crit, leads=ste + inf_std,
                               explanation="new RBBB + LAFB with ischaemic ST changes")
        if ischemic or new:
            return self.result(Status.BORDERLINE, crit, leads=ste + inf_std,
                               explanation="RBBB + LAFB " + ("with ischaemic ST changes (newness unknown - "
                                                              "no prior ECG)" if ischemic else
                                                              "new, without ischaemic ST changes"))
        return self.result(Status.ABSENT, crit, explanation="RBBB + LAFB without ischaemic ST changes, "
                                                            "newness unknown")
