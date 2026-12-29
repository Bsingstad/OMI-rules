# Literature basis of the OMI rules

This document records, for every rule, the criteria as implemented, the sources, the evidence
level and every operationalisation choice made where the literature is qualitative. Thresholds are
in mm at standard calibration (1 mm = 0.1 mV); ST levels are J-point values relative to the PR
segment unless stated otherwise.

**Verification status.** Items marked ✅ were checked against the primary paper (full text or
abstract) or an authoritative review during development (November 2026). Items marked ⚠️ come from
secondary sources or the developer's background knowledge and **must be verified against the
original paper before publication**.

Key overview sources:
- Byrne RA et al. *2023 ESC Guidelines for the management of acute coronary syndromes.* Eur Heart J 2023;44:3720-3826 (ESC2023).
- Thygesen K et al. *Fourth Universal Definition of MI.* Eur Heart J 2019;40:237-269 (UDMI4).
- Ricci F, …, Meyers HP, Herman R, Smith SW. *ECG patterns of occlusion myocardial infarction: a narrative review.* Ann Emerg Med 2025;85:330-340 (open access) ✅. This is the main source for the OMI-pattern table.
- Kontos MC et al. *2022 ACC Expert Consensus Decision Pathway on acute chest pain.* JACC 2022;80:1925-1960. It lists hyperacute T waves and posterior OMI as STEMI equivalents (as cited by Ricci 2025).

---

## 1. The twelve requested patterns

| # | Pattern (rule id) | Implemented criteria | Evidence | Verification / notes |
|---|---|---|---|---|
| 1 | Hyperacute T waves (`hyperacute_t_waves`) | Published **HATW score** with lead-group-specific nested logistic equations (limb / V2-V3 / V4-V6). Inputs: T-wave area J→T end (mV·ms), total QRS amplitude (max−min, mV), T peak→end and J→T peak (ms). **Lead eligibility:** not aVR or V1; QRS ≤110 ms; QRS amplitude ≥1 mm; positive T ≥1 mm; both T limbs ≥40 ms; no inverted or biphasic dip (>0.5 mm before the peak, >1 mm after it). **Present** if 2 contiguous leads have a mean score ≥0.7; **borderline** at ≥0.5. | single study (multi-centre derivation + validation). Validation spec 98.4%, sens 20.7% in STEMI-negative patients. | ✅ Equations read from Figure 2 of Meyers HP et al. JACC Adv 2025;4:102120. Our feature extraction differs from the PMcardio software used in the paper; the symmetry term in V4-V6 is very sensitive to T-end placement (0.157 per ms). |
| 2 | de Winter (`de_winter`) | Up-sloping J-point STD ≥1 mm continuing into tall positive T in ≥2 contiguous precordial leads. "Tall" T = ≥5 mm **and** ≥50% of QRS amplitude (*inferred*). Supportive: STE in aVR, no precordial STE. Borderline: STD 0.5–1 mm or a single lead. | validated (several series) | ✅ de Winter 2008 NEJM; Verouden 2009; Ricci 2025. |
| 3 | Wellens A (`wellens_type_a`) | Biphasic (+/−) T in **V2 and V3**, terminal negativity ≥0.5 mm. ST <1 mm in V2-V3, no Q/QS in V1-V4, R waves ≥1 mm in V2-V3. **Present only if symptoms = pain-free**; otherwise borderline ("Wellens-like"). | validated | ✅ concept and V2-V3 location (Ricci 2025, Rhinehardt 2002). ⚠️ the exact Rhinehardt 2002 criteria list is from background knowledge. |
| 4 | Wellens B (`wellens_type_b`) | As for type A, but T inversion ≥2 mm in V2 and V3. A 1–2 mm inversion is borderline. | validated | "Deep" = 2 mm is an *inferred* operationalisation. |
| 5 | Aslanger (`aslanger_pattern`) | All three of: (1) STE in III (≥0.5 mm), not in II or aVF; (2) STD ≥0.5 mm in any of V4-V6 with positive or terminally positive T, and none in V2; (3) ST V1 > ST V2. | single study | ✅ criteria (Aslanger 2020 J Electrocardiol 61:41-46, via LITFL and Ricci 2025). The 0.5 mm thresholds are *inferred* ("often <1 mm"). |
| 6 | South African flag (`south_african_flag`) | STE ≥0.5 mm in I, aVL **and** V2, with STD ≥0.5 mm in III. Partial patterns are borderline. | case series / expert | ✅ Littmann 2016 Am J Emerg Med 34:107-109; Ricci 2025. Amplitude thresholds are *inferred* ("often subtle"). |
| 7 | Posterior OMI (`posterior_omi`) | Ischaemic STD maximal in V1-V4 (not V5-V6). **Present:** STD ≥0.5 mm in ≥2 contiguous of V1-V4, or ≥1 mm in one of V2-V4. **Borderline:** ≥0.5 mm in a single lead of V2-V4. STD must persist at J+60 ms; isolated V1 STD is not counted. Not applicable in RBBB, LBBB, pacing or LVH. | validated / guideline concept | ✅ Meyers 2021 JAHA 10:e022866 (spec 96-97%, sens 37%); UDMI4 posterior criterion. "Persist at J+60" is *inferred* (operationalises "ischaemic"). |
| 8 | Terminal QRS distortion (`terminal_qrs_distortion`) | With STE ≥1 mm in V2-V4: absence of **both** an S wave (terminal QRS not >0.2 mm below baseline) **and** a J-point notch in V2 **or** V3. Not applicable in BBB, pacing or LVH. | single study (0/171 early repolarisation) | ✅ Lee 2016 Am J Emerg Med 34:2182-5. Ricci's table says "either V2 or V3"; its text says "both". The original's "either" is implemented. The J wave is notch-only (slur detection not implemented). |
| 9 | Modified Sgarbossa (`modified_sgarbossa`) | In LBBB or ventricular pacing, any of: concordant STE ≥1 mm; concordant STD ≥1 mm in V1-V3; STE ≥1 mm with ST/S ≤ −0.25. Borderline: ST/S ≤ −0.20, or concordant STD in V4-V6 (Dodd 2021). Also `sgarbossa_original` (5/3/2 points, ≥3) and `barcelona_criteria`. | validated | ✅ Smith 2012; Meyers 2015; Dodd 2021 (paced: sens 81% vs 56%); Di Marco 2020 JAHA (Barcelona: deviation ≥1 mm concordant in any lead, or discordant in leads with max(R,S) ≤6 mm). |
| 10 | Precordial swirl (`precordial_swirl`) | Narrow QRS, no LVH: STE in V1 and/or V2 with STD in V5 and/or V6 (each ≥0.5 mm) is **borderline**. Adding a T/S amplitude ratio >0.40 in V2 makes it **present**. | single study | ✅ Goss 2025 J Electrocardiol (art. 153931): broad definition PPV 42% / spec 92%; with T/S >0.4, PPV 70% / spec 98%. Amplitude thresholds are *inferred* ("any"). |
| 11 | Northern OMI (`northern_omi`) | **Present** (Ricci 2025 definition): STE in aVR and aVL with negative T in both, plus STD with positive or biphasic T in the inferior leads and in V4-V6. **Borderline** (Ni 2026 modified definition): STE in aVR and aVL with STD in II, III and aVF. | expert (new) | ✅ Ricci 2025 introduces the pattern; Ni 2026 J Electrocardiol 95:154212 (found few cases meeting the original definition). Not validated. |
| 12 | New bifascicular block (`new_bifascicular_block`) | RBBB plus LAFB, with STE ≥1 mm in V1-V4/I/aVL or concordant inferior STD ≥1 mm. **Present** only if a prior ECG lacked RBBB+LAFB; borderline without a prior. | expert / registry | ✅ Ricci 2025 table; Widimsky 2012 EHJ (RBBB in AMI). Conduction definitions follow AHA/ACCF/HRS 2009 (Surawicz). |

## 2. Additional patterns found and implemented

| Pattern (rule id) | Criteria | Evidence | Verification / notes |
|---|---|---|---|
| ESC/UDMI STEMI criteria (`stemi_esc`) | J-point STE in ≥2 contiguous leads: V2-V3 ≥2.5 mm (men <40), ≥2 mm (men ≥40), ≥1.5 mm (women); ≥1 mm elsewhere. Not applicable in LBBB or pacing. Borderline: a contiguous pair at ≥75% of threshold. | guideline | ✅ thresholds (UDMI4/ESC2023). For unknown sex, the V2-V3 policy defaults to 2 mm (configurable). |
| Posterior leads (`posterior_leads_ste`) / right-sided leads (`right_ventricular_ste`) | V7-V9 ≥0.5 mm (≥1 mm in men <40); V3R/V4R ≥0.5 mm (≥1 mm in men <30). Only if these leads were recorded. | guideline | ✅ UDMI4/ESC2023. |
| Inferior STE with aVL STD (`avl_std_inferior_omi`) | STE in ≥2 inferior leads with STD in aVL; aVL TWI instead of STD is borderline. | single study | ✅ Bischof 2016 (aVL STD separates inferior STEMI from pericarditis). Present in 50% of OMIs in Meyers' series (Ricci 2025, Table 1). |
| Smith/Driver LAD formula (`lad_formula_4var`, `lad_formula_3var`) | 4-variable: 0.052·QTc − 0.151·QRSV2 − 0.268·RV4 + 1.062·STE60V3 ≥18.2 (borderline ≥17.75 is an implementation choice). 3-variable: >23.4 (modifier only). Approximate study gate: anterior STE ≥1 mm in V2-V4; exclude precordial STE >5 mm, inferior/precordial STD ≥0.5 mm, inverted T V2-V6, any measured Q in V2-V4 and TQRSD. | validated (external: Bozbeyoglu 2018) | ✅ Primary published equations and cut-points checked against Smith 2012, Driver 2017 and Bozbeyoglu 2018. ⚠️ The gate still approximates source eligibility; the two papers differ in inferior STD definitions and morphology exclusions are incomplete. See [source audit](SOURCE_VERIFICATION.md). |
| RBBB with anterior STE (`rbbb_omi`) | In RBBB (no LVH): STE ≥1 mm at J and J+40 in ≥2 contiguous of V1-V4. | single study / expert | Widimsky 2012; Neumann 2019 (STEMI mm-criteria 40% sensitive in RBBB). |
| BBB/pacing with ongoing symptoms (`bbb_paced_ongoing_ischemia`) | LBBB, RBBB or pacing with symptoms = ongoing → borderline. | guideline | ⚠️ ESC 2023 wording is paraphrased (manage like STEMI when ischaemic symptoms are ongoing); verify against the guideline text. Ricci 2025 confirms the RBBB recommendation. |
| Diffuse STD with aVR STE (`diffuse_std_avr_ste`, high-risk, **not** OMI) | STD ≥1 mm in ≥8 leads with STE in aVR and/or V1; aVR > V1 favours left main. | guideline | ⚠️ ESC 2023 wording paraphrased; Yamaji 2001; Knotts 2013 (usually not an occlusion). |
| LVH with disproportionate STE (`lvh_disproportionate_ste`) | In LVH, STE/QRS (peak-to-peak) ≥25% in any of V1-V3. | single study (n=79) | ✅ Armstrong 2012 (ratio of STE to R-S magnitude; median 25% vs 9.2%). ⚠️ The exact denominator (R-S magnitude vs S depth) should be checked; it is configurable. |
| Sclarovsky-Birnbaum grade 3 (`sclarovsky_birnbaum_grade3`, modifier) | In STE leads, S disappears (Rs leads) or J ≥50% of R (qR leads), in ≥2 contiguous leads. | validated (prognostic) | ⚠️ Birnbaum & Drew 2003 Postgrad Med J (background knowledge). |
| Subtle STE with reciprocal STD (`subtle_ste_reciprocal`, modifier) | STE ≥0.5 mm (below ESC threshold) in ≥2 contiguous leads with reciprocal STD ≥0.5 mm. | expert | Operationalisation of a general principle (Meyers 2021 IJC Heart Vasc; Ricci 2025: reciprocal change in 82%). Demoted to a modifier because it is not a named, published rule. |
| RV involvement (`rv_involvement`, modifier) | Inferior STE with V4R STE ≥1 mm (or V1 STE ≥1 mm and > V2 as a borderline surrogate). | validated | ✅ Zehender 1993 (V4R); ⚠️ the V1 surrogate is from Zimetbaum 2003 (background knowledge). |
| Culprit localisation (`inferior_culprit_localization`, `anterior_culprit_localization`, modifiers) | RCA vs LCx (STE III > II, STD I/aVL; Zimetbaum 2003). Proximal vs distal LAD (aVR STE, V5 STD, RBBB, V1 STE >2.5 mm, inferior STD vs STE; Engelen 1999). | validated / single study | ⚠️ background knowledge; verify thresholds. |
| T-wave signs (modifiers): `avl_t_inversion`, `precordial_t_imbalance` (TV1 > TV6), `inverted_u_waves`; `t_pseudonormalization` (prior ECG needed; OMI-equivalent, expert) | see rule descriptions | expert / single study | ⚠️ Hassen 2014; Manno 1983; Gerson 1979 (background knowledge). |
| Guideline context (modifiers): `ischemic_std_twi`, `pathological_q_waves`, `dynamic_st_change` | UDMI4 ischaemic STD ≥0.5 mm / TWI >1 mm; V2-V3 Q >20 ms or QS; other leads Q ≥30 ms and ≥1 mm deep or QS in two contiguous leads; new STE ≥1 mm or STD ≥0.5 mm vs prior ECG. | guideline | ✅ UDMI4 Table 3 (Q-wave subset; LVH/LBBB excluded, QS tolerance is inferred). See [source audit](SOURCE_VERIFICATION.md). |

## 3. Mimics

| Mimic (rule id) | Criteria | Source |
|---|---|---|
| LV aneurysm (`lv_aneurysm_mimic`) | Anterior STE with Q/QS in V1-V4. Acute MI is favoured if ΣT/ΣQRS (V1-V4) >0.22 or any lead T/QRS ≥0.36; otherwise the pattern is aneurysm-like. | ✅ Klein 2015; Smith 2005. ⚠️ The QRS amplitude definition (largest single deflection) is *inferred*. |
| LVH with proportionate STE (`lvh_ste_mimic`) | LVH voltage with STE/QRS <25% in all STE leads V1-V3. | Armstrong 2012 |
| Early repolarisation (`early_repolarization_pattern`) | J notch with J ≥1 mm in ≥2 contiguous inferior or lateral leads, QRS <120 ms. | Macfarlane 2015 consensus. Slur detection not implemented. |
| Pericarditis (`pericarditis_pattern`) | Diffuse STE (≥5 leads, ≥2 territories) without reciprocal STD (except aVR/V1), with PR depression or STE II ≥ III. | ESC 2015 pericardial guidelines; Bischof 2016 |
| Brugada type 1 (`brugada_type1`) | Coved STE ≥2 mm in V1/V2 descending into a negative T. | ESC 2022 ventricular arrhythmia guidelines |
| Hyperkalaemia (`hyperkalemia_t_waves`) | Tall (≥5 mm or ≥R), narrow (full width at half maximum ≤90 ms), symmetric T in ≥2 precordial leads. | *Inferred* operationalisation (Levis 2013 description) |
| Takotsubo (`takotsubo_pattern`) | Anterior STE with STD in aVR and no STE in V1. | ⚠️ Kosuge 2010 JACC (reported sens 91% / spec 96%; background knowledge) |

## 4. Measurement methods reused (signal front-end)

- **Filtering:** zero-phase Butterworth filters, high-pass 0.5 Hz (≤0.67 Hz for zero-phase filters per AHA, Kligfield 2007), plus a mains notch.
- **QRS detection:** multi-lead Pan-Tompkins-style energy detector (Pan & Tompkins 1985). Per-lead normalisation and capping make it robust to single-lead artefacts. NeuroKit2 (Makowski 2021) is optional.
- **Median beat:** sample-wise median of aligned dominant beats, excluding premature or poorly correlated beats.
- **Global QRS onset/offset (J point):** spatial-velocity threshold, as in the Glasgow program and BRAVEHEART (Stabenau & Waks 2023).
- **T end:** median of per-lead tangent-method T ends (Lepeschkin & Surawicz 1952).
- **Baseline:** PR segment / PQ junction (AHA/ACCF/HRS 2009 Part IV, Rautaharju).
- **Conduction:** AHA/ACCF/HRS 2009 Part III (Surawicz) for BBB and fascicular blocks; Sokolow-Lyon and Cornell voltage for LVH.

## 5. Bias and population notes

- Most OMI-pattern papers come from a small number of expert groups (Smith/Meyers/Aslanger), mostly as retrospective, angiography-selected or case-control series. Many patterns (Northern OMI, precordial swirl, South African flag) have little or no independent validation.
- ST-elevation thresholds were derived largely in populations of Western-European descent. J-point amplitudes vary with ethnicity, age and sex (Ricci 2025, citing Macfarlane 2014 and Reddy 2008). This is relevant both for the Chinese validation cohort and for Norwegian use.
- Sex-specific thresholds exist only for V2-V3. Women were under-represented in several derivation cohorts (e.g. 17.6% of OMI patients were female in the HATW validation group).
- Thresholds chosen where the literature is qualitative ("*inferred*" above) are design decisions that should be reviewed by the research group.
