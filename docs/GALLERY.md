# Synthetic-ECG gallery

One picture per rule, showing an example that the rule detects. Leads reported by the rule are
drawn in **red**; for rules that compare with an earlier ECG, the prior ECG is the dashed grey
trace.

> **These are not real ECGs.** Each figure is a schematic reconstruction of the synthetic
> *measurement set* used in the rule's positive unit test (`tests/test_rules.py`, built with
> `omi_rules.testing.make_ecg`). The beats pass through the measured ST levels and T-wave
> amplitudes, but QRS and T shapes are idealised. Use them to understand what a rule looks for,
> not as teaching examples of real-world morphology or for clinical decisions.

Regenerate with `python scripts/make_gallery.py` (needs `matplotlib`). Spotted a picture that
doesn't match the published pattern? Please open a
[verification issue](https://github.com/Bsingstad/OMI-rules/issues/new?template=verification.md).

## Contents

**STEMI criteria (ESC 2023):** [Posterior-lead ST elevation (V7-V9)](#posterior-leads-ste) · [Right-sided lead ST elevation (V3R/V4R)](#right-ventricular-ste) · [STEMI criteria (ESC 2023 / 4th UDMI)](#stemi-esc)

**OMI patterns (STEMI-negative / STEMI-equivalent):** [Aslanger pattern](#aslanger-pattern) · [Inferior ST elevation with ST depression in aVL](#avl-std-inferior-omi) · [Barcelona criteria (LBBB)](#barcelona-criteria) · [Bundle branch block / paced rhythm with ongoing ischaemic symptoms](#bbb-paced-ongoing-ischemia) · [de Winter pattern](#de-winter) · [Hyperacute T waves (HATW score)](#hyperacute-t-waves) · [Subtle LAD occlusion vs early repolarisation - 4-variable formula](#lad-formula-4var) · [LVH with disproportionate anterior ST elevation](#lvh-disproportionate-ste) · [Smith-modified Sgarbossa criteria](#modified-sgarbossa) · [New bifascicular block (RBBB + LAFB) with ischaemic changes](#new-bifascicular-block) · [Northern OMI](#northern-omi) · [Posterior OMI (ST depression maximal in V1-V4)](#posterior-omi) · [Precordial swirl sign](#precordial-swirl) · [Anterior ST elevation in RBBB](#rbbb-omi) · [Sgarbossa criteria (original, weighted)](#sgarbossa-original) · [South African flag sign](#south-african-flag) · [T-wave pseudo-normalisation (vs prior ECG)](#t-pseudonormalization) · [Terminal QRS distortion (V2-V3)](#terminal-qrs-distortion) · [Wellens syndrome - type A (biphasic T)](#wellens-type-a) · [Wellens syndrome - type B (deep T inversion)](#wellens-type-b)

**High-risk ischaemia (not usually occlusion):** [Diffuse ST depression with ST elevation in aVR/V1](#diffuse-std-avr-ste)

**Supportive signs and modifiers:** [LAD occlusion site (proximal vs distal)](#anterior-culprit-localization) · [T inversion in aVL (early inferior OMI sign)](#avl-t-inversion) · [Dynamic ST change versus prior ECG](#dynamic-st-change) · [Inferior OMI culprit (RCA vs LCx)](#inferior-culprit-localization) · [Inverted U waves (V2-V5)](#inverted-u-waves) · [Ischaemic ST depression / T-wave inversion (ESC/UDMI)](#ischemic-std-twi) · [Subtle LAD occlusion vs early repolarisation - 3-variable formula](#lad-formula-3var) · [Pathological Q waves (4th UDMI)](#pathological-q-waves) · [Loss of precordial T-wave balance (T V1 > T V6)](#precordial-t-imbalance) · [Right-ventricular involvement in inferior OMI](#rv-involvement) · [Sclarovsky-Birnbaum ischaemia grade 3](#sclarovsky-birnbaum-grade3) · [Subtle ST elevation with reciprocal ST depression](#subtle-ste-reciprocal)

**Mimics:** [Brugada type 1 pattern](#brugada-type1) · [Early repolarisation pattern (J waves)](#early-repolarization-pattern) · [Hyperkalaemia-type peaked T waves](#hyperkalemia-t-waves) · [LV aneurysm morphology (persistent STE with Q waves)](#lv-aneurysm-mimic) · [LVH with proportionate anterior ST elevation](#lvh-ste-mimic) · [Acute pericarditis pattern](#pericarditis-pattern) · [Takotsubo-favouring ECG (vs anterior STEMI)](#takotsubo-pattern)

## STEMI criteria (ESC 2023)

<a id="posterior-leads-ste"></a>
### Posterior-lead ST elevation (V7-V9)

`posterior_leads_ste` · evidence: guideline_endorsed · engine result on this example: **present** (leads: V7, V8, V9)

![Posterior-lead ST elevation (V7-V9)](gallery/posterior_leads_ste.png)

> ST elevation >= 0.5 mm (>= 1 mm in men < 40 y) in posterior leads V7-V9 (>= 2 leads present; borderline if one lead). Requires recorded posterior leads.

<a id="right-ventricular-ste"></a>
### Right-sided lead ST elevation (V3R/V4R)

`right_ventricular_ste` · evidence: guideline_endorsed · engine result on this example: **present** (leads: V4R)

![Right-sided lead ST elevation (V3R/V4R)](gallery/right_ventricular_ste.png)

> ST elevation >= 0.5 mm (>= 1 mm in men < 30 y) in V3R/V4R (ESC); V4R >= 1 mm predicts RV infarction in inferior MI (Zehender 1993). Requires right-sided leads.

<a id="stemi-esc"></a>
### STEMI criteria (ESC 2023 / 4th UDMI)

`stemi_esc` · evidence: guideline_endorsed · engine result on this example: **present** (leads: V2, V3, V4)

![STEMI criteria (ESC 2023 / 4th UDMI)](gallery/stemi_esc.png)

> New J-point ST elevation in >= 2 contiguous leads: >= 1 mm in all leads other than V2-V3; in V2-V3 >= 2.5 mm (men < 40 y), >= 2 mm (men >= 40 y), >= 1.5 mm (women). Not applicable in LBBB or ventricular pacing (use Sgarbossa-type rules). Borderline: a contiguous pair reaching >= 75% of the thresholds, or one lead at threshold with a contiguous lead >= 75%.


## OMI patterns (STEMI-negative / STEMI-equivalent)

<a id="aslanger-pattern"></a>
### Aslanger pattern

`aslanger_pattern` · evidence: single_study · engine result on this example: **present** (leads: III, V5, V6, V1)

![Aslanger pattern](gallery/aslanger_pattern.png)

> (1) ST elevation in III but not in other inferior leads; (2) ST depression in any of V4-V6 (but not V2) with a positive or terminally positive T wave; (3) ST in V1 higher than in V2. All three -> present; (1) plus one other -> borderline.

<a id="avl-std-inferior-omi"></a>
### Inferior ST elevation with ST depression in aVL

`avl_std_inferior_omi` · evidence: single_study · engine result on this example: **present** (leads: II, III, aVF, aVL)

![Inferior ST elevation with ST depression in aVL](gallery/avl_std_inferior_omi.png)

> Any ST elevation in >= 2 inferior leads together with ST depression in aVL: aVL STD is a reciprocal change that distinguishes inferior OMI from pericarditis (Bischof 2016); present in ~50% of STEMI-negative OMI (Ricci 2025). T inversion in aVL instead of STD -> borderline.

<a id="barcelona-criteria"></a>
### Barcelona criteria (LBBB)

`barcelona_criteria` · evidence: single_study · engine result on this example: **present** (leads: V3)

![Barcelona criteria (LBBB)](gallery/barcelona_criteria.png)

> In LBBB: ST deviation >= 1 mm concordant with the QRS polarity in any lead, or ST deviation >= 1 mm discordant with the QRS in any lead with max(R|S) voltage <= 6 mm. Di Marco 2020: sensitivity 93-95%, specificity 89-94% for acute MI (outcome: AMI, not specifically occlusion). Not validated for paced rhythm.

<a id="bbb-paced-ongoing-ischemia"></a>
### Bundle branch block / paced rhythm with ongoing ischaemic symptoms

`bbb_paced_ongoing_ischemia` · evidence: guideline_endorsed · engine result on this example: **borderline** (leads: -)

![Bundle branch block / paced rhythm with ongoing ischaemic symptoms](gallery/bbb_paced_ongoing_ischemia.png)

> ESC 2023 lists LBBB, RBBB and ventricular paced rhythm among atypical ECG presentations: with ongoing ischaemic symptoms these patients should be managed similarly to STEMI (primary PCI strategy), whether or not the BBB is known. Reported as borderline (clinical, not ECG-specific).

<a id="de-winter"></a>
### de Winter pattern

`de_winter` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V2, V3, V4)

![de Winter pattern](gallery/de_winter.png)

> 1-3 mm up-sloping J-point ST depression in precordial leads continuing into tall, positive, symmetrical T waves (>= 2 contiguous precordial leads), usually with 1-2 mm STE in aVR and without precordial STE. ~2% of anterior MI; proximal LAD occlusion. 'Tall' is operationalised as T >= 0.5 mV and >= 50% of the QRS amplitude.

<a id="hyperacute-t-waves"></a>
### Hyperacute T waves (HATW score)

`hyperacute_t_waves` · evidence: single_study · engine result on this example: **present** (leads: V2, V3)

![Hyperacute T waves (HATW score)](gallery/hyperacute_t_waves.png)

> Per-lead HATW score (Meyers et al. 2025) from T-wave magnitude (area J->T end relative to total QRS amplitude) and symmetry (T peak-to-end vs J-to-peak) with lead-group specific published coefficients; positive if 2 contiguous eligible leads have a mean score >= 0.7 (validation: specificity 98.4%, sensitivity 20.7% for OMI without STEMI criteria). Not applicable if QRS >= 110 ms. Borderline: mean >= 0.5.

<a id="lad-formula-4var"></a>
### Subtle LAD occlusion vs early repolarisation - 4-variable formula

`lad_formula_4var` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V2, V3, V4)

![Subtle LAD occlusion vs early repolarisation - 4-variable formula](gallery/lad_formula_4var.png)

> Driver 2017: 0.052*QTc(Bazett, ms) - 0.151*QRSV2(mm, R+S) - 0.268*RV4(mm) + 1.062*STE60V3(mm, ST 60 ms after J in V3); >= 18.2 favours LAD occlusion. Only for STE >= 1 mm in V2-V4 without obvious OMI features. Externally validated by Bozbeyoglu 2018 (sens 83%, spec 88%). Borderline 17.75-18.2.

<a id="lvh-disproportionate-ste"></a>
### LVH with disproportionate anterior ST elevation

`lvh_disproportionate_ste` · evidence: single_study · engine result on this example: **present** (leads: V2, V3)

![LVH with disproportionate anterior ST elevation](gallery/lvh_disproportionate_ste.png)

> In LVH by voltage, STE >= 25% of the QRS (R-S) magnitude in any of V1-V3 suggests STEMI/OMI (Armstrong 2012: median ratio 25% in culprit vs 9.2% without; single registry, n=79).

<a id="modified-sgarbossa"></a>
### Smith-modified Sgarbossa criteria

`modified_sgarbossa` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V2)

![Smith-modified Sgarbossa criteria](gallery/modified_sgarbossa.png)

> In LBBB or ventricular paced rhythm, any of: (1) concordant STE >= 1 mm in >= 1 lead; (2) concordant STD >= 1 mm in >= 1 of V1-V3; (3) STE >= 1 mm with ST/S ratio <= -0.25 (STE >= 25% of the preceding S-wave depth) in >= 1 lead. Validated: LBBB sens 80%/spec 99% (Meyers 2015); paced sens 81%/spec 96% (Dodd 2021). Borderline: ST/S <= -0.20, or concordant STD in V4-V6 (Dodd 2021 extension).

<a id="new-bifascicular-block"></a>
### New bifascicular block (RBBB + LAFB) with ischaemic changes

`new_bifascicular_block` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: V2, V3)

![New bifascicular block (RBBB + LAFB) with ischaemic changes](gallery/new_bifascicular_block.png)

> New RBBB plus new LAFB with concordant ST elevation in anterior and/or lateral leads or concordant ST depression in inferior leads (Ricci 2025; Widimsky 2012). 'New' requires a prior ECG; without one, the finding is borderline.

<a id="northern-omi"></a>
### Northern OMI

`northern_omi` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: aVR, aVL, II, III, aVF, V5, V6)

![Northern OMI](gallery/northern_omi.png)

> Ricci 2025: any ST elevation in aVR and aVL with negative T waves, and any ST depression in inferior and lateral precordial leads with positive or biphasic T waves (present). Ni 2026 modified definition: STE in aVR and aVL with reciprocal STD in at least II, III and aVF (borderline). Newly described; not yet validated.

<a id="posterior-omi"></a>
### Posterior OMI (ST depression maximal in V1-V4)

`posterior_omi` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V1, V2, V3, V4)

![Posterior OMI (ST depression maximal in V1-V4)](gallery/posterior_omi.png)

> Ischaemic ST depression in V1-V4 that is maximal in V1-V4 (rather than V5-V6), not explained by an abnormal QRS (RBBB, LBBB, LVH, pacing). Meyers 2021: specificity 96-97% for OMI (sensitivity 37%). 'Ischaemic' is operationalised as STD persisting at J+60 ms. Present: >= 0.5 mm in >= 2 contiguous of V1-V4 (4th UDMI posterior criterion) or >= 1 mm in one of V2-V4; borderline: >= 0.5 mm in a single lead of V2-V4 (Meyers: 'of any amplitude'; isolated V1 STD is not counted). Supportive: tall R (R/S > 1 in V2), upright T, posterior-lead STE.

<a id="precordial-swirl"></a>
### Precordial swirl sign

`precordial_swirl` · evidence: single_study · engine result on this example: **present** (leads: V1, V2, V5, V6)

![Precordial swirl sign](gallery/precordial_swirl.png)

> Narrow QRS with ST depression in V5 and/or V6 and ST elevation in V1 and/or V2 (often with STE in aVR). Goss 2025: this broad definition PPV 42% / spec 92% (borderline); adding T/S amplitude ratio > 0.40 in V2 gave PPV 70% / spec 98% (present).

<a id="rbbb-omi"></a>
### Anterior ST elevation in RBBB

`rbbb_omi` · evidence: single_study · engine result on this example: **present** (leads: V2, V3)

![Anterior ST elevation in RBBB](gallery/rbbb_omi.png)

> In RBBB the expected secondary change in V1-V3 is ST depression / T inversion; ST elevation >= 1 mm in >= 2 contiguous of V1-V4 is therefore abnormal and suggests (proximal) LAD occlusion (Widimsky 2012; STEMI mm-criteria only ~40% sensitive in RBBB, Neumann 2019). Borderline: >= 0.5 mm.

<a id="sgarbossa-original"></a>
### Sgarbossa criteria (original, weighted)

`sgarbossa_original` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V5)

![Sgarbossa criteria (original, weighted)](gallery/sgarbossa_original.png)

> In LBBB / ventricular pacing: concordant STE >= 1 mm in any lead (5 points), STD >= 1 mm in V1-V3 (3 points), discordant STE >= 5 mm (2 points); score >= 3 positive (specificity ~90-98%, low sensitivity). Score 2 -> borderline.

<a id="south-african-flag"></a>
### South African flag sign

`south_african_flag` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: I, aVL, V2, III)

![South African flag sign](gallery/south_african_flag.png)

> ST elevation (often subtle) in I, aVL and V2 with ST depression in III - high lateral OMI, typically first diagonal occlusion (Littmann 2016; Durant & Singh 2015). Borderline if STE in I/aVL with STD in III but without V2, or aVL+V2 with STD in III.

<a id="t-pseudonormalization"></a>
### T-wave pseudo-normalisation (vs prior ECG)

`t_pseudonormalization` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: V2, V3, V4)

![T-wave pseudo-normalisation (vs prior ECG)](gallery/t_pseudonormalization.png)

> T waves that were inverted on a prior ECG (e.g. reperfusion/Wellens T waves) and are now upright in >= 2 contiguous leads - suggests re-occlusion in the right clinical context. Requires a prior ECG.

<a id="terminal-qrs-distortion"></a>
### Terminal QRS distortion (V2-V3)

`terminal_qrs_distortion` · evidence: single_study · engine result on this example: **present** (leads: V3, V2)

![Terminal QRS distortion (V2-V3)](gallery/terminal_qrs_distortion.png)

> In the presence of anterior ST elevation, absence of BOTH an S wave and a J wave (terminal notch) in V2 or V3. Found in 0/171 benign early-repolarisation ECGs (Lee 2016); highly specific for LAD occlusion. S wave regarded as absent if the terminal QRS does not go more than 0.2 mm below the PR baseline. Not applicable in bundle branch block, pacing or LVH (outside the derivation population).

<a id="wellens-type-a"></a>
### Wellens syndrome - type A (biphasic T)

`wellens_type_a` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V2, V3)

![Wellens syndrome - type A (biphasic T)](gallery/wellens_type_a.png)

> Biphasic T waves with initial positivity and terminal negativity in V2 and V3, isoelectric or minimally elevated ST (< 1 mm), no precordial Q waves, preserved R progression, in a patient with recently resolved angina. Present only when the clinical context is 'pain_free'; otherwise borderline ('Wellens-like').

<a id="wellens-type-b"></a>
### Wellens syndrome - type B (deep T inversion)

`wellens_type_b` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V2, V3, V4)

![Wellens syndrome - type B (deep T inversion)](gallery/wellens_type_b.png)

> Deep, symmetric T-wave inversion in V2-V3 (operationalised as >= 2 mm; 1-2 mm borderline), isoelectric or minimally elevated ST (< 1 mm), no precordial Q waves, preserved R progression, in a patient with recently resolved angina. Present only when the clinical context is 'pain_free'; otherwise borderline ('Wellens-like').


## High-risk ischaemia (not usually occlusion)

<a id="diffuse-std-avr-ste"></a>
### Diffuse ST depression with ST elevation in aVR/V1

`diffuse_std_avr_ste` · evidence: guideline_endorsed · engine result on this example: **present** (leads: aVR, I, II, III, aVL, aVF, V4, V5, V6)

![Diffuse ST depression with ST elevation in aVR/V1](gallery/diffuse_std_avr_ste.png)

> ST depression >= 1 mm in >= 6 surface leads with ST elevation in aVR and/or V1 (ESC 2023; Knotts 2013 evaluated > 7 leads): suggests left-main / LM-equivalent or multivessel subendocardial ischaemia. Usually NOT an acute occlusion (Knotts 2013) but very high risk. STE aVR > V1 favours left main (Yamaji 2001).


## Supportive signs and modifiers

<a id="anterior-culprit-localization"></a>
### LAD occlusion site (proximal vs distal)

`anterior_culprit_localization` · evidence: single_study · engine result on this example: **present** (leads: V2, V3, V4)

![LAD occlusion site (proximal vs distal)](gallery/anterior_culprit_localization.png)

> With anterior STE: STE in aVR, ST depression in V5, RBBB or STE in V1 > 2.5 mm suggest occlusion proximal to the first septal branch; inferior ST depression suggests proximal to D1; inferior ST elevation suggests distal ('wrap-around') LAD (Engelen 1999).

<a id="avl-t-inversion"></a>
### T inversion in aVL (early inferior OMI sign)

`avl_t_inversion` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: aVL)

![T inversion in aVL (early inferior OMI sign)](gallery/avl_t_inversion.png)

> New T-wave inversion in aVL with an upright-dominant aVL QRS may be the earliest reciprocal sign of inferior OMI (Hassen 2014; Bischof 2016). Supportive only.

<a id="dynamic-st-change"></a>
### Dynamic ST change versus prior ECG

`dynamic_st_change` · evidence: guideline_endorsed · engine result on this example: **present** (leads: V2, V3)

![Dynamic ST change versus prior ECG](gallery/dynamic_st_change.png)

> New J-point ST elevation >= 1 mm or new ST depression >= 0.5 mm in >= 2 contiguous leads compared with a prior ECG (requires the prior ECG). Serial ECGs are recommended by ESC 2023 when the first ECG is non-diagnostic.

<a id="inferior-culprit-localization"></a>
### Inferior OMI culprit (RCA vs LCx)

`inferior_culprit_localization` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: II, III, aVF)

![Inferior OMI culprit (RCA vs LCx)](gallery/inferior_culprit_localization.png)

> With inferior STE: STE III > II plus STD in I/aVL favours RCA (STE in V1/V4R: proximal RCA with RV involvement); STE II >= III without STD in I, with STE in I/aVL/V5-V6 or STD in V1-V3, favours LCx (Zimetbaum & Josephson 2003).

<a id="inverted-u-waves"></a>
### Inverted U waves (V2-V5)

`inverted_u_waves` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: V3, V4)

![Inverted U waves (V2-V5)](gallery/inverted_u_waves.png)

> Negative U waves in >= 2 contiguous leads of V2-V5 - described as a marker of LAD ischaemia/stenosis (Gerson 1979). Low-amplitude, measurement-sensitive sign.

<a id="ischemic-std-twi"></a>
### Ischaemic ST depression / T-wave inversion (ESC/UDMI)

`ischemic_std_twi` · evidence: guideline_endorsed · engine result on this example: **present** (leads: V4, V5, V6)

![Ischaemic ST depression / T-wave inversion (ESC/UDMI)](gallery/ischemic_std_twi.png)

> New horizontal or down-sloping ST depression >= 0.5 mm in >= 2 contiguous leads and/or T-wave inversion > 1 mm in >= 2 contiguous leads with prominent R wave or R/S > 1 (4th UDMI). Indicates ischaemia; not by itself an occlusion pattern.

<a id="lad-formula-3var"></a>
### Subtle LAD occlusion vs early repolarisation - 3-variable formula

`lad_formula_3var` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V3, V4)

![Subtle LAD occlusion vs early repolarisation - 3-variable formula](gallery/lad_formula_3var.png)

> Smith 2012: 1.196*STE60V3(mm) + 0.059*QTc(ms) - 0.326*RV4(mm); > 23.4 favours LAD occlusion. Superseded by the 4-variable formula; reported for comparison only.

<a id="pathological-q-waves"></a>
### Pathological Q waves (4th UDMI)

`pathological_q_waves` · evidence: guideline_endorsed · engine result on this example: **present** (leads: II, aVF)

![Pathological Q waves (4th UDMI)](gallery/pathological_q_waves.png)

> Any Q wave >= 20 ms or QS complex in V2-V3; or Q >= 30 ms and >= 1 mm deep (or QS) in I, II, aVL, aVF or V4-V6 in any two contiguous leads. Indicates prior or evolving infarction (with STE: consider LV aneurysm vs subacute OMI).

<a id="precordial-t-imbalance"></a>
### Loss of precordial T-wave balance (T V1 > T V6)

`precordial_t_imbalance` · evidence: single_study · engine result on this example: **present** (leads: V1, V6)

![Loss of precordial T-wave balance (T V1 > T V6)](gallery/precordial_t_imbalance.png)

> Upright T wave in V1 taller than the T wave in V6 - associated with coronary artery disease (Manno 1983). Non-specific supportive sign.

<a id="rv-involvement"></a>
### Right-ventricular involvement in inferior OMI

`rv_involvement` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: II, III, aVF, V4R)

![Right-ventricular involvement in inferior OMI](gallery/rv_involvement.png)

> Inferior STE with STE >= 1 mm in V4R (Zehender 1993) or, if right-sided leads are not recorded, STE >= 1 mm in V1 exceeding that in V2 (surrogate; borderline).

<a id="sclarovsky-birnbaum-grade3"></a>
### Sclarovsky-Birnbaum ischaemia grade 3

`sclarovsky_birnbaum_grade3` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V2, V3)

![Sclarovsky-Birnbaum ischaemia grade 3](gallery/sclarovsky_birnbaum_grade3.png)

> Grade 3 ischaemia: in leads with ST elevation, disappearance of the S wave in leads with an Rs configuration, or J point >= 50% of the R-wave amplitude in leads with a qR configuration, in >= 2 contiguous leads. Marks severe transmural ischaemia / poor prognosis in STEMI.

<a id="subtle-ste-reciprocal"></a>
### Subtle ST elevation with reciprocal ST depression

`subtle_ste_reciprocal` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: II, III, aVF, aVL)

![Subtle ST elevation with reciprocal ST depression](gallery/subtle_ste_reciprocal.png)

> ST elevation >= 0.5 mm in >= 2 contiguous leads not reaching ESC thresholds, together with reciprocal ST depression >= 0.5 mm in the opposite territory (inferior<->I/aVL, anterior->inferior, V5-V6->V1-V3). Reciprocity supports OMI (Meyers 2021; Ricci 2025: reciprocal change in ~82% of OMI). This is an operationalisation of a general principle rather than a published named pattern, so it is reported as a supportive modifier.


## Mimics

<a id="brugada-type1"></a>
### Brugada type 1 pattern

`brugada_type1` · evidence: guideline_endorsed · engine result on this example: **present** (leads: V1)

![Brugada type 1 pattern](gallery/brugada_type1.png)

> Coved ST elevation >= 2 mm at the J point in V1 and/or V2 descending into a negative T wave (ESC 2022 ventricular arrhythmia guidelines). Mimics anterior STEMI.

<a id="early-repolarization-pattern"></a>
### Early repolarisation pattern (J waves)

`early_repolarization_pattern` · evidence: guideline_endorsed · engine result on this example: **present** (leads: II, III, aVF)

![Early repolarisation pattern (J waves)](gallery/early_repolarization_pattern.png)

> J-point elevation >= 0.1 mV with terminal QRS notching or slurring in >= 2 contiguous inferior and/or lateral leads (excluding V1-V3), QRS < 120 ms (Macfarlane 2015 consensus). Benign variant - does NOT exclude superimposed OMI.

<a id="hyperkalemia-t-waves"></a>
### Hyperkalaemia-type peaked T waves

`hyperkalemia_t_waves` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: V2, V3, V4)

![Hyperkalaemia-type peaked T waves](gallery/hyperkalemia_t_waves.png)

> Tall, narrow-based, symmetric ('tented') T waves in >= 2 precordial leads: T >= 0.5 mV (or >= R amplitude), full width at half maximum <= 90 ms and ascending/descending ratio <= 1.3. Inferred operationalisation of the classic description (narrow base distinguishes them from broad hyperacute T waves). Check potassium.

<a id="lv-aneurysm-mimic"></a>
### LV aneurysm morphology (persistent STE with Q waves)

`lv_aneurysm_mimic` · evidence: validated_multiple_studies · engine result on this example: **present** (leads: V1, V2, V3, V4)

![LV aneurysm morphology (persistent STE with Q waves)](gallery/lv_aneurysm_mimic.png)

> Anterior STE with Q/QS waves in V1-V4: acute MI is favoured if sum(T V1-V4)/sum(QRS V1-V4) > 0.22 or any single lead T/QRS >= 0.36 (Smith 2005; Klein 2015); otherwise the ECG is consistent with LV aneurysm (old infarct). QRS amplitude = largest single QRS deflection (operationalisation).

<a id="lvh-ste-mimic"></a>
### LVH with proportionate anterior ST elevation

`lvh_ste_mimic` · evidence: single_study · engine result on this example: **present** (leads: V2, V3)

![LVH with proportionate anterior ST elevation](gallery/lvh_ste_mimic.png)

> LVH by voltage with STE >= 1 mm in V1-V3 that is < 25% of the QRS (R-S) magnitude in every such lead - STE proportionate to the QRS, consistent with LVH repolarisation (Armstrong 2012).

<a id="pericarditis-pattern"></a>
### Acute pericarditis pattern

`pericarditis_pattern` · evidence: case_series_or_expert_opinion · engine result on this example: **present** (leads: I, II, III, aVF, V2, V3, V4, V5, V6)

![Acute pericarditis pattern](gallery/pericarditis_pattern.png)

> Diffuse ST elevation (>= 1 mm in >= 5 leads across >= 2 territories) without reciprocal ST depression (except aVR/V1), no ST depression in aVL, STE in II >= III, and PR-segment depression (>= 0.5 mm in >= 2 leads) or STE II >= III (Adler 2015; Bischof 2016). ST depression in aVL argues strongly against pericarditis.

<a id="takotsubo-pattern"></a>
### Takotsubo-favouring ECG (vs anterior STEMI)

`takotsubo_pattern` · evidence: single_study · engine result on this example: **present** (leads: aVR, V1, V2, V3, V4, V5)

![Takotsubo-favouring ECG (vs anterior STEMI)](gallery/takotsubo_pattern.png)

> In patients with anterior ST elevation: ST depression in aVR together with absence of ST elevation in V1 favours takotsubo syndrome over anterior STEMI (Kosuge 2010: sensitivity 91%, specificity 96%; Japanese single-centre cohort).

