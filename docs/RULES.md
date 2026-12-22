# Rule catalogue

Generated with `omi-rules rules --markdown` (do not edit by hand).

| Rule id | Pattern | Category | Evidence | Territory | References |
|---|---|---|---|---|---|
| `posterior_leads_ste` | Posterior-lead ST elevation (V7-V9) | stemi_criteria | guideline_endorsed | posterior (LCx / RCA) | ESC2023, Thygesen2019 |
| `right_ventricular_ste` | Right-sided lead ST elevation (V3R/V4R) | stemi_criteria | guideline_endorsed | right ventricle (proximal RCA) | ESC2023, Thygesen2019, Zehender1993 |
| `stemi_esc` | STEMI criteria (ESC 2023 / 4th UDMI) | stemi_criteria | guideline_endorsed |  | ESC2023, Thygesen2019 |
| `aslanger_pattern` | Aslanger pattern | omi_equivalent | single_study | inferior OMI (LCx > RCA) with multivessel disease | Aslanger2020, Ricci2025 |
| `avl_std_inferior_omi` | Inferior ST elevation with ST depression in aVL | omi_equivalent | single_study | inferior (RCA/LCx) | Bischof2016, Ricci2025, Hassen2014 |
| `barcelona_criteria` | Barcelona criteria (LBBB) | omi_equivalent | single_study |  | DiMarco2020 |
| `bbb_paced_ongoing_ischemia` | Bundle branch block / paced rhythm with ongoing ischaemic symptoms | omi_equivalent | guideline_endorsed |  | ESC2023 |
| `de_winter` | de Winter pattern | omi_equivalent | validated_multiple_studies | proximal LAD | deWinter2008, Verouden2009, Ricci2025 |
| `hyperacute_t_waves` | Hyperacute T waves (HATW score) | omi_equivalent | single_study |  | Meyers2025HATW, SmithMeyers2023, Kontos2022, Ricci2025 |
| `lad_formula_4var` | Subtle LAD occlusion vs early repolarisation - 4-variable formula | omi_equivalent | validated_multiple_studies | LAD | Driver2017, Bozbeyoglu2018, Smith2012Formula, Ricci2025 |
| `lvh_disproportionate_ste` | LVH with disproportionate anterior ST elevation | omi_equivalent | single_study | LAD | Armstrong2012, Hancock2009 |
| `modified_sgarbossa` | Smith-modified Sgarbossa criteria | omi_equivalent | validated_multiple_studies |  | Smith2012Sgarbossa, Meyers2015, Dodd2021, Ricci2025 |
| `new_bifascicular_block` | New bifascicular block (RBBB + LAFB) with ischaemic changes | omi_equivalent | case_series_or_expert_opinion | proximal LAD (septal perforators) | Ricci2025, Widimsky2012, Surawicz2009 |
| `northern_omi` | Northern OMI | omi_equivalent | case_series_or_expert_opinion | LAD / first-diagonal bifurcation in multivessel disease (proposed) | Ricci2025, Ni2026 |
| `posterior_omi` | Posterior OMI (ST depression maximal in V1-V4) | omi_equivalent | validated_multiple_studies | posterior (LCx / RCA or branches) | Meyers2021JAHA, Thygesen2019, ESC2023, Kontos2022, Ricci2025 |
| `precordial_swirl` | Precordial swirl sign | omi_equivalent | single_study | LAD proximal to the first septal perforator | Goss2025, Ricci2025 |
| `rbbb_omi` | Anterior ST elevation in RBBB | omi_equivalent | single_study | LAD | Widimsky2012, Neumann2019, ESC2023, Ricci2025 |
| `sgarbossa_original` | Sgarbossa criteria (original, weighted) | omi_equivalent | validated_multiple_studies |  | Sgarbossa1996, ESC2023, Dodd2021 |
| `south_african_flag` | South African flag sign | omi_equivalent | case_series_or_expert_opinion | first diagonal (D1) / high lateral | Littmann2016, Durant2015, Ricci2025 |
| `t_pseudonormalization` | T-wave pseudo-normalisation (vs prior ECG) | omi_equivalent | case_series_or_expert_opinion |  | Ricci2025, Rhinehardt2002 |
| `terminal_qrs_distortion` | Terminal QRS distortion (V2-V3) | omi_equivalent | single_study | LAD | Lee2016, Ricci2025 |
| `wellens_type_a` | Wellens syndrome - type A (biphasic T) | omi_equivalent | validated_multiple_studies | proximal LAD (reperfused occlusion / critical stenosis) | deZwaan1982, deZwaan1989, Rhinehardt2002, Ricci2025 |
| `wellens_type_b` | Wellens syndrome - type B (deep T inversion) | omi_equivalent | validated_multiple_studies | proximal LAD (reperfused occlusion / critical stenosis) | deZwaan1982, deZwaan1989, Rhinehardt2002, Ricci2025 |
| `diffuse_std_avr_ste` | Diffuse ST depression with ST elevation in aVR/V1 | high_risk_non_omi | guideline_endorsed | left main / three-vessel subendocardial ischaemia | ESC2023, Yamaji2001, Knotts2013 |
| `anterior_culprit_localization` | LAD occlusion site (proximal vs distal) | modifier | single_study |  | Engelen1999, BirnbaumDrew2003 |
| `avl_t_inversion` | T inversion in aVL (early inferior OMI sign) | modifier | case_series_or_expert_opinion | inferior (RCA/LCx) | Hassen2014, Bischof2016 |
| `dynamic_st_change` | Dynamic ST change versus prior ECG | modifier | guideline_endorsed |  | ESC2023, Thygesen2019 |
| `inferior_culprit_localization` | Inferior OMI culprit (RCA vs LCx) | modifier | validated_multiple_studies |  | Zimetbaum2003, BirnbaumDrew2003 |
| `inverted_u_waves` | Inverted U waves (V2-V5) | modifier | case_series_or_expert_opinion | LAD | Gerson1979 |
| `ischemic_std_twi` | Ischaemic ST depression / T-wave inversion (ESC/UDMI) | modifier | guideline_endorsed |  | Thygesen2019, ESC2023 |
| `lad_formula_3var` | Subtle LAD occlusion vs early repolarisation - 3-variable formula | modifier | validated_multiple_studies | LAD | Smith2012Formula, Bozbeyoglu2018 |
| `pathological_q_waves` | Pathological Q waves (4th UDMI) | modifier | guideline_endorsed |  | Thygesen2019 |
| `precordial_t_imbalance` | Loss of precordial T-wave balance (T V1 > T V6) | modifier | single_study |  | Manno1983 |
| `rv_involvement` | Right-ventricular involvement in inferior OMI | modifier | validated_multiple_studies | proximal RCA (RV branch) | Zehender1993, Zimetbaum2003, ESC2023 |
| `sclarovsky_birnbaum_grade3` | Sclarovsky-Birnbaum ischaemia grade 3 | modifier | validated_multiple_studies |  | BirnbaumDrew2003 |
| `subtle_ste_reciprocal` | Subtle ST elevation with reciprocal ST depression | modifier | case_series_or_expert_opinion |  | Meyers2021IJC, Ricci2025, Bischof2016 |
| `brugada_type1` | Brugada type 1 pattern | mimic | guideline_endorsed |  | Zeppenfeld2022 |
| `early_repolarization_pattern` | Early repolarisation pattern (J waves) | mimic | guideline_endorsed |  | Macfarlane2015 |
| `hyperkalemia_t_waves` | Hyperkalaemia-type peaked T waves | mimic | case_series_or_expert_opinion |  | Levis2013, SmithMeyers2023 |
| `lv_aneurysm_mimic` | LV aneurysm morphology (persistent STE with Q waves) | mimic | validated_multiple_studies |  | Klein2015, Smith2005 |
| `lvh_ste_mimic` | LVH with proportionate anterior ST elevation | mimic | single_study |  | Armstrong2012, Hancock2009 |
| `pericarditis_pattern` | Acute pericarditis pattern | mimic | case_series_or_expert_opinion |  | Adler2015, Bischof2016 |
| `takotsubo_pattern` | Takotsubo-favouring ECG (vs anterior STEMI) | mimic | single_study |  | Kosuge2010 |
