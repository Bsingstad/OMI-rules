# Source-concordance audit: LAD formulas, pathological Q waves and Barcelona

Scope: verification issues #11, #32, #33 and #7, on the research-only rule
engine. The audit uses published study abstracts/methods and an official
guideline table; it does not evaluate diagnostic accuracy or clinical safety.
All regression inputs are synthetic measurements, not patient data.

| Rule | Source and finding | Disposition |
| --- | --- | --- |
| `lad_formula_3var` (#32) | [Smith 2012, abstract](https://pubmed.ncbi.nlm.nih.gov/22520989/) gives the coefficients, units, V3 J+60 ms, V4 R amplitude and a strict >23.4 cut-point. [Driver 2017](https://pubmed.ncbi.nlm.nih.gov/28460689/) describes the same earlier cut-point inclusively; retain the original derivation's strict inequality and disclose the difference. | Arithmetic confirmed; shared exclusions corrected as below. |
| `lad_formula_4var` (#11) | [Driver 2017, Results](https://doi.org/10.1016/j.jelectrocard.2017.04.005) establishes the four coefficients and 18.2 inclusive cut-point. 17.75 is an alternative cut-point at matched specificity, not a study-defined borderline label. [Bozbeyoglu 2018, Methods and Results](https://doi.org/10.1111/anec.12568) independently confirms coefficients and cut-points. External sensitivity 83.3%, specificity 87.7% for the four-variable formula. | Keep arithmetic; label borderline explicitly as local policy. Both rules now exclude measured Q waves in V2-V4 regardless of depth and only exclude precordial STE above (not equal to) 5 mm. |
| `pathological_q_waves` (#33) | [Thygesen et al., Fourth UDMI, Table 3](https://doi.org/10.1161/CIR.0000000000000617) identifies the V2-V3 duration criterion as strictly above 20 ms and specifies applicability without LVH or LBBB. A missing R measurement cannot establish a QS morphology. | Correct strict inequality and LVH exclusion; distinguish missing inputs from true absence. A measured R or R' above the configured QS tolerance rules out QS; a known sufficient Q criterion still takes precedence over unknowns. |
| `barcelona_criteria` (#7) | [Di Marco 2020, abstract](https://pubmed.ncbi.nlm.nih.gov/32627643/) defines concordant ST deviation at least 1 mm in any lead or discordant deviation at least 1 mm in a lead whose largest absolute QRS deflection is at most 6 mm. Population: LBBB referred for primary PCI; endpoint AMI rather than specifically OMI. | Numeric thresholds confirmed with inclusive/exclusive boundary tests. Enforce the existing documented non-applicability to ventricular pacing even when conflicting conduction overrides declare both pacing and LBBB. |

## Deliberately unresolved study-to-software differences

- The LAD gate is an approximation, not a reproduction of trial entry
  criteria. Driver's description includes straight or convex ST morphology
  and summed inferior STD; Bozbeyoglu's Methods use convex morphology and
  inferior reciprocal STD above 1 mm. The current input schema does not
  encode ST convexity explicitly, and the shared 0.5-mm inferior/precordial
  depression threshold is an operational choice. The cohorts' STE entry
  criteria and exact exclusion measurements should be reviewed with ECG
  experts; we do not silently select one study in the shared gate.
- The four-variable `17.75 <= score < 18.2` band is not a third category
  validated by Driver; it is the software's use of two published thresholds.
- The Q-wave modifier focuses on the standard-lead Q/QS portion of Table 3,
  and is not the full prior-MI definition (the posterior/supplemental leads,
  R/S criterion, and evaluation of non-ischaemic causes remain outside
  this rule). In particular the 0.025 mV QS tolerance is an existing
  implementation choice, not a guideline-validated tolerance. The existing
  adjacent-lead convention and other-lead thresholds were not changed.
- The Barcelona thresholds apply to published LBBB populations, not to
  all pacing contexts. The tests do not establish performance in real ECGs.

## Reproduction

Run `python -m pytest tests/test_source_verification.py` and the full test
suite. The cases were run against the unchanged base before implementing
the fixes: 13 of 24 cases failed on the unchanged base (11 passed); all 24
passed after the patch. Full suite: 289 passed, four pre-existing expected
failures unchanged. Clinical expert review is requested before merge or use of the
changes for research involving clinical interpretation.

AI assistance: OpenAI ChatGPT was used for literature-source retrieval,
comparison, coding and test design; proposed changes remain subject to
human review and manuscript accountability.
