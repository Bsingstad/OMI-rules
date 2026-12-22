---
title: 'omi-rules: an open, literature-based rule engine for occlusion myocardial infarction patterns on the 12-lead electrocardiogram'
tags:
  - Python
  - electrocardiography
  - ECG
  - myocardial infarction
  - occlusion myocardial infarction
  - clinical decision rules
  - interpretable machine learning baselines
authors:
  - name: Bjørn-Jostein Singstad
    orcid: 0000-0000-0000-0000  # TODO: replace with the author's ORCID
    affiliation: 1
  # TODO: add co-authors (name, orcid, affiliation) and confirm authorship with all contributors
affiliations:
  - name: University of South-Eastern Norway, Norway  # TODO: confirm department and add ROR id
    index: 1
date: 22 December 2026
bibliography: paper.bib
---

# Summary

A heart attack caused by a completely blocked coronary artery, an *occlusion myocardial
infarction* (OMI), needs emergency treatment to open the artery. The first test in the emergency
department is the 12-lead electrocardiogram (ECG). Guidelines decide on emergency treatment mainly
by whether the ECG shows "ST-segment elevation" above fixed millimetre thresholds
[@byrne2023; @thygesen2019]. Many occlusions do not meet these thresholds but show other,
well-described ECG patterns, such as hyperacute T waves [@meyers2025hatw], de Winter T waves
[@dewinter2008], ST depression maximal in V1–V4 [@meyers2021posterior], or excessive ST deviation
in left bundle branch block [@smith2012sgarbossa]; see @ricci2025 for a review.

`omi-rules` is a Python package that turns these published criteria into transparent, testable
code. Given a raw 12-lead ECG signal, or measurements taken from another program, it measures the
ECG, applies 43 rules derived from the 2023 European Society of Cardiology (ESC) guidelines, the
Fourth Universal Definition of Myocardial Infarction and the OMI literature, and reports for every
rule whether it is present, borderline, absent, not applicable or not evaluable. Each report lists
the leads and criteria involved, the measured values, the evidence level and the references. The
package is intended for research: as an interpretable baseline for machine-learning models, for
characterising ECG datasets, and for teaching. It is not a medical device.

# Statement of need

Expert readers who apply OMI patterns find more occlusions than readers who apply ST-elevation
criteria alone [@meyers2021accuracy], and machine-learning models trained to detect OMI now
outperform the criteria in retrospective studies [@alzaiti2023; @herman2024]. Research on OMI
detection still lacks an open, reproducible reference implementation of the criteria themselves.
The patterns are scattered across guidelines, original studies and case series
[@aslanger2020; @lee2016; @littmann2016]. They are often
stated qualitatively ("tall", "bulky", "subtle"), and they interact with each other and with
conduction abnormalities. Some criteria apply only with a normal QRS, others only in left bundle
branch block or paced rhythm [@sgarbossa1996; @smith2012sgarbossa; @meyers2015; @dimarco2020]. As a result,
studies that compare new models with "OMI criteria" re-implement them by hand, in different ways,
and rarely publish the code.

`omi-rules` addresses this need for three groups of users:

- **ECG and cardiology researchers** who need a documented, configurable implementation of the
  STEMI criteria and OMI patterns, for example to label or characterise a dataset or to quantify
  how many occlusions each pattern captures.
- **Machine-learning researchers** who need an interpretable comparator for deep-learning OMI
  models, or a way to explain model decisions in terms of named clinical patterns.
- **Educators** who want a precise, executable definition of each pattern with worked examples.

# State of the field

Open-source ECG software mainly provides signal processing: filtering, beat detection and
waveform delineation, for example NeuroKit2 [@makowski2021], ECGdeli [@pilia2021] and the
PhysioNet WFDB tools [@goldberger2000]. These libraries return fiducial points and intervals, but
they do not encode clinical decision rules for acute coronary occlusion. Commercial
interpretation programs in ECG machines apply STEMI criteria, but their algorithms are proprietary
and cannot be inspected or modified. Published OMI machine-learning models [@alzaiti2023;
@herman2024] learn their own representations and are not implementations of the clinical criteria.
To our knowledge, no open-source package implements the OMI-pattern literature as a whole.

We therefore built a dedicated package rather than extending a delineation library. The decisive
reason is that the rules need clinical measurement conventions that general-purpose libraries do
not guarantee: ST levels relative to the PR baseline at the J point and at fixed offsets after it,
zero-phase filtering that preserves the ST segment [@kligfield2007], and lead-specific and sex- and
age-specific thresholds. The rule layer is, however, decoupled from our signal front-end. Users
can supply measurements from another program or from manual reading, so `omi-rules` can sit on top
of existing delineation tools instead of competing with them.

# Software design

The package has three layers.

1. **Signal front-end** (`omi_rules.signal`). Zero-phase filtering, a multi-lead
   Pan–Tompkins-style QRS detector [@pan1985], a median beat, QRS onset and offset from the
   multi-lead spatial velocity, and a tangent-based T-wave end. The output is a plain data model
   (`ECGMeasurements`) with per-lead amplitudes in millivolts, ST levels at J and J+20 to J+80 ms,
   QRS wave amplitudes and T-wave morphology.
2. **Rules** (`omi_rules.rules`). Each rule is a small class that registers itself with the
   engine and declares its category (STEMI criteria, OMI equivalent, modifier, high-risk pattern
   or mimic), evidence level, references, default parameters and dependencies on other rules. A
   rule returns a status together with every criterion it checked, the leads involved and the
   measured values. All thresholds are parameters that users can override.
3. **Engine** (`omi_rules.engine`). A conduction classifier (bundle branch blocks, fascicular
   block, left ventricular hypertrophy, pacing) determines which rules are applicable. Rules then
   run in dependency order; for example, posterior OMI is evaluated after de Winter, because
   de Winter also produces precordial ST depression. Results are aggregated with a deliberately
   simple, inspectable logic: *OMI likely* if any STEMI or OMI-equivalent rule is present, *OMI
   possible* if only borderline findings exist.

Several design choices trade sensitivity or convenience for transparency. Rules return explicit
*not applicable* and *not evaluable* states instead of silent negatives, so users can see when a
criterion could not be assessed, for example because posterior leads, symptoms or a prior ECG were
missing. Where the literature is qualitative, the chosen operational thresholds are documented as
inferred and exposed as parameters. Published scores are implemented from their equations; the
hyperacute T-wave score, for example, uses the coefficients published by Meyers et al.
[@meyers2025hatw]. The package depends only on NumPy and SciPy (WFDB and pandas are optional for
input and output), and provides a Python API, a command-line interface, and human-readable and
JSON reports.

The test suite builds synthetic measurement sets and checks, for every rule, that it fires on a
positive example, stays silent on a normal ECG, handles near-misses and borderline cases, and
respects its applicability gates. Known differences between a rule's documentation and its
behaviour are recorded as strict expected failures, so that they stay visible until they are
resolved.

# Research impact statement

`omi-rules` has been applied in a retrospective external evaluation on a labelled cohort of
17,960 12-lead ECGs from Chongqing Medical University, using a patient-level split into a
development subset (used for all rule refinements) and a held-out subset (evaluated once). The
same outputs, one column per rule and criterion, were used to analyse how the rules complement a
deep-learning ECG model. Aggregate results and their caveats are documented in the repository
(`docs/VALIDATION.md`); manuscripts describing these evaluations are in preparation.
[TODO: update with publications, preprints or other users once available.] Because every
finding is traceable to named criteria and references, the package can also serve as a
transparent baseline when new OMI models are reported, and as a teaching resource for the
growing set of OMI patterns [@ricci2025].

# AI usage disclosure

Generative AI was used extensively in this project, and we describe it here in full.

- **Claude Code** (Anthropic; model Claude Opus 5.5, `claude-opus-5-5`), used in Visual Studio
  Code in November–December 2026:
  - searched and summarised the literature and extracted the rule criteria, including the
    published hyperacute T-wave score equations;
  - proposed the software architecture and wrote the package code under supervision.
  - wrote the test suite, the documentation and the evaluation scripts;
  - proposed operational thresholds where the literature is qualitative;
  - ran the evaluation scripts locally under the author's supervision;
  


The human author defined the scope of the software (the OMI patterns to implement), required
that published algorithms be reused and cited, provided the evaluation data and controlled access
to them, and decided on the data-handling rules. The author take responsibility for the accuracy, originality and licensing of the software and this paper.

# Acknowledgements

No funding was granted for this research

# References
