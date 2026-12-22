<div align="center">

# OMI-rules

**Open, literature-based detection of occlusion myocardial infarction (OMI) patterns from 12-lead ECG**

[![tests](https://github.com/Bsingstad/OMI-rules/actions/workflows/tests.yml/badge.svg)](https://github.com/Bsingstad/OMI-rules/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Rules](https://img.shields.io/badge/rules-43-orange)](docs/RULES.md)
[![Gallery](https://img.shields.io/badge/gallery-43%20synthetic%20ECGs-e74c3c)](docs/GALLERY.md)
[![Contributions welcome](https://img.shields.io/badge/contributions-welcome-brightgreen)](CONTRIBUTING.md)
[![Discussions](https://img.shields.io/badge/ask-Discussions-8957e5?logo=github)](https://github.com/Bsingstad/OMI-rules/discussions)
[![Research use only](https://img.shields.io/badge/use-research%20only-lightgrey)](#research-use-only)

</div>

Many heart attacks caused by a **completely blocked coronary artery** do not meet the classic
"STEMI" millimetre criteria, but they leave other, well-described fingerprints on the ECG:
hyperacute T waves, de Winter T waves, ST depression maximal in V1–V4, excessive ST deviation in
bundle branch block, and many more.

**omi-rules** turns those published criteria into transparent, tested Python code. Give it a raw
12-lead ECG, or measurements from another program, and it tells you **which patterns are present,
in which leads, with which measured values, and according to which paper**.

```text
Assessment: OMI PATTERN DETECTED  (confidence: high, OMI score 0.90)
Conduction: none  (QRS 90 ms, axis 50 deg)
Suggested territory/culprit: posterior (LCx / RCA or branches)

Detected OMI / STEMI patterns:
  - Posterior OMI (ST depression maximal in V1-V4) [V1, V2, V3] (validated_multiple_studies):
    ST depression maximal in V2 (-1.5 mm), present in V1, V2, V3
      caveat: posterior leads V7-V9 not recorded - consider recording them

Supportive / modifying findings:
  - Ischaemic ST depression / T-wave inversion (ESC/UDMI) [V1, V2, V3] (guideline_endorsed)
```

<sub>Real output for a synthetic example (`omi_rules.testing.make_ecg`).</sub>

## Why omi-rules?

- 🔍 **Transparent.** No black box: every finding lists the criteria checked, the leads, the
  measured values and the references.
- 📚 **Grounded in the literature.** 43 rules from the 2023 ESC guidelines, the 4th Universal
  Definition of MI and the OMI literature, each tagged with its evidence level.
- 🧩 **Honest about uncertainty.** Rules say *not applicable* or *not evaluable* instead of
  silently returning "negative", and inferred thresholds are flagged.
- ⚙️ **Configurable.** Every threshold is a parameter, and conduction flags can be overridden.
- 🪶 **Lightweight.** Only NumPy and SciPy are required. Use it from Python or the command line.
- 🤝 **Useful next to machine learning.** An interpretable baseline for deep-learning OMI models,
  and a vocabulary for explaining their decisions.

## Quick start

```bash
git clone https://github.com/Bsingstad/OMI-rules.git
cd OMI-rules
pip install -e ".[io]"         # numpy, scipy (+ wfdb and pandas for file input)
```

```python
from omi_rules import OMIEngine, ClinicalContext, Sex, Symptoms
from omi_rules.signal import measure_ecg          # raw signal -> measurements

ecg = measure_ecg(signal_mV, fs=500, lead_names=["I", "II", "III", "aVR", "aVL", "aVF",
                                                  "V1", "V2", "V3", "V4", "V5", "V6"])
result = OMIEngine().evaluate(ecg, ClinicalContext(sex=Sex.FEMALE, age=67,
                                                   symptoms=Symptoms.ONGOING))
print(result.to_text())            # human-readable report
result.to_dict()                   # every rule, criterion, lead, value and reference
```

Or from the command line:

```bash
omi-rules analyze path/to/wfdb_record --sex male --age 58 --symptoms ongoing
omi-rules analyze ecg.npy --fs 500 --json
omi-rules rules                    # list all rules
omi-rules bibliography             # all references
```

No signal? Build `ECGMeasurements` yourself, from manual reading or another ECG program
(amplitudes in mV relative to the PR baseline; ST at J and J+20…J+80 ms), or start from
`omi_rules.testing.make_ecg()`.

## What it detects

| Group | Patterns |
|---|---|
| **STEMI criteria** (guideline) | ESC/UDMI ST elevation with sex- and age-specific V2–V3 thresholds · posterior leads V7–V9 · right-sided leads V3R/V4R |
| **OMI equivalents** | hyperacute T waves (published HATW score) · de Winter · Wellens A/B · posterior OMI · terminal QRS distortion · precordial swirl · Aslanger · South African flag · inferior STE with aVL ST depression · Northern OMI · subtle-LAD 4-variable formula · T-wave pseudo-normalisation |
| **Conduction abnormalities** | modified Sgarbossa · original Sgarbossa · Barcelona · anterior STE in RBBB · new bifascicular block · BBB/pacing with ongoing symptoms · LVH with disproportionate STE |
| **High risk (not occlusion)** | diffuse ST depression with ST elevation in aVR |
| **Modifiers** | culprit localisation (RCA vs LCx, proximal vs distal LAD) · RV involvement · Sclarovsky–Birnbaum grade 3 · subtle STE with reciprocity · ischaemic ST-T changes · Q waves · aVL T inversion · TV1 > TV6 · inverted U waves · dynamic change vs prior ECG |
| **Mimics** | LV aneurysm (T/QRS) · LVH · early repolarisation · pericarditis · Brugada type 1 · hyperkalaemia · Takotsubo |

The full rule list is in [docs/RULES.md](docs/RULES.md). Criteria, thresholds and sources are in
[docs/LITERATURE.md](docs/LITERATURE.md).

### 🖼️ See what each rule detects

The **[synthetic-ECG gallery](docs/GALLERY.md)** has one picture per rule, drawn from the rule's
tested example, with the leads the rule reports in red. For example, the de Winter pattern:

<p align="center"><a href="docs/GALLERY.md#de-winter"><img src="docs/gallery/de_winter.png" width="560" alt="Synthetic de Winter pattern: up-sloping ST depression into tall T waves in V2-V4"></a></p>

<sub>Schematic reconstructions of synthetic measurements, not patient ECGs.</sub>

## How it works

```mermaid
flowchart LR
    A[Raw 12-lead ECG] --> B[Zero-phase filtering]
    B --> C[Multi-lead QRS detection]
    C --> D[Median beat]
    D --> E[Delineation<br/>QRS on/off, T end]
    E --> F[Per-lead measurements]
    M[Measurements from<br/>other software] -.-> F
    F --> G[Conduction classifier<br/>BBB · LAFB · LVH · pacing]
    G --> H[43 rules]
    H --> I[Report<br/>text · JSON]
```

The final classification is deliberately simple:

| Classification | Condition |
|---|---|
| `omi_likely` | ≥ 1 STEMI or OMI-equivalent rule is present |
| `omi_possible` | only borderline findings |
| `high_risk_ischemia` | only a high-risk non-occlusion pattern |
| `no_omi_pattern` | none of the above |

**Configure anything:**

```python
OMIEngine(params={"modified_sgarbossa": {"ratio": -0.20}})           # change a threshold
ClinicalContext(conduction_overrides={"ventricular_paced": True})     # override a flag
OMIEngine().evaluate(ecg, ctx, prior=prior_ecg)                       # enable "new"/dynamic rules
```

## Validation (preliminary)

The package was evaluated retrospectively on a labelled cohort from Chongqing Medical University,
with a patient-level development/held-out split. Held-out set: n = 11,213 ECGs, 739 OMI. Figures
are for the current code.

| Classifier | Sensitivity | Specificity | Sensitivity in STEMI-negative OMI* |
|---|---|---|---|
| Rule engine (`omi_likely`) | 56.3% | 77.5% | 41.9% |
| ESC STEMI criteria only | 21.9% | 92.9% | 6.0% |

<sub>*NSTEMI-labelled OMI versus flag-free controls.</sub>

Please read the caveats in [docs/VALIDATION.md](docs/VALIDATION.md) (ECG timing, population,
measurement transfer) before interpreting these numbers.

## Limitations

- Several patterns rest on single studies or expert case series. Every finding reports its
  evidence level.
- Where the literature is qualitative ("bulky", "subtle"), thresholds were **inferred**. They are
  marked in [docs/LITERATURE.md](docs/LITERATURE.md) and need expert review.
- Source studies under-represent women and non-European populations, and sex-specific thresholds
  exist only for V2–V3.
- J-wave detection finds notches but not slurs. Posterior and right-sided leads, symptoms and
  prior ECGs are needed for several rules.

## Contributing 💛

**Contributions are very welcome**, from cardiologists, ECG researchers, data scientists and
students alike. You don't need to write code to help:

- 🩺 **Check a rule** against its primary paper: pick an issue labelled
  [`verification`](https://github.com/Bsingstad/OMI-rules/issues?q=is%3Aissue+is%3Aopen+label%3Averification).
  It takes about 20 minutes and needs no coding. Rules marked ⚠️ in
  [docs/LITERATURE.md](docs/LITERATURE.md) are the most urgent.
- 💬 **Ask or answer a question** in [Discussions](https://github.com/Bsingstad/OMI-rules/discussions).
- ➕ **Add a new OMI pattern**: there is a step-by-step recipe.
- 🧪 **Add test cases**, especially tricky near-misses and mimics.
- 🔌 **Add an input format**, for example DICOM or HL7 aECG XML readers in `omi_rules.io`.
- 🐛 **Report a bug** or an ECG where a rule behaves unexpectedly (never share patient data).

Start with **[CONTRIBUTING.md](CONTRIBUTING.md)**. It includes a recipe for adding a rule in
seven steps. Please also read our [Code of Conduct](CODE_OF_CONDUCT.md).

**Every contribution is credited.** Contributors are listed below, releases thank contributors by
name, and substantial contributors are invited to co-author future papers
([authorship policy](CONTRIBUTING.md#credit-and-authorship)).

### Contributors

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->
<!-- prettier-ignore-start -->
<!-- markdownlint-disable -->
<table>
  <tbody>
    <tr>
      <td align="center" valign="top" width="14.28%"><a href="https://github.com/Bsingstad"><img src="https://avatars.githubusercontent.com/Bsingstad?s=80" width="80px;" alt="Bjørn-Jostein Singstad"/><br /><sub><b>Bjørn-Jostein Singstad</b></sub></a><br />💻 🔬 📖 🚧 🤔</td>
    </tr>
  </tbody>
</table>
<!-- markdownlint-restore -->
<!-- prettier-ignore-end -->
<!-- ALL-CONTRIBUTORS-LIST:END -->

<sub>Key: 💻 code · 🩺 rule verification · 🔬 research · 📖 documentation · 👀 review ·
⚠️ tests · 🤔 ideas · 🚧 maintenance. Built with [all-contributors](https://allcontributors.org).</sub>

## Development

```bash
pip install -e ".[io,dev]"
python -m pytest                   # 265 tests, plus 4 strict expected failures documenting known issues
```

**Data policy:** no patient data are stored in this repository, and `.gitignore` blocks common
ECG and output formats.

## Citing

A software paper is in preparation for the *Journal of Open Source Software*
([paper/paper.md](paper/paper.md)). Until it is published, please cite this repository.

## AI assistance

This code base and its documentation were developed with substantial help from AI coding
assistants (Claude Code, Anthropic; OpenAI Codex). See [docs/AI_USE.md](docs/AI_USE.md) and the
AI usage disclosure in [paper/paper.md](paper/paper.md). The AI is not an author; the authors are
responsible for the content.

## Research use only

**This is a research tool, not a medical device.** The output describes ECG patterns and is not a
diagnosis, and the absence of a detected pattern does not exclude OMI. Clinical use would require
regulatory assessment (EU MDR) and prospective validation.

## License

MIT. See [LICENSE](LICENSE).
