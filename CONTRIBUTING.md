# Contributing to omi-rules 💛

Thank you for considering a contribution! omi-rules is better with more eyes on it, whether you
are a cardiologist, an ECG researcher, a data scientist or a student. Every contribution counts,
from fixing a typo to adding a new OMI pattern.

**Contents**

- [Ways to contribute](#ways-to-contribute)
- [Ground rules](#ground-rules)
- [Set up your environment](#set-up-your-environment)
- [Recipe: add a new OMI rule in seven steps](#recipe-add-a-new-omi-rule-in-seven-steps)
- [Recipe: verify a criterion against its source](#recipe-verify-a-criterion-against-its-source)
- [Recipe: report a bug or a surprising result](#recipe-report-a-bug-or-a-surprising-result)
- [Pull request checklist](#pull-request-checklist)
- [Credit and authorship](#credit-and-authorship)
- [Getting help](#getting-help)

## Ways to contribute

| You are… | You could… |
|---|---|
| 🩺 a clinician / ECG expert | verify criteria marked ⚠️ in [docs/LITERATURE.md](docs/LITERATURE.md), suggest missing patterns, review thresholds marked *inferred* |
| 🧑‍💻 a developer | add a rule, add input readers (DICOM, HL7 aECG XML), improve delineation (e.g. J-wave *slur* detection), speed things up |
| 🧪 a tester | write tests for near-misses, mimics and conduction abnormalities |
| 📝 a writer / teacher | improve documentation, add worked examples or tutorials |
| 🔬 a researcher | apply omi-rules to your dataset and report what you learn (aggregate results only) |

Not sure where to start? Open an issue and say hello. We are happy to help you find a good first
task.

## Ground rules

1. **Never share patient data.** Do not attach ECG files, screenshots with identifiers,
   per-patient outputs or measurement caches to issues or pull requests. Use synthetic examples,
   for example `omi_rules.testing.make_ecg()`. `.gitignore` blocks common ECG formats; please do
   not force-add them.
2. **Every rule needs a primary source.** Cite the original publication (with DOI or PMID). When
   the source is qualitative ("bulky", "subtle") and you choose a number, mark the threshold as
   *inferred* and explain your choice.
3. **Be explicit about evidence.** Choose the evidence level honestly: guideline, validated in
   several studies, single study, or case series/expert opinion.
4. **Prefer "not applicable" to a wrong answer.** If a rule is not valid in a context (for
   example a wide QRS or LBBB), return `not_applicable`. If a measurement is missing, return
   `not_evaluable`.
5. **Disclose AI assistance.** If you used generative AI for code, tests or text, say so in your
   pull request: which tool, and what it did.
6. **Be kind.** We follow our [Code of Conduct](CODE_OF_CONDUCT.md).

## Set up your environment

```bash
git clone <repository-url>
cd OMI-detection-rules
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -e ".[io,dev]"
python -m pytest                 # all tests should pass (a few are marked as expected failures)
```

Create a branch for your work: `git checkout -b rule/my-new-pattern`.

## Recipe: add a new OMI rule in seven steps

This walks through adding a fictitious pattern, the *Example sign*: ST elevation ≥ 1 mm in aVL
with ST depression ≥ 1 mm in V2.

### 1. Read the source and write down the criteria

Before writing code, list the criteria as they appear in the paper: which leads, what amplitudes,
which measurement point (J, J+60 ms…), and what is excluded (BBB, LVH, pacing…). Note every place
where you have to choose a number yourself.

### 2. Add the reference

Add the publication to [`omi_rules/rules/refs.py`](omi_rules/rules/refs.py):

```python
EXAMPLE2026 = R("Example2026", "Doe J, Roe R. The Example sign of high lateral OMI. "
                "J Electrocardiol. 2026;90:1-5.", doi="10.xxxx/xxxxx")
```

### 3. Write the rule

Put it in the module for its territory (`anterior.py`, `inferior_lateral.py`,
`posterior_global.py`, `t_wave.py`, `stemi.py`, `conduction_omi.py`, `mimics.py`) or create a new
module in `omi_rules/rules/`. Rules register themselves with `@register`, so no other wiring is
needed.

```python
@register
class ExampleSign(Rule):
    id = "example_sign"                         # unique snake_case id
    name = "Example sign"
    category = Category.OMI_EQUIVALENT          # or STEMI / MODIFIER / HIGH_RISK / MIMIC
    evidence_level = EvidenceLevel.SINGLE_STUDY
    territory = "high lateral (D1)"
    description = ("STE >= 1 mm in aVL with STD >= 1 mm in V2 (Doe 2026). "
                   "Borderline: both >= 0.5 mm (inferred).")
    references = (refs.EXAMPLE2026,)
    default_params = {"ste_mv": 0.1, "std_mv": 0.1, "borderline_mv": 0.05}   # every threshold

    def evaluate(self, ctx: RuleContext):
        ecg, p = ctx.ecg, self.params
        conf = h.depolarization_confounders(ctx.conduction, rbbb=True)       # narrow-QRS rule
        if conf:
            return self.not_applicable(", ".join(conf))
        avl, v2 = ecg.value("aVL", "st_j"), ecg.value("V2", "st_j")
        if avl is None or v2 is None:
            return self.not_evaluable("ST level missing in aVL or V2")
        crit = [self.crit("ste_avl", "STE >= 1 mm in aVL", avl >= p["ste_mv"], ["aVL"],
                          st_mm=h.to_mm(avl)),
                self.crit("std_v2", "STD >= 1 mm in V2", v2 <= -p["std_mv"], ["V2"],
                          st_mm=h.to_mm(v2))]
        if avl >= p["ste_mv"] and v2 <= -p["std_mv"]:
            return self.result(Status.PRESENT, crit, leads=["aVL", "V2"],
                               explanation="STE in aVL with STD in V2")
        if avl >= p["borderline_mv"] and v2 <= -p["borderline_mv"]:
            return self.result(Status.BORDERLINE, crit, leads=["aVL", "V2"],
                               explanation="small STE in aVL with small STD in V2")
        return self.result(Status.ABSENT, crit)
```

Useful building blocks in [`omi_rules/rules/helpers.py`](omi_rules/rules/helpers.py) include
`ste_leads`, `std_leads`, `esc_ste_leads`, `contiguous_subset`, `leads_meeting`, `r_s_ratio`,
`depolarization_confounders` and `territory_from_leads`. All amplitudes are in **mV relative to
the PR baseline** (0.1 mV = 1 mm). If your rule reads another rule's result, list that rule in
`requires = ("other_rule",)` and use `ctx.findings["other_rule"]`.

### 4. Add tests

In [`tests/test_rules.py`](tests/test_rules.py):

- add at least one **positive case** to `POSITIVE_CASES` (the suite checks that every rule has
  one):

  ```python
  Case("example_sign", "avl_v2", lambda: make_ecg({"aVL": {"st_j": 0.12}, "V2": {"st_j": -0.12}})),
  ```

- add **near-miss** tests: just below the threshold → borderline or absent, plus the excluded
  contexts (RBBB, LBBB, pacing…) → not applicable;
- bump the expected rule count in `test_registry_size_and_ids` (currently 43).

The suite checks automatically that your rule stays silent on a normal ECG and that its metadata
are complete. If the code knowingly deviates from the paper, document it with
`@pytest.mark.xfail(strict=True, reason=...)` instead of hiding it.

### 5. Document it

- Add the criteria, the source and any inferred thresholds to
  [docs/LITERATURE.md](docs/LITERATURE.md).
- Regenerate the rule catalogue: `omi-rules rules --markdown > docs/RULES.md`.
- Regenerate the gallery, which draws your positive test case:
  `pip install -e ".[docs]"` then `python scripts/make_gallery.py`.
- If the README pattern table should mention it, add it there too.

### 6. Run everything

```bash
python -m pytest
omi-rules rules | grep example_sign
```

### 7. Open a pull request

Describe the pattern and its source, list the inferred thresholds, and tick the
[checklist](#pull-request-checklist). A maintainer, ideally together with a clinician, will review
the criteria as well as the code.

## Recipe: verify a criterion against its source

This is one of the most valuable contributions, and no coding is needed.

1. Pick an open issue labelled
   [`verification`](https://github.com/Bsingstad/OMI-rules/issues?q=is%3Aissue+is%3Aopen+label%3Averification)
   (there is one per rule; those labelled `needs source check` are the most urgent) and comment
   "I'll take this".
2. Read the primary publication linked in the issue. The rule's picture in the
   [gallery](docs/GALLERY.md) shows an example that it detects.
3. Compare the publication with the implementation summarised in the issue (description, thresholds,
   link to the code).
4. Post your verdict as a comment, using the template in the issue, with the relevant quote, table
   or figure. If you are confident, open a pull request that removes the ⚠️ marker in
   `docs/LITERATURE.md` or fixes the threshold.

Maintainers can regenerate the issues from the code with `python scripts/make_verification_issues.py`.

## Recipe: report a bug or a surprising result

Open an issue with:

- what you ran (Python version, omi-rules version or commit, the command or code);
- what you expected and what happened;
- a **synthetic** reproduction if possible, for example a `make_ecg({...})` call or a measurement
  dictionary. Do not include real patient ECGs.

## Pull request checklist

- [ ] Tests pass locally (`python -m pytest`).
- [ ] New or changed rules have positive and near-miss tests.
- [ ] Every threshold is a parameter in `default_params`; inferred thresholds are labelled.
- [ ] References added to `refs.py` (with DOI or PMID) and to `docs/LITERATURE.md`.
- [ ] `docs/RULES.md` regenerated if rules changed.
- [ ] No patient data, identifiers or per-patient outputs anywhere in the diff.
- [ ] AI assistance (if any) disclosed in the PR description.

## Credit and authorship

We want every contribution to be visible, and substantial contributions to count academically.

### Everyone is credited

- **Contributors list.** Everyone who contributes is listed in the README's
  [Contributors](README.md#contributors) section, by contribution type: code, rule verification,
  review, ideas, documentation, tests or validation. Non-code work such as checking a rule against
  its source counts just as much as code.
- **Release notes.** Each release thanks the people whose work it contains, by name.
- **Software releases.** Contributors with substantial contributions are listed as creators of the
  archived (Zenodo) software release, so the release DOI credits them.

### Authorship on papers

Future papers about omi-rules (for example a software paper update or a validation study) follow
the [ICMJE (Vancouver) authorship criteria](https://www.icmje.org/recommendations/browse/roles-and-responsibilities/defining-the-role-of-authors-and-contributors.html),
which Norwegian research-ethics guidelines also refer to. Authors must:

1. have made a **substantial contribution** to the work, such as implementing or substantially
   revising rules or core modules, verifying a set of rules against their primary sources in a way
   that changed or confirmed the implementation, or contributing a validation on their own data
   (aggregate results only);
2. help **draft or critically revise** the manuscript;
3. **approve** the final version; and
4. agree to be **accountable** for the work.

Contributors who meet criterion 1 are **invited** to co-author before submission and can take part
in criteria 2–4. Anyone can decline. Contributions that do not meet all four criteria are
acknowledged by name in the paper. Author order is discussed openly among the authors. Disagreements
are resolved under the authors' institutional guidelines.

The examples in criterion 1 are a guide, not a quota. If you are unsure whether your work
qualifies, ask in an issue or contact the maintainers; we would rather discuss it early.

Generative AI tools cannot be authors. Their use is disclosed instead (see
[docs/AI_USE.md](docs/AI_USE.md)).

## Getting help

- **Questions and ideas:** ask in [GitHub Discussions](https://github.com/Bsingstad/OMI-rules/discussions).
  Questions are welcome; there are no silly ones.
- **Bugs:** see the bug recipe above.
- **Security or patient-data concerns:** please do not open a public issue; contact the
  maintainers privately.

Thank you for helping make OMI detection more transparent! 🫀
