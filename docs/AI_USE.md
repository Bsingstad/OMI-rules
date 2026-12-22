# Documentation of AI assistance

This file is provided to support transparent reporting under the USN AI policy (17 June 2025) and
the ALLEA European Code of Conduct for Research Integrity. Adapt it for the methods section or
acknowledgements of any publication. The AI system is not an author; the researchers are
responsible for the content.

## Tool and period

- Claude Code (Anthropic), model Claude Opus 5.5 (`claude-opus-5-5`), used in VS Code.
- Initial development session: 29-30 November 2026.

## What the AI did (initial session)

1. **Literature search:**
   - targeted web searches and reading of open-access full texts and abstracts (e.g. Ricci et al. 2025 review; Meyers et al. 2025 HATW paper, including the published equations in Figure 2)
   - summarised the criteria in docs/LITERATURE.md
   - some criteria were filled in from the model's background knowledge; these are marked ⚠️ and have not yet been verified against the primary papers
2. **Software:**
   - designed and wrote the complete package: data model, 43 rules, engine, signal front-end, CLI and evaluation script
   - an AI sub-agent wrote the automated test suite
3. **Threshold choices:** chose operational thresholds where the literature is qualitative (marked *inferred*).
4. **Evaluation:**
   - ran the evaluation on the Chongqing cohort locally on the researcher's computer
   - proposed and applied the rule refinements on the development split
   - interpreted the results
5. **Documentation:** wrote the README, LITERATURE, VALIDATION and this file.

## Later sessions (December 2026)

- **Claude Code (Claude Opus 5.5):**
  - corrected the de Winter tall-T logic after a synthetic test exposed it, and updated the affected test data
  - wrote the pseudocode appendix and the analysis comparing the rule engine with a deep-learning model
  - drafted the JOSS paper (`paper/`), README, CONTRIBUTING, Code of Conduct, issue/PR templates and CI workflows
- **OpenAI Codex** ([version to be filled in]):
  - ran and extended the evaluation pipeline that combines model and rule outputs
  - drafted an article manuscript
  - changed `omi_rules/signal/measure.py` to use `scipy.integrate.trapezoid`

## Data handling

- The Chongqing dataset was processed locally. With the researcher's explicit clearance, a small number of individual records (WFDB headers, label-file rows, plots of 4 median beats) and aggregate statistics were viewed in the AI session. No patient data were written to the repository.
- The ethical and legal basis for using this cohort must be documented by the research group (the clearance given in the session is not a substitute for REK/DPIA/data-agreement documentation).

## What the researchers must verify

- every criterion marked ⚠️ in docs/LITERATURE.md, against the original publication
- the inferred thresholds (clinical plausibility)
- the code (review and tests)
- the label definitions and coding of the validation cohort (OMI definition, `gender` coding)

## Suggested methods text (edit as appropriate)

> The rule-based OMI detection software was developed with the assistance of a generative AI
> coding assistant (Claude Code, Anthropic; model Claude Opus 5.5), which was used for literature
> searching, drafting of rule implementations, signal-processing code, test code, evaluation scripts
> and documentation. All rule definitions were checked by the authors against the cited primary
> literature, and the authors take full responsibility for the software and its evaluation.

The last sentence is only accurate once that verification has actually been done.
