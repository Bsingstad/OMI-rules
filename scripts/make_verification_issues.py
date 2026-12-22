"""Generate (and optionally post) one GitHub "criterion verification" issue per rule.

Each issue asks a clinician or ECG enthusiast to compare a rule's implementation with its primary
publication. The issue text is built from the rule registry (description, thresholds, references,
source location) and from the matching rows of docs/LITERATURE.md, so it stays in step with the code.

Usage
-----
    # 1. write the issues as Markdown files for review (default: build/verification_issues/)
    python scripts/make_verification_issues.py --repo OWNER/NAME

    # 2. after reviewing them, post them with the GitHub CLI (needs `gh auth login`)
    python scripts/make_verification_issues.py --repo OWNER/NAME --post

    # post only some rules, e.g. to test
    python scripts/make_verification_issues.py --repo OWNER/NAME --post --only de_winter

Posting also creates the labels (if missing) and a tracker issue that links every rule issue.
"""
from __future__ import annotations

import argparse
import inspect
import json
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from omi_rules.rules import RULE_REGISTRY, load_all_rules  # noqa: E402

CATEGORY_TITLES = {  # Category enum value -> heading, in tracker order
    "stemi_criteria": "STEMI criteria (ESC 2023)",
    "omi_equivalent": "OMI patterns (STEMI-negative / STEMI-equivalent)",
    "high_risk_non_omi": "High-risk ischaemia (not usually occlusion)",
    "conduction": "Conduction context",
    "modifier": "Supportive signs and modifiers",
    "mimic": "Mimics",
}
CATEGORY_ORDER = list(CATEGORY_TITLES)
LABELS = {
    "verification": ("0e8a16", "Check a rule against its primary publication"),
    "help wanted": ("008672", "Extra attention is needed"),
    "no coding needed": ("c5def5", "Suitable for clinicians; no programming required"),
    "needs source check": ("d93f0b", "Contains criteria not yet checked against the primary paper"),
}


def _val(x) -> str:
    return getattr(x, "value", x) if x is not None else "-"


def _fmt_param(v) -> str:
    if isinstance(v, (list, tuple, set)):
        return ", ".join(str(i) for i in v)
    if isinstance(v, dict):
        return json.dumps(v, ensure_ascii=False)
    return str(v)


def literature_rows(rule_id: str) -> list[list[str]]:
    """Table rows of docs/LITERATURE.md that mention `rule_id` (split into cells)."""
    rows = []
    for line in (ROOT / "docs" / "LITERATURE.md").read_text(encoding="utf-8").splitlines():
        if line.startswith("|") and re.search(rf"`{re.escape(rule_id)}`", line):
            rows.append([c.strip() for c in line.strip().strip("|").split("|")])
    return rows


def source_link(cls, repo: str | None, branch: str) -> str:
    path = Path(inspect.getsourcefile(cls)).resolve().relative_to(ROOT).as_posix()
    line = inspect.getsourcelines(cls)[1]
    if repo:
        return f"[`{path}` line {line}](https://github.com/{repo}/blob/{branch}/{path}#L{line})"
    return f"`{path}` line {line}"


def build_issue(cls, repo: str | None, branch: str) -> tuple[str, str, list[str]]:
    lit = literature_rows(cls.id)
    flagged = any("⚠" in " ".join(r) for r in lit)
    labels = ["verification", "help wanted", "no coding needed"] + (["needs source check"] if flagged else [])

    refs = []
    for r in cls.references:
        link = (f" https://doi.org/{r.doi}" if r.doi else
                f" https://pubmed.ncbi.nlm.nih.gov/{r.pmid}/" if r.pmid else f" {r.url}" if r.url else "")
        refs.append(f"- {r.citation}{link}" + (f"  \n  _Note: {r.note}_" if r.note else ""))

    params = "\n".join(f"| `{k}` | {_fmt_param(v)} |" for k, v in cls.default_params.items())

    notes = []
    for row in lit:
        notes.append(f"- {row[-1]}")
        if len(row) >= 3 and row[-3] != row[0]:  # rows with an "implemented criteria" column
            notes.insert(len(notes) - 1, f"- **As documented:** {row[-3]}")

    body = f"""> 🩺 **No coding needed — about 20 minutes.** Compare what omi-rules does with what the source
> publication says, then post your verdict as a comment. Clinicians, ECG enthusiasts and students are all welcome.
> Please never post patient ECGs or identifiers.

## The rule

| | |
|---|---|
| Rule id | `{cls.id}` |
| Name | {cls.name} |
| Category | {CATEGORY_TITLES.get(_val(cls.category), _val(cls.category))} |
| Evidence level | {_val(cls.evidence_level)} |
| Territory | {_val(cls.territory)} |
| Source code | {source_link(cls, repo, branch)} |

**What the implementation does**

> {cls.description.strip() or "(no description; see the source code)"}
"""
    if params:
        body += f"""
**Thresholds and settings** (defaults; amplitudes in mV unless the name says otherwise, 0.1 mV = 1 mm)

| Parameter | Default |
|---|---|
{params}
"""
    body += "\n## Primary source(s)\n\n" + ("\n".join(refs) if refs else "_None listed — help us find one!_") + "\n"
    if notes:
        body += ("\n## What we already know\n\nFrom [docs/LITERATURE.md]"
                 + (f"(https://github.com/{repo}/blob/{branch}/docs/LITERATURE.md)" if repo else "(docs/LITERATURE.md)")
                 + ". ✅ = checked during development, ⚠️ = **not yet checked against the primary paper**, "
                   "*inferred* = threshold chosen by us where the source is qualitative.\n\n" + "\n".join(notes) + "\n")
    body += f"""
## How to verify

1. Open the primary source above (full text if possible; the abstract is a start).
2. Compare it with the implementation, point by point:
   - **Leads**, and how many (contiguous) leads must be involved
   - **Thresholds** (mm / mV / ms / ratios), sex- or age-specific values, and `>` vs `≥`
   - **Where ST is measured** (J point, J+60, J+80) and the reference baseline
   - **Exclusions** (LBBB, RBBB, pacing, LVH, wide QRS, early repolarisation …)
   - What should count as **present** vs **borderline**
   - Whether thresholds marked *inferred* are reasonable, or does the source give a number?
3. Post a comment using the template below. Quote page, table or figure numbers where you can.

## Verdict (copy into a comment)

```
Verdict: [ ] matches  [ ] differs  [ ] source is ambiguous  [ ] could not access the source
Source checked (full text / abstract / guideline section):
What differs or is ambiguous (with page/table/figure):
Suggested change (optional):
```

Thank you! Verifiers are credited in the project (see CONTRIBUTING.md). If you would like to fix a
difference yourself, see the recipe in CONTRIBUTING.md — but a comment is already a great contribution.
"""
    title = f"Verification: {cls.name} (`{cls.id}`)"
    return title, body, labels


def tracker_body(entries: list[tuple[str, str, str]]) -> str:
    lines = ["Help us check every rule in omi-rules against its primary publication. Each item below is a",
             "self-contained issue that takes about 20 minutes and **needs no coding**. Pick one, comment",
             "\"I'll take this\", and post your verdict. ⚠️ marks rules with criteria not yet checked against",
             "the primary paper — those are the most valuable.", ""]
    current = None
    for cat, ref, flag in entries:
        if cat != current:
            lines += ["", f"### {CATEGORY_TITLES.get(cat, cat)}", ""]
            current = cat
        lines.append(f"- [ ] {ref}{' ⚠️' if flag else ''}")
    return "\n".join(lines) + "\n"


def gh(*args: str) -> str:
    out = subprocess.run(["gh", *args], capture_output=True, text=True, encoding="utf-8")
    if out.returncode != 0:
        raise RuntimeError(f"gh {' '.join(args[:2])} failed: {out.stderr.strip()}")
    return out.stdout.strip()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", help="GitHub repository OWNER/NAME (used for links and for posting)")
    ap.add_argument("--branch", default="main", help="branch for source-code links (default: main)")
    ap.add_argument("--out", type=Path, default=ROOT / "build" / "verification_issues")
    ap.add_argument("--only", nargs="+", metavar="RULE_ID", help="restrict to these rule ids")
    ap.add_argument("--post", action="store_true", help="create the issues on GitHub with the gh CLI")
    ap.add_argument("--pause", type=float, default=3.0, help="seconds between posts (GitHub rate limits)")
    a = ap.parse_args()
    if a.post and not a.repo:
        ap.error("--post requires --repo OWNER/NAME")

    load_all_rules()
    rules = sorted(RULE_REGISTRY.values(), key=lambda c: (CATEGORY_ORDER.index(_val(c.category))
                                                          if _val(c.category) in CATEGORY_ORDER else 99, c.id))
    if a.only:
        unknown = set(a.only) - {c.id for c in rules}
        if unknown:
            ap.error(f"unknown rule id(s): {', '.join(sorted(unknown))}")
        rules = [c for c in rules if c.id in a.only]

    a.out.mkdir(parents=True, exist_ok=True)
    issues = []
    for i, cls in enumerate(rules, 1):
        title, body, labels = build_issue(cls, a.repo, a.branch)
        path = a.out / f"{i:02d}_{cls.id}.md"
        path.write_text(f"<!-- title: {title} -->\n<!-- labels: {', '.join(labels)} -->\n\n{body}", encoding="utf-8")
        issues.append((cls, title, body, labels, path))
    n_flag = sum("needs source check" in x[3] for x in issues)
    print(f"Wrote {len(issues)} issue files to {a.out} ({n_flag} flagged 'needs source check').")

    entries = []
    if a.post:
        for name, (color, desc) in LABELS.items():
            gh("label", "create", name, "--repo", a.repo, "--color", color, "--description", desc, "--force")
        for cls, title, _body, labels, path in issues:
            body_file = path.with_suffix(".body.md")
            body_file.write_text(_body, encoding="utf-8")
            url = gh("issue", "create", "--repo", a.repo, "--title", title, "--body-file", str(body_file),
                     *[x for lab in labels for x in ("--label", lab)])
            body_file.unlink()
            print(f"  created {url}")
            entries.append((_val(cls.category), url, "needs source check" in labels))
            time.sleep(a.pause)
    else:
        entries = [(_val(c.category), f"{t}", "needs source check" in lab) for c, t, _b, lab, _p in issues]

    tracker = tracker_body(entries)
    (a.out / "00_tracker.md").write_text(tracker, encoding="utf-8")
    if a.post and not a.only:
        tf = a.out / "00_tracker.body.md"
        tf.write_text(tracker, encoding="utf-8")
        url = gh("issue", "create", "--repo", a.repo, "--title", "Verification tracker: check every rule against its source",
                 "--body-file", str(tf), "--label", "verification", "--label", "help wanted")
        tf.unlink()
        print(f"Tracker issue: {url}  (consider pinning it)")
    elif not a.post:
        print("Review the files, then re-run with --post to create the issues.")


if __name__ == "__main__":
    main()
