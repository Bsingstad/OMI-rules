---
name: Bug report
about: A rule or measurement behaves unexpectedly
labels: bug
---

> ⚠️ **Do not attach real patient ECGs, screenshots with identifiers, or per-patient outputs.**
> Use a synthetic reproduction (e.g. `omi_rules.testing.make_ecg({...})`).

**What happened?**

**What did you expect?**

**Synthetic reproduction**

```python
from omi_rules import OMIEngine, ClinicalContext
from omi_rules.testing import make_ecg

ecg = make_ecg({...})
print(OMIEngine().evaluate(ecg, ClinicalContext()).to_text(verbose=True))
```

**Environment:** Python version, operating system, omi-rules version or commit.
