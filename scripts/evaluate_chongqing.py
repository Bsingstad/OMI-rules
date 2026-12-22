"""Evaluate the OMI rule engine on the Chongqing Medical University cohort.

Stage 1 (slow, cached): measure every ECG (raw 10-s signal -> median beat -> measurements) and
write one JSON line per record to ``--cache`` (patient-derived data: keep it OUTSIDE the repo).
Stage 2 (fast): run the rule engine on the cached measurements and write AGGREGATE metrics only
(markdown + CSV) to ``--out``.

Cohorts mirror the foundation-model external validation (paper_external_validation_*.py):
  * time-restricted cohort: rows with any coronary flag are excluded if Time_Interval >= 4320 min
    (72 h); flag-free rows are kept;
  * "vs rest": OMI vs all other ECGs in the cohort;
  * "vs flag-free": OMI vs ECGs without any diagnostic/procedural flag.

Usage:
    python scripts/evaluate_chongqing.py --root "C:/.../Chongqing Medical University Data" \
        --cache <scratch>/chongqing_measurements.jsonl --out results/chongqing --workers 8
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from omi_rules import ECGMeasurements, OMIEngine  # noqa: E402
from omi_rules.io import CULPRIT_COLUMNS, ChongqingDataset, ChongqingRecord  # noqa: E402

FLAG_COLS = ["AMI", "OMI", "CTO", "PCI", "NSTEMI", "STEMI", "UA", *CULPRIT_COLUMNS, "VF_VT", "Paced", "Prior_PCI"]
TERRITORY = {"LAD": ("PLAD", "MLAD", "DLAD", "DB"), "LCx": ("PLCX", "MLCX", "DLCX", "OM"),
             "RCA": ("PRCA", "MRCA", "DRCA"), "LM": ("LM",)}

_DS = None


def _init(root, split, source):
    global _DS, _SOURCE
    _DS = ChongqingDataset(root, split)
    _SOURCE = source


def _measure(rec: ChongqingRecord):
    from omi_rules.signal import measure_beat, measure_ecg
    try:
        x, fs, names = _DS.load_raw(rec)
        e = measure_ecg(x, fs, names, record_id=rec.record_id)
        if _SOURCE == "median":
            med = _DS.load_median(rec)
            if med is not None:
                e2 = measure_beat(med[0], med[1], med[2], rr_ms=e.globals.rr_ms,
                                  rr_irregular=e.globals.rr_irregular, record_id=rec.record_id)
                e = e2
        return {"record_id": rec.record_id, "ok": True, "m": e.to_dict()}
    except Exception as exc:  # keep going; failures are reported in aggregate
        return {"record_id": rec.record_id, "ok": False, "error": f"{type(exc).__name__}: {exc}"}


def stage_measure(args):
    ds = ChongqingDataset(args.root, args.split)
    recs = list(ds.records())
    if args.limit:
        recs = recs[: args.limit]
    done = set()
    if os.path.exists(args.cache):
        with open(args.cache, encoding="utf-8") as f:
            done = {json.loads(line)["record_id"] for line in f if line.strip()}
    todo = [r for r in recs if r.record_id not in done]
    print(f"measuring {len(todo)} records ({len(done)} cached)", flush=True)
    t0 = time.time()
    os.makedirs(os.path.dirname(os.path.abspath(args.cache)), exist_ok=True)
    with open(args.cache, "a", encoding="utf-8") as out, \
            Pool(args.workers, initializer=_init, initargs=(args.root, args.split, args.source)) as pool:
        for i, res in enumerate(pool.imap_unordered(_measure, todo, chunksize=16), 1):
            out.write(json.dumps(res) + "\n")
            if i % 1000 == 0:
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f}s", flush=True)
    print(f"done in {time.time() - t0:.0f}s", flush=True)


# ---------------------------------------------------------------------------------------------
def _conf(y, p):
    y, p = np.asarray(y, bool), np.asarray(p, bool)
    tp, fp = int((y & p).sum()), int((~y & p).sum())
    fn, tn = int((y & ~p).sum()), int((~y & ~p).sum())
    sens = tp / (tp + fn) if tp + fn else float("nan")
    spec = tn / (tn + fp) if tn + fp else float("nan")
    ppv = tp / (tp + fp) if tp + fp else float("nan")
    lr = sens / (1 - spec) if spec < 1 else float("inf")
    return dict(tp=tp, fp=fp, fn=fn, tn=tn, sens=sens, spec=spec, ppv=ppv, lr_pos=lr)


def _auroc(y, s):
    y, s = np.asarray(y, bool), np.asarray(s, float)
    pos, neg = s[y], s[~y]
    if not len(pos) or not len(neg):
        return float("nan")
    order = np.argsort(np.concatenate([pos, neg]), kind="mergesort")
    ranks = np.empty(len(order))
    allv = np.concatenate([pos, neg])[order]
    # average ranks for ties
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return float((ranks[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def _ci(k, n, z=1.96):
    """Wilson 95% CI."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


def _pct(x):
    return "n/a" if x != x else f"{100 * x:.1f}%"


def patient_subset(patient_id: str) -> str:
    """Stable patient-level split: 30% 'dev' (rule refinement allowed), 70% 'holdout' (report only)."""
    import hashlib
    h = int(hashlib.md5(str(patient_id).encode("utf-8")).hexdigest(), 16) % 100
    return "dev" if h < 30 else "holdout"


def stage_evaluate(args):
    ds = ChongqingDataset(args.root, args.split)
    rows = {r.record_id: r for r in ds.records()
            if args.subset == "all" or patient_subset(r.row["Patient_id"]) == args.subset}
    meas, failures = {}, []
    with open(args.cache, encoding="utf-8") as f:
        for line in f:
            d = json.loads(line)
            (meas.__setitem__(d["record_id"], d["m"]) if d["ok"] else failures.append(d))
    engine = OMIEngine()
    results = []
    for rid, m in meas.items():
        rec = rows.get(rid)
        if rec is None:
            continue
        a = engine.evaluate(ECGMeasurements.from_dict(m), rec.clinical_context())
        results.append((rec, a))
    rule_ids = [f.rule_id for f in results[0][1].findings]
    # cohorts
    def flagged(rec):
        return any(int(rec.row.get(c, 0) or 0) for c in FLAG_COLS)
    tr = [(r, a) for r, a in results if not (flagged(r) and float(r.row.get("Time_Interval", 0)) >= 4320)]
    y = np.array([r.omi for r, _ in tr])
    stemi = np.array([bool(int(r.row["STEMI"])) for r, _ in tr])
    ctrl = np.array([not flagged(r) for r, _ in tr])
    cls = np.array([a.classification.value for _, a in tr])
    score = np.array([a.omi_score for _, a in tr])
    status = {rid: np.array([a.finding(rid).status.value for _, a in tr]) for rid in rule_ids}
    terr = {t: np.array([any(int(r.row.get(c, 0) or 0) for c in cols) for r, _ in tr]) for t, cols in TERRITORY.items()}

    L = []
    L.append("# Chongqing external evaluation of the OMI rule engine\n")
    L.append(f"Subset: **{args.subset}** (patient-level split by MD5(Patient_id) mod 100 < 30 = dev).  ")
    n_fail = sum(1 for f in failures if f["record_id"] in rows)
    L.append(f"Records in subset with measurements: {len(results)} (measurement failures: {n_fail}).  ")
    L.append(f"Time-restricted cohort (flagged & Time_Interval >= 72 h excluded): n = {len(tr)}, OMI = {int(y.sum())} "
             f"({100 * y.mean():.1f}%), STEMI-OMI = {int((y & stemi).sum())}, NSTEMI-OMI = {int((y & ~stemi).sum())}, "
             f"flag-free controls = {int(ctrl.sum())}.\n")
    L.append("Pacing status taken from the `Paced` label (clinical override); sex from `gender` (1 = male assumed).\n")

    def block(title, pred):
        L.append(f"\n### {title}\n")
        L.append("| Comparison | TP | FP | FN | TN | Sensitivity (95% CI) | Specificity (95% CI) | PPV | LR+ |")
        L.append("|---|---|---|---|---|---|---|---|---|")
        for name, mask, yy in (("All OMI vs rest", np.ones_like(y), y),
                               ("All OMI vs flag-free", y | ctrl, y),
                               ("STEMI-OMI vs flag-free", (y & stemi) | ctrl, y & stemi),
                               ("NSTEMI-OMI vs flag-free", (y & ~stemi) | ctrl, y & ~stemi)):
            c = _conf(yy[mask], pred[mask])
            s_ci, p_ci = _ci(c["tp"], c["tp"] + c["fn"]), _ci(c["tn"], c["tn"] + c["fp"])
            L.append(f"| {name} | {c['tp']} | {c['fp']} | {c['fn']} | {c['tn']} | {_pct(c['sens'])} "
                     f"({_pct(s_ci[0])}-{_pct(s_ci[1])}) | {_pct(c['spec'])} ({_pct(p_ci[0])}-{_pct(p_ci[1])}) | "
                     f"{_pct(c['ppv'])} | {c['lr_pos']:.2f} |")

    L.append("\n## Overall classification\n")
    block("Rule engine: OMI_LIKELY", cls == "omi_likely")
    block("Rule engine: OMI_LIKELY or OMI_POSSIBLE", np.isin(cls, ["omi_likely", "omi_possible"]))
    block("Baseline: ESC STEMI criteria only (stemi_esc present)", status["stemi_esc"] == "present")
    omi_eq = [rid for rid in rule_ids if results[0][1].finding(rid).category.value == "omi_equivalent"]
    any_eq = np.any([status[r] == "present" for r in omi_eq], axis=0)
    block("OMI-equivalent patterns only (any, excluding STEMI criteria)", any_eq)
    L.append(f"\nAUROC of the continuous OMI score: all OMI vs rest {_auroc(y, score):.3f}; "
             f"vs flag-free {_auroc(y[y | ctrl], score[y | ctrl]):.3f}; "
             f"NSTEMI-OMI vs flag-free {_auroc((y & ~stemi)[(y & ~stemi) | ctrl], score[(y & ~stemi) | ctrl]):.3f}\n")

    L.append("\n## Per-rule performance (status = present; time-restricted cohort)\n")
    L.append("Sensitivity is per OMI subgroup; specificity vs all non-OMI and vs flag-free controls. "
             "Applicable = not 'not_applicable'/'not_evaluable'.\n")
    L.append("| Rule | Category | n present | n borderline | applicable | Sens all OMI | Sens NSTEMI-OMI | "
             "Spec vs rest | Spec vs flag-free | PPV | LAD | LCx | RCA |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    csv_rows = []
    for rid in rule_ids:
        st = status[rid]
        pres = st == "present"
        cat = results[0][1].finding(rid).category.value
        appl = ~np.isin(st, ["not_applicable", "not_evaluable"])
        c_all = _conf(y, pres)
        c_n = _conf((y & ~stemi)[(y & ~stemi) | ctrl], pres[(y & ~stemi) | ctrl])
        c_ctrl = _conf(y[y | ctrl], pres[y | ctrl])
        tsens = {t: (pres & y & m).sum() / max(1, (y & m).sum()) for t, m in terr.items()}
        row = dict(rule=rid, category=cat, n_present=int(pres.sum()), n_borderline=int((st == "borderline").sum()),
                   applicable=int(appl.sum()), sens_all=c_all["sens"], sens_nstemi=c_n["sens"],
                   spec_rest=c_all["spec"], spec_ctrl=c_ctrl["spec"], ppv=c_all["ppv"],
                   **{f"sens_{t}": v for t, v in tsens.items()})
        csv_rows.append(row)
        L.append(f"| `{rid}` | {cat} | {row['n_present']} | {row['n_borderline']} | {row['applicable']} | "
                 f"{_pct(row['sens_all'])} | {_pct(row['sens_nstemi'])} | {_pct(row['spec_rest'])} | "
                 f"{_pct(row['spec_ctrl'])} | {_pct(row['ppv'])} | {_pct(tsens['LAD'])} | {_pct(tsens['LCx'])} | "
                 f"{_pct(tsens['RCA'])} |")
    sub_fail = [f for f in failures if f["record_id"] in rows]
    if sub_fail:
        L.append("\n## Measurement failures\n")
        for k, v in Counter(f["error"].split(":")[0] for f in sub_fail).most_common():
            L.append(f"- {k}: {v}")
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "report.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    with open(os.path.join(args.out, "per_rule.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0]))
        w.writeheader()
        w.writerows(csv_rows)
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--split", default="train")
    ap.add_argument("--cache", required=True, help="JSONL measurement cache (keep outside the repository)")
    ap.add_argument("--out", default="results/chongqing")
    ap.add_argument("--source", choices=["raw", "median"], default="raw")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--stage", choices=["measure", "evaluate", "all"], default="all")
    ap.add_argument("--subset", choices=["dev", "holdout", "all"], default="dev",
                    help="patient-level subset to evaluate (refine rules on 'dev' only)")
    args = ap.parse_args()
    if args.stage in ("measure", "all"):
        stage_measure(args)
    if args.stage in ("evaluate", "all"):
        stage_evaluate(args)


if __name__ == "__main__":
    main()
