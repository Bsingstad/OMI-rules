"""Command-line interface.

    omi-rules analyze RECORD [--sex male --age 63 --symptoms ongoing] [--json] [--verbose]
    omi-rules rules [--markdown]
    omi-rules bibliography

RECORD may be a WFDB record path (without extension; needs ``wfdb``), a ``.csv`` (one column
per lead, header = lead names, values in mV; needs ``--fs``), a ``.npy`` array
(n_samples, n_leads) in mV (needs ``--fs`` and ``--leads``), a Chongqing-style ``.med`` median
beat, or a ``.json`` file with pre-computed measurements (``ECGMeasurements.to_dict()``).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

from .engine import OMIEngine
from .leads import STANDARD_12
from .models import ClinicalContext, ECGMeasurements, Sex, Symptoms


def _load(path: str, fs: float | None, leads: list[str] | None) -> ECGMeasurements:
    from .signal import measure_beat, measure_ecg
    rid = os.path.splitext(os.path.basename(path))[0]
    ext = os.path.splitext(path)[1].lower()
    if ext == ".json":
        with open(path, encoding="utf-8") as f:
            return ECGMeasurements.from_dict(json.load(f))
    if ext == ".med":
        from .io import load_med
        beat, f, names = load_med(path)
        return measure_beat(beat, f, names, record_id=rid)
    if ext == ".csv":
        import csv
        with open(path, encoding="utf-8") as f:
            r = csv.reader(f)
            header = next(r)
            data = np.array([[float(v) for v in row] for row in r])
        if not fs:
            raise SystemExit("--fs is required for CSV input")
        return measure_ecg(data, fs, header, record_id=rid)
    if ext == ".npy":
        if not fs:
            raise SystemExit("--fs is required for .npy input")
        return measure_ecg(np.load(path), fs, leads or list(STANDARD_12), record_id=rid)
    from .io import load_wfdb
    x, f, names = load_wfdb(path[:-4] if ext in (".hea", ".dat") else path)
    return measure_ecg(x, f, names, record_id=rid)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="omi-rules", description="Rule-based OMI ECG pattern detection "
                                 "(research use only, not a medical device).")
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("analyze", help="analyse one ECG")
    a.add_argument("record")
    a.add_argument("--fs", type=float)
    a.add_argument("--leads", help="comma-separated lead names for .npy input")
    a.add_argument("--sex", choices=["male", "female"])
    a.add_argument("--age", type=float)
    a.add_argument("--symptoms", choices=[s.value for s in Symptoms], default="unknown")
    a.add_argument("--paced", action="store_true", help="declare ventricular pacing")
    a.add_argument("--prior", help="prior ECG (same formats) for 'new'/dynamic comparisons")
    a.add_argument("--json", action="store_true", help="print the full JSON result")
    a.add_argument("--verbose", action="store_true")
    r = sub.add_parser("rules", help="list implemented rules")
    r.add_argument("--markdown", action="store_true")
    sub.add_parser("bibliography", help="print all references")
    args = ap.parse_args(argv)

    if args.cmd == "rules":
        from .report import rule_catalogue_markdown
        from .rules import load_all_rules
        if args.markdown:
            print(rule_catalogue_markdown())
        else:
            for rid, cls in sorted(load_all_rules().items()):
                print(f"{rid:32s} {cls.category.value:20s} {cls.evidence_level.value:30s} {cls.name}")
        return 0
    if args.cmd == "bibliography":
        from .report import bibliography
        for k, v in bibliography().items():
            print(f"[{k}] {v}")
        return 0

    leads = args.leads.split(",") if args.leads else None
    ecg = _load(args.record, args.fs, leads)
    prior = _load(args.prior, args.fs, leads) if args.prior else None
    ctx = ClinicalContext(sex=Sex(args.sex) if args.sex else None, age=args.age,
                          symptoms=Symptoms(args.symptoms),
                          conduction_overrides={"ventricular_paced": True} if args.paced else {})
    res = OMIEngine().evaluate(ecg, ctx, prior)
    if args.json:
        print(json.dumps({"assessment": res.to_dict(), "measurements": ecg.to_dict()}, indent=2))
    else:
        print(res.to_text(verbose=args.verbose))
    return 0


if __name__ == "__main__":
    sys.exit(main())
