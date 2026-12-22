"""Build the synthetic-ECG gallery: one figure per rule, showing what the rule detects.

Each figure is drawn from the rule's positive test case in ``tests/test_rules.py`` (built with
``omi_rules.testing.make_ecg``), so every picture is exactly the input that the test suite checks
makes the rule fire. The engine is run on that measurement set and the leads the rule reports are
highlighted.

``make_ecg`` produces *measurements* (Q/R/S amplitudes, ST level at J..J+80 ms, T amplitude, shape
and timing ...), not signals. The beats are therefore schematic reconstructions of those
measurements (sum of Gaussians, passing exactly through the measured ST points); they illustrate
the criteria and are not realistic ECGs.

Usage::

    pip install matplotlib
    python scripts/make_gallery.py                # writes docs/gallery/*.png and docs/GALLERY.md
    python scripts/make_gallery.py --only de_winter --out build/gallery
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "tests")]

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import test_rules  # noqa: E402  (tests/test_rules.py: POSITIVE_CASES)
from conftest import DEFAULT_CLINICAL, evaluate, finding  # noqa: E402
from omi_rules.rules import RULE_REGISTRY, load_all_rules  # noqa: E402
from omi_rules.signal.synthetic import NORMAL_SPECS  # noqa: E402

CATEGORY_TITLES = {
    "stemi_criteria": "STEMI criteria (ESC 2023)",
    "omi_equivalent": "OMI patterns (STEMI-negative / STEMI-equivalent)",
    "high_risk_non_omi": "High-risk ischaemia (not usually occlusion)",
    "conduction": "Conduction context",
    "modifier": "Supportive signs and modifiers",
    "mimic": "Mimics",
}
LAYOUT = [["I", "aVR", "V1", "V4"], ["II", "aVL", "V2", "V5"], ["III", "aVF", "V3", "V6"]]
EXTRA_ORDER = ["V3R", "V4R", "V5R", "V6R", "V7", "V8", "V9"]
HIGHLIGHT, TRACE, PRIOR = "#c0392b", "#111111", "#7f8c8d"
GRID_MINOR, GRID_MAJOR, PAPER = "#f6c9c9", "#eb9a9a", "#fffafa"
MS_PER_MV = 400.0  # 25 mm/s and 10 mm/mV: 1 mm = 40 ms = 0.1 mV


def _g(t, mu, sigma):
    return np.exp(-0.5 * ((t - mu) / max(sigma, 1e-6)) ** 2)


def _smooth_step(t, a, b):
    """0 before a, 1 after b, smooth in between."""
    x = np.clip((t - a) / max(b - a, 1e-6), 0, 1)
    return 3 * x ** 2 - 2 * x ** 3


def _v(x, default=0.0):
    return default if x is None else float(x)


def t_end_ms(lm, qrs_ms):
    return qrs_ms + _v(lm.t_peak_time_ms, 200) + _v(lm.t_peak_to_end_ms, 100)


def render_beat(lm, qrs_ms: float, t: np.ndarray) -> np.ndarray:
    """Schematic single beat (mV) of one LeadMeasurement; t in ms relative to QRS onset."""
    d = float(qrs_ms)
    q, r, s = _v(lm.q_amp), _v(lm.r_amp), _v(lm.s_amp)
    rp = _v(lm.r_prime_amp)

    # ---- P wave and PR segment ----------------------------------------------------------------
    p = NORMAL_SPECS.get(lm.lead, NORMAL_SPECS.get("V6" if not lm.lead.endswith("R") else "V1"))["p"]
    y = p * _g(t, -115, 20)
    pr = _v(lm.pr_deviation)
    if pr:
        y += pr * (_smooth_step(t, -95, -75) - _smooth_step(t, t_end_ms(lm, d), t_end_ms(lm, d) + 40))

    # ---- QRS (tapered to zero at the J point) ---------------------------------------------------
    qrs = np.zeros_like(t)
    last_c = 0.6 * d                                  # centre of the last QRS deflection
    if r <= 0.02 and q < -0.3:                       # QS complex
        qrs += q * _g(t, 0.42 * d, 0.15 * d)
        last_c = 0.42 * d
    else:
        if q:
            qd = _v(lm.q_duration_ms, 20) or 20
            qrs += q * _g(t, qd / 2, qd / 4)
        rpt = _v(lm.r_peak_time_ms, 0.4 * d)
        rc = 0.32 * d if rp else min(max(rpt, 0.2 * d), 0.62 * d)
        rs = min(rc, d - rc) / 3.0
        if lm.qrs_notched:
            qrs += r * 0.95 * (_g(t, rc - rs, 0.8 * rs) + _g(t, rc + rs, 0.8 * rs))
        else:
            qrs += r * _g(t, rc, rs)
        end = 0.78 * d if rp else d
        last_c = rc
        if s:
            qrs += s * _g(t, rc + 0.5 * (end - rc), (end - rc) / 6.0)
            last_c = rc + 0.5 * (end - rc)
        if rp:
            qrs += rp * _g(t, 0.88 * d, 0.055 * d)
            last_c = 0.88 * d
    if lm.j_wave:
        qrs += _v(lm.j_wave_amp, 0.1) * _g(t, 0.96 * d, 0.045 * d)
    y += qrs * (1 - _smooth_step(t, d - 8, d + 4))

    # ---- ST segment through the measured points, then T and U ------------------------------------
    knots_t = [d + k for k in (0, 20, 40, 60, 80)]
    knots_v = [lm.st_j, lm.st_j20, lm.st_j40, lm.st_j60, lm.st_j80]
    pts = [(kt, kv) for kt, kv in zip(knots_t, knots_v) if kv is not None]
    if not pts:
        pts = [(d, 0.0)]
    kt, kv = map(np.array, zip(*pts))
    te = t_end_ms(lm, d)
    tp = d + _v(lm.t_peak_time_ms, 200)
    last_t, last_v = kt[-1], kv[-1]
    base = np.where(t <= last_t, np.interp(t, kt, kv), last_v * (1 - _smooth_step(t, last_t, te)))
    # the ST level is reached from the last QRS deflection onwards (no step at the J point)
    on = _smooth_step(t, last_c, d)

    fwhm = _v(lm.t_fwhm_ms, 110) or 110
    ratio = _v(lm.t_asc_desc_ratio, 2.0) or 2.0
    tot = 2 * fwhm / 2.355
    sd = tot / (1 + ratio)
    sa = min(ratio * sd, (tp - d) / 2.5)
    sd = min(sd, max(te - tp, 20) / 3.0)
    b_tp = float(np.interp(tp, t, base))
    tpos, tneg = _v(lm.t_pos_amp), _v(lm.t_neg_amp)
    morph = getattr(lm.t_morphology, "value", lm.t_morphology)
    if morph == "unknown":
        morph = "upright" if tpos >= abs(tneg) else "inverted"

    def lobe(amp, centre, s_left, s_right):
        return amp * np.exp(-0.5 * ((t - centre) / np.where(t < centre, s_left, s_right)) ** 2)

    if morph == "upright":
        tw = lobe(tpos - b_tp, tp, sa, sd)
    elif morph == "inverted":
        tw = lobe(tneg - b_tp, tp, sa, sd)
    elif morph == "biphasic_pos_neg":
        tw = lobe(tpos - b_tp, tp - 35, 0.6 * sa, 22) + lobe(tneg, tp + 45, 22, 0.8 * sd)
    elif morph == "biphasic_neg_pos":
        tw = lobe(tneg - b_tp, tp - 35, 0.6 * sa, 22) + lobe(tpos, tp + 45, 22, 0.8 * sd)
    else:  # flat
        tw = lobe(0.02, tp, sa, sd)
    st_t = (base + tw) * on

    # force the curve through the measured ST points (T-wave onset otherwise shifts them)
    resid = kv - np.interp(kt, t, st_t)
    corr = np.interp(t, kt, resid) * (t >= d) * (1 - _smooth_step(t, last_t, min(last_t + 50, tp - 10)))
    y += st_t + corr * on
    if _v(lm.u_amp):
        y += _v(lm.u_amp) * _g(t, te + 70, 28)
    return y


def _paper(ax, x0, x1, y0, y1):
    ax.set_facecolor(PAPER)
    for step, col, lw in ((40, GRID_MINOR, 0.35), (200, GRID_MAJOR, 0.7)):
        for x in np.arange(np.ceil(x0 / step) * step, x1 + 1, step):
            ax.axvline(x, color=col, lw=lw, zorder=0)
    for step, col, lw in ((0.1, GRID_MINOR, 0.35), (0.5, GRID_MAJOR, 0.7)):
        for yv in np.arange(np.ceil(y0 / step) * step, y1 + 1e-9, step):
            ax.axhline(yv, color=col, lw=lw, zorder=0)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(MS_PER_MV)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def draw_case(case, out_png: Path) -> dict:
    cls = RULE_REGISTRY[case.rule]
    ecg = case.ecg()
    prior = case.prior() if case.prior else None
    assessment = evaluate(ecg, prior=prior, **case.clinical)
    f = finding(assessment, case.rule)
    flagged = set(f.leads)

    qrs = _v(ecg.globals.qrs_ms, 90)
    extras = [ld for ld in EXTRA_ORDER if ld in ecg.leads]
    rows = [r for r in LAYOUT] + ([extras] if extras else [])
    all_leads = [ld for row in rows for ld in row if ld in ecg.leads]
    te = max(t_end_ms(ecg.leads[ld], qrs) for ld in all_leads)
    x0, x1 = -220.0, te + (150.0 if any(_v(ecg.leads[ld].u_amp) for ld in all_leads) else 90.0)
    t = np.arange(x0, x1, 1.0)
    beats = {ld: render_beat(ecg.leads[ld], qrs, t) for ld in all_leads}
    pbeats = {}
    if prior is not None:
        pq = _v(prior.globals.qrs_ms, 90)
        pbeats = {ld: render_beat(prior.leads[ld], pq, t) for ld in all_leads if ld in prior.leads}
    lo = min(min(b.min() for b in beats.values()), *(b.min() for b in pbeats.values())) if pbeats else \
        min(b.min() for b in beats.values())
    hi = max(max(b.max() for b in beats.values()), *(b.max() for b in pbeats.values())) if pbeats else \
        max(b.max() for b in beats.values())
    y0, y1 = np.floor((lo - 0.15) * 2) / 2, np.ceil((hi + 0.15) * 2) / 2

    panel_w = (x1 - x0) / MS_PER_MV
    panel_h = y1 - y0
    fig_w = 11.0
    fig_h = fig_w * (panel_h * len(rows)) / (panel_w * 4) + 1.5
    fig, axes = plt.subplots(len(rows), 4, figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.01, right=0.99, top=1 - 1.0 / fig_h, bottom=0.45 / fig_h,
                        wspace=0.02, hspace=0.04)
    for ri, row in enumerate(rows):
        for ci in range(4):
            ax = axes[ri][ci]
            ld = row[ci] if ci < len(row) else None
            if ld is None or ld not in ecg.leads:
                ax.axis("off")
                continue
            _paper(ax, x0, x1, y0, y1)
            hit = ld in flagged
            if ld in pbeats:
                ax.plot(t, pbeats[ld], color=PRIOR, lw=1.0, ls="--", zorder=2)
            ax.plot(t, beats[ld], color=HIGHLIGHT if hit else TRACE, lw=1.6 if hit else 1.1, zorder=3)
            ax.text(0.03, 0.95, ld, transform=ax.transAxes, va="top", ha="left", fontsize=10,
                    fontweight="bold" if hit else "normal", color=HIGHLIGHT if hit else TRACE)

    status = getattr(f.status, "value", f.status)
    ctx = {**DEFAULT_CLINICAL, **case.clinical}
    ctx_txt = ", ".join(f"{k}={getattr(v, 'value', v)}" for k, v in ctx.items())
    fig.text(0.01, 1 - 0.35 / fig_h, cls.name, fontsize=14, fontweight="bold", va="center")
    fig.text(0.01, 1 - 0.72 / fig_h,
             f"rule: {cls.id}   |   engine result: {status.upper()}   |   flagged leads (red): "
             f"{', '.join(f.leads) or '-'}   |   context: {ctx_txt}"
             + ("   |   dashed grey = prior ECG" if prior is not None else ""),
             fontsize=8.5, va="center", color="#333333")
    fig.text(0.01, 0.2 / fig_h, "Schematic beats reconstructed from synthetic measurements "
             "(omi_rules.testing.make_ecg). Not a patient ECG; for illustrating rule criteria only. "
             "25 mm/s, 10 mm/mV, QRS %d ms." % qrs, fontsize=7.5, color="#666666", va="center")
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=100, facecolor="white")
    plt.close(fig)
    try:  # shrink the file ~4x with an adaptive palette (keeps the repository small)
        from PIL import Image
        with Image.open(out_png) as im:
            im.convert("RGB").quantize(colors=48, method=Image.Quantize.MEDIANCUT).save(out_png, optimize=True)
    except ImportError:
        pass
    return {"status": status, "leads": list(f.leads), "context": ctx_txt, "prior": prior is not None,
            "expected": getattr(case.expected, "value", case.expected)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=ROOT / "docs" / "gallery", help="folder for the PNGs")
    ap.add_argument("--md", type=Path, default=ROOT / "docs" / "GALLERY.md", help="gallery page to write")
    ap.add_argument("--only", nargs="+", metavar="RULE_ID")
    a = ap.parse_args()

    load_all_rules()
    cases = {}
    for c in test_rules.POSITIVE_CASES:
        cases.setdefault(c.rule, c)            # first (main) positive case per rule
    order = list(CATEGORY_TITLES)
    rule_ids = sorted(cases, key=lambda r: (order.index(RULE_REGISTRY[r].category.value)
                                            if RULE_REGISTRY[r].category.value in order else 99, r))
    if a.only:
        rule_ids = [r for r in rule_ids if r in a.only]

    results, problems = {}, []
    for rid in rule_ids:
        info = draw_case(cases[rid], a.out / f"{rid}.png")
        results[rid] = info
        if info["status"] != info["expected"]:
            problems.append(f"{rid}: engine gave {info['status']}, test expects {info['expected']}")
        print(f"  {rid:32s} {info['status']}")

    if not a.only:
        write_markdown(a.md, a.out, rule_ids, results)
        print(f"Wrote {len(rule_ids)} figures to {a.out} and {a.md}")
    if problems:
        print("WARNING:\n  " + "\n  ".join(problems))
        sys.exit(1)


def write_markdown(md: Path, img_dir: Path, rule_ids, results) -> None:
    rel = Path("gallery") if img_dir.resolve() == (md.parent / "gallery").resolve() else img_dir
    lines = [
        "# Synthetic-ECG gallery",
        "",
        "One picture per rule, showing an example that the rule detects. Leads reported by the rule are",
        "drawn in **red**; for rules that compare with an earlier ECG, the prior ECG is the dashed grey",
        "trace.",
        "",
        "> **These are not real ECGs.** Each figure is a schematic reconstruction of the synthetic",
        "> *measurement set* used in the rule's positive unit test (`tests/test_rules.py`, built with",
        "> `omi_rules.testing.make_ecg`). The beats pass through the measured ST levels and T-wave",
        "> amplitudes, but QRS and T shapes are idealised. Use them to understand what a rule looks for,",
        "> not as teaching examples of real-world morphology or for clinical decisions.",
        "",
        "Regenerate with `python scripts/make_gallery.py` (needs `matplotlib`). Spotted a picture that",
        "doesn't match the published pattern? Please open a",
        "[verification issue](https://github.com/Bsingstad/OMI-rules/issues/new?template=verification.md).",
        "",
    ]
    current = None
    toc, body = [], []
    for rid in rule_ids:
        cls, info = RULE_REGISTRY[rid], results[rid]
        cat = cls.category.value
        if cat != current:
            current = cat
            toc.append(f"\n\n**{CATEGORY_TITLES.get(cat, cat)}:** ")
            body += ["", f"## {CATEGORY_TITLES.get(cat, cat)}", ""]
        toc.append(f"[{cls.name}](#{rid.replace('_', '-')}) · ")
        body += [
            f'<a id="{rid.replace("_", "-")}"></a>',
            f"### {cls.name}",
            "",
            f"`{rid}` · evidence: {cls.evidence_level.value} · engine result on this example: "
            f"**{info['status']}** (leads: {', '.join(info['leads']) or '-'})",
            "",
            f"![{cls.name}]({(rel / (rid + '.png')).as_posix()})",
            "",
            f"> {cls.description.strip()}",
            "",
        ]
    toc_txt = "".join(toc).replace(" · \n", "\n").rstrip(" ·")
    md.write_text("\n".join(lines) + "\n## Contents" + toc_txt + "\n" + "\n".join(body) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
