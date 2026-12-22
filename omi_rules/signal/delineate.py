"""Global (multi-lead) delineation of a representative beat.

* QRS onset/offset: threshold on the multi-lead spatial velocity (root-sum-square of the
  first derivative over all leads), a standard global-fiducial approach (cf. the Glasgow
  program and BRAVEHEART: Stabenau HF, Waks JW. BRAVEHEART: open-source software for automated
  electrocardiographic and vectorcardiographic analysis. Comput Methods Programs Biomed.
  2023;242:107798. doi:10.1016/j.cmpb.2023.107798). The QRS offset is the J point.
* T-wave end: tangent method (Lepeschkin E, Surawicz B. The measurement of the Q-T interval of
  the electrocardiogram. Circulation. 1952;6:378-388) applied per lead with a T wave >= 0.1 mV
  (steepest return-to-baseline tangent after the T peak, intersected with the isoelectric
  level); the global T end is the median of the per-lead values, which is robust to baseline
  drift in individual leads. Falls back to the tangent on the multi-lead RMS curve.
* Isoelectric baseline: mean of the PR segment / PQ junction (25-5 ms before QRS onset), per
  AHA/ACCF/HRS 2009 Part IV (Rautaharju et al.).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from .preprocess import bandpass


@dataclass
class Fiducials:
    qrs_on: int
    r: int
    qrs_off: int            # J point
    t_peak: int
    t_end: int
    base_lo: int
    base_hi: int
    tp_lo: Optional[int] = None
    tp_hi: Optional[int] = None
    p_peak: Optional[int] = None
    p_on: Optional[int] = None
    notes: list[str] = field(default_factory=list)


def spatial_velocity(beat: np.ndarray, fs: float, smooth_hz: float = 40.0) -> np.ndarray:
    xs = bandpass(beat, fs, None, smooth_hz)
    d = np.gradient(xs, axis=0) * fs
    return np.sqrt(np.sum(d ** 2, axis=1))


def _tangent_t_end(x: np.ndarray, t_lo: int, t_hi: int, s_hi: int, fs: float,
                   min_amp: float = 0.1) -> Optional[int]:
    """Tangent-method T end of one baseline-corrected lead (None if T too small / no tangent)."""
    if t_hi <= t_lo + 5:
        return None
    seg = x[t_lo:t_hi]
    pk = t_lo + int(np.argmax(np.abs(seg)))
    amp = x[pk]
    if abs(amp) < min_amp or s_hi <= pk + 3:
        return None
    sgn = np.sign(amp)
    d = np.gradient(x * sgn) * fs                       # make the T wave positive
    k = pk + int(np.argmin(d[pk:s_hi]))                 # steepest return to baseline
    if d[k] >= 0:
        return None
    te = k + int(round((0.0 - x[k] * sgn) / d[k] * fs))
    if te <= k or te > k + int(0.2 * fs):
        return None
    return te


def find_qrs_center(beat: np.ndarray, fs: float, hint: Optional[int] = None) -> int:
    sv = spatial_velocity(beat, fs)
    if hint is None:
        return int(np.argmax(sv))
    w = int(0.08 * fs)
    lo, hi = max(0, hint - w), min(len(sv), hint + w)
    return lo + int(np.argmax(sv[lo:hi]))


def delineate(beat: np.ndarray, fs: float, r_index: Optional[int] = None, rr_ms: Optional[float] = None,
              onset_frac: float = 0.06, offset_frac: float = 0.08, lead_ii: Optional[int] = None) -> Fiducials:
    n = beat.shape[0]
    notes: list[str] = []
    sv = spatial_velocity(beat, fs)
    c = find_qrs_center(beat, fs, r_index)
    r = c if r_index is None else r_index
    pre_lo, pre_hi = max(0, c - int(0.35 * fs)), max(1, c - int(0.12 * fs))
    noise = float(np.percentile(sv[pre_lo:pre_hi], 30)) if pre_hi > pre_lo + 5 else 0.0
    peak = float(np.max(sv[max(0, c - int(0.06 * fs)):c + int(0.06 * fs)]))
    thr_on = noise + onset_frac * (peak - noise)
    thr_off = noise + offset_frac * (peak - noise)
    hold = max(2, int(0.008 * fs))

    qrs_on = max(0, c - int(0.15 * fs))
    for i in range(c, max(hold, c - int(0.15 * fs)), -1):
        if np.all(sv[i - hold:i] < thr_on):
            qrs_on = i - 1
            break
    qrs_off = min(n - 1, c + int(0.2 * fs))
    for i in range(c, min(n - hold, c + int(0.2 * fs))):
        if np.all(sv[i:i + hold] < thr_off):
            qrs_off = i
            break
    dur = (qrs_off - qrs_on) / fs * 1000
    if dur < 50 or dur > 240:
        notes.append(f"implausible QRS duration {dur:.0f} ms")

    b_hi = max(1, qrs_on - int(0.005 * fs))
    b_lo = max(0, qrs_on - int(0.025 * fs))
    if b_hi - b_lo < 2:
        b_lo, b_hi = 0, max(2, qrs_on)
        notes.append("short PR window for baseline")
    base = beat[b_lo:b_hi].mean(axis=0)

    xs = bandpass(beat, fs, None, 40.0) - base
    y = np.sqrt(np.mean(xs ** 2, axis=1))
    rr_samples = int(rr_ms * fs / 1000) if rr_ms else None
    t_lo = qrs_off + int(0.06 * fs)
    t_hi = min(n - 2, qrs_on + int(0.60 * fs))
    if rr_samples:
        t_hi = min(t_hi, r + rr_samples - int(0.15 * fs))
    if t_hi <= t_lo + 5:
        t_hi = min(n - 2, t_lo + int(0.3 * fs))
        notes.append("T-wave search window truncated")
    t_peak = t_lo + int(np.argmax(y[t_lo:t_hi]))
    s_hi = min(n - 2, t_hi + int(0.1 * fs))
    per_lead = []
    for li in range(xs.shape[1]):
        te = _tangent_t_end(xs[:, li], t_lo, t_hi, s_hi, fs)
        if te is not None:
            per_lead.append(te)
    if len(per_lead) >= 3:
        t_end = int(np.median(per_lead))
    else:
        dy = np.gradient(y) * fs
        k = t_peak if s_hi <= t_peak + 2 else t_peak + int(np.argmin(dy[t_peak:s_hi]))
        y_base = float(np.median(y[b_lo:b_hi])) if b_hi > b_lo else 0.0
        if dy[k] < 0:
            t_end = k + int(round((y_base - y[k]) / dy[k] * fs))
        else:
            t_end = t_hi
            notes.append("T-end tangent failed")
        t_end = int(np.clip(t_end, k + 1, min(n - 1, k + int(0.25 * fs))))
        notes.append("T end from RMS curve (few leads with measurable T)")
    t_end = int(np.clip(t_end, t_peak + 1, n - 1))

    tp_lo, tp_hi = t_end + int(0.04 * fs), (r + rr_samples - int(0.22 * fs)) if rr_samples else n - 1
    tp_hi = min(tp_hi, n - 1)
    if tp_hi - tp_lo < int(0.03 * fs):
        tp_lo = tp_hi = None

    p_peak = p_on = None
    pw_lo, pw_hi = max(0, qrs_on - int(0.30 * fs)), qrs_on - int(0.04 * fs)
    if pw_hi - pw_lo > 10:
        sig = xs[:, lead_ii] if lead_ii is not None else y
        seg = np.abs(sig[pw_lo:pw_hi])
        j = int(np.argmax(seg))
        if seg[j] >= 0.04:
            p_peak = pw_lo + j
            thr = 0.2 * seg[j]
            on = p_peak
            while on > pw_lo and abs(sig[on]) > thr:
                on -= 1
            p_on = on
    return Fiducials(qrs_on=qrs_on, r=r, qrs_off=qrs_off, t_peak=t_peak, t_end=t_end, base_lo=b_lo,
                     base_hi=b_hi, tp_lo=tp_lo, tp_hi=tp_hi, p_peak=p_peak, p_on=p_on, notes=notes)
