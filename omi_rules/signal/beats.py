"""QRS detection and representative (median) beat construction.

QRS detection uses a multi-lead variant of the Pan-Tompkins energy detector (band-pass 5-25 Hz,
squared derivative summed over leads, 120 ms moving-window integration, adaptive threshold)
- Pan J, Tompkins WJ. A real-time QRS detection algorithm. IEEE Trans Biomed Eng.
1985;32:230-236. doi:10.1109/TBME.1985.325532.
If ``neurokit2`` is installed it can be used instead (``method="neurokit"``) - Makowski D,
et al. NeuroKit2: A Python toolbox for neurophysiological signal processing. Behav Res Methods.
2021;53:1689-1696. doi:10.3758/s13428-020-01516-y.

The representative beat is the sample-wise median of time-aligned dominant beats (the approach
used by commercial 12-lead programs, e.g. the Glasgow program), after excluding premature or
poorly correlated beats.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import signal as sps

from .preprocess import bandpass


@dataclass
class MedianBeat:
    beat: np.ndarray            # (n_samples, n_leads), mV
    r_index: int                # fiducial (R) sample within ``beat``
    fs: float
    rr_ms: float | None = None
    rr_irregular: bool | None = None
    n_beats: int = 0
    n_rejected: int = 0
    notes: list[str] = field(default_factory=list)


def qrs_energy(x: np.ndarray, fs: float) -> np.ndarray:
    """Multi-lead Pan-Tompkins style energy signal.

    Each lead's squared derivative is normalised by its median and capped at its 99.5th
    percentile before summation, so that a single lead with large transient artefacts
    (electrode pops, saturation) cannot dominate the detector.
    """
    bp = bandpass(x, fs, 5.0, 25.0, order=2)
    d = np.gradient(bp, axis=0) * fs
    e = d ** 2
    e = e / (np.median(e, axis=0, keepdims=True) + 1e-12)
    e = np.minimum(e, np.percentile(e, 99.5, axis=0, keepdims=True))
    e = np.sum(e, axis=1)
    win = max(1, int(round(0.12 * fs)))
    return np.convolve(e, np.ones(win) / win, mode="same")


def detect_r_peaks(x: np.ndarray, fs: float, method: str = "energy") -> np.ndarray:
    """Return fiducial sample indices (peak of multi-lead QRS slope energy, refined)."""
    if method == "neurokit":
        import neurokit2 as nk  # optional dependency
        lead = int(np.argmax(np.ptp(bandpass(x, fs, 5, 25), axis=0)))
        _, info = nk.ecg_peaks(x[:, lead], sampling_rate=int(fs), method="neurokit")
        return np.asarray(info["ECG_R_Peaks"], dtype=int)
    e = qrs_energy(x, fs)
    cand, _ = sps.find_peaks(e, distance=int(0.25 * fs))
    if len(cand) == 0:
        return cand
    # threshold relative to the median of the k largest candidates (k = beats expected at 40/min),
    # robust to a few artefact spikes
    k = max(3, int(len(x) / fs * 40 / 60))
    top = np.sort(e[cand])[::-1][:k]
    peaks = cand[e[cand] >= 0.3 * np.median(top)]
    # refine to the maximum of the spatial magnitude of the band-passed signal (+-60 ms)
    bp = bandpass(x, fs, 1.0, 40.0)
    mag = np.sqrt(np.sum(bp ** 2, axis=1))
    w = int(0.06 * fs)
    refined = []
    for p in peaks:
        lo, hi_ = max(0, p - w), min(len(mag), p + w)
        refined.append(lo + int(np.argmax(mag[lo:hi_])))
    return np.unique(np.asarray(refined, dtype=int))


def median_beat(x: np.ndarray, fs: float, r_peaks: np.ndarray, pre_ms: float = 400.0,
                post_ms: float = 700.0, min_corr: float = 0.90) -> MedianBeat:
    """Median beat from aligned dominant beats (premature / poorly correlated beats excluded)."""
    pre, post = int(pre_ms * fs / 1000), int(post_ms * fs / 1000)
    r_peaks = np.asarray(r_peaks, dtype=int)
    notes = []
    rr = np.diff(r_peaks) / fs * 1000.0
    rr_med = float(np.median(rr)) if len(rr) else None
    rr_irr = None
    if len(rr) >= 3:
        rr_irr = bool(np.std(rr) / np.mean(rr) > 0.12)
    keep = []
    for i, r in enumerate(r_peaks):
        if r - pre < 0 or r + post > len(x):
            continue
        if rr_med and i > 0 and rr[i - 1] < 0.8 * rr_med and not rr_irr:
            continue                                # premature beat
        keep.append(r)
    if not keep:
        raise ValueError("no complete beats available for a median beat")
    stack = np.stack([x[r - pre:r + post] for r in keep])   # (n_beats, n_samples, n_leads)
    # fine alignment (+-10 ms) by cross-correlation with the first-pass median around the QRS
    tmpl = np.median(stack, axis=0)
    w = int(0.1 * fs)
    s = int(0.01 * fs)
    seg_t = tmpl[pre - w:pre + w]
    aligned = []
    for r in keep:
        best, best_k = -np.inf, 0
        for k in range(-s, s + 1):
            if r + k - pre < 0 or r + k + post > len(x):
                continue
            seg = x[r + k - w:r + k + w]
            c = float(np.sum(seg * seg_t))
            if c > best:
                best, best_k = c, k
        aligned.append(r + best_k)
    stack = np.stack([x[r - pre:r + post] for r in aligned])
    tmpl = np.median(stack, axis=0)
    corr = []
    for b in stack:
        a, t = b[pre - w:pre + w].ravel(), tmpl[pre - w:pre + w].ravel()
        corr.append(np.corrcoef(a, t)[0, 1])
    corr = np.asarray(corr)
    good = corr >= min_corr
    if good.sum() >= max(3, len(stack) // 2):
        stack = stack[good]
    else:
        notes.append("many beats poorly correlated with the template (ectopy/noise)")
    beat = np.median(stack, axis=0)
    return MedianBeat(beat=beat, r_index=pre, fs=fs, rr_ms=rr_med, rr_irregular=rr_irr,
                      n_beats=int(len(stack)), n_rejected=int(len(r_peaks) - len(stack)), notes=notes)
