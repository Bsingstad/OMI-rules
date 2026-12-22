"""Synthetic 12-lead ECG generator (sum-of-Gaussians beat model) for testing the pipeline.

Each lead's beat is built from Gaussian P, Q, R, S, R' waves, an ST offset that starts at the
J point and decays to zero at T end, and an asymmetric Gaussian T wave - in the spirit of
McSharry PE, et al. A dynamical model for generating synthetic electrocardiogram signals.
IEEE Trans Biomed Eng. 2003;50:289-294 (doi:10.1109/TBME.2003.808805).
Leads are generated independently (no Einthoven consistency) - adequate for unit tests.
"""
from __future__ import annotations

from typing import Optional

import numpy as np

from ..leads import STANDARD_12

#: Normal-ish lead specifications (mV / ms). Keys: p, q, r, s, rp, st, t, t_peak (ms after J),
#: t_sl / t_sr (left/right T sigma, ms).
NORMAL_SPECS: dict[str, dict] = {
    "I":   dict(p=0.08, q=-0.05, r=0.8, s=-0.1, st=0.0, t=0.25),
    "II":  dict(p=0.12, q=-0.05, r=1.2, s=-0.15, st=0.0, t=0.30),
    "III": dict(p=0.05, q=-0.03, r=0.5, s=-0.2, st=0.0, t=0.12),
    "aVR": dict(p=-0.1, q=0.0, r=0.1, s=-0.9, st=0.0, t=-0.25),
    "aVL": dict(p=0.03, q=-0.05, r=0.4, s=-0.2, st=0.0, t=0.10),
    "aVF": dict(p=0.08, q=-0.04, r=0.8, s=-0.15, st=0.0, t=0.20),
    "V1":  dict(p=0.05, q=0.0, r=0.25, s=-1.0, st=0.03, t=0.10),
    "V2":  dict(p=0.06, q=0.0, r=0.5, s=-1.5, st=0.08, t=0.50),
    "V3":  dict(p=0.06, q=0.0, r=0.8, s=-1.0, st=0.06, t=0.50),
    "V4":  dict(p=0.06, q=0.0, r=1.4, s=-0.6, st=0.03, t=0.45),
    "V5":  dict(p=0.06, q=-0.08, r=1.6, s=-0.3, st=0.0, t=0.35),
    "V6":  dict(p=0.06, q=-0.06, r=1.2, s=-0.15, st=0.0, t=0.25),
}


def _g(t, mu, sigma):
    return np.exp(-0.5 * ((t - mu) / sigma) ** 2)


def lead_beat(t_ms: np.ndarray, spec: dict, qrs_ms: float = 90.0, qt_ms: float = 380.0,
              pr_ms: float = 160.0) -> np.ndarray:
    """One lead; ``t_ms`` is time relative to QRS onset."""
    s = {"p": 0.0, "q": 0.0, "r": 0.0, "s": 0.0, "rp": 0.0, "st": 0.0, "t": 0.0,
         "t_peak": None, "t_sl": None, "t_sr": None, "j": 0.0, **spec}
    y = s["p"] * _g(t_ms, -pr_ms + 50.0, 22.0)
    y = y + s["q"] * _g(t_ms, 0.12 * qrs_ms, 0.05 * qrs_ms)
    y = y + s["r"] * _g(t_ms, 0.42 * qrs_ms, 0.10 * qrs_ms)
    y = y + s["s"] * _g(t_ms, 0.72 * qrs_ms, 0.08 * qrs_ms)
    if s["rp"]:
        y = y + s["rp"] * _g(t_ms, 0.88 * qrs_ms, 0.06 * qrs_ms)
    if s["j"]:   # terminal notch (J wave)
        y = y + s["j"] * _g(t_ms, 0.97 * qrs_ms, 0.035 * qrs_ms)
    j = qrs_ms
    st_seg = qt_ms - j
    t_peak = s["t_peak"] if s["t_peak"] is not None else 0.62 * st_seg
    sl = s["t_sl"] if s["t_sl"] is not None else 0.30 * t_peak
    sr = s["t_sr"] if s["t_sr"] is not None else (st_seg - t_peak) / 3.0
    # ST offset: on at J, smoothly back to 0 at T end
    on = 1.0 / (1.0 + np.exp(-(t_ms - (j - 3.0)) / 1.5))
    frac = np.clip((t_ms - j) / st_seg, 0.0, 1.0)
    off = 1.0 - (3 * frac ** 2 - 2 * frac ** 3)
    y = y + s["st"] * on * off
    tc = j + t_peak
    sig = np.where(t_ms < tc, sl, sr)
    y = y + s["t"] * np.exp(-0.5 * ((t_ms - tc) / sig) ** 2) * on
    return y


def synth_ecg(specs: Optional[dict[str, dict]] = None, fs: float = 500.0, duration_s: float = 10.0,
              hr_bpm: float = 70.0, qrs_ms: float = 90.0, qt_ms: Optional[float] = None, pr_ms: float = 160.0,
              noise_mv: float = 0.005, wander_mv: float = 0.05, seed: int = 0,
              leads: tuple[str, ...] = STANDARD_12) -> tuple[np.ndarray, list[str]]:
    """Return (signal (n_samples, n_leads) in mV, lead names)."""
    rng = np.random.default_rng(seed)
    specs = {**NORMAL_SPECS, **(specs or {})}
    rr = 60000.0 / hr_bpm
    if qt_ms is None:
        qt_ms = 400.0 * np.sqrt(rr / 1000.0)            # QTc ~ 400 ms
    n = int(duration_s * fs)
    t = np.arange(n) / fs * 1000.0
    onsets = np.arange(300.0, duration_s * 1000 - 200, rr)
    x = np.zeros((n, len(leads)))
    for li, ld in enumerate(leads):
        spec = specs.get(ld, {})
        for o in onsets:
            lo, hi = int(max(0, (o - 400) * fs / 1000)), int(min(n, (o + 800) * fs / 1000))
            x[lo:hi, li] += lead_beat(t[lo:hi] - o, spec, qrs_ms, qt_ms, pr_ms)
    x += noise_mv * rng.standard_normal(x.shape)
    if wander_mv:
        phase = rng.uniform(0, 2 * np.pi, len(leads))
        x += wander_mv * np.sin(2 * np.pi * 0.15 * t[:, None] / 1000.0 + phase)
    return x, list(leads)
