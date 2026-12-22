"""Filtering and lead utilities.

Zero-phase (forward-backward) filtering preserves ST-segment levels; AHA recommends a
low-frequency cut-off <= 0.67 Hz for zero-phase filters (Kligfield P, et al. Recommendations
for the standardization and interpretation of the electrocardiogram: part I. Circulation
2007;115:1306-1324, doi:10.1161/CIRCULATIONAHA.106.180200).
"""
from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
from scipy import signal as sps


def bandpass(x: np.ndarray, fs: float, low: Optional[float], high: Optional[float], order: int = 2) -> np.ndarray:
    """Zero-phase Butterworth filter along axis 0. ``low``/``high`` may be None."""
    nyq = fs / 2.0
    if high is not None and high >= 0.95 * nyq:
        high = None
    if low and high:
        sos = sps.butter(order, [low / nyq, high / nyq], btype="band", output="sos")
    elif low:
        sos = sps.butter(order, low / nyq, btype="high", output="sos")
    elif high:
        sos = sps.butter(order, high / nyq, btype="low", output="sos")
    else:
        return x.copy()
    padlen = min(x.shape[0] - 1, 3 * (2 * len(sos) + 1) * 10)
    return sps.sosfiltfilt(sos, x, axis=0, padlen=padlen)


def notch(x: np.ndarray, fs: float, f0: float = 50.0, q: float = 30.0) -> np.ndarray:
    if f0 >= fs / 2:
        return x.copy()
    b, a = sps.iirnotch(f0, q, fs)
    return sps.filtfilt(b, a, x, axis=0)


def preprocess(x: np.ndarray, fs: float, highpass: Optional[float] = 0.5, lowpass: Optional[float] = 150.0,
               mains_hz: Optional[float] = 50.0) -> np.ndarray:
    """Baseline-wander removal (zero-phase high-pass), mains notch and low-pass.

    ``x`` has shape (n_samples, n_leads) in mV. Defaults keep ST levels intact
    (0.5 Hz zero-phase high-pass is within the AHA 0.67 Hz limit).
    """
    x = np.asarray(x, dtype=float)
    x = x - np.median(x, axis=0, keepdims=True)
    if mains_hz:
        x = notch(x, fs, mains_hz)
    return bandpass(x, fs, highpass, lowpass)


def derive_limb_leads(I: np.ndarray, II: np.ndarray) -> dict[str, np.ndarray]:
    """III, aVR, aVL, aVF from I and II (Einthoven / Goldberger relations)."""
    return {"III": II - I, "aVR": -(I + II) / 2.0, "aVL": I - II / 2.0, "aVF": II - I / 2.0}


def complete_leads(x: np.ndarray, lead_names: Sequence[str]) -> tuple[np.ndarray, list[str]]:
    """Add derived limb leads if only I and II (plus precordials) were recorded."""
    names = list(lead_names)
    if "I" in names and "II" in names:
        derived = derive_limb_leads(x[:, names.index("I")], x[:, names.index("II")])
        extra = [k for k in ("III", "aVR", "aVL", "aVF") if k not in names]
        if extra:
            x = np.column_stack([x] + [derived[k] for k in extra])
            names += extra
    return x, names
