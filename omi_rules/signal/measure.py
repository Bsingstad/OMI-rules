"""Per-lead and global measurements on the representative beat -> ``ECGMeasurements``."""
from __future__ import annotations

import math
from typing import Optional, Sequence

import numpy as np
from scipy import signal as sps
from scipy.integrate import trapezoid

from ..conduction import qrs_axis_from_leads
from ..leads import normalize_lead_name
from ..models import ECGMeasurements, GlobalMeasurement, LeadMeasurement, TMorphology
from .beats import MedianBeat, detect_r_peaks, median_beat
from .delineate import Fiducials, delineate
from .preprocess import complete_leads, preprocess

DEFAULTS = {
    "lobe_min_mv": 0.03,      # smallest QRS deflection treated as a wave
    "lobe_hyst_mv": 0.01,
    "notch_prom_mv": 0.05,    # QRS / J-point notch prominence
    "t_flat_mv": 0.05,
    "t_biphasic_minor_frac": 0.15,
    "u_min_mv": 0.02,
}


def _lobes(seg: np.ndarray, min_amp: float, hyst: float) -> list[dict]:
    lobes, cur, start = [], 0, 0
    for i, v in enumerate(seg):
        s = 1 if v > hyst else (-1 if v < -hyst else 0)
        if s == 0:
            continue
        if cur == 0:
            cur, start = s, i
        elif s != cur:
            lobes.append((cur, start, i))
            cur, start = s, i
    if cur:
        lobes.append((cur, start, len(seg)))
    out = []
    for sgn, a, b in lobes:
        part = seg[a:b]
        idx = a + (int(np.argmax(part)) if sgn > 0 else int(np.argmin(part)))
        if abs(seg[idx]) >= min_amp:
            out.append({"sign": sgn, "start": a, "end": b, "peak": idx, "amp": float(seg[idx])})
    merged: list[dict] = []
    for lb in out:
        if merged and merged[-1]["sign"] == lb["sign"]:
            m = merged[-1]
            if abs(lb["amp"]) > abs(m["amp"]):
                m["peak"], m["amp"] = lb["peak"], lb["amp"]
            m["end"] = lb["end"]
        else:
            merged.append(dict(lb))
    return merged


def _qrs_waves(seg: np.ndarray, fs: float, p: dict) -> dict:
    lobes = _lobes(seg, p["lobe_min_mv"], p["lobe_hyst_mv"])
    ms = 1000.0 / fs
    res = dict(q_amp=0.0, r_amp=0.0, s_amp=0.0, r_prime_amp=0.0, s_prime_amp=0.0, q_duration_ms=0.0,
               s_duration_ms=0.0, r_peak_time_ms=None, qrs_notched=False)
    if not lobes:
        return res
    i = 0
    if lobes[0]["sign"] < 0:
        res["q_amp"] = lobes[0]["amp"]
        res["q_duration_ms"] = lobes[0]["end"] * ms
        i = 1
    pos = [lb for lb in lobes[i:] if lb["sign"] > 0]
    neg = [lb for lb in lobes[i:] if lb["sign"] < 0]
    if pos:
        res["r_amp"] = pos[0]["amp"]
        res["r_peak_time_ms"] = pos[-1]["peak"] * ms
        if len(pos) > 1:
            res["r_prime_amp"] = max(lb["amp"] for lb in pos[1:])
    if neg:
        s = neg[0]
        res["s_amp"] = s["amp"]
        res["s_duration_ms"] = (s["end"] - s["start"]) * ms
        if len(neg) > 1:
            res["s_prime_amp"] = min(lb["amp"] for lb in neg[1:])
    for lb in lobes:   # notching within a lobe
        part = seg[lb["start"]:lb["end"]] * lb["sign"]
        if len(part) > 4:
            pk, _ = sps.find_peaks(part, prominence=p["notch_prom_mv"])
            if len(pk) >= 2:
                res["qrs_notched"] = True
    return res


def _j_notch(x: np.ndarray, fid: Fiducials, r_peak: Optional[int], fs: float, p: dict) -> tuple[bool, float]:
    """Terminal QRS notch (J wave): a local maximum in the last ~40% of the QRS after the R peak."""
    dur = fid.qrs_off - fid.qrs_on
    lo = max(fid.qrs_on + int(0.6 * dur), (r_peak or fid.qrs_on) + int(0.01 * fs))
    hi = min(len(x) - 1, fid.qrs_off + int(0.01 * fs))
    if hi - lo < 4:
        return False, 0.0
    seg = x[lo:hi + 1]
    pk, props = sps.find_peaks(seg, prominence=p["notch_prom_mv"])
    pk = [k for k in pk if seg[k] >= 0.05]
    if not pk:
        return False, 0.0
    k = max(pk, key=lambda j: seg[j])
    return True, float(seg[k])


def _t_wave(x: np.ndarray, j: int, t_end: int, fs: float, p: dict) -> dict:
    ms = 1000.0 / fs
    out: dict = {}
    if t_end - j < int(0.08 * fs):
        return out
    w_lo = j + int(0.04 * fs)
    win = x[w_lo:t_end + 1]
    pos_i, neg_i = int(np.argmax(win)), int(np.argmin(win))
    pos, neg = max(0.0, float(win[pos_i])), min(0.0, float(win[neg_i]))
    out["t_pos_amp"], out["t_neg_amp"] = pos, neg
    major, minor = max(pos, -neg), min(pos, -neg)
    if major < p["t_flat_mv"]:
        morph = TMorphology.FLAT
    elif minor >= p["t_flat_mv"] and minor >= p["t_biphasic_minor_frac"] * major:
        morph = TMorphology.BIPHASIC_POS_NEG if pos_i < neg_i else TMorphology.BIPHASIC_NEG_POS
    else:
        morph = TMorphology.UPRIGHT if pos >= -neg else TMorphology.INVERTED
    out["t_morphology"] = morph
    dom_i = w_lo + (pos_i if pos >= -neg else neg_i)
    amp = x[dom_i]
    out["t_peak_time_ms"] = (dom_i - j) * ms
    out["t_peak_to_end_ms"] = (t_end - dom_i) * ms
    out["t_asc_desc_ratio"] = (dom_i - j) / max(1, t_end - dom_i)
    out["t_area"] = float(trapezoid(x[j:t_end + 1], dx=ms))
    half = 0.5 * amp
    a = dom_i
    while a > j and (x[a] - half) * np.sign(amp) > 0:
        a -= 1
    b = dom_i
    while b < t_end and (x[b] - half) * np.sign(amp) > 0:
        b += 1
    out["t_fwhm_ms"] = (b - a) * ms
    if amp > 0:
        out["t_pre_peak_dip"] = min(0.0, float(np.min(x[j:dom_i + 1]) - x[j]))
        out["t_post_peak_dip"] = min(0.0, float(np.min(x[dom_i:t_end + 1]) - x[t_end]))
    return out


def measure_beat(beat: np.ndarray, fs: float, lead_names: Sequence[str], fid: Optional[Fiducials] = None,
                 rr_ms: Optional[float] = None, rr_irregular: Optional[bool] = None, n_beats: Optional[int] = None,
                 record_id: str = "", **params) -> ECGMeasurements:
    """Measure a representative beat (n_samples, n_leads; mV)."""
    p = {**DEFAULTS, **params}
    names = [normalize_lead_name(n) for n in lead_names]
    beat, names = complete_leads(np.asarray(beat, float), names)
    if fid is None:
        fid = delineate(beat, fs, None, rr_ms, lead_ii=names.index("II") if "II" in names else None)
    ms = 1000.0 / fs
    base = beat[fid.base_lo:fid.base_hi].mean(axis=0)
    x_all = beat - base
    leads: dict[str, LeadMeasurement] = {}
    for li, name in enumerate(names):
        x = x_all[:, li]
        seg = x[fid.qrs_on:fid.qrs_off + 1]
        w = _qrs_waves(seg, fs, p)
        r_peak = None
        if w["r_peak_time_ms"] is not None:
            r_peak = fid.qrs_on + int(round(w["r_peak_time_ms"] / ms))

        def st(off_ms: float) -> Optional[float]:
            i = fid.qrs_off + int(round(off_ms / ms))
            if i + 2 >= len(x):
                return None
            return float(np.mean(x[max(0, i - 2):i + 3]))

        jw, jamp = _j_notch(x, fid, r_peak, fs, p)
        lm = LeadMeasurement(lead=name, **{k: v for k, v in w.items()},
                             qrs_area=float(trapezoid(seg, dx=ms)),
                             st_j=st(0), st_j20=st(20), st_j40=st(40), st_j60=st(60), st_j80=st(80),
                             j_wave=jw, j_wave_amp=jamp)
        for k, v in _t_wave(x, fid.qrs_off, fid.t_end, fs, p).items():
            setattr(lm, k, v)
        if fid.tp_lo is not None:
            tp = float(np.mean(x[fid.tp_lo:fid.tp_hi + 1]))
            lm.pr_deviation = 0.0 - tp
            u_hi = min(fid.tp_hi, fid.t_end + int(0.25 * fs))
            u_lo = fid.t_end + int(0.04 * fs)
            if u_hi - u_lo > int(0.04 * fs):
                useg = x[u_lo:u_hi] - tp
                k = int(np.argmax(np.abs(useg)))
                lm.u_amp = float(useg[k]) if abs(useg[k]) >= p["u_min_mv"] else 0.0
        leads[name] = lm
    qrs_ms = (fid.qrs_off - fid.qrs_on) * ms
    qt_ms = (fid.t_end - fid.qrs_on) * ms
    g = GlobalMeasurement(qrs_ms=qrs_ms, qt_ms=qt_ms, rr_ms=rr_ms, rr_irregular=rr_irregular, n_beats=n_beats,
                          heart_rate_bpm=60000.0 / rr_ms if rr_ms else None,
                          p_wave_present=fid.p_peak is not None,
                          pr_ms=(fid.qrs_on - fid.p_on) * ms if fid.p_on is not None else None)
    if rr_ms:
        g.qtc_bazett_ms = qt_ms / math.sqrt(rr_ms / 1000.0)
        g.qtc_fridericia_ms = qt_ms / (rr_ms / 1000.0) ** (1 / 3)
    ecg = ECGMeasurements(leads=leads, globals=g, record_id=record_id, quality_notes=list(fid.notes))
    ecg.globals.qrs_axis_deg = qrs_axis_from_leads(ecg)
    return ecg


def measure_ecg(signal: np.ndarray, fs: float, lead_names: Sequence[str], record_id: str = "",
                filter_signal: bool = True, mains_hz: Optional[float] = 50.0,
                r_peak_method: str = "energy", **params) -> ECGMeasurements:
    """Full pipeline: filtering -> QRS detection -> median beat -> delineation -> measurements.

    ``signal``: (n_samples, n_leads) array in mV (a 10-s resting 12-lead ECG).
    """
    x = np.asarray(signal, float)
    if x.ndim != 2:
        raise ValueError("signal must have shape (n_samples, n_leads)")
    if x.shape[0] < x.shape[1]:
        x = x.T
    names = [normalize_lead_name(n) for n in lead_names]
    x, names = complete_leads(x, names)
    xf = preprocess(x, fs, mains_hz=mains_hz) if filter_signal else x
    peaks = detect_r_peaks(xf, fs, method=r_peak_method)
    if len(peaks) < 2:
        raise ValueError("fewer than 2 QRS complexes detected")
    mb: MedianBeat = median_beat(xf, fs, peaks)
    beat, names, dropped = drop_bad_leads(mb.beat, names)
    fid = delineate(beat, fs, mb.r_index, mb.rr_ms, lead_ii=names.index("II") if "II" in names else None)
    ecg = measure_beat(beat, fs, names, fid=fid, rr_ms=mb.rr_ms, rr_irregular=mb.rr_irregular,
                       n_beats=mb.n_beats, record_id=record_id, **params)
    ecg.quality_notes.extend(mb.notes)
    if dropped:
        ecg.quality_notes.append("leads dropped for implausible median-beat amplitude: " + ", ".join(dropped))
    return ecg


def drop_bad_leads(beat: np.ndarray, names: list[str], max_ptp_mv: float = 8.0,
                   min_ptp_mv: float = 0.02) -> tuple[np.ndarray, list[str], list[str]]:
    """Remove leads whose median beat is implausible (artefact/saturation or flat line)."""
    ptp = np.ptp(beat, axis=0)
    keep = [i for i, v in enumerate(ptp) if min_ptp_mv <= v <= max_ptp_mv]
    dropped = [names[i] for i in range(len(names)) if i not in keep]
    return beat[:, keep], [names[i] for i in keep], dropped
