"""Loaders for WFDB records, device median beats and the Chongqing OMI cohort layout.

Chongqing layout (as provided to the research group):
    <root>/ECG_row_data/row_data/NNNNN.hea|.dat   10 s, 500 Hz, 12 leads, mV (WFDB)
    <root>/ECG_median_data/med_data/NNNNN.med     1 s median beat, 500 Hz, int16 (uV), 12 leads
                                                  interleaved (sample-major), standard lead order
    <root>/CSV/CSV/train.csv                      labels (OMI, STEMI, NSTEMI, culprit segments, Paced ...)
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Iterator, Optional

import numpy as np

from .leads import STANDARD_12, normalize_lead_name
from .models import ClinicalContext, Sex

CULPRIT_COLUMNS = ("LM", "PLAD", "MLAD", "DLAD", "DB", "PLCX", "MLCX", "DLCX", "OM", "PRCA", "MRCA", "DRCA")


def load_wfdb(path_without_ext: str) -> tuple[np.ndarray, float, list[str]]:
    """Read a WFDB record -> (signal (n, leads) in mV, fs, lead names). Requires ``wfdb``."""
    import wfdb  # optional dependency
    rec = wfdb.rdrecord(path_without_ext)
    sig = rec.p_signal.astype(float)
    units = [u.lower() for u in (rec.units or ["mv"] * sig.shape[1])]
    for i, u in enumerate(units):
        if u in ("uv", "µv"):
            sig[:, i] /= 1000.0
    names = [normalize_lead_name(n) for n in rec.sig_name]
    return sig, float(rec.fs), names


def load_med(path: str, n_leads: int = 12, scale_mv: float = 0.001,
             lead_names: tuple[str, ...] = STANDARD_12) -> tuple[np.ndarray, float, list[str]]:
    """Read a Chongqing ``.med`` median beat (int16, sample-major, uV) -> (beat, 500.0, names)."""
    raw = np.fromfile(path, dtype="<i2")
    if raw.size % n_leads:
        raise ValueError(f"{path}: size not divisible by {n_leads}")
    return raw.reshape(-1, n_leads).astype(float) * scale_mv, 500.0, list(lead_names)


@dataclass
class ChongqingRecord:
    record_id: str
    row: dict

    @property
    def omi(self) -> bool:
        return bool(int(self.row.get("OMI", 0)))

    @property
    def culprits(self) -> list[str]:
        return [c for c in CULPRIT_COLUMNS if int(self.row.get(c, 0) or 0)]

    def clinical_context(self, male_code: int = 1) -> ClinicalContext:
        """Clinical context from label columns. ``gender`` coding assumed 1 = male (verify)."""
        g = self.row.get("gender")
        sex = None if g is None or g != g else (Sex.MALE if int(g) == male_code else Sex.FEMALE)
        age = self.row.get("age")
        overrides = {"ventricular_paced": True} if int(self.row.get("Paced", 0) or 0) else {}
        return ClinicalContext(sex=sex, age=None if age is None or age != age else float(age),
                               conduction_overrides=overrides)


class ChongqingDataset:
    def __init__(self, root: str, split: str = "train"):
        import pandas as pd
        self.root = root
        self.df = pd.read_csv(os.path.join(root, "CSV", "CSV", f"{split}.csv"))
        self.raw_dir = os.path.join(root, "ECG_row_data", "row_data")
        self.med_dir = os.path.join(root, "ECG_median_data", "med_data")

    def __len__(self) -> int:
        return len(self.df)

    def records(self) -> Iterator[ChongqingRecord]:
        for row in self.df.to_dict("records"):
            rid = os.path.splitext(str(row["ecg_row_record"]))[0]
            yield ChongqingRecord(record_id=rid, row=row)

    def load_raw(self, rec: ChongqingRecord) -> tuple[np.ndarray, float, list[str]]:
        return load_wfdb(os.path.join(self.raw_dir, rec.record_id))

    def load_median(self, rec: ChongqingRecord) -> Optional[tuple[np.ndarray, float, list[str]]]:
        med = os.path.splitext(str(rec.row.get("ecg_med_record", rec.record_id)))[0]
        path = os.path.join(self.med_dir, med + ".med")
        return load_med(path) if os.path.exists(path) else None
