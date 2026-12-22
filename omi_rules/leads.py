"""Lead names, anatomical lead groups and lead contiguity.

Contiguity follows the 4th Universal Definition of MI (Thygesen et al., Eur Heart J
2019;40:237-269) and the 2023 ESC ACS guidelines (Byrne et al., Eur Heart J
2023;44:3720-3826): "contiguous leads" are neighbouring leads within one territory -
anterior/precordial V1-V6 (adjacent leads), inferior II/III/aVF, lateral/apical I/aVL,
posterior V7-V9 and right-sided V3R-V6R.
"""
from __future__ import annotations

from itertools import combinations
from typing import Iterable

STANDARD_12: tuple[str, ...] = ("I", "II", "III", "aVR", "aVL", "aVF",
                                "V1", "V2", "V3", "V4", "V5", "V6")
LIMB: tuple[str, ...] = STANDARD_12[:6]
PRECORDIAL: tuple[str, ...] = STANDARD_12[6:]
POSTERIOR: tuple[str, ...] = ("V7", "V8", "V9")
RIGHT_SIDED: tuple[str, ...] = ("V3R", "V4R", "V5R", "V6R")
ALL_LEADS: tuple[str, ...] = STANDARD_12 + POSTERIOR + RIGHT_SIDED

#: Cabrera (orderly) sequence of the frontal-plane leads (with aVR inverted).
CABRERA: tuple[str, ...] = ("aVL", "I", "-aVR", "II", "aVF", "III")

LEAD_GROUPS: dict[str, tuple[str, ...]] = {
    "inferior": ("II", "III", "aVF"),
    "high_lateral": ("I", "aVL"),
    "low_lateral": ("V5", "V6"),
    "lateral": ("I", "aVL", "V5", "V6"),
    "septal": ("V1", "V2"),
    "anterior": ("V3", "V4"),
    "anteroseptal": ("V1", "V2", "V3", "V4"),
    "precordial": PRECORDIAL,
    "posterior": POSTERIOR,
    "right_ventricular": RIGHT_SIDED,
}

# Ordered sequences in which neighbours are contiguous.
_PRECORDIAL_SEQUENCE = ("V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9")
_RIGHT_SEQUENCE = ("V3R", "V4R", "V5R", "V6R")
# Territories in which any two leads are contiguous.
_TERRITORY_SETS = (
    frozenset({"II", "III", "aVF"}),
    frozenset({"I", "aVL"}),
    frozenset({"V7", "V8", "V9"}),
)

_ALIASES = {name.upper(): name for name in ALL_LEADS}
_ALIASES.update({"-AVR": "-aVR", "AVR": "aVR", "AVL": "aVL", "AVF": "aVF",
                 "LEAD I": "I", "LEAD II": "II", "LEAD III": "III",
                 "D1": "I", "D2": "II", "D3": "III", "DI": "I", "DII": "II", "DIII": "III"})


def normalize_lead_name(name: str) -> str:
    """Map common spellings ("AVR", "avr", "Lead II", "v1", "V4r") to canonical names."""
    key = str(name).strip().upper().replace("_", "").replace(" ", " ")
    if key in _ALIASES:
        return _ALIASES[key]
    key2 = key.replace("LEAD", "").strip()
    if key2 in _ALIASES:
        return _ALIASES[key2]
    raise ValueError(f"Unknown ECG lead name: {name!r}")


def contiguous(a: str, b: str) -> bool:
    """True if two leads are anatomically contiguous (ESC / 4th UDMI convention)."""
    if a == b:
        return False
    for seq in (_PRECORDIAL_SEQUENCE, _RIGHT_SEQUENCE):
        if a in seq and b in seq and abs(seq.index(a) - seq.index(b)) == 1:
            return True
    return any(a in s and b in s for s in _TERRITORY_SETS)


def contiguous_pairs(leads: Iterable[str]) -> list[tuple[str, str]]:
    """All contiguous pairs among ``leads``."""
    ls = list(dict.fromkeys(leads))
    return [(a, b) for a, b in combinations(ls, 2) if contiguous(a, b)]


def has_contiguous_pair(leads: Iterable[str]) -> bool:
    return bool(contiguous_pairs(leads))


def leads_in_contiguous_pairs(leads: Iterable[str]) -> list[str]:
    """Subset of ``leads`` that belong to at least one contiguous pair (order preserved)."""
    ls = list(dict.fromkeys(leads))
    keep = {x for pair in contiguous_pairs(ls) for x in pair}
    return [x for x in ls if x in keep]


def territory_of(lead: str) -> list[str]:
    """Anatomical group names containing ``lead``."""
    return [g for g, members in LEAD_GROUPS.items() if lead in members]
