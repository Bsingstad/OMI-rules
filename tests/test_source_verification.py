"""Synthetic source-concordance regressions for issues #7, #11, #32 and #33.

Measurement values are artificial, not patient traces. These are tests of the
research implementation, not validation of diagnostic performance.
"""
import pytest

from conftest import lbbb_ecg, rule_finding, rule_status
from omi_rules import Status
from omi_rules.testing import make_ecg

LAD = ("lad_formula_3var", "lad_formula_4var")


def lad_ecg(**changes):
    spec = {"V2": {"r_amp": 0.30, "s_amp": -0.70},
            "V3": {"st_j": 0.20, "st_j60": 0.30},
            "V4": {"r_amp": 0.80}}
    for lead, values in changes.items():
        spec.setdefault(lead, {}).update(values)
    return make_ecg(spec, globals_={"qtc_bazett_ms": 450.0})


@pytest.mark.parametrize("rule", LAD)
@pytest.mark.parametrize("wave", [-0.03, -0.099])
def test_lad_formula_excludes_measured_q_wave_even_if_shallow(rule, wave):
    # Bozbeyoglu 2018, Methods: Q waves in V2-V4 excluded; no depth threshold.
    result = rule_finding(rule, lad_ecg(V2={"q_amp": wave}))
    assert result.status is Status.NOT_APPLICABLE
    assert "Q waves" in result.explanation


@pytest.mark.parametrize("rule", LAD)
@pytest.mark.parametrize("st,expected", [
    (0.5, Status.PRESENT),
    (0.50001, Status.NOT_APPLICABLE),
])
def test_lad_formula_obvious_ste_strict_boundary(rule, st, expected):
    # Both Driver's description and Bozbeyoglu's Methods use >5 mm.
    assert rule_status(rule, lad_ecg(V3={"st_j": st, "st_j60": st})) is expected


@pytest.mark.parametrize("duration,expected", [
    (19.999, Status.ABSENT), (20., Status.ABSENT), (20.001, Status.PRESENT),
])
def test_udmi4_v2_q_duration_strict_boundary(duration, expected):
    # Table 3: >0.02 s in V2-V3, not >=0.02 s.
    ecg = make_ecg({"V2": {"q_amp": -0.08, "q_duration_ms": duration}})
    assert rule_status("pathological_q_waves", ecg) is expected


def test_udmi4_pathological_q_waves_not_applicable_in_lvh():
    ecg = make_ecg({"V2": {"q_amp": -0.10, "q_duration_ms": 25.0}})
    assert rule_status("pathological_q_waves", ecg,
                       conduction_overrides={"lvh": True}) is Status.NOT_APPLICABLE


@pytest.mark.parametrize("r,rprime,duration,expected", [
    (None, 0., 10., Status.NOT_EVALUABLE),
    (0., 0.3, 10., Status.ABSENT),
    (0., 0., 10., Status.PRESENT),
    (0.5, 0., None, Status.NOT_EVALUABLE),
])
def test_udmi4_qs_and_missing_features(r, rprime, duration, expected):
    ecg = make_ecg({"V2": {"q_amp": -0.08, "r_amp": r,
                          "r_prime_amp": rprime, "s_amp": 0., "q_duration_ms": duration}})
    assert rule_status("pathological_q_waves", ecg) is expected


@pytest.mark.parametrize("voltage,st,expected", [
    (0.6, -0.1, Status.PRESENT),
    (0.60001, -0.1, Status.ABSENT),
    (0.6, -0.09999, Status.ABSENT),
    (1.0, 0.1, Status.PRESENT),
])
def test_barcelona_thresholds(voltage, st, expected):
    # Di Marco 2020: any lead; max(R|S) <= 0.6 mV for discordant branch.
    ecg = lbbb_ecg({"aVL": {"r_amp": voltage, "st_j": st}})
    assert rule_status("barcelona_criteria", ecg) is expected


@pytest.mark.parametrize("other,expected", [
    ({"II": {"q_amp": -0.15, "q_duration_ms": 35.0},
      "aVF": {"q_amp": -0.15, "q_duration_ms": None}}, Status.NOT_EVALUABLE),
    ({"II": {"q_amp": -0.15, "q_duration_ms": 35.0},
      "aVL": {"q_amp": -0.15, "q_duration_ms": None}}, Status.ABSENT),
    ({"II": {"q_amp": -0.15, "q_duration_ms": 35.0},
      "aVF": {"q_amp": -0.15, "q_duration_ms": 35.0},
      "V2": {"q_amp": None}}, Status.PRESENT),
])
def test_udmi4_missing_input_is_decisive_only_for_possible_pair(other, expected):
    assert rule_status("pathological_q_waves", make_ecg(other)) is expected


def test_barcelona_excludes_paced_rhythm_even_with_lbbb_override():
    # Explicit contradictory flags must not admit an unvalidated paced rhythm.
    ecg = lbbb_ecg({"V3": {"st_j": -0.15}})
    assert rule_status("barcelona_criteria", ecg,
                       conduction_overrides={"lbbb": True, "ventricular_paced": True}) is Status.NOT_APPLICABLE
