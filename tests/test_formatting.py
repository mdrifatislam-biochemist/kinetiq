"""Tests for number, name and unit formatting (audit issue #6) and figure details."""

import math

import numpy as np

import kinetiq
from kinetiq import models as m
from kinetiq.formatting import format_pm, format_se, format_value, model_label, param_label, pretty_unit


def test_value_rounded_to_precision_of_its_error():
    assert format_pm(184.07, 6.25) == "184.1 ± 6.2"
    assert format_pm(11.2, 0.2401) == "11.20 ± 0.24"
    assert format_pm(20.78, 3.5495) == "20.8 ± 3.5"
    assert format_pm(0.06412, 0.008281) == "0.0641 ± 0.0083"
    assert format_pm(7739.7, 13700) == "7740 ± 14000"  # SE > value: keep 3 significant figures


def test_undetermined_error_is_said_in_words():
    assert format_pm(2.07e9, math.nan) == "2.07e+09 (not determined)"
    assert format_se(math.nan) == "not determined"
    assert format_value(3.14159, math.nan) == "3.142"


def test_names_and_units():
    assert model_label("michaelis_menten") == "Michaelis–Menten"
    assert param_label("Km") == r"$K_\mathrm{m}$"
    assert param_label("Vmax", html=True) == "V<sub>max</sub>"
    assert pretty_unit("uM/min") == "µM/min"
    assert pretty_unit("nmol/min/mg") == "nmol/min/mg"
    assert pretty_unit("umol/min") == "µmol/min"


def test_curve_not_drawn_beyond_highest_concentration():
    S = np.geomspace(0.5, 30, 10)
    res = kinetiq.fit({"substrate": S, "rate": m.michaelis_menten(S, 10, 5)}, "mm")
    fig = kinetiq.plot_fit(res)
    curve = fig.axes[0].lines[0]
    assert curve.get_xdata().max() <= 30
    box = fig.axes[0].texts[0].get_text()
    assert "standard error" in box and "Michaelis–Menten" in fig.axes[0].get_title(loc="left")


def test_poorly_determined_values_keep_significant_figures():
    # Follow-up QA report, issue 2: 464.32 +/- 1274 was shown as "500 +/- 1300" and a
    # positive lower limit of 47.86 as "0".
    from kinetiq.formatting import format_pm, format_value

    assert format_pm(464.32, 1274.14) == "464 ± 1300"
    assert format_value(47.86, 1274.14) == "47.9"
    assert format_value(164.64, 1342.77) == "165"
    # Well-determined values are still rounded to their standard error.
    assert format_pm(184.07, 6.25) == "184.1 ± 6.2"
    assert format_pm(0.047708, 0.01265) == "0.048 ± 0.013"
