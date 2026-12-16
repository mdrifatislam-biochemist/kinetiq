"""Checks that the rate equations behave as textbook biochemistry says they should."""

import numpy as np
import pytest

from kinetiq import models as m


def test_michaelis_menten_half_vmax_at_km():
    # By definition, the rate is Vmax/2 when [S] = Km.
    assert m.michaelis_menten(5.0, Vmax=10.0, Km=5.0) == pytest.approx(5.0)


def test_michaelis_menten_saturates():
    assert m.michaelis_menten(1e9, Vmax=10.0, Km=5.0) == pytest.approx(10.0, rel=1e-6)
    assert m.michaelis_menten(0.0, Vmax=10.0, Km=5.0) == 0.0


def test_hill_with_n_equal_1_is_michaelis_menten():
    S = np.linspace(0, 100, 50)
    assert np.allclose(m.hill(S, 10, 5, 1.0), m.michaelis_menten(S, 10, 5))


@pytest.mark.parametrize("model", [m.competitive, m.uncompetitive, m.noncompetitive])
def test_inhibition_models_reduce_to_mm_without_inhibitor(model):
    S = np.linspace(0, 100, 50)
    assert np.allclose(model(S, 0.0, 10, 5, 3), m.michaelis_menten(S, 10, 5))


def test_mixed_reduces_to_competitive_and_noncompetitive():
    S, I = np.linspace(0.1, 100, 50), 7.0
    # Kiu -> infinity gives competitive inhibition
    assert np.allclose(m.mixed(S, I, 10, 5, 3, 1e15), m.competitive(S, I, 10, 5, 3))
    # Ki == Kiu gives pure non-competitive inhibition
    assert np.allclose(m.mixed(S, I, 10, 5, 3, 3), m.noncompetitive(S, I, 10, 5, 3))


def test_competitive_inhibitor_raises_apparent_km_only():
    # Competitive inhibition: Vmax unchanged at saturating substrate.
    assert m.competitive(1e9, 50.0, 10, 5, 3) == pytest.approx(10.0, rel=1e-5)
    # Apparent Km = Km * (1 + I/Ki): half-maximal rate is reached there.
    km_app = 5 * (1 + 6 / 3)
    assert m.competitive(km_app, 6.0, 10, 5, 3) == pytest.approx(5.0)


def test_four_parameter_logistic_midpoint_and_plateaus():
    f = m.four_parameter_logistic
    assert f(2.0, bottom=0, top=100, IC50=2.0, hill_slope=1.0) == pytest.approx(50.0)
    assert f(1e-9, 0, 100, 2.0, 1.0) == pytest.approx(100.0, rel=1e-6)
    assert f(1e9, 0, 100, 2.0, 1.0) == pytest.approx(0.0, abs=1e-6)
    assert f(0.0, 0, 100, 2.0, 1.0) == pytest.approx(100.0)  # zero dose = untreated control


def test_get_model_aliases_and_errors():
    assert m.get_model("MM").name == "michaelis_menten"
    assert m.get_model("IC50").name == "dose_response"
    with pytest.raises(KeyError, match="Available models"):
        m.get_model("not_a_model")


def test_every_model_has_consistent_metadata():
    for model in m.MODELS.values():
        k = len(model.params)
        assert len(model.lower) == k and len(model.upper) == k, model.name
        assert set(model.units_like) <= set(model.params), model.name
def test_noncompetitive_halves_vmax_when_inhibitor_equals_ki():
    # Pure non-competitive inhibition: at [I] = Ki, apparent Vmax = Vmax / 2.
    # At saturating substrate the rate approaches the apparent Vmax.
    v = m.noncompetitive(1e9, 3.0, 10.0, 5.0, 3.0)  # S, I, Vmax, Km, Ki
    assert v == pytest.approx(5.0, rel=1e-6)
