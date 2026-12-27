"""Comparison with measurements, and reproduction of published model curves."""
from pathlib import Path

import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric import published


@pytest.mark.parametrize("density, low, high", [(1e20, 0.9, 1.1), (1e26, 1.0, 1.35), (2.8e26, 1.2, 1.6)])
def test_silicon_mobility_at_room_temperature(density, low, high):
    """Ratio of the model to the fit of measured mobilities, including where the model is known to be high."""
    ratio = te.bulk_silicon_model().solve(300, density).mobility / te.datasets.silicon_mobility_fit(density)
    assert low < ratio < high


def test_seebeck_of_doped_silicon_without_fitting():
    d = te.datasets.si_sic(0)
    t = np.array([350.0, 600.0, 900.0, 1100.0])
    n, s = (np.interp(t, d["temperature"], d[k]) for k in ("density", "seebeck"))
    np.testing.assert_allclose(te.bulk_silicon_model().solve(t, n).seebeck, s, rtol=0.12)


def test_silicon_germanium_against_vining():
    model = te.TransportModel(te.silicon_germanium(0.3), [te.AcousticPhonons(), te.IntervalleyPhonons(),
                                                         te.IonizedImpurities(), te.AlloyDisorder()])
    for density, data in te.datasets.sige_vining().items():
        t, sigma = data["conductivity"]
        np.testing.assert_allclose(model.solve(t, density).conductivity, sigma, rtol=0.22)
        t, s = data["seebeck"]
        np.testing.assert_allclose(model.solve(t, density).seebeck, s, rtol=0.08)


@pytest.fixture(scope="module")
def curves():
    out = {}
    for line in (Path(__file__).parent / "data" / "sic_paper_500K.csv").read_text().splitlines()[3:]:
        name, x, y = line.split(",")
        out.setdefault(name, []).append((10 ** float(x) * 1e6, float(y)))
    return {k: np.array(v).T for k, v in out.items()}


def test_published_silicon_curves(curves):
    model = published.silicon_model()
    get = lambda name: model.solve(500, curves[name][0])
    np.testing.assert_allclose(get("sigma.bulk").conductivity / 1e5, curves["sigma.bulk"][1], rtol=0.03)
    np.testing.assert_allclose(-get("seebeck.bulk").seebeck * 1e6, curves["seebeck.bulk"][1], rtol=0.01)
    np.testing.assert_allclose(get("lorenz.bulk").lorenz * 1e8, curves["lorenz.bulk"][1], rtol=0.01)
    np.testing.assert_allclose(get("fermi_level.bulk").fermi_level, curves["fermi_level.bulk"][1], atol=0.002)


def test_published_nanocomposite_curves(curves):
    model = published.silicon_model(inclusions=True)
    sigma = model.solve(500, curves["sigma.sic5"][0]).scaled(0.95).conductivity
    np.testing.assert_allclose(sigma / 1e5, curves["sigma.sic5"][1], rtol=0.03)
    np.testing.assert_allclose(-model.solve(500, curves["seebeck.sic5"][0]).seebeck * 1e6, curves["seebeck.sic5"][1], rtol=0.01)


def test_readers(tmp_path):
    files = te.datasets.silicon_dft()
    k, bands = te.io.read_eigenval(files["eigenval"])
    assert k.shape == (800, 3) and bands.shape == (800, 8)
    gap = bands[:, 4].min() - bands[:, 3].max()
    assert 0.4 < gap < 0.8                                   # indirect gap of silicon in the PBE functional
    p = tmp_path / "data.csv"
    p.write_text("T,sigma\n500,20\n300,10\n")
    out = te.io.read_measurements(p, {"temperature": 0, "conductivity": 1}, {"conductivity": 1e2}, delimiter=",")
    np.testing.assert_allclose(out["temperature"], [300, 500])
    np.testing.assert_allclose(out["conductivity"], [1000, 2000])
    x = np.linspace(0, 6, 80)
    noisy = np.sin(x) + np.random.default_rng(0).normal(0, 0.05, x.size)
    assert np.abs(te.io.smooth(x, noisy) - np.sin(x)).max() < 0.1


def test_datasets():
    d = te.datasets.si_sic(5, "cooling")
    assert d["temperature"][0] == pytest.approx(320) and np.all(d["density"] > 1e26) and np.all(d["seebeck"] < 0)
    with pytest.raises(ValueError, match="available"):
        te.datasets.si_sic(3)
