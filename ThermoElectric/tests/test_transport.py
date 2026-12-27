import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import K_B, LORENZ_DEGENERATE, LORENZ_NONDEGENERATE_ACOUSTIC, M_E, Q

PARABOLIC = te.Material("test", te.EllipsoidalBand(0.3, 0.3, 1), 12.0, mass_density=5000.0, sound_velocity=5000.0,
                        acoustic_deformation_potential=10.0)


def test_drude_conductivity():
    r = te.TransportModel(te.silicon(alpha=0), te.ConstantLifetime(1e-14)).solve([300, 900], [1e24, 1e27])
    mass = te.silicon().band.conductivity_mass * M_E
    np.testing.assert_allclose(r.conductivity, np.array([1e24, 1e27]) * Q ** 2 * 1e-14 / mass, rtol=1e-6)


def test_nondegenerate_acoustic_limits():
    r = te.TransportModel(PARABOLIC, te.AcousticPhonons()).solve(400.0, 1e20)
    assert r.lorenz == pytest.approx(LORENZ_NONDEGENERATE_ACOUSTIC, rel=1e-4)
    assert r.mean_energy == pytest.approx(2 * K_B * 400, rel=1e-4)
    assert r.seebeck == pytest.approx(-(2 * K_B * 400 - r.fermi_level) / 400, rel=1e-6)


def test_metallic_limits():
    r = te.TransportModel(PARABOLIC, te.ConstantLifetime(1e-14)).solve(20.0, 1e27)
    assert r.lorenz == pytest.approx(LORENZ_DEGENERATE, rel=1e-3)
    mott = -np.pi ** 2 / 3 * K_B ** 2 * 20 * 1.5 / r.fermi_level
    assert r.seebeck == pytest.approx(mott, rel=2e-3)


def test_carrier_sign_and_shapes():
    holes = te.TransportModel(PARABOLIC.with_(carrier="p"), te.AcousticPhonons())
    t, n = np.array([300.0, 500.0, 700.0]), np.array([1e24, 1e25])
    r = holes.solve(t[:, None], n)
    assert r.conductivity.shape == (3, 2)
    assert np.all(r.seebeck > 0)
    assert r.seebeck[1, 1] == pytest.approx(holes.solve(500.0, 1e25).seebeck)
    np.testing.assert_allclose(r.zt(2.0), r.power_factor * t[:, None] / (r.thermal_conductivity + 2.0))


def test_save(tmp_path):
    te.TransportModel(PARABOLIC, te.AcousticPhonons()).solve([300, 400], 1e25).save(tmp_path / "out.csv")
    lines = (tmp_path / "out.csv").read_text().splitlines()
    assert lines[0].startswith("T_K,n_m^-3") and len(lines) == 3


def test_equal_bands_combine_to_twice_the_conductivity_and_opposite_bands_give_bipolar_heat():
    n = te.TransportModel(PARABOLIC, te.AcousticPhonons()).solve(600.0, 1e24)
    p = te.TransportModel(PARABOLIC.with_(carrier="p"), te.AcousticPhonons()).solve(600.0, 1e24)
    same, both = te.combine_bands(n, n), te.combine_bands(n, p)
    assert same["conductivity"] == pytest.approx(2 * n.conductivity)
    assert same["bipolar_thermal_conductivity"] == pytest.approx(0, abs=1e-12)
    assert both["seebeck"] == pytest.approx(0, abs=1e-12)
    expected = 600 * n.conductivity * p.conductivity / (n.conductivity + p.conductivity) * (n.seebeck - p.seebeck) ** 2
    assert both["bipolar_thermal_conductivity"] == pytest.approx(expected)


def test_ideal_filtering_limits_and_direct_integration():
    model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IonizedImpurities()])
    bulk = model.solve(500.0, 3e26)
    f = te.ideal_filtering(model, 500.0, 3e26, [0.0, 0.2])
    assert f["conductivity"][0] == pytest.approx(bulk.conductivity, rel=1e-5)
    assert f["seebeck"][0] == pytest.approx(bulk.seebeck, rel=1e-5)
    s = model.state(500.0, 3e26)
    e = np.linspace(0.2, s.energy[-1], 40001)
    sigma, seebeck, *_ = te.coefficients(e, np.interp(e, s.energy, model.kernel(s)), s.fermi_level, 500.0)
    assert f["conductivity"][1] == pytest.approx(sigma, rel=1e-4)
    assert f["seebeck"][1] == pytest.approx(seebeck, rel=1e-4)


def test_best_threshold_obeys_the_optimum_condition():
    """At the best cut-off U = E_F + e T |S(U)| / 2 (arXiv:2110.13375, Eq. 19)."""
    model = te.TransportModel(PARABOLIC, te.AcousticPhonons())
    u, pf = te.best_threshold(model, 500.0, 1e27)
    s = te.ideal_filtering(model, 500.0, 1e27, u)["seebeck"]
    mu = float(model.solve(500.0, 1e27).fermi_level)
    assert u == pytest.approx(mu + 500 * abs(s) / 2, abs=4e-3)
    assert pf > model.solve(500.0, 1e27).power_factor


def test_strong_phenomenological_filter_tends_to_the_ideal_one():
    model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IonizedImpurities()])
    r = model.with_(te.PhenomenologicalFilter(0.15, 1e-20)).solve(500.0, 3e26)
    f = te.ideal_filtering(model, 500.0, 3e26, 0.15)
    assert r.conductivity == pytest.approx(f["conductivity"], rel=1e-2)
    assert r.seebeck == pytest.approx(f["seebeck"], rel=1e-2)


def test_effective_medium():
    em = te.effective_medium
    assert em.cylinders_across(0.25) == pytest.approx(0.6)
    assert em.spheres(0.3) == pytest.approx(em.maxwell(0.3, 0.0))
    assert em.maxwell(0.3, 1.0) == pytest.approx(1.0)
    p = np.linspace(0.01, 0.6, 5)
    assert np.all(em.cylinders_across(p) < em.spheres(p)) and np.all(em.spheres(p) < em.along_pores(p))


def test_fit_recovers_a_known_parameter():
    build = lambda factor: te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IonizedImpurities(empirical_factor=factor)])
    t, n = np.array([300.0, 600.0, 900.0]), np.full(3, 1e26)
    fit = te.fit_conductivity(build, 1.0, t, n, build(2.5).solve(t, n).conductivity)
    assert fit.parameters[0] == pytest.approx(2.5, rel=1e-3)
    assert fit.rms_relative_error < 1e-4


def test_errors_are_clear():
    with pytest.raises(ValueError, match="alloy_potential"):
        te.TransportModel(te.silicon(), te.AlloyDisorder()).solve(300, 1e25)
    with pytest.raises(ValueError, match="positive"):
        te.bulk_silicon_model().solve(300, -1e25)
    with pytest.raises(ValueError):
        te.TransportModel(te.silicon(), [])
