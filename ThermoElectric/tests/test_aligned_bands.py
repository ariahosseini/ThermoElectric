"""Poisson's equation around an inclusion, and scattering by the bent bands."""
import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.scattering import ellipsoid
from ThermoElectric.scattering.inclusions import sphere_cross_section

SI, SIC = te.silicon(), te.silicon_carbide()
ALONG, ACROSS = ellipsoid.scaled_axes(SI.band)


def flat(value):
    return lambda s: np.full_like(np.asarray(s, dtype=float), value)


# ---------------------------------------------------------------- Poisson's equation
def test_same_material_has_flat_bands():
    b = te.align_sphere(4e-9, 0.0, SI, SI, 500, 1e26, inclusion_doping=1e26)
    np.testing.assert_allclose(b.band_edge, 0, atol=1e-6)
    np.testing.assert_allclose(b.density, 1e26, rtol=1e-5)


@pytest.mark.parametrize("temperature, density", [(300, 1e26), (900, 1e24)])
def test_small_step_against_the_linear_solution(temperature, density):
    """For a small offset d, E_c - d is A sinh(r/L)/r - d inside and B exp(-(r - R)/L')/r outside, L the screening length."""
    r, d = 3e-9, 1e-4
    inclusion = SI.with_(dielectric_constant=6.0)
    b = te.align_sphere(r, d, SI, inclusion, temperature, density, inclusion_doping=density)
    k, k1 = (1 / te.screening_length(SI.band, eps, density, temperature) for eps in (6.0, 11.7))
    # continuity of the potential and of eps times its slope
    m = np.array([[np.sinh(k * r) / r, -1 / r],
                  [6.0 * (k * np.cosh(k * r) / r - np.sinh(k * r) / r ** 2), 11.7 * (k1 / r + 1 / r ** 2)]])
    a, c = np.linalg.solve(m, [d, 0])
    assert b.center == pytest.approx(a * k, abs=1e-3 * d)                      # band edge, so the offset d is included
    assert b.rim == pytest.approx(c / r, abs=1e-3 * d)


def test_large_doped_inclusion_becomes_bulk():
    """Far from the interface the inclusion is neutral, so its band edge follows from its own Fermi level."""
    b = te.align_sphere(30e-9, -0.45, SI, SIC, 500, 2e26, inclusion_doping=1e26)
    assert b.center == pytest.approx(b.fermi_level - te.fermi_level(SIC.band, 1e26, 500), abs=1e-4)


def test_total_charge_is_zero():
    trapped = 2e17
    b = te.align_sphere(4e-9, -0.45, SI, SIC, 500, 2.8e26, interface_carriers=trapped)
    out = ~b.inside
    edges = np.append(b.radius, 2 * b.r[out] - b.radius)                       # rebuild the cell edges from the centers
    for i in range(1, edges.size):
        edges[i] = 2 * b.r[out][i - 1] - edges[i - 1]
    missing = 4 * np.pi / 3 * np.sum((2.8e26 - b.density[out]) * np.diff(edges ** 3))
    assert missing == pytest.approx(b.carriers_inside + trapped * 4 * np.pi * b.radius ** 2, rel=1e-3)


def test_silicon_carbide_in_doped_silicon_is_a_low_barrier():
    """Undoped 8 nm particles: a separate program with parabolic bands gave 0.122, 0.134 and 0.167 eV at the center."""
    silicon = te.silicon(alpha=0)
    for temperature, center in ((300, 0.122), (500, 0.134), (1000, 0.167)):
        b = te.align_sphere(4e-9, -0.45, silicon, SIC, temperature, 2.8e26)
        assert b.center == pytest.approx(center, abs=2e-3)
        assert b.center > 0 > b.at(b.radius, inside=True)                       # barrier in the middle, dip at the edge
    larger = te.align_sphere(20e-9, -0.45, silicon, SIC, 500, 2.8e26)
    assert larger.center > 0.25


def test_trapped_carriers_and_acceptors_raise_the_barrier():
    plain, trapped, acceptors = (te.align_sphere(4e-9, -0.45, SI, SIC, 500, 2.8e26, **k).band_edge.max()
                                 for k in ({}, {"interface_carriers": 3e17}, {"inclusion_doping": -1e26}))
    assert trapped > plain + 0.05
    assert acceptors > plain + 0.05


# ---------------------------------------------------------------- flat layers
def charge(temperature, density, low, high, doping, offset=0.0):
    """Integral of doping - n over the band edge from ``low`` to ``high``: eps / 2e times the change of its squared slope."""
    level = te.fermi_level(SI.band, density, temperature)
    x, w = np.polynomial.legendre.leggauss(40)
    v = low + (high - low) * (x + 1) / 2
    n = np.array([te.carrier_density(SI.band, level - y - offset, temperature) for y in v])
    return (high - low) / 2 * w @ (doping - n)


@pytest.mark.parametrize("temperature, density, thickness, offset", [(500, 3e26, 5e-9, 0.0), (300, 1e26, 8e-9, 0.0),
                                                                     (800, 3e26, 3e-9, 0.15)])
def test_layer_against_the_first_integral(temperature, density, thickness, offset):
    """Multiplied by its slope, Poisson's equation can be integrated once. The thickness then follows from the height."""
    b = te.align_layer(thickness, offset, SI, SI, temperature, density)
    top, where = b.height - offset, (temperature, density)
    outside, inside = charge(*where, 0, b.rim, density), -charge(*where, b.rim, top, 0.0, offset)
    assert outside == pytest.approx(inside, rel=1e-3)                                   # one slope at the interface
    # thickness / 2 = integral of dV / slope; with V = top - s^2 nothing diverges at the top
    x, w = np.polynomial.legendre.leggauss(40)
    s = np.sqrt(top - b.rim) * (x + 1) / 2
    eps = SI.dielectric_constant * te.constants.EPS_0 / te.constants.Q
    slope = np.array([np.sqrt(-2 / eps * charge(*where, top - y ** 2, top, 0.0, offset)) for y in s])
    assert np.sqrt(top - b.rim) * (w @ (2 * s / slope)) == pytest.approx(thickness, rel=2e-3)


@pytest.mark.parametrize("density", [1e25, 3e26])
def test_trapped_carriers_against_the_first_integral(density):
    """The field of half the trapped charge points into each grain. Full depletion would leave out the electrons in ``charge``."""
    b, trapped = te.align_layer(0, 0.0, SI, SI, 500, density, interface_carriers=1e17), 1e17
    full = te.constants.Q * trapped ** 2 / (8 * SI.dielectric_constant * te.constants.EPS_0)
    assert charge(500, density, 0, b.height, density) == pytest.approx(full, rel=1e-3)
    assert b.height > te.trap_barrier(trapped, density, SI.dielectric_constant)


def test_shape_of_a_layer():
    flat_bands = te.align_layer(5e-9, 0.0, SI, SI, 500, 3e26, layer_doping=3e26)
    assert flat_bands.height == pytest.approx(0, abs=1e-6)
    b = te.align_layer(5e-9, 0.15, SI, SI, 500, 3e26)
    assert b.at(0) == pytest.approx(b.height, abs=1e-5)
    np.testing.assert_allclose(b.at([-1e-9, 2.4e-9]), b.at([1e-9, -2.4e-9]))
    assert b.at(2.499e-9) - b.at(2.501e-9) == pytest.approx(0.15, abs=2e-3)
    assert b.width == pytest.approx(5e-9)                                               # cut off by the step at the faces
    rounded = te.align_layer(5e-9, 0.0, SI, SI, 500, 3e26)
    assert rounded.at(rounded.width / 2) == pytest.approx(rounded.height / 2, abs=1e-4)
    wide = te.align_layer(0, 0.0, SI, SI, 500, 1e25, interface_carriers=1e17)
    assert wide.at(wide.width / 2) == pytest.approx(wide.height / 2, abs=1e-4)
    with pytest.raises(ValueError):
        te.align_layer(-1e-9, 0.0, SI, SI, 500, 3e26)


# ---------------------------------------------------------------- scattering by a potential that depends on r
@pytest.mark.parametrize("v", [6.0, -6.0, 60.0])
def test_constant_profile_is_the_step_barrier(v):
    x = np.array([0.3, 1.0, 4.0])
    strength = np.full(x.size, abs(v))
    inner, outer = flat(np.sign(v)), flat(0.0)
    round_valley = ellipsoid.radial_cross_section(x, strength, inner, outer, 1.5)
    np.testing.assert_allclose(round_valley, [sphere_cross_section(k, k * k - v, 1.0) for k in x], rtol=1e-4)
    np.testing.assert_allclose(ellipsoid.profile_cross_sections(x, strength, inner, outer, 1.1, ALONG, ACROSS),
                               ellipsoid.spheroid_cross_sections(x, v, ALONG, ACROSS, steps=100), rtol=5e-3)


def test_weak_profile_equals_born():
    """Golden rule with the Fourier transform of the calculated potential, 4 pi int U sin(qr) r dr / q."""
    s = te.carrier_state(SI, 500, 1e26)
    twin = SI.with_(dielectric_constant=9.0)
    weak = te.AlignedInclusions(4e-9, 0.05, twin, 1e-3, doping=1e26)
    b = weak.bands(s)
    parts = [np.linspace(0, b.radius, 1201), np.linspace(b.radius, 4 * b.radius, 3001)]
    u = [b.at(r, inside) for r, inside in zip(parts, (True, False))]

    def element(q):
        grid = np.linspace(1e6, q.max(), 500)
        f = sum(np.trapezoid(4 * np.pi * v * r * np.sin(grid[:, None] * r) / grid[:, None], r) for r, v in zip(parts, u))
        return np.interp(q, grid, f ** 2)

    e = np.array([0.03, 0.1, 0.3])
    born = weak.number * ellipsoid.born_rates(element, SI.band, e)
    for exact, expected in zip(weak.axis_rates(s), born):
        np.testing.assert_allclose(np.interp(e, s.energy, exact), expected, rtol=0.02)


@pytest.mark.parametrize("energy, offset, along, across", [(0.05, -0.45, 1.246, 1.296), (0.1, 0.2, 1.197, 4.143)])
def test_aligned_silicon_carbide_against_the_integral_equation(energy, offset, along, across):
    """The Lippmann-Schwinger equation on a cubic grid, a separate program, gives these numbers within 1 %."""
    s = te.carrier_state(SI, 500, 2.8e26)
    x = te.AlignedInclusions(4e-9, 0.05, SIC, offset)
    scale = x.number * SI.band.scattering_velocity(energy) * x.radius ** 2
    found = [np.interp(energy, s.energy, y) / scale for y in x.axis_rates(s)]
    np.testing.assert_allclose(found, [along, across], rtol=0.02)


def test_aligned_inclusions_in_a_model():
    model = te.bulk_silicon_model()
    x = te.AlignedInclusions(4e-9, 0.05, SIC, -0.45, valley="sphere")
    s = model.state(500, 2.8e26)
    assert np.all(np.isfinite(x.rate(s))) and np.all(x.rate(s) >= 0)
    assert model.with_(x).solve(500, 2.8e26).conductivity < model.solve(500, 2.8e26).conductivity
    assert np.all(te.AlignedInclusions(4e-9, 0.0, SIC, -0.45, valley="sphere").rate(s) == 0)
