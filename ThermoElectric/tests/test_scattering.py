"""Every rate against an analytic limit or an independent calculation."""
import warnings

import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import EPS_0, HBAR, HBAR_J, K_B, M_E, Q
from ThermoElectric.scattering import ellipsoid
from ThermoElectric.scattering.boundaries import golden_rule
from ThermoElectric.scattering.impurities import phase_shifts
from ThermoElectric.scattering.inclusions import cylinder_cross_section, sphere_cross_section

SI = te.silicon()
PARABOLIC = te.silicon(alpha=0)


def at(state, values, energy):
    return np.interp(energy, state.energy, values)


# ---------------------------------------------------------------- impurities
@pytest.mark.parametrize("density", [1e24, 1e26])
def test_born_thomas_fermi_equals_brooks_herring(density):
    s = te.carrier_state(SI, 300, density)
    e = np.array([0.01, 0.05, 0.2])
    length = te.screening_length(SI.band, 11.7, density, 300)
    rate = te.IonizedImpurities("thomas-fermi", "born").rate(s)
    np.testing.assert_allclose(at(s, rate, e), te.brooks_herring_rate(SI.band, e, density, length, 11.7), rtol=2e-3)


def test_brooks_herring_tends_to_the_strongly_screened_limit():
    e = np.array([0.01, 0.1])
    ratio = te.brooks_herring_rate(SI.band, e, 1e26, 1e-12, 11.7) / te.strongly_screened_rate(SI.band, e, 1e26, 1e-12, 11.7)
    np.testing.assert_allclose(ratio, 1, rtol=1e-3)


def test_strongly_screened_rate_is_the_golden_rule_for_a_contact_potential():
    """Independent SI evaluation: 1/tau = (2 pi/hbar) N |V(q=0)|^2 N1, V(0) = e^2 L^2 / eps (Lundstrom, Eq. 2.47)."""
    n, length, e = 1e26, 5e-10, 0.1
    v0 = Q ** 2 * length ** 2 / (11.7 * EPS_0)                                   # J m^3
    m = SI.band.dos_mass * M_E * (1 + 2 * 0.5 * e)
    k = np.sqrt(2 * SI.band.dos_mass * M_E * e * (1 + 0.5 * e) * Q) / HBAR_J
    n1 = m * k / (2 * np.pi ** 2 * HBAR_J ** 2)                                  # 1/(J m^3)
    assert te.strongly_screened_rate(SI.band, e, n, length, 11.7) == pytest.approx(2 * np.pi / HBAR_J * n * v0 ** 2 * n1)


def test_conwell_weisskopf_against_brooks_herring_logarithm():
    e, n = 0.2, 1e22
    ratio = te.conwell_weisskopf_rate(SI.band, e, n, 11.7) / te.brooks_herring_rate(SI.band, e, n, n ** (-1 / 3), 11.7)
    assert 0.5 < ratio < 2


def test_phase_shifts_of_a_weak_potential_are_born():
    k, length = np.array([0.4, 2.0]), 1.5
    d = phase_shifts(k, np.full(2, 1e-4), lambda r: np.exp(-r / length), 20 * length, 6)
    # first order: delta_0 = (c / 4k) ln(1 + 4 k^2 L^2)
    np.testing.assert_allclose(d[:, 0], 1e-4 / (4 * k) * np.log1p(4 * k ** 2 * length ** 2), rtol=1e-3)


def test_phase_shifts_against_direct_integration():
    from scipy.integrate import solve_ivp
    k, c, length = 0.8, 0.9, 1.2
    d = phase_shifts([k], [c], lambda r: np.exp(-r / length), 20 * length, 0)[0, 0]
    u = solve_ivp(lambda r, y: [y[1], (-c * np.exp(-r / length) / r - k ** 2) * y[0]], (1e-9, 20 * length), [1e-9, 1.0],
                  rtol=1e-10, atol=1e-13).y[:, -1]
    exact = np.arctan2(k * u[0], u[1]) - k * 20 * length
    assert np.mod(d - exact + 1, np.pi) == pytest.approx(1, abs=1e-5)


def test_phase_shifts_count_bound_states():
    """Levinson: a potential strong enough for one bound state starts at pi. The Yukawa threshold is c L = 1.68."""
    weak, strong = (phase_shifts([1e-3], [c], lambda r: np.exp(-r), 20.0, 0)[0, 0] for c in (1.0, 2.5))
    assert abs(weak) < 0.1
    assert strong == pytest.approx(np.pi, abs=0.1)


def test_cross_section_is_identical_with_more_partial_waves(monkeypatch):
    from ThermoElectric.scattering import impurities
    s = te.carrier_state(SI, 300, 1e24)
    few = te.IonizedImpurities().rate(s)
    monkeypatch.setattr(impurities, "_L_EXACT", 70)
    impurities._cross_section.cache_clear()
    np.testing.assert_allclose(te.IonizedImpurities().rate(s)[1:], few[1:], rtol=1e-3)
    impurities._cross_section.cache_clear()


def test_exact_and_born_agree_for_weakly_charged_impurities():
    s = te.carrier_state(SI, 300, 1e26)
    a, b = (te.IonizedImpurities(method=m, charge=0.01).rate(s)[1:] for m in ("phase-shifts", "born"))
    np.testing.assert_allclose(a, b, rtol=2e-2)


def test_impurity_mobility_against_sanborn_allen_mahan():
    """Fig. 2 of Phys. Rev. B 46, 15123 (1992): n-Si at 300 K, curves read by eye to about 10 cm^2/Vs.

    Same band as in the reference; their phonon model differs from the one used here."""
    band = te.EllipsoidalBand(0.33, 0.33, 6)
    paper = {1e25: (305, 250, 255, 180), 1e26: (230, 165, 165, 100)}
    material = PARABOLIC.with_(band=band, acoustic_deformation_potential=9.5, sound_velocity=(98e9 / 2329) ** 0.5)
    for density, values in paper.items():
        options = [(s, m) for s in ("thomas-fermi", "rpa") for m in ("born", "phase-shifts")]
        for (screening, method), expected in zip(options, values):
            model = te.TransportModel(material, [te.AcousticPhonons(), te.IonizedImpurities(screening, method)])
            mobility = float(model.solve(300, density).mobility) * 1e4 * 0.33 / 0.268       # conductivity mass 0.268
            assert mobility == pytest.approx(expected, rel=0.16)


# ---------------------------------------------------------------- phonons and alloy
def test_acoustic_rate_against_textbook_mobility():
    """Bardeen-Shockley: mu = 2 sqrt(2 pi) e hbar^4 rho u^2 / (3 m_d^1.5 m_c D^2 (kT)^1.5)."""
    m = PARABOLIC
    md, mc, kt = m.band.dos_mass * M_E, m.band.conductivity_mass * M_E, K_B * 300 * Q
    expected = (2 * np.sqrt(2 * np.pi) * Q * HBAR_J ** 4 * m.mass_density * m.sound_velocity ** 2
                / (3 * md ** 1.5 * mc * (m.acoustic_deformation_potential * Q) ** 2 * kt ** 1.5))
    assert te.TransportModel(m, te.AcousticPhonons()).solve(300, 1e20).mobility == pytest.approx(expected, rel=1e-5)


def test_intervalley_rate_high_temperature_limit():
    """For kT far above the phonon energy, absorption plus emission is pi D^2 Z / (rho w) * 2 kT/(hbar w) N1."""
    branch = te.IntervalleyPhonon(2e10, 5.0, 4)
    m = PARABOLIC.with_(intervalley_phonons=(branch,))
    s = te.carrier_state(m, 1500, 1e22)
    w = K_B * 5.0 * Q / HBAR_J
    expected = np.pi * (2e10 * Q) ** 2 * 4 / (2329 * w) * 2 * K_B * 1500 * Q / (HBAR_J * w) * m.band.dos_per_valley(0.2) / Q
    assert at(s, te.IntervalleyPhonons().rate(s), 0.2) == pytest.approx(expected, rel=1e-3)


def test_undoped_silicon_mobility():
    mobility = te.TransportModel(SI, [te.AcousticPhonons(), te.IntervalleyPhonons()]).solve(300, 1e19).mobility
    assert mobility == pytest.approx(te.datasets.silicon_mobility_fit(1e19), rel=0.1)


def test_alloy_rate_is_scattering_by_random_cells():
    """Harrison & Hauser: spheres of radius sqrt(3) a / 4 with offset U on 4 random sites per cubic cell."""
    m = te.silicon_germanium(0.2, 0.7)
    s, a = te.carrier_state(m, 300, 1e25), m.lattice_constant
    volume = 4 / 3 * np.pi * (np.sqrt(3) * a / 4) ** 3
    expected = 2 * np.pi / HBAR * 4 / a ** 3 * 0.2 * 0.8 * (0.7 * volume) ** 2 * m.band.dos_per_valley(0.1)
    assert at(s, te.AlloyDisorder().rate(s), 0.1) == pytest.approx(expected, rel=1e-4)


# ---------------------------------------------------------------- inclusions and boundaries
def test_hard_sphere_limits():
    r = 4e-9
    assert sphere_cross_section(1e-4 / r, None, r) == pytest.approx(4 * np.pi * r ** 2, rel=1e-3, abs=0)
    assert sphere_cross_section(200 / r, None, r) == pytest.approx(np.pi * r ** 2, rel=0.01, abs=0)


def test_hard_cylinder_short_wavelength_limit():
    r = 4e-9
    assert cylinder_cross_section(300 / r, None, r) == pytest.approx(8 / 3 * r, rel=0.02)


def test_high_barrier_tends_to_a_hard_wall():
    k, r = 1e9, 4e-9
    assert sphere_cross_section(k, -1e24, r) == pytest.approx(sphere_cross_section(k, None, r), rel=2e-3, abs=0)
    assert cylinder_cross_section(k, -1e24, r) == pytest.approx(cylinder_cross_section(k, None, r), rel=2e-3)


@pytest.mark.parametrize("barrier", [1e-4, -1e-4])
def test_weak_sphere_equals_born(barrier):
    s = te.carrier_state(SI, 300, 1e26)
    exact = te.SphericalInclusions(4e-9, 0.05, barrier).rate(s)
    born = te.BornInclusions("sphere", (4e-9,), 0.05, barrier).rate(s)
    e = np.array([0.05, 0.1, 0.3])
    np.testing.assert_allclose(at(s, exact, e), at(s, born, e), rtol=1e-2)


def test_weak_cylinder_equals_two_dimensional_born():
    """sigma = (m U / hbar^2)^2 / k * int (1 - cos) |F(q)|^2 d theta / (2 pi) in two dimensions."""
    from scipy.special import j1
    k, r, u = 1.1e9, 3e-9, 1e-5                                         # u: barrier in eV
    m = 0.3 * M_E
    theta = np.linspace(0, 2 * np.pi, 4001)[1:-1]
    q = 2 * k * np.sin(theta / 2)
    f = 2 * np.pi * r * j1(q * r) / q
    born = (m * u * Q / HBAR_J ** 2) ** 2 / (2 * np.pi * k) * np.sum((1 - np.cos(theta)) * f ** 2) * (theta[1] - theta[0])
    assert cylinder_cross_section(k, k ** 2 - 2 * m * u * Q / HBAR_J ** 2, r) == pytest.approx(born, rel=1e-3, abs=0)


@pytest.mark.parametrize("shape, dimensions, volume", [
    ("sphere", (2.0,), 4 / 3 * np.pi * 8), ("box", (1.0, 2.0, 3.0), 6.0), ("cylinder", (1.5, 2.0), np.pi * 4.5),
    ("prism", (2.0, 1.5, 3.0), 4.5)])
def test_form_factors_against_monte_carlo(shape, dimensions, volume):
    zero, v = te.form_factor(shape, dimensions, np.zeros(3))
    assert v == pytest.approx(volume)
    assert zero == pytest.approx(1.0)
    rng = np.random.default_rng(1)
    p = rng.uniform(-3, 3, (1_500_000, 3))
    x, y, z = p.T
    inside = {"sphere": lambda: x ** 2 + y ** 2 + z ** 2 < 4,
              "box": lambda: (abs(x) < 0.5) & (abs(y) < 1) & (abs(z) < 1.5),
              "cylinder": lambda: (x ** 2 + y ** 2 < 2.25) & (abs(z) < 1),
              "prism": lambda: (y > 0) & (abs(x) < 1 - y / 1.5) & (abs(z) < 1.5)}[shape]()
    q = np.array([0.7, -0.4, 0.5])
    assert abs(te.form_factor(shape, dimensions, q)[0]) == pytest.approx(abs(np.mean(np.exp(1j * p[inside] @ q))), abs=0.01)


def test_born_warns_for_high_barriers():
    s = te.carrier_state(SI, 300, 1e26)
    with pytest.warns(UserWarning, match="too high"):
        te.BornInclusions("sphere", (4e-9,), 0.05, 1.0).rate(s)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        te.BornInclusions("sphere", (4e-9,), 0.05, 0.001).rate(s)


def test_large_hard_spheres_approach_the_geometric_rate():
    s = te.carrier_state(SI, 300, 1e26)
    r = 60e-9
    exact, geometric = te.SphericalInclusions(r, 0.05, None).rate(s), te.ConvexPores(r / 3, 0.05).rate(s)
    assert at(s, exact, 0.4) == pytest.approx(at(s, geometric, 0.4), rel=0.05)


def test_boundary_potential_long_wavelength_limit():
    s = te.carrier_state(SI, 300, 1e20)
    b = te.BoundaryPotential(50e-9, 0.045, disc_radius=1e-10, decay_length=1e-10)
    m0 = 0.045 * 2 * 1e-10 * np.pi * 1e-20                              # height times effective volume
    expected = 4 * 0.7 / (50e-9 * 1e-20) * golden_rule(lambda q: np.full_like(q, m0 ** 2), SI.band, 0.03)
    assert at(s, b.rate(s), 0.03) == pytest.approx(expected, rel=2e-2)


def test_grain_size_sets_the_mean_free_path():
    s = te.carrier_state(SI, 300, 1e26)
    path = s.velocity[1:] / te.GrainBoundaries(20e-9).rate(s)[1:]
    np.testing.assert_allclose(path, 20e-9)


def test_no_inclusions_no_scattering():
    s = te.carrier_state(SI, 300, 1e26)
    assert np.all(te.BornInclusions("sphere", (1e-9,), 0.05, 0.0).rate(s) < 1e-3)
    assert np.all(te.SphericalInclusions(8e-9, 0.05, 0.0).rate(s) == 0)
    assert np.all(te.SphericalInclusions(4e-9, 0.0, 1.0).rate(s) == 0)
    with pytest.raises(ValueError):
        te.SphericalInclusions(4e-9, 1.2, 1.0)


# ---------------------------------------------------------------- inclusions between ellipsoidal valleys
ALONG, ACROSS = ellipsoid.scaled_axes(SI.band)


def test_spheroid_tends_to_the_sphere():
    x = np.array([0.3, 1.0, 4.0])
    for v in (3.0, -3.0, 60.0):
        exact = [sphere_cross_section(k, k * k - v, 1.0) for k in x]
        np.testing.assert_allclose(ellipsoid.spheroid_cross_sections(x, v, 1 + 1e-7, 1.0), [exact, exact], rtol=1e-5)


def test_hard_spheroid_at_long_wavelength_scatters_with_its_capacitance():
    """sigma = 4 pi C^2, with C the electrostatic capacitance of a prolate spheroid."""
    focus, depth = np.sqrt(ALONG ** 2 - ACROSS ** 2), 1 / 30
    capacitance = focus / np.arccosh(ALONG / ACROSS)
    sigma = ellipsoid.spheroid_cross_sections([0.005], depth ** -2, ALONG + depth, ACROSS + depth)[:, 0]
    np.testing.assert_allclose(sigma, 4 * np.pi * capacitance ** 2, rtol=0.01)


def test_large_hard_spheroid_tends_to_the_geometric_limit():
    s = te.carrier_state(SI, 300, 1e26)
    pore, geometric = te.SphericalInclusions(60e-9, 0.05, None), te.ConvexPores(20e-9, 0.05)
    for exact, limit in zip(pore.axis_rates(s), geometric.axis_rates(s)):
        assert at(s, exact, 0.4) == pytest.approx(at(s, limit, 0.4), rel=0.1)


@pytest.mark.parametrize("x, v, along, across", [(1.0, 6.0, 2.220, 3.840), (2.5, 6.0, 0.626, 2.174), (2.5, -6.0, 1.173, 2.765)])
def test_spheroid_against_the_integral_equation(x, v, along, across):
    """Reference: Lippmann-Schwinger equation solved on a cubic grid (silicon masses), a method that shares no code."""
    sigma = ellipsoid.spheroid_cross_sections([x], v, ALONG, ACROSS)[:, 0]
    np.testing.assert_allclose(sigma, [along, across], rtol=0.01)


def test_born_rate_is_the_integral_over_the_ellipsoid():
    """Sum over an energy surface in the unscaled k space: dS' / |grad E|, with triangles as area elements."""
    band, energy, r, u = PARABOLIC.band, 0.08, 3e-9, 1e-4
    mass = np.array([0.19, 0.19, 0.98]) * M_E
    semi = np.sqrt(2 * mass * energy * Q) / HBAR_J
    t, p = np.linspace(0, np.pi, 41), np.linspace(0, 2 * np.pi, 41)
    grid = np.stack([np.outer(np.sin(t), np.cos(p)), np.outer(np.sin(t), np.sin(p)), np.outer(np.cos(t), np.ones(41))], -1) * semi
    a, b, c, d = grid[:-1, :-1], grid[1:, :-1], grid[1:, 1:], grid[:-1, 1:]
    center = np.concatenate([(a + b + c) / 3, (a + c + d) / 3]).reshape(-1, 3)
    area = np.concatenate([np.cross(b - a, c - a), np.cross(c - a, d - a)]).reshape(-1, 3)
    slope = HBAR_J ** 2 * np.linalg.norm(center / mass, axis=1) / Q                                      # eV m
    states = np.linalg.norm(area, axis=1) / 2 / slope
    q = np.linalg.norm(center[:, None] - center[None], axis=2)
    np.fill_diagonal(q, 1.0)
    m2 = (4 * np.pi * u / q ** 3 * (np.sin(q * r) - q * r * np.cos(q * r))) ** 2                         # as in the papers
    np.fill_diagonal(m2, 0.0)
    change = (center[:, None] - center[None]) ** 2
    lost = np.einsum("i,j,ij,ijk->k", states, states, m2, change) / (2 * states @ center ** 2)
    expected = 2 * np.pi / HBAR / (2 * np.pi) ** 3 * lost * 0.05 / (4 / 3 * np.pi * r ** 3)
    s = te.carrier_state(PARABOLIC, 300, 1e26)
    along, across = te.BornInclusions("sphere", (r,), 0.05, u).axis_rates(s)
    assert at(s, along, energy) == pytest.approx(expected[2], rel=0.02)
    assert at(s, across, energy) == pytest.approx(expected[0], rel=0.02)
    assert band.dos_per_valley(energy) == pytest.approx(states.sum() / (2 * np.pi) ** 3, rel=0.01)


def test_ellipsoidal_and_spherical_valleys_agree_when_the_masses_are_equal():
    round_valley = te.Material("test", te.EllipsoidalBand(0.33, 0.33, 6), 11.7)
    s = te.carrier_state(round_valley, 300, 1e26)
    along, across = te.SphericalInclusions(4e-9, 0.05, 0.3).axis_rates(s)
    np.testing.assert_array_equal(along, across)
    with pytest.raises(ValueError, match="valley"):
        te.SphericalInclusions(4e-9, 0.05, 0.3, valley="cube")


def test_born_and_full_solution_agree_on_the_ellipsoid():
    s = te.carrier_state(SI, 300, 1e26)
    for exact, born in zip(te.SphericalInclusions(4e-9, 0.05, 1e-4).axis_rates(s),
                           te.BornInclusions("sphere", (4e-9,), 0.05, 1e-4).axis_rates(s)):
        np.testing.assert_allclose(at(s, exact, [0.05, 0.1, 0.3]), at(s, born, [0.05, 0.1, 0.3]), rtol=1e-2)
