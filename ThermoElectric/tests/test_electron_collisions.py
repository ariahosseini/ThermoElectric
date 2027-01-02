"""Collisions between electrons, against plasma theory, Fermi-liquid theory, direct sampling and limits with a known answer."""
import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import EPS_0, HBAR, HBAR_J, K_B, M_E, Q
from ThermoElectric.scattering.ellipsoid import scaled_axes
from ThermoElectric.scattering.impurities import lindhard_ratio

COLLISIONS = te.ElectronElectronCollisions
SILICON = te.bulk_silicon_model()


def grid(state):
    return state.energy[::5]


@pytest.mark.parametrize("material, temperature, density", [(te.silicon(), 500, 3e26), (te.silicon(), 300, 1e23),
                                                            (te.lead_telluride(300), 300, 1e25),
                                                            (te.gallium_arsenide(), 300, 1e23)])
def test_number_energy_and_momentum_are_conserved(material, temperature, density):
    state = te.carrier_state(material, temperature, density)
    e, band = grid(state), material.band
    exchange, drift = COLLISIONS().collisions(state, e)
    size = np.diag(exchange)
    assert np.abs(exchange.sum(axis=1)).max() < 1e-12 * size.max()
    assert np.abs(exchange @ e).max() < 1e-12 * (size * e).max()
    # a common shift of all wave vectors: v_i tau_i proportional to hbar k_i, so tau_i = m_i (1 + 2 alpha E)
    masses = (band.longitudinal_mass, band.transverse_mass)[:len(drift) // e.size]
    shift = np.concatenate([m * (1 + 2 * band.alpha * e) for m in masses])
    assert np.abs(drift @ shift).max() < 1e-12 * (np.diag(drift) * shift).max()
    for matrix in (exchange, drift):
        assert np.allclose(matrix, matrix.T, rtol=0, atol=1e-12 * np.abs(matrix).max())
        assert np.linalg.eigvalsh(matrix)[0] > -1e-12 * np.abs(matrix).max()


def test_hydrogen_plasma():
    """Spitzer and Harm (1953): collisions between electrons leave 0.5908 / 1.0159 of the conductivity of a thin hydrogen plasma,
    and lower the Lorenz number from 4 to 1.6220 (k / e)^2; numbers from Table IV of arXiv:1612.05574. This holds for an infinite
    Coulomb logarithm, so the results are extrapolated in its inverse."""
    plasma, inverse, found = te.Material("plasma", te.EllipsoidalBand(1, 1), 1.0), [], []
    for density in (1e18, 1e15, 1e12):
        length = te.screening_length(plasma.band, 1.0, density, 300)
        ions = te.CustomRate(lambda s: te.brooks_herring_rate(s.band, np.maximum(s.energy, 1e-9), density, length, 1.0))  # noqa: B023
        alone, both = (te.TransportModel(plasma, m).solve(300, density) for m in ([ions], [ions, COLLISIONS("static")]))
        inverse.append(1 / np.log(2 * length * np.sqrt(3 * M_E * K_B * 300 * Q) / HBAR_J))
        found.append([both.conductivity / alone.conductivity, both.lorenz / K_B ** 2, alone.lorenz / K_B ** 2])
    ratio, lorenz, lorentz = np.polynomial.polynomial.polyfit(inverse, found, 2)[0]
    assert ratio == pytest.approx(0.5908 / 1.0159, rel=0.01)
    assert lorenz == pytest.approx(1.6220, rel=0.015)
    assert lorentz == pytest.approx(4, rel=0.01)


def test_lifetime_in_a_cold_metal():
    """Fermi-liquid theory: the rate is proportional to (pi k T)^2 + (E - E_F)^2, with a prefactor from the screened potential."""
    metal, temperature = te.Material("metal", te.EllipsoidalBand(1, 1), 10.0), 20
    state = te.carrier_state(metal, temperature, 1e27)
    kt, mu = K_B * temperature, state.fermi_level
    own, unit = metal.band.wavevector(mu), M_E * Q / HBAR_J ** 2
    q = (np.arange(4000) + 0.5) / 4000 * 2 * own
    screened = te.screening_length(metal.band, 10.0, 1e27, temperature) ** -2 * lindhard_ratio(q, state)
    potential = Q / (10 * EPS_0) / (q ** 2 + screened)                                                            # eV m^3
    # 2 spins times golden rule times (number of pairs) times (one angle fixed by the energy), integrated over q and omega
    front = 2 * (2 * np.pi / HBAR) / (2 * np.pi ** 2) * unit ** 2 / (4 * np.pi ** 2) * unit / (2 * own)
    front *= np.sum(potential ** 2) * (q[1] - q[0]) / 2
    rate, expected = COLLISIONS("static").rate(state), front * ((np.pi * kt) ** 2 + (state.energy - mu) ** 2)
    weight = state.dos * state.window
    assert state.integrate(weight * rate) == pytest.approx(state.integrate(weight * expected), rel=0.03)
    near = np.abs(state.energy - mu) < 4 * kt
    assert rate[near] == pytest.approx(expected[near], rel=0.15, abs=0)


@pytest.mark.parametrize("material, temperature, density", [(te.silicon(), 500, 3e26), (te.lead_telluride(300), 300, 1e25)])
def test_ellipsoidal_valleys_against_random_pairs(material, temperature, density):
    """The sum over pairs in the definition, from random wave vectors in random valleys. The energy fixes one angle."""
    band, eps = material.band, material.dielectric_constant
    state, kt = te.carrier_state(material, temperature, density), K_B * temperature
    rng, number = np.random.default_rng(3), 1_000_000
    e, scale = grid(state), np.array(scaled_axes(band))
    speed = HBAR_J * scale / (np.array([band.longitudinal_mass, band.transverse_mass]) * M_E)
    times = np.array([1 + 3 * e / kt, 0.3 + e / kt]) * (1 + 2 * band.alpha * e)
    exchange, drift = COLLISIONS("static").collisions(state, e)
    exact = e ** 2 @ exchange @ e ** 2, times.ravel() @ drift @ times.ravel()

    axes = np.eye(3) if band.valleys == 6 else np.array([[1, 1, 1], [1, 1, -1], [1, -1, 1], [-1, 1, 1]]) / 3 ** 0.5
    unit, filled = band.dos_mass * M_E * Q / HBAR_J ** 2, lambda x: te.fermi_dirac(x, state.fermi_level, temperature)
    energy = lambda k: (lambda g: 2 * g / (1 + np.sqrt(1 + 4 * band.alpha * g)))(np.sum(k ** 2, axis=1) / (2 * unit))

    def directions():
        x = rng.normal(size=(number, 3))
        return x / np.linalg.norm(x, axis=1)[:, None]

    def draw(x, weight):                                                # values of x with the density ``weight``, and its inverse
        edge = np.concatenate([[0], np.cumsum(weight)]) / weight.sum()
        i = np.clip(np.searchsorted(edge, rng.random(number)) - 1, 0, x.size - 1)
        step = x[1] - x[0]
        return x[i] + (rng.random(number) - 0.5) * step, weight.sum() * step / weight[i]

    k = (np.arange(2000) + 0.5) / 2000 * band.wavevector(state.energy[-1] * 0.8)
    occupied = k ** 2 * filled(k ** 2 / unit / (1 + np.sqrt(1 + 2 * band.alpha * k ** 2 / unit)))
    (size1, one1), (size2, one2) = draw(k, occupied), draw(k, occupied)
    screened = te.screening_length(band, eps, density, temperature) ** -2
    q = (np.arange(2000) + 0.5) / 2000 * 3 * k[-1]
    size, oneq = draw(q, q ** 2 / (q ** 2 + screened) ** 2)
    valley = axes[rng.integers(len(axes), size=(2, number))]
    along = lambda x, axis: np.sum(x * axis, axis=1)[:, None] * axis
    k1, to = size1[:, None] * directions(), size[:, None] * directions()
    change = [along(to, a) / scale[0] + (to - along(to, a)) / scale[1] for a in valley]
    k3 = k1 + change[0]
    e1, e3, e2 = energy(k1), energy(k3), energy(size2[:, None] * [[1, 0, 0]])
    e4, length = e1 + e2 - e3, np.linalg.norm(change[1], axis=1)
    cosine = (size2 ** 2 + length ** 2 - 2 * unit * e4 * (1 + band.alpha * e4)) / (2 * size2 * length)
    possible = (e4 > 0) & (np.abs(cosine) < 1)
    unit_change, any_ = change[1] / length[:, None], directions()
    side = any_ - along(any_, unit_change)
    side /= np.linalg.norm(side, axis=1)[:, None]
    cosine = np.clip(cosine, -1, 1)[:, None]
    k2 = size2[:, None] * (cosine * unit_change + np.sqrt(1 - cosine ** 2) * side)
    k4 = k2 - change[1]
    peak = np.where(possible, unit * (1 + 2 * band.alpha * e4) / (2 * size2 * length), 0)
    table = np.linspace(0, q[-1] / scale.min(), 800)[1:]
    scaled = [np.linalg.norm(along(to, a[None]) / scale[0] + (to - along(to, a[None])) / scale[1], axis=1) for a in axes]
    share = np.mean([np.interp(x, table, lindhard_ratio(table, state)) for x in scaled], axis=0)
    potential = Q / (eps * EPS_0) / (size ** 2 + share * screened)
    weight = 2 * np.pi / HBAR * potential ** 2 * peak * filled(e1) * filled(e2) * (1 - filled(e3)) * (1 - filled(e4)) / (4 * kt)
    weight *= (2 * band.valleys) ** 2 * size1 ** 2 * one1 * size2 ** 2 * one2 * size ** 2 * oneq / (2 * np.pi ** 2) ** 3

    def phi(x, at, axis):
        return speed[0] * (1 + 3 * at / kt)[:, None] * along(x, axis) + speed[1] * (0.3 + at / kt)[:, None] * (x - along(x, axis))

    lost = phi(k1, e1, valley[0]) + phi(k2, e2, valley[1]) - phi(k3, e3, valley[0]) - phi(k4, e4, valley[1])
    assert np.mean(weight * (e1 ** 2 + e2 ** 2 - e3 ** 2 - e4 ** 2) ** 2) == pytest.approx(exact[0], rel=0.04, abs=0)
    assert np.mean(weight * np.sum(lost ** 2, axis=1)) / 3 == pytest.approx(exact[1], rel=0.025, abs=0)


def test_one_lifetime_in_a_parabolic_valley_hides_them():
    material = te.Material("one", te.EllipsoidalBand(0.3, 0.3), 12.0)
    alone = te.TransportModel(material, te.ConstantLifetime(1e-13))
    a, b = (m.solve(300, 1e24) for m in (alone, alone.with_(COLLISIONS())))
    assert b.conductivity == pytest.approx(a.conductivity, rel=1e-6)
    assert b.seebeck == pytest.approx(a.seebeck, rel=1e-6)
    assert b.thermal_conductivity < 0.9 * a.thermal_conductivity                     # heat flows without momentum, and is stopped
    assert b.hall_factor == pytest.approx(1, rel=1e-5)


def test_frequent_collisions_give_all_valleys_one_drift():
    """Each valley alone drifts with e tau / m_i. Together they share one momentum per carrier, which fades within tau."""
    material = te.Material("six", te.EllipsoidalBand(0.98, 0.19, 6), 11.7)
    found = [te.TransportModel(material, [te.ConstantLifetime(time), COLLISIONS()]).solve(300, 1e25).mobility / (Q * time / M_E)
             for time in (1e-17, 1e-8)]
    assert found[0] == pytest.approx((1 / 0.98 + 2 / 0.19) / 3, rel=1e-3)
    assert found[1] == pytest.approx(3 / (0.98 + 2 * 0.19), rel=1e-3)


POLAR = te.TransportModel(te.gallium_arsenide(), [te.PolarOpticalPhonons(), te.AcousticPhonons()])


@pytest.mark.parametrize("model", [SILICON, POLAR])
def test_the_two_drives_obey_onsager(model):
    model = model.with_(COLLISIONS())
    s = model.state(300, 1e24)
    excess = s.energy - s.fermi_level
    field, heat = model._respond(s, model._systems(s), excess)
    base = s.dos * s.velocity ** 2 / 3 * s.window
    assert s.integrate(base * heat) == pytest.approx(s.integrate(base * field * excess), rel=2e-3)


def test_silicon():
    """They matter most near 1e18-1e19 1/cm^3. The Pauli principle blocks them in a metal, and there are few at light doping."""
    density = np.array([1e21, 1e24, 1e25, 1e27])
    alone, both = (m.solve(300, density) for m in (SILICON, SILICON.with_(COLLISIONS())))
    assert both.mobility / alone.mobility == pytest.approx([0.994, 0.902, 0.935, 0.998], abs=0.004)
    assert both.lorenz / alone.lorenz == pytest.approx([0.99, 0.84, 0.82, 0.98], abs=0.01)


def test_grain_boundaries_with_collisions_between_electrons():
    model, barrier = SILICON.with_(COLLISIONS()), te.GrainBarrier(0.15, 5e-9)
    crystal, polycrystal = model.solve(500, 3e26), te.PolycrystalModel(model, 50e-9, barrier)
    open_ = te.PolycrystalModel(model, 50e-9, te.GrainBarrier(1e-9, 1e-9)).solve(500, 3e26)
    for name in ("conductivity", "seebeck", "thermal_conductivity"):
        assert getattr(open_, name) == pytest.approx(getattr(crystal, name), rel=1e-3)

    eq, got = polycrystal.equation(500, 3e26), polycrystal.solve(500, 3e26)
    response = eq.response()
    assert Q * response.sum() == pytest.approx(got.conductivity, rel=1e-6)
    low, high = (eq.response(limit).sum() for limit in ("none", "full"))
    assert low < response.sum() < high < eq.conductance.sum()

    # the same equation in finite differences, from the middle of the grain to the boundary
    ok = eq.grain > 1e-9 * eq.grain.max()
    grain, exchange = eq.conductance[np.ix_(ok, ok)], eq.exchange[np.ix_(ok, ok)]
    results = []
    for cells in (30, 60):
        h = eq.size / 2 / cells
        before = np.linalg.inv(2 * grain / h + h * exchange)
        for _ in range(cells - 2):
            before = np.linalg.inv(2 * grain / h + h * exchange - grain @ before @ grain / h ** 2)
        end = grain / h + h / 2 * exchange + np.diag(2 * eq.boundary[ok]) - grain @ before @ grain / h ** 2
        flow = grain.sum(axis=1) - 2 / eq.size * grain @ np.linalg.solve(end, grain.sum(axis=1))
        results.append([flow.sum(), flow @ eq.excess[ok]])
    exact = (4 * np.array(results[1]) - results[0]) / 3
    assert response.sum() == pytest.approx(exact[0], rel=1e-4)
    assert response.sum(axis=0) @ eq.excess == pytest.approx(exact[1], rel=1e-4)

    position = np.linspace(0, eq.size / 2, 201)
    flow = eq.profile(position)[1].sum(axis=1)
    assert flow == pytest.approx(np.full(201, response.sum()), rel=1e-4)                # the total current is the same everywhere
    energy, tau, boundary = polycrystal.lifetimes(500, 3e26)
    state = model.state(500, 3e26)
    flow = np.interp(state.energy, energy, 1 / (1 / tau + 1 / boundary)) * state.dos * state.velocity ** 2 / 3 * state.window
    assert Q * state.integrate(flow) == pytest.approx(got.conductivity, rel=2e-3)


def test_collisions_between_electrons_alone_raise_the_conductivity_of_grains():
    """Without phonons, they are the only way to exchange energy."""
    model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IonizedImpurities(), COLLISIONS()])
    with_, without = (te.PolycrystalModel(model, 50e-9, te.GrainBarrier(0.15, 5e-9), energy_exchange=on).solve(500, 3e26)
                      for on in (True, False))
    assert with_.conductivity > 1.02 * without.conductivity
    assert abs(with_.seebeck) < abs(without.seebeck)


def test_wrong_use():
    with pytest.raises(ValueError, match="dynamic"):
        COLLISIONS("none")
    with pytest.raises(ValueError, match="alone"):
        te.TransportModel(te.silicon(), COLLISIONS()).solve(300, 1e24)
    with pytest.raises(ValueError, match="EllipsoidalBand"):
        te.TransportModel(te.silicon_holes(), [te.AcousticPhonons(), COLLISIONS()]).solve(300, 1e24)
    with pytest.raises(ValueError, match="<100>"):
        two = te.Material("two", te.EllipsoidalBand(1, 0.2, 2), 10.0)
        te.TransportModel(two, [te.ConstantLifetime(1e-14), COLLISIONS()]).solve(300, 1e24)
    with pytest.raises(ValueError, match="mean free path"):
        te.PorousLattice("cylinder", (5e-9, np.inf), 0.1).transport(SILICON.with_(COLLISIONS()), 300, 1e24)
