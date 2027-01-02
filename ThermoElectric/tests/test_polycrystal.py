"""Grains in series with their boundaries, against exact limits, an independent solution and measured polycrystalline silicon."""
import dataclasses

import numpy as np
import pytest
from scipy.sparse.linalg import LinearOperator, gmres

import ThermoElectric as te
from ThermoElectric import polycrystal
from ThermoElectric.constants import HBAR_J, K_B, M_E, Q

SPHERE = te.EllipsoidalBand(0.3, 0.3, 1)
SILICON = te.bulk_silicon_model()
LAYER = te.GrainBarrier(0.66, 0.7e-9)                       # high and thin, as in polycrystalline silicon


class Passes:
    """A boundary with a given probability to pass."""

    def __init__(self, function):
        self.function = function

    def transmission(self, band, energy):
        return np.broadcast_to(self.function(energy), energy.shape)


# ---------------------------------------------------------------- the barrier
@pytest.mark.parametrize("height, width", [(0.66, 0.7e-9), (0.15, 3e-9), (0.05, 5e-9)])
def test_rectangular_barrier_against_the_textbook_formula(height, width):
    x, w = np.polynomial.legendre.leggauss(400)
    for energy in (0.03, 0.12, 0.3):
        e = energy * (x + 1) / 2
        decay = np.sqrt(2 * 0.3 * M_E * Q * (height - e) + 0j) / HBAR_J
        exact = np.real(1 / (1 + height ** 2 * np.sinh(decay * width) ** 2 / (4 * e * (height - e)))) @ w / 2
        assert te.GrainBarrier(height, width).transmission(SPHERE, energy) == pytest.approx(exact, rel=0.01)


def test_wide_barrier_is_the_classical_limit():
    """Only the energy of the motion across counts, so a share 1 - V/E of the flux passes."""
    e = np.array([0.1, 0.3, 0.6])
    passed = te.GrainBarrier(0.2, 200e-9, "depletion").transmission(SPHERE, e)
    np.testing.assert_allclose(passed, np.clip(1 - 0.2 / e, 0, 1), atol=0.02)


def test_barrier_of_trapped_charge(monkeypatch):
    b = te.GrainBarrier.from_traps(3e17, 1e26, 11.7)
    assert b.height == pytest.approx(te.trap_barrier(3e17, 1e26, 11.7))
    assert b.width == pytest.approx(3e-9)
    e, band = np.array([0.05, 0.2]), te.silicon().band
    coarse = b.transmission(band, e)
    monkeypatch.setattr(polycrystal, "SLICES", 128)
    np.testing.assert_allclose(b.transmission(band, e), coarse, rtol=5e-3)


def test_coverage_and_errors():
    band, e = te.silicon().band, np.array([0.1, 0.4])
    full, half = (te.GrainBarrier(0.3, 2e-9, coverage=c).transmission(band, e) for c in (1, 0.5))
    np.testing.assert_allclose(half, (1 + full) / 2)
    np.testing.assert_allclose(te.GrainBarrier(0.0, 2e-9).transmission(band, e), 1, atol=1e-6)
    for bad in ({"height": -1, "width": 1e-9}, {"height": 0.1, "width": 0}, {"height": 0.1, "width": 1e-9, "shape": "round"},
                {"height": 0.1, "width": 1e-9, "coverage": 2}):
        with pytest.raises(ValueError):
            te.GrainBarrier(**bad)
    with pytest.raises(ValueError):
        te.PolycrystalModel(SILICON, 0, LAYER)
    with pytest.raises(ValueError):
        te.PolycrystalModel(SILICON, 1e-8, LAYER, boundary_temperature_drop=1)


def steps(height, width, shape="rectangular", n=25):
    """Potential (eV) at ``n`` places in the barrier, and their distance (nm)."""
    x = (np.arange(n) + 0.5) / n * 2 - 1
    return height * (1 - np.abs(x)) ** 2 if shape == "depletion" else np.full(n, height), width / n


def passes_with_collisions(energy, potential, step, path):
    """Probability to pass a barrier in which electrons collide, from the wave equation at one energy; eV and nm.

    An electron that collides starts again from the same place in a random direction. The level width follows from the waves
    themselves (self-consistent Born approximation), which conserves the current. The crystal has the band ``SPHERE``.
    Also returns a matrix: what leaves the barrier in each direction on one side, if as much as arrives there is missing on the
    other side. The directions are those of ``polycrystal._flights``.
    """
    unit, n = HBAR_J ** 2 / (2 * 0.3 * M_E * Q) * 1e18, potential.size
    hop = unit / step ** 2
    node, weight = np.polynomial.legendre.leggauss(48)
    node, weight = (node + 1) / 2, weight / 2
    cosine, part, *_ = polycrystal._flights(0.3, 0.3)
    along = np.r_[energy * (1 - cosine ** 2), energy + 1.5 * node ** 2]     # energy of the motion along the barrier: open, closed
    weight = np.r_[energy * 2 * cosine * part, 3 * weight * node]
    phase = np.arccos(1 - (energy - along) / (2 * hop) + 0j)
    lead = -hop * np.exp(1j * np.where(phase.imag < 0, -phase, phase))
    entry = np.where(along < energy, -2 * lead.imag, 0)
    chain = hop * (np.eye(n, k=1) + np.eye(n, k=-1)) - np.diag(potential + 2 * hop)
    system = (energy - along)[:, None, None] * np.eye(n) + chain + 0j
    system[:, 0, 0] -= lead
    system[:, -1, -1] -= lead
    strength, level = unit / (path * step), np.full(n, 1e-3)
    for _ in range(40):
        waves = np.linalg.inv(system + 0.5j * np.diag(level))
        level = (level - 2 * strength * weight @ np.einsum("eii->ei", waves).imag) / 2
    reach = np.abs(np.linalg.inv(system + 0.5j * np.diag(level))) ** 2
    first = level * np.einsum("e,ei->i", weight * entry, reach[:, :, 0]) / energy
    again = strength * np.einsum("e,eij->ij", weight, reach) * level[:, None] / level
    left, right = (strength * np.einsum("e,ei->i", weight * entry, reach[:, i]) / level for i in (0, -1))
    np.testing.assert_allclose(again.sum(axis=0) + left + right, 1, atol=1e-4)
    passed = (weight * entry ** 2 @ reach[:, 0, -1]) / energy + right @ np.linalg.solve(np.eye(n) - again, first)
    hit = (entry[:, None] * reach[:, 0] * level)[:cosine.size]                                # first collision at each place
    through = (entry ** 2 * reach[:, 0, -1])[:cosine.size]
    filled = strength * (weight[:cosine.size, None] * hit).T / level[:, None] ** 2
    filled = np.linalg.solve(np.eye(n) - again.T, filled - filled[::-1])
    return passed, np.diag(1 - 2 * through - hit.sum(axis=1)) + hit @ filled


def interface(barrier, path, potential, step, level):
    """Conductance and mean energy of an interface between crystals without collisions: reflection alone, model, wave equation."""
    e = np.linspace(max(barrier.height - 0.12, 0.01), barrier.height + 0.3, 15)
    conductance = lambda y: SPHERE.dos(y) * SPHERE.velocity(y) * path * 1e-9 / 3
    # the grain has no collisions here, so its share is put back
    added = SPHERE.dos(e) * SPHERE.velocity(e) / 4 * barrier.collisions(SPHERE, e, conductance)
    slices, thickness = barrier.profile()
    added += 3 / 4 * thickness / (path * 1e-9) * (e[:, None] > slices).sum(axis=1)
    alone, model = barrier.transmission(SPHERE, e), barrier.transmission(SPHERE, e, added=added)
    exact = np.array([passes_with_collisions(y, potential, step, path)[0] for y in e])
    weight = e / np.cosh((e - level) / (2 * 0.043)) ** 2                                              # 500 K
    return ((k.sum(), k @ e / k.sum()) for k in (weight * t / (1 - t) for t in (alone, model, exact)))


@pytest.mark.parametrize("height, width, path, shape", [(0.15, 5, 3, "rectangular"), (0.2, 8, 5, "rectangular"),
                                                        (0.04, 5, 8, "rectangular"), (0.15, 8, 4, "depletion")])
def test_collisions_inside_the_barrier(height, width, path, shape):
    barrier = te.GrainBarrier(height, width * 1e-9, shape)
    (g0, _), (g1, u1), (g, u) = interface(barrier, path, *steps(height, width, shape), 0.1)
    assert g1 == pytest.approx(g, rel=0.12)
    assert u1 == pytest.approx(u, abs=0.008)
    assert g0 > 1.5 * g                                                     # reflection alone lets too much through


@pytest.mark.parametrize("layer, density, path", [(te.GrainLayer(5e-9), 3e26, 4), (te.GrainLayer(3e-9, 0.15), 3e26, 4),
                                                  (te.GrainLayer(0, interface_carriers=2e17), 7e25, 4)])
def test_collisions_inside_a_calculated_barrier(layer, density, path):
    state = SILICON.state(500, density)
    barrier = layer(state)
    slices, thickness = barrier.profile()
    joined = max(1, round(0.25e-9 / thickness))                                        # the wave equation needs fewer steps
    half = slices[slices.size // 2:]
    half = np.pad(half, (0, -half.size % joined)).reshape(-1, joined).mean(axis=1)
    (_, _), (g1, u1), (g, u) = interface(barrier, path, np.r_[half[::-1], half], joined * thickness * 1e9, state.fermi_level)
    assert g1 == pytest.approx(g, rel=0.07)
    assert u1 == pytest.approx(u, abs=0.008)


@pytest.mark.parametrize("height, width, path, shape", [(0.15, 5, 3, "rectangular"), (0.2, 8, 5, "rectangular"),
                                                        (0.04, 5, 8, "rectangular"), (0.15, 8, 4, "depletion")])
def test_collisions_inside_the_barrier_for_all_directions(height, width, path, shape):
    """Between thick crystals where electrons collide too. The collisions inside mix the directions of those that arrive."""
    model = te.TransportModel(te.Material("test", SPHERE, 12.0), te.GrainBoundaries(path * 1e-9))
    eq = te.PolycrystalModel(model, 200e-9, te.GrainBarrier(height, width * 1e-9, shape)).equation(500, 1e25)
    speed, k = polycrystal._flights(0.3, 0.3)[3::2]
    kx, exact, ours = np.outer(speed, k), 0, 0
    for i in np.searchsorted(eq.energy, np.linspace(height + 0.01, height + 0.25, 8)):
        _, out = passes_with_collisions(eq.energy[i], *steps(height, width, shape), path)
        system = np.c_[1 - out.sum(axis=1), 1 / (1 - kx) - out @ (1 / (1 + kx))]                  # out @ psi(x) = psi(-x)
        largest = np.abs(system).max(axis=0)
        level = np.linalg.solve(system / largest, speed + out @ speed)[0] / largest[0]
        exact += eq.grain[i] / (2 * level * path)
        ours += eq.grain[i] / (eq.grain[i] / eq.boundary[i] * 1e9 + width)        # the grain reaches to the middle of the barrier
    assert ours == pytest.approx(exact, rel=0.1)


def test_collisions_change_only_thick_barriers():
    solve = lambda barrier, inside: te.PolycrystalModel(SILICON, 50e-9, barrier, barrier_collisions=inside).solve(500, 3e26)
    values = lambda barrier: [float(solve(barrier, inside).conductivity) for inside in (True, False)]
    thin, thick = values(te.GrainBarrier(0.15, 0.3e-9)), values(te.GrainBarrier(0.15, 8e-9))
    assert thin[0] == pytest.approx(thin[1], rel=0.01)
    assert thick[0] < 0.95 * thick[1]


# ---------------------------------------------------------------- a layer with a calculated barrier
def test_layer_between_lightly_doped_grains_is_a_rectangular_barrier():
    """So few carriers do not bend the bands over a few nm. Only the offset is left."""
    band, e, state = te.silicon().band, np.array([0.05, 0.14, 0.2, 0.4]), SILICON.state(300, 1e22)
    found = te.GrainLayer(3e-9, 0.15)(state)
    assert found.height == pytest.approx(0.15, abs=1e-3)
    np.testing.assert_allclose(found.transmission(band, e), te.GrainBarrier(0.15, 3e-9).transmission(band, e), rtol=0.02)


def test_trapped_carriers_in_lightly_doped_grains_bend_the_bands_like_a_parabola():
    """Full depletion needs a barrier of many kT."""
    found = te.GrainLayer(0, interface_carriers=4e16)(SILICON.state(300, 1e24))
    parabola = te.GrainBarrier.from_traps(4e16, 1e24, 11.7)
    assert found.height == pytest.approx(parabola.height, abs=0.03)                     # about kT is missing there
    assert found.width == pytest.approx(parabola.width, rel=0.1)
    e = np.array([0.1, 0.4, 0.7])
    np.testing.assert_allclose(found.transmission(SPHERE, e + found.height - parabola.height), parabola.transmission(SPHERE, e),
                               atol=0.05)


def test_undoped_layer():
    """The layer without dopants that docs/grain_boundaries.md describes, against the crystal."""
    phonons = [te.AcousticPhonons(), te.IntervalleyPhonons()]
    clean, same, doped = (te.GrainLayer(5e-9, scattering=x, doping=n) for x, n in ((phonons, 0), (None, 0), (None, 3e26)))
    crystal = SILICON.solve(500, 3e26)
    solve = lambda layer: te.PolycrystalModel(SILICON, 100e-9, layer).solve(500, 3e26)
    r = solve(clean)
    assert r.conductivity / crystal.conductivity == pytest.approx(0.553, abs=0.002)
    assert r.seebeck / crystal.seebeck == pytest.approx(1.305, abs=0.004)
    assert 0.9 * r.conductivity < solve(same).conductivity < r.conductivity              # dopants in the layer cost a little more
    everything = te.GrainLayer(5e-9, scattering=SILICON.scattering)
    assert solve(everything).conductivity == pytest.approx(solve(same).conductivity, rel=1e-3)
    assert solve(doped).conductivity == pytest.approx(crystal.conductivity, rel=2e-3)    # no barrier is left
    # more electrons make the barrier higher
    heights = [clean(SILICON.state(500, n)).height for n in (3e25, 1e26, 3e26)]
    assert np.all(np.diff(heights) > 0.02)


def test_slices_of_a_layer_are_thin_enough(monkeypatch):
    band, state, e = te.silicon().band, SILICON.state(500, 3e26), np.array([0.1, 0.17, 0.3])
    coarse = te.GrainLayer(5e-9)(state).transmission(band, e)
    monkeypatch.setattr(polycrystal, "SLICE", 0.06e-9)
    np.testing.assert_allclose(te.GrainLayer(5e-9)(state).transmission(band, e), coarse, rtol=0.02)
    for bad in ({"thickness": -1e-9}, {"thickness": 0}):
        with pytest.raises(ValueError):
            te.GrainLayer(**bad)
    with pytest.raises(ValueError):
        te.GrainLayer(1e-9, coverage=2)(state)


# ---------------------------------------------------------------- limits of the grain
def test_no_barrier_gives_the_crystal():
    crystal = SILICON.solve([300, 900], [1e24, 3e26])
    for exchange in (True, False):
        r = te.PolycrystalModel(SILICON, 20e-9, te.GrainBarrier(0, 1e-9), exchange).solve([300, 900], [1e24, 3e26])
        for key in ("conductivity", "seebeck", "thermal_conductivity", "mean_energy"):
            np.testing.assert_allclose(getattr(r, key), getattr(crystal, key), rtol=2e-3)


def test_landauer_prefactor():
    """Electrons in random directions, without energy exchange: 1/path = 1/bulk path + (4/3) (1 - T)/(T L), arXiv:0908.2252."""
    path, size, passed = 10e-9, 40e-9, 0.3
    material = te.Material("test", SPHERE, 12.0)
    model = te.TransportModel(material, te.GrainBoundaries(path))
    r = te.PolycrystalModel(model, size, Passes(lambda e: passed), directions="random").solve(300, 1e25)
    expected = 1 / (1 + 4 / 3 * path * (1 - passed) / (passed * size))
    assert r.conductivity / model.solve(300, 1e25).conductivity == pytest.approx(expected, rel=1e-4)


def test_threshold_without_exchange_is_ideal_filtering():
    threshold = 0.15
    r = te.PolycrystalModel(SILICON, 1e-6, Passes(lambda e: (e > threshold) * 1.0), energy_exchange=False).solve(500, 3e26)
    ideal = te.ideal_filtering(SILICON, 500, 3e26, [threshold])
    assert r.conductivity == pytest.approx(ideal["conductivity"][0], rel=0.01)
    assert r.seebeck == pytest.approx(ideal["seebeck"][0], rel=0.01)


def test_wide_grains_keep_their_seebeck_coefficient():
    """Far beyond the relaxation length, resistances add for all electrons together, and filtering is lost."""
    barrier = te.GrainBarrier(0.2, 4e-9)
    model = te.PolycrystalModel(SILICON, 3e-6, barrier)
    assert 5e-9 < model.energy_relaxation_length(500, 3e26) < 30e-9
    bulk, r = SILICON.solve(500, 3e26), model.solve(500, 3e26)
    frozen = te.PolycrystalModel(SILICON, 3e-6, barrier, energy_exchange=False).solve(500, 3e26)
    assert r.seebeck == pytest.approx(bulk.seebeck, rel=0.02)
    assert abs(frozen.seebeck) > 1.1 * abs(bulk.seebeck)
    # the resistance of one boundary no longer depends on the size of the grain
    wider = te.PolycrystalModel(SILICON, 6e-6, barrier).solve(500, 3e26)
    extra = [L * (1 / x.conductivity - 1 / bulk.conductivity) for L, x in ((3e-6, r), (6e-6, wider))]
    assert extra[0] == pytest.approx(extra[1], rel=0.02, abs=0)


@pytest.mark.parametrize("size", [10e-9, 100e-9, 2e-6])
def test_equation_of_the_grain(size):
    """The profile solves the equation and its boundary condition, and its mean flow gives the coefficients."""
    model = te.PolycrystalModel(SILICON, size, te.GrainBarrier(0.15, 5e-9))
    eq, r = model.equation(500, 3e26), model.solve(500, 3e26)
    inside = eq.response()
    assert Q * inside.sum() == pytest.approx(r.conductivity)
    assert -(inside @ eq.excess).sum() / inside.sum() / 500 == pytest.approx(r.seebeck)
    for force in (np.ones(eq.energy.size), eq.excess):
        mean = inside @ force
        chi, flow = eq.profile([-size / 2, size / 2], force)
        np.testing.assert_allclose(chi[0], -chi[1])
        known = eq.grain > 1e-9 * eq.grain.max()
        np.testing.assert_allclose(flow[1][known], (2 * eq.boundary * chi[1])[known], atol=1e-7 * flow[1].max())
        x, h = np.linspace(-0.45, 0.45, 7) * size, 1e-4 * min(size, 1e-8)
        (chi, _), (_, ahead), (_, behind) = (eq.profile(x + d, force) for d in (0, h, -h))
        loss = chi @ eq.exchange                                                     # = -d(flow)/dx
        np.testing.assert_allclose((behind - ahead) / (2 * h), loss, atol=1e-4 * np.abs(loss).max())
        nodes, weights = np.polynomial.legendre.leggauss(60)
        average = weights / 2 @ eq.profile(nodes * size / 2, force)[1]
        np.testing.assert_allclose(average, mean, atol=1e-3 * np.abs(mean).max())
        np.testing.assert_allclose(mean, eq.grain * force - 2 / size * eq.grain * eq.profile(size / 2, force)[0][0],
                                   atol=1e-7 * np.abs(mean).max())


def test_bounds_on_the_conductivity():
    """At fixed grains and boundaries, exchange of energy only raises F Lambda F, up to the limit of one common level."""
    eq = te.PolycrystalModel(SILICON, 1e-7, te.GrainBarrier(0.15, 5e-9)).equation(500, 3e26)
    lower, middle, upper = (eq.response(x) for x in ("none", "phonons", "full"))
    stronger = dataclasses.replace(eq, exchange=2 * eq.exchange).response()
    for force in (np.ones(eq.energy.size), eq.excess, eq.excess ** 2, np.sin(eq.excess / 0.05)):
        values = [force @ m @ force for m in (lower, middle, stronger, upper)]
        assert np.all(np.diff(values) > 0)
    frozen = te.PolycrystalModel(SILICON, 1e-7, te.GrainBarrier(0.15, 5e-9), energy_exchange=False).solve(500, 3e26)
    assert Q * lower.sum() == pytest.approx(frozen.conductivity)
    bulk = SILICON.solve(500, 3e26)
    assert -(upper @ eq.excess).sum() / upper.sum() / 500 == pytest.approx(bulk.seebeck, rel=1e-3)
    with pytest.raises(ValueError):
        eq.response("some")
    with pytest.raises(ValueError):
        eq.profile(6e-8)


def test_temperature_drop_at_the_boundary():
    """Where few electrons pass, the Seebeck coefficients of grain and interface count by their temperature drops."""
    barrier, share = Passes(lambda e: 1e-3 / (1 + np.exp(-(e - 0.2) / 0.03))), 0.3
    plain, moved = (te.PolycrystalModel(SILICON, 3e-6, barrier, boundary_temperature_drop=x).solve(500, 3e26) for x in (0, share))
    state = SILICON.state(500, 3e26)
    e = state.energy[::5]
    passed = np.interp(state.energy, e, barrier.transmission(state.band, e))
    interface = state.dos * state.velocity * state.window * passed / (1 - passed)
    mean = state.integrate(interface * state.energy) / state.integrate(interface)
    own = -(mean - state.fermi_level) / 500
    assert moved.conductivity == pytest.approx(plain.conductivity)
    assert moved.seebeck == pytest.approx((1 - share) * SILICON.solve(500, 3e26).seebeck + share * own, rel=0.02)


def test_phonons_that_exchange_energy():
    """The rate of absorption, weighted with the electrons that start, must equal that of emission from the upper energy."""
    polar = te.TransportModel(te.gallium_arsenide(), te.PolarOpticalPhonons())
    for model, mechanism in ((SILICON, te.IntervalleyPhonons()), (polar, te.PolarOpticalPhonons())):
        s = model.state(300, 1e24)
        absorbed = sum(s.integrate(s.dos * s.window * r) for _, r in mechanism.exchange(s))
        both = s.integrate(s.dos * s.window * mechanism.rate(s))
        assert both == pytest.approx(2 * absorbed, rel=0.01)
    assert te.PolycrystalModel(te.TransportModel(te.silicon(), te.AcousticPhonons()), 1e-8, LAYER).energy_relaxation_length(
        300, 1e25) == np.inf


# ---------------------------------------------------------------- an independent solution
def angles_and_energies(model, size, passed, temperature, density, phonon, cells=80, order=12, per_phonon=6,
                        frozen=False, lifetimes=False):
    """Conductivity and Seebeck coefficient from the Boltzmann equation on a grid of positions, directions and energies.

    Nothing is averaged over directions. ``passed`` is a function of the energy, or a barrier that lets fewer electrons pass the
    flatter they arrive. With ``frozen``, electrons collide as often but keep their energy. Above 200 nm the result needs more
    ``cells``: 640 are enough up to 700 nm.
    With ``lifetimes``, the function returns the energies and the lifetime of the boundaries at each of them.
    """
    state = model.state(temperature, density)
    energy = (np.arange(int(1.1 / phonon * per_phonon)) + 0.5) * phonon / per_phonon
    at = lambda y: np.interp(energy, state.energy, y)
    weight, speed = at(state.dos * state.window), at(state.velocity)
    exchange = np.zeros((energy.size,) * 2)
    (_, rate), = next(m for m in model.scattering if m.exchange(state)).exchange(state)
    low = np.arange(energy.size - per_phonon)
    exchange[low, low + per_phonon] = at(rate)[low]
    exchange[low + per_phonon, low] = at(rate)[low] * weight[low] / np.maximum(weight[low + per_phonon], 1e-300)
    elastic = at(sum(m.rate(state) for m in model.scattering if not m.exchange(state)))
    total = elastic + exchange.sum(axis=1)
    if frozen:
        elastic, exchange = total, np.zeros(exchange.shape)
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = x[order // 2:], w[order // 2:] / 2
    width = np.diff(size * (1 + np.sin(np.pi * (np.linspace(0, 1, cells + 1) - 0.5))) / 2)
    fade = np.exp(-(total / speed)[:, None, None] * width / x[:, None])
    mean = (1 - fade) / ((total / speed)[:, None, None] * width / x[:, None])
    if isinstance(passed, te.GrainBarrier):
        go = passed.transmission_by_direction(SPHERE, energy, x, [1 / SPHERE.longitudinal_mass])[:, 0]
    else:
        go = passed(energy)[:, None]
    back = 1 - go

    def fly(phi, force):
        source = ((elastic[:, None] * phi + exchange @ phi) / total[:, None])[:, None, :]
        push = (force * speed / total)[:, None, None] * x[:, None]
        sources = source - push, (source + push)[..., ::-1]                      # to the right, and to the left in flight order
        fades, means = (fade, fade[..., ::-1]), (mean, mean[..., ::-1])

        def run(start, side):
            inside = np.empty(fade.shape)
            for i in range(cells):
                s = sources[side][..., i]
                inside[..., i] = s + (start - s) * means[side][..., i]
                start = s + (start - s) * fades[side][..., i]
            return start, inside

        ends, survive = [run(np.zeros(fade.shape[:2]), side)[0] for side in (0, 1)], fade.prod(axis=2)
        # what leaves one grain enters the next one or is reflected
        a, b = 1 - go * survive, -back * survive
        r = [go * ends[0] + back * ends[1], go * ends[1] + back * ends[0]]
        starts = (a * r[0] - b * r[1]) / (a ** 2 - b ** 2), (a * r[1] - b * r[0]) / (a ** 2 - b ** 2)
        right, left = run(starts[0], 0)[1], run(starts[1], 1)[1][..., ::-1]
        return np.einsum("m,nmi->ni", w, right + left), np.einsum("m,nmi,i->n", w * x, right - left, width) / size

    shape, zero = (energy.size, cells), np.zeros(energy.size)

    def matrix(v):
        v = v.reshape(shape)
        # a constant may be added to the solution, to each energy on its own if they do not mix; its mean is set to zero
        mean = (v @ width)[:, None] / size if frozen else (weight @ v @ width) / (weight.sum() * size)
        return (v - fly(v, zero)[0] + mean).ravel()

    force = np.ones(energy.size)
    n = energy.size * cells
    start = fly(np.zeros(shape), force)[0].ravel()
    found, failed = gmres(LinearOperator((n, n), matrix, dtype=float), start, rtol=1e-6, restart=200)
    assert not failed
    current = -weight * speed * fly(found.reshape(shape), force)[1] * phonon / per_phonon
    if lifetimes:
        crystal = weight * speed ** 2 / 3 / total * phonon / per_phonon
        return energy, 1 / total / (crystal / current - 1)
    return Q * current.sum(), -(current @ energy / current.sum() - state.fermi_level) / temperature


def one_phonon_model(phonon):
    """A spherical valley with acoustic phonons and one optical phonon, energy in eV."""
    material = te.Material("test", SPHERE, 12.0, mass_density=2329.0, sound_velocity=9000.0, acoustic_deformation_potential=9.0,
                           intervalley_phonons=(te.IntervalleyPhonon(1.2e11, phonon / K_B, 1),))
    return te.TransportModel(material, [te.AcousticPhonons(), te.IntervalleyPhonons()])


def smooth_step(height):
    return lambda e: 0.9 / (1 + np.exp(-(e - height) / 0.02)) + 1e-4


@pytest.mark.parametrize("points", [201, 401, 2001])
def test_every_energy_loses_as_much_energy_as_its_phonons_carry_away(points, monkeypatch):
    """M @ E is the net loss of energy at each energy, the sum of hbar w (emission - absorption).

    Phonons that end between two grid points cost up to 5 %. Uneven weights, as in Simpson's rule, cost up to half the loss.
    """
    monkeypatch.setattr(polycrystal, "STEP", 2000 // (points - 1))
    crystal = te.bulk_silicon_model()
    state, step = crystal.state(500, 3e26), polycrystal.STEP
    eq = te.PolycrystalModel(crystal, 100e-9, te.GrainBarrier(0.15, 5e-9)).equation(500, 3e26)
    phonons = next(m for m in crystal.scattering if m.exchange(state))
    loss = sum(w * (emitted - absorbed) for w, absorbed, emitted in phonons._channels(state))[::step]
    size = sum(w * (emitted + absorbed) for w, absorbed, emitted in phonons._channels(state))[::step]
    found = eq.exchange @ eq.energy / np.where(eq.weight > 0, eq.weight * (state.dos * state.window)[::step], 1)
    away = (eq.energy > 0.08) & (eq.energy < 0.6)                            # from the edge, where emission starts with a step
    assert np.abs((found - loss) / size)[away].max() < 0.08


@pytest.mark.parametrize("size, height", [(80e-9, 0.25), (400e-9, 0.25), (200e-9, 0.15)])
def test_exchange_on_a_grid_that_phonons_connect_exactly(size, height):
    """The same equation on even energies, one phonon 12 steps apart, so that nothing is interpolated between grid points."""
    phonon, steps, passed = 0.06, 12, smooth_step(height)
    model, state = one_phonon_model(phonon), one_phonon_model(phonon).state(500, 3e25)
    energy = (np.arange(20 * steps) + 0.5) * phonon / steps
    at = lambda y: np.interp(energy, state.energy, y)
    weight, grain, share = at(state.dos * state.window), at(model.kernel(state)), passed(energy)
    boundary = weight * at(state.velocity) / 4 * share / (1 - share)
    (_, rate), = te.IntervalleyPhonons().exchange(state)
    low, moved = np.arange(energy.size - steps), (weight * at(rate))[:-steps]
    exchange = np.zeros((energy.size,) * 2)
    for i, j, sign in ((low, low, 1), (low + steps, low + steps, 1), (low, low + steps, -1), (low + steps, low, -1)):
        exchange[i, j] += sign * moved
    eq = te.GrainEquation(energy, energy - state.fermi_level, np.ones(energy.size), grain, boundary, exchange, size)
    exact = eq.response().sum() / eq.response("none").sum()
    ours = [te.PolycrystalModel(model, size, Passes(passed), x, directions="random").solve(500, 3e25).conductivity
            for x in (True, False)]
    assert exact > 1.15
    assert ours[0] / ours[1] == pytest.approx(exact, rel=1e-3)


def test_exchange_alone_raises_the_conductivity():
    """Electrons collide as often in both cases. Only whether optical phonons change their energy differs."""
    phonon, passed = 0.06, smooth_step(0.25)
    model, where = one_phonon_model(phonon), (500, 3e25)
    direct = [angles_and_energies(model, 80e-9, passed, *where, phonon, frozen=x)[0] for x in (False, True)]
    ours = [te.PolycrystalModel(model, 80e-9, Passes(passed), x).solve(*where).conductivity for x in (True, False)]
    assert direct[0] / direct[1] == pytest.approx(1.21, abs=0.01)
    assert ours[0] / ours[1] == pytest.approx(direct[0] / direct[1], abs=0.015)


@pytest.mark.parametrize("size", [5e-9, 20e-9, 80e-9])
def test_against_a_solution_with_angles(size):
    phonon = 0.06
    model, passed = one_phonon_model(phonon), smooth_step(0.15)
    r = te.PolycrystalModel(model, size, Passes(passed)).solve(500, 3e25)
    sigma, seebeck = angles_and_energies(model, size, passed, 500, 3e25, phonon)
    assert r.conductivity == pytest.approx(sigma, rel=0.025)
    assert r.seebeck == pytest.approx(seebeck, rel=0.015)


@pytest.mark.parametrize("width, size, sigma_off, seebeck_off", [(0.5e-9, 20e-9, 0.005, 0.005), (5e-9, 80e-9, 0.03, 0.04)])
def test_all_directions_against_a_solution_with_angles(width, size, sigma_off, seebeck_off):
    """Barriers that stop mainly electrons which fly almost along them. The mean free path is 30 nm."""
    model, barrier, where = one_phonon_model(0.06), te.GrainBarrier(0.15, width), (500, 3e25)
    sigma, seebeck = angles_and_energies(model, size, barrier, *where, 0.06, order=24)
    ours, random = (te.PolycrystalModel(model, size, barrier, barrier_collisions=False, directions=x).solve(*where)
                    for x in ("all", "random"))
    assert ours.conductivity == pytest.approx(sigma, rel=sigma_off)
    assert ours.seebeck == pytest.approx(seebeck, rel=seebeck_off)
    assert random.conductivity < 0.92 * sigma


# ---------------------------------------------------------------- the boundaries as a scattering rate
def test_lifetime_without_exchange():
    """Random directions give 1/tau = (4/3) (v/L) (1 - T)/T: a boundary is one more rate at each energy."""
    model, passed = one_phonon_model(0.06), smooth_step(0.15)
    for size in (50e-9, 100e-9):
        grains = te.PolycrystalModel(model, size, Passes(passed), energy_exchange=False, directions="random")
        energy, crystal, boundary = grains.lifetimes(500, 3e25)
        rate = 4 / 3 * SPHERE.velocity(energy) / size * (1 - passed(energy)) / passed(energy)
        assert boundary == pytest.approx(1 / rate, rel=1e-4, abs=0)
        state = model.state(500, 3e25)
        assert crystal == pytest.approx(np.interp(energy, state.energy, model.lifetime(state)), abs=0)


def test_lifetime_against_a_solution_with_angles():
    """With exchange. The lifetimes differ most where the boundaries hardly matter and a small difference decides."""
    model, passed, size = one_phonon_model(0.06), smooth_step(0.25), 80e-9
    energy, direct = angles_and_energies(model, size, passed, 500, 3e25, 0.06, cells=160, lifetimes=True)
    where, _, ours = te.PolycrystalModel(model, size, Passes(passed)).lifetimes(500, 3e25)
    here = (energy > 0.05) & (energy < 0.4)
    assert direct[here].max() > 100 * direct[here].min()
    assert np.exp(np.interp(energy, where, np.log(ours)))[here] == pytest.approx(direct[here], rel=0.12, abs=0)


@pytest.mark.parametrize("size", [20e-9, 100e-9])
def test_lifetime_gives_the_conductivity_and_the_seebeck_coefficient(size):
    """Integrated like any other lifetime, as another code would do it. The heat that electrons conduct comes out too low."""
    layer = te.GrainLayer(5e-9, scattering=[te.AcousticPhonons(), te.IntervalleyPhonons()])
    model, state = te.PolycrystalModel(SILICON, size, layer), SILICON.state(500, 3e26)
    energy, crystal, boundary = model.lifetimes(500, 3e26)
    assert np.all(boundary > 0)
    flux = np.interp(energy, state.energy, state.dos * state.velocity ** 2 / 3 * state.window)
    sigma, seebeck, heat, _ = te.coefficients(energy, flux / (1 / crystal + 1 / boundary), state.fermi_level, 500)
    r = model.solve(500, 3e26)
    assert sigma == pytest.approx(r.conductivity, rel=1e-3)
    assert seebeck == pytest.approx(r.seebeck, rel=1e-3)
    assert heat < 0.8 * r.thermal_conductivity


# ---------------------------------------------------------------- measurements
def test_measured_polycrystalline_silicon():
    """Hall mobility of phosphorus-doped films, Nano Express 2, 010037 (2021): 9.2 cm2/Vs as deposited, 35.4 annealed.

    The crystals measure 12 nm and 97 nm. Mandurah, Saraswat & Kamins (1981) fitted the barrier to other phosphorus-doped films:
    0.66 eV above the Fermi level, 6.4 angstrom wide. To test the boundaries alone, the model gives the loss against a crystal,
    and the mobility of the crystal is measured.
    """
    def layer(state):
        return te.GrainBarrier(0.66 + float(state.fermi_level), 0.64e-9)

    for density, size, measured, low, high in ((8.1e25, 12e-9, 9.2, 1.7, 2.2), (2.4e26, 97e-9, 35.4, 1.0, 1.3)):
        crystal = SILICON.solve(300, density).conductivity
        kept = te.PolycrystalModel(SILICON, size, layer).solve(300, density).conductivity / crystal
        assert low < kept * te.datasets.silicon_mobility_fit(density) * 1e4 / measured < high
        # the size of the grains alone, or a weak potential, leave far too much
        simple = SILICON.with_(te.GrainBoundaries(size)).solve(300, density).conductivity / crystal
        assert simple > 1.2 * kept
