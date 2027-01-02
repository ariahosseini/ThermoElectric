"""Golden-rule scattering by flat grain boundaries, against closed forms, the wave equation and the Boltzmann equation."""
import warnings
from dataclasses import dataclass

import numpy as np
import pytest
from scipy.special import sici

import ThermoElectric as te
from ThermoElectric.constants import HBAR_J, M_E, Q
from ThermoElectric.scattering.ellipsoid import normal_masses

MASS = 0.26
SPHERE = te.EllipsoidalBand(MASS, MASS, 1)
UNIT = HBAR_J ** 2 / (MASS * M_E * Q)                        # hbar^2/m, eV m^2


@dataclass(frozen=True)
class Decay(te.GrainBarrier):
    """A layer with the potential U exp(-|z|/z0), like that of the discs of ``BoundaryPotential``. ``width`` is 16 z0."""

    def profile(self, number=160):
        step, z0 = self.width / number, self.width / 16
        z = np.abs((np.arange(number) + 0.5) * step - self.width / 2)
        return self.height * np.exp(-z / z0) * np.sinh(step / 2 / z0) / (step / 2 / z0), step


def reflection(barrier, energy, mass=MASS):
    """Probability to reflect an electron that flies straight at the barrier, from the wave equation."""
    heights, thickness = barrier.profile()
    k = lambda e: np.sqrt(2 * mass * M_E * Q * (np.asarray(energy, dtype=float) - e) + 0j) / HBAR_J
    wave, slope = 1 + 0j, 1j * k(0)
    for v in heights[::-1]:                                   # from the transmitted wave back to the incoming one
        inside = k(v + 1e-9)
        c, s = np.cos(inside * thickness), np.sin(inside * thickness)
        wave, slope = wave * c - slope * s / inside, slope * c + wave * inside * s
    return 1 - 4 / np.abs(wave + slope / (1j * k(0))) ** 2


def boltzmann_rate(reflect, path, size, cells=160):
    """Inverse mean free path (1/m) that flat boundaries at a distance ``size`` add to the one of the crystal, ``path``.

    The Boltzmann equation is solved for all positions and directions at one energy. ``reflect`` gives the probability of
    reflection for each cosine of the angle to the normal. Collisions in the crystal send electrons in all directions.
    """
    edges = np.r_[0, np.geomspace(1e-4, 1, 13)]               # electrons that fly along the boundary need a fine grid
    x, w = np.polynomial.legendre.leggauss(8)
    half = np.diff(edges) / 2
    mu, weight = (edges[:-1, None] + half[:, None] * (1 + x)).ravel(), (half[:, None] * w).ravel()
    width = np.diff(size * (1 - np.cos(np.pi * np.linspace(0, 1, cells + 1))) / 2)
    thick = width / (path * mu[:, None])
    fade, mean = np.exp(-thick), -np.expm1(-thick) / thick
    survive = fade.prod(axis=1)

    def solve(reflected):
        keep = 1 - 2 * reflected                              # what flies left is the mirror image of what flies right, times -1

        def fly(level, force):
            source, flow = level + force * (mu * path)[:, None], np.empty(thick.shape)

            def run(start):
                for i in range(cells):
                    flow[:, i] = source[:, i] + (start - source[:, i]) * mean[:, i]
                    start = source[:, i] + (start - source[:, i]) * fade[:, i]
                return start

            first = keep * run(np.zeros(mu.size)) / (1 - keep * survive)
            last = run(first)
            return weight @ (flow - flow[:, ::-1]) / 2, weight * mu @ (first + last) / 2

        odd = [np.r_[v, -v[::-1]] for v in np.eye(cells // 2)]
        matrix = np.eye(cells // 2) - np.array([fly(v, 0)[0][:cells // 2] for v in odd]).T
        level = np.linalg.solve(matrix, fly(np.zeros(cells), 1)[0][:cells // 2])
        return 1 / (3 * fly(np.r_[level, -level[::-1]], 1)[1])

    return solve(np.broadcast_to(reflect(mu), mu.shape)) - solve(np.zeros(mu.size))


def boundary_rates(barrier, energy, path=10e-9, size=100e-9, **options):
    """Inverse mean free paths of the boundaries: golden rule, Boltzmann equation, and electrons in random directions."""
    s = te.carrier_state(te.Material("test", SPHERE, 12.0), 300, 1e25)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        golden = np.interp(energy, s.energy[1:], (te.BornBoundaries(size, barrier).rate(s) / np.maximum(s.velocity, 1))[1:])
    passed = barrier.transmission(SPHERE, energy)
    return (golden, boltzmann_rate(lambda mu: reflection(barrier, energy * mu ** 2), path, size, **options),
            4 / 3 * (1 - passed) / (passed * size))


# ---------------------------------------------------------------- the formula
def test_reflection_against_the_wave_equation():
    e = np.array([0.03, 0.1, 0.4])
    weak = te.GrainBarrier(1e-4, 3e-9)
    np.testing.assert_allclose(te.born_reflection(weak, e, MASS), reflection(weak, e), rtol=0.01)
    # a thin layer: the golden rule gives R / (1 - R) at any height
    thin = te.GrainBarrier(3.0, 0.02e-9)
    exact = reflection(thin, e)
    assert exact[0] > 0.1
    np.testing.assert_allclose(te.born_reflection(thin, e, MASS), exact / (1 - exact), rtol=0.01)
    # a thick one: more than 1, and nothing at all where the exact result is nearly 1
    thick = te.GrainBarrier(0.15, 5e-9)
    np.testing.assert_allclose(te.born_reflection(thick, [0.02, 0.1], MASS), [13.0, 0.393], rtol=0.01)
    assert te.born_reflection(thick, UNIT / 2 * (np.pi / 5e-9) ** 2, MASS) < 1e-20
    assert reflection(thick, 0.0579) > 0.99


def test_rate_in_a_spherical_valley():
    """Closed form for a rectangular barrier, and its limit for a thin one."""
    s = te.carrier_state(te.Material("test", SPHERE, 12.0), 300, 1e25)
    k, v, size = s.band.wavevector(s.energy[1:]), s.velocity[1:], 40e-9
    for height, width in ((0.001, 5e-9), (0.05, 0.05e-9)):
        x = 2 * k * width
        cin = np.where(x < 1e-2, x ** 2 / 4, np.euler_gamma + np.log(x) - sici(x)[1])
        expected = 3 * (height * Q / (HBAR_J * k)) ** 2 * cin / (v * size)
        rate = te.BornBoundaries(size, te.GrainBarrier(height, width)).rate(s)[1:]
        np.testing.assert_allclose(rate, expected, rtol=2e-3)
    np.testing.assert_allclose(rate[:400], 3 * (0.05 * 0.05e-9 * Q / HBAR_J) ** 2 / (v * size)[:400], rtol=2e-3)


@pytest.mark.parametrize("band", [SPHERE, te.silicon().band])
def test_wide_inclusions_become_boundaries(band):
    """Plates of side a, scattered by as inclusions. Their edges add a part that falls as 1/a, which two sizes remove."""
    size, width, height, e = 50e-9, 1e-9, 0.02, np.array([0.1])
    found = []
    for side in (20e-9, 40e-9):
        plates = te.OrientedInclusions("box", (side, side, width), width / size, height, current="z")
        scale = np.array([plates._scale(band, axis)[2] for axis in range(3)]) ** -2
        found.append(scale @ [plates._born(band, e, axis)[2, 0] for axis in range(3)] / scale.sum())
    s = te.carrier_state(te.Material("test", band, 12.0), 300, 1e25)
    boundaries = te.BornBoundaries(size, te.GrainBarrier(height, width))
    if band is SPHERE:
        expected = np.interp(0.1, s.energy, boundaries.rate(s))
    else:                                                     # valleys along x, y and z only, as for the plates
        k, v, rates = band.wavevector(0.1), band.scattering_velocity(0.1), []
        for mass in (band.longitudinal_mass, band.transverse_mass):
            x, stretch = 2 * k * np.sqrt(mass / band.dos_mass) * width, np.sqrt(mass / band.dos_mass)
            cin = np.euler_gamma + np.log(x) - sici(x)[1]
            rates.append(3 * (height * Q / (HBAR_J * k * stretch)) ** 2 * cin * stretch / (v * size))
        expected = (rates[0] / band.longitudinal_mass + 2 * rates[1] / band.transverse_mass) / (
            1 / band.longitudinal_mass + 2 / band.transverse_mass)
    assert 2 * found[1] - found[0] == pytest.approx(expected, rel=0.015)


def test_wide_discs_become_a_layer():
    """Minnich et al. (2009) cover the boundary with discs. Wide ones scatter like a layer of the same area and potential."""
    height, decay, distance, e = 0.045, 2e-9, 100e-9, np.array([0.02, 0.05, 0.1, 0.2])
    s = te.carrier_state(te.Material("test", SPHERE, 12.0), 300, 1e25)
    weak = te.BornBoundaries(distance, Decay(height / 100, 16 * decay)).rate(s)               # the golden rule goes as U^2
    layer = 1e4 * np.interp(e, s.energy, weak)
    k, v = SPHERE.wavevector(e), SPHERE.velocity(e)
    closed = 12 * (height * decay * Q / HBAR_J) ** 2 / (v * distance * (1 + (2 * k * decay) ** 2))
    np.testing.assert_allclose(layer, closed, rtol=0.01)
    size = 4 * np.pi / 3 * distance                           # 4 pi / size of area per volume, turned in all directions
    discs = [np.interp(e, s.energy, te.BoundaryPotential(size, height, r, decay, coverage=1).rate(s)) for r in (20e-9, 40e-9)]
    assert np.all(discs[1] > 1.05 * closed)
    np.testing.assert_allclose(2 * discs[1] - discs[0], closed, rtol=0.015)                  # their edges add a part like 1/r


def test_orientations_of_the_valleys():
    """A thin layer: 3 (U w)^2 / (hbar^2 v L) for the speed in each direction, each with its share 1/m_n in the conductivity."""
    band, s = te.silicon().band, te.carrier_state(te.silicon(), 300, 1e25)
    inverse, flux = normal_masses(band)
    share = flux * np.sqrt(inverse)
    fastest = band.scattering_velocity(s.energy[1:])[:, None] * np.sqrt(band.dos_mass * inverse)
    expected = 3 * (0.1 * 0.01e-9 * Q / HBAR_J) ** 2 / (30e-9 * fastest) @ share / share.sum()
    rate = te.BornBoundaries(30e-9, te.GrainBarrier(0.1, 0.01e-9)).rate(s)[1:]
    np.testing.assert_allclose(rate, expected, rtol=3e-3)
    # an orientation counts as in the mean square speed
    assert share @ np.ones(share.size) / (flux / np.sqrt(inverse)).sum() == pytest.approx(1 / band.conductivity_mass)


# ---------------------------------------------------------------- where it holds
def test_boltzmann_equation_for_known_boundaries():
    """Mayadas & Shatzkes' 3/2 for weak reflection in all directions, Landauer's 4/3 for strong one."""
    for reflected, factor in ((1e-3, 1.5), (0.99, 4 / 3)):
        rate = boltzmann_rate(lambda mu, r=reflected: r + 0 * mu, 5e-9, 100e-9)
        assert rate == pytest.approx(factor * reflected / (1 - reflected) / 100e-9, rel=0.01)


@pytest.mark.parametrize("width", [0.3e-9, 1e-9, 3e-9])
@pytest.mark.parametrize("energy", [0.05, 0.3])
def test_golden_rule_against_the_boltzmann_equation(width, energy):
    """The error depends on the height over hbar^2 / (m w^2) alone."""
    for strength, low, high in ((0.01, 0.97, 1.01), (0.25, 0.85, 0.95), (0.5, 0.74, 0.86)):
        golden, exact, _ = boundary_rates(te.GrainBarrier(strength * UNIT / width ** 2, width), energy)
        assert low < golden / exact < high


def test_strength_of_a_curved_barrier():
    """The parabola of trapped charge errs as much as a flat barrier of the same strength."""
    s, size = te.carrier_state(te.Material("test", SPHERE, 12.0), 300, 1e22), 100e-9
    flat = te.BornBoundaries(size, te.GrainBarrier(0.1, 1e-9)).strength(s)
    assert flat == pytest.approx(0.1 * 1e-18 / UNIT)
    unit = te.BornBoundaries(size, te.GrainBarrier(0.1, 3e-9, "depletion")).strength(s)
    golden, exact, _ = boundary_rates(te.GrainBarrier(0.1 * 0.5 / unit, 3e-9, "depletion"), 0.1)
    assert golden / exact == pytest.approx(0.8, abs=0.03)


def test_random_directions_hold_for_high_barriers_only():
    """The textbook formula lets electrons arrive from random directions. Weak barriers stop only those that fly along them."""
    golden, exact, random = boundary_rates(te.GrainBarrier(0.15, 5e-9), 0.1)
    assert random == pytest.approx(exact, rel=0.02)
    assert golden < 0.02 * exact
    golden, exact, random = boundary_rates(te.GrainBarrier(0.05, 0.5e-9), 0.1)
    assert golden == pytest.approx(exact, rel=0.04)
    assert 1.5 * exact < random < 3 * exact


# ---------------------------------------------------------------- all directions in PolycrystalModel
def added_by_boundaries(band, boundary, size=100e-9, path=10e-9, **options):
    """Energies and the inverse mean free path that PolycrystalModel adds at each, without exchange of energy."""
    model = te.TransportModel(te.Material("test", band, 12.0), te.GrainBoundaries(path))
    options = {"energy_exchange": False, "barrier_collisions": False} | options
    energy, _, lifetime = te.PolycrystalModel(model, size, boundary, **options).lifetimes(300, 1e25)
    state = model.state(300, 1e25)
    return energy, 1 / (lifetime * np.interp(energy, state.energy, state.velocity))


@pytest.mark.parametrize("height, width", [(0.05, 0.5e-9), (0.15, 0.5e-9), (0.3, 2e-9), (0.15, 5e-9)])
def test_polycrystal_against_the_boltzmann_equation(height, width):
    """A solution for all positions and directions, for boundaries that are far apart compared with the mean free path."""
    barrier = te.GrainBarrier(height, width)
    energy, ours = added_by_boundaries(SPHERE, barrier)
    for i in np.searchsorted(energy, (0.05, 0.1, 0.2)):
        assert ours[i] == pytest.approx(boltzmann_rate(lambda mu, e=energy[i]: reflection(barrier, e * mu ** 2), 10e-9, 100e-9),
                                        rel=3e-3)


@pytest.mark.parametrize("band", [SPHERE, te.silicon().band])
def test_polycrystal_has_the_golden_rule_as_its_limit(band):
    """Weak barriers give the golden rule, also in the valleys of silicon. Random directions give about four times as much."""
    barrier, s = te.GrainBarrier(0.001, 0.1e-9), te.carrier_state(te.Material("test", band, 12.0), 300, 1e25)
    golden = te.BornBoundaries(100e-9, barrier).rate(s)[1:] / s.velocity[1:]
    for directions, low, high in (("all", 0.998, 1.001), ("random", 3.5, 4.2)):
        energy, ours = added_by_boundaries(band, barrier, directions=directions)
        here = (energy > 0.03) & (energy < 0.4)
        ratio = ours[here] / np.interp(energy[here], s.energy[1:], golden)
        assert low < ratio.min() and ratio.max() < high


class Passes:
    """A boundary with the same probability to pass in all directions."""

    def __init__(self, share):
        self.share = share

    def transmission(self, band, energy):
        return np.full(energy.shape, self.share)


def test_limits_of_the_correction():
    """Opaque boundaries send electrons back in all directions: no correction. Weak ones: 3/2 (Mayadas & Shatzkes), not 4/3."""
    c, w = np.polynomial.legendre.leggauss(40)
    for band in (SPHERE, te.silicon().band, te.EllipsoidalBand(0.26, 0.26 * (1 + 1e-6), 6)):
        inverse = (c ** 2 / band.longitudinal_mass + (1 - c ** 2) / band.transverse_mass)        # for all orientations
        weak = 9 / 8 * (w @ inverse ** 1.5) * (w @ inverse ** 0.5) / (w @ inverse) ** 2
        for passed, factor in ((1e-4, 1), (1 - 1e-4, weak)):
            ours, random = (added_by_boundaries(band, Passes(passed), directions=x)[1][50] for x in ("all", "random"))
            assert ours / random == pytest.approx(factor, rel=1e-3)


def test_options_and_other_bands():
    model, barrier, silicon = te.bulk_silicon_model(), te.GrainBarrier(0.1, 2e-9, coverage=0.7), te.silicon().band
    with pytest.raises(ValueError, match="directions"):
        te.PolycrystalModel(model, 50e-9, barrier, directions="some")
    with pytest.raises(ValueError, match="EllipsoidalBand"):
        barrier.transmission_by_direction(object(), 0.1, np.array([0.5]), np.array([1.0]))
    # the average over directions, each with its share of the flux, is the usual probability
    (c, w), (inverse, flux), e = np.polynomial.legendre.leggauss(40), normal_masses(silicon), np.array([0.05, 0.12, 0.3])
    passed = barrier.transmission_by_direction(silicon, e, np.sqrt((c + 1) / 2), inverse)
    mean = np.einsum("emc,m,c->e", passed, flux / flux.sum(), w / 2)
    np.testing.assert_allclose(mean, barrier.transmission(silicon, e, order=40))


def test_warning_coverage_and_layers():
    model, where = te.bulk_silicon_model(), (500, 3e26)
    s = model.state(*where)
    with pytest.warns(UserWarning, match="PolycrystalModel"):
        te.BornBoundaries(50e-9, te.GrainBarrier(0.15, 5e-9)).rate(s)
    with pytest.raises(ValueError):
        te.BornBoundaries(0, te.GrainBarrier(0.15, 5e-9))
    thin = te.GrainBarrier(0.1, 0.4e-9)
    full, half = (te.BornBoundaries(50e-9, te.GrainBarrier(0.1, 0.4e-9, coverage=c)).rate(s) for c in (1, 0.5))
    np.testing.assert_allclose(half, full / 2)
    assert np.all(te.BornBoundaries(50e-9, te.GrainBarrier(0, 1e-9)).rate(s) == 0)
    assert np.all(np.isfinite(full))
    crystal = model.solve(*where).conductivity
    assert 0.9 * crystal < model.with_(te.BornBoundaries(50e-9, thin)).solve(*where).conductivity < crystal
    # a layer whose potential follows from Poisson's equation
    layer = te.GrainLayer(0.4e-9, offset=0.1)
    assert te.BornBoundaries(50e-9, layer).strength(s) < 0.5
    assert np.all(te.BornBoundaries(50e-9, layer).rate(s) > 0)
