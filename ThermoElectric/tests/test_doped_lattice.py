"""Phonons scattered by dopant atoms and by free carriers."""
import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import HBAR_J, K_B, M_E, Q
from ThermoElectric.lattice import ATOMS

SILICON = te.silicon()


def electrons(temperature, density, material=SILICON):
    return te.carrier_state(material, temperature, density)


def single(frequency, wave, branch, temperature=np.nan):
    """A spectrum of a few chosen phonons."""
    one = np.ones(len(frequency))
    return te.PhononSpectrum(1e-6 * np.linspace(1, 2, len(one)), one, temperature, frequency=np.array(frequency),
                             wave_number=np.array(wave), speed=8000 * one, branch=np.array(branch))


# ------------------------------------------------------------------ dopant atoms
def test_dopant_variance():
    n = 5e25
    share = n * (5.431e-10) ** 3 / 8
    assert te.dopant_variance("Ge", n, SILICON) == pytest.approx(share * ((72.63 / 28.0855 - 1) ** 2 + 31 * (0.05 / 1.17) ** 2))
    # twice the density, twice the strength; boron disturbs silicon far more than phosphorus does
    assert te.dopant_variance("B", 2 * n, SILICON) == pytest.approx(2 * te.dopant_variance("B", n, SILICON))
    assert te.dopant_variance("B", n, SILICON) > 10 * te.dopant_variance("P", n, SILICON)
    # in an alloy, a silicon atom is itself lighter and smaller than the average
    alloy = te.silicon_germanium(0.3)
    assert te.dopant_variance("Si", n, alloy) > 0 and te.dopant_variance("Si", n, SILICON) == 0
    with pytest.raises(ValueError, match="unknown dopant"):
        te.dopant_variance("Xx", n, SILICON)
    assert set("P As Sb B Al Ga".split()) < set(ATOMS)


def test_point_defects_against_rayleigh_and_klemens():
    """At low frequency the rate is V G w^4 / (4 pi v^3), with 3/v^3 the sum over the three branches (Klemens 1955)."""
    s = te.silicon_phonons(300)
    low = (s.frequency < 0.6e12) & (s.frequency > 0.1e12)
    omega = 2 * np.pi * s.frequency[low]
    slow = [np.median(2 * np.pi * s.frequency[low & (s.branch == b)] / s.wave_number[low & (s.branch == b)]) for b in (1, 2, 3)]
    expected = (5.431e-10) ** 3 / 8 * 1e-3 * omega ** 4 / (4 * np.pi) * np.mean([v ** -3.0 for v in slow])
    assert s.point_defect_rate(1e-3)[low] == pytest.approx(expected, rel=0.15)


def test_states_are_normalized():
    s = te.silicon_phonons(300)
    f, first = np.unique(s.frequency, return_index=True)
    assert np.trapezoid(s.states[first], f) == pytest.approx(1, abs=0.05)


# ------------------------------------------------------------------ free carriers
def test_carrier_rate_against_ziman():
    """Closed form for one spherical parabolic valley (Ziman, Phil. Mag. 1, 191 (1956))."""
    mass, potential, rho, t = 0.3, 6.0, 2329.0, 300.0
    m = te.Material("one valley", te.EllipsoidalBand(mass, mass), 11.7, mass_density=rho,
                    acoustic_deformation_potential=potential)
    for n in (1e23, 1e25, 3e26):
        s = electrons(t, n, m)
        q = np.array([2e8, 8e8, 2e9, 4e9])
        omega = 8430.0 * q
        kt, mk = K_B * t, mass * M_E
        least = HBAR_J ** 2 * (q / 2 - mk * omega / (HBAR_J * q)) ** 2 / (2 * mk) / Q
        x = (s.fermi_level - least) / kt
        filled = np.logaddexp(0, x) - np.logaddexp(0, x - HBAR_J * omega / Q / kt)
        exact = (potential * Q) ** 2 * mk ** 2 * kt * Q * q / (2 * np.pi * rho * HBAR_J ** 4 * omega) * filled
        rate = single(omega / (2 * np.pi), q, [3] * 4).carrier_rate(s)
        assert rate[:3] == pytest.approx(exact[:3], rel=5e-3)
        assert rate[3] == pytest.approx(exact[3], rel=0.03)


def test_carrier_rate_in_ellipsoidal_valleys_against_a_sum_over_states():
    """Golden rule summed over the wave vectors of electrons in the six real valleys, for random directions of the phonon."""
    random = np.random.default_rng(1)
    band, t, n = te.EllipsoidalBand(0.98, 0.19, 6), 300.0, 1e26
    m = SILICON.with_(band=band)
    s, count = electrons(t, n, m), 4_000_000
    q, omega = 1.2e9, 1.2e9 * 5000.0
    masses = np.array([0.98, 0.19, 0.19]) * M_E
    # draw k in the stretched valley, uniformly in a sphere that holds all electrons
    largest = band.wavevector(max(s.fermi_level, 0) + 14 * K_B * t)
    k = random.normal(size=(count, 3))
    k *= (largest * random.random(count) ** (1 / 3) / np.linalg.norm(k, axis=1))[:, None]
    direction = random.normal(size=(count, 3))
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    stretch = np.sqrt(masses / (band.dos_mass * M_E))
    before = HBAR_J ** 2 * np.sum((k * stretch) ** 2 / (2 * masses), axis=1)
    after = HBAR_J ** 2 * np.sum((k * stretch + q * direction) ** 2 / (2 * masses), axis=1)
    width = 1.5e-3 * Q
    delta = np.exp(-((after - before - HBAR_J * omega) / width) ** 2 / 2) / (np.sqrt(2 * np.pi) * width)
    kt = K_B * t * Q
    filled = 1 / (1 + np.exp((before - s.fermi_level * Q) / kt))
    filled = filled - 1 / (1 + np.exp((before + HBAR_J * omega - s.fermi_level * Q) / kt))
    volume = 4 / 3 * np.pi * largest ** 3 / (2 * np.pi) ** 3
    c2 = direction[:, 0] ** 2
    for branch, square in ((3, (1.01 + 8.84 * c2) ** 2), (1, 8.84 ** 2 * c2 * (1 - c2) / 2)):
        coupling = HBAR_J * square * Q ** 2 * q ** 2 / (2 * SILICON.mass_density * omega)
        expected = 6 * 2 * 2 * np.pi / HBAR_J * volume * np.mean(coupling * delta * filled)
        rate = single([omega / (2 * np.pi)], [q], [branch]).carrier_rate(s)[0]
        assert rate == pytest.approx(expected, rel=0.03)


def test_carriers_stop_only_long_waves():
    s = te.silicon_phonons(300)
    rate = s.carrier_rate(electrons(300, 1e25))
    assert np.all(rate >= 0) and np.all(rate[s.branch > 3] == 0)
    assert rate[s.wave_number > 6e9].max() < 1e-3 * rate.max()
    # at low frequency the rate is proportional to the frequency
    low = (s.branch == 3) & (s.frequency < 0.5e12)
    ratio = rate[low] / s.frequency[low]
    assert ratio.max() / ratio.min() < 1.1


# ------------------------------------------------------------------ doped silicon
def left(temperature, density, element="P", material=SILICON):
    s = te.silicon_phonons(temperature)
    return s.with_dopants(electrons(temperature, density, material), element).total / s.total


def test_doped_silicon_against_first_principles():
    """Dongre et al., J. Mater. Chem. A 8, 1273 (2020), 300 K: P takes 40 % at 1e20 and 80 % at 1e21, B over 60 % at 1e20."""
    assert left(300, 1e26) == pytest.approx(0.60, abs=0.03)
    assert left(300, 1e27) == pytest.approx(0.20, abs=0.12)
    assert left(300, 1e26, "B", te.silicon_holes()) == pytest.approx(0.40, abs=0.10)


def test_doped_silicon_against_measurements():
    # 3e20 boron, 300 K: 47 W/(m K) in total
    lattice = left(300, 3e26, "B", te.silicon_holes()) * te.silicon_phonons(300).total
    assert lattice == pytest.approx(46, rel=0.1)
    # 7e18 phosphorus, 300 K: 101 W/(m K) against 132 undoped
    assert left(300, 7e24) == pytest.approx(101 / 132, abs=0.07)


def test_light_doping_changes_nothing():
    assert left(300, 1e21) == pytest.approx(1, abs=2e-3)


def test_dopants_combine_with_pores_and_grains():
    s, state = te.silicon_phonons(800), electrons(800, 1e26)
    doped = s.with_dopants(state, "P")
    rate = s.carrier_rate(state) + s.point_defect_rate(te.dopant_variance("P", 1e26, SILICON))
    assert doped.total == pytest.approx(s.with_scattering(rate).total)
    assert s.with_grains(1e-7).with_dopants(state, "P").total == pytest.approx(doped.with_grains(1e-7).total)
    # small pores stop the same long mean free paths, so doping takes a smaller share from porous silicon
    pores = te.PorousLattice("sphere", (4e-9,), 0.05)
    assert pores.conductivity(doped) / pores.conductivity(s) > doped.total / s.total
    more = s.with_dopants(state, "P", density=5e26)                    # atoms that are not ionized count too
    assert more.total < doped.total


def test_wrong_input_is_refused():
    s = te.silicon_phonons(300)
    with pytest.raises(ValueError, match="400 K"):
        s.with_carriers(electrons(400, 1e25))
    with pytest.raises(ValueError, match="frequency"):
        te.PhononSpectrum([1.0], [1.0]).with_point_defects(1e-3)
    with pytest.raises(ValueError, match="one number for each"):
        te.PhononSpectrum([1.0], [1.0], frequency=[1.0, 2.0])
