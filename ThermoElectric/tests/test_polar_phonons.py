"""Polar optical phonons, and the Boltzmann equation solved over all energies."""
import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import EPS_0, HBAR_J, K_B, M_E, Q
from ThermoElectric.scattering import ellipsoid, phonons

GAAS = te.gallium_arsenide()
PARABOLIC = GAAS.with_(band=te.EllipsoidalBand(0.063, 0.063))
MASS = 0.063 * M_E
UNSCREENED = te.PolarOpticalPhonons(screening=False)


def contrast(material=PARABOLIC):
    return 1 / material.high_frequency_dielectric_constant - 1 / material.dielectric_constant


def test_rate_against_the_closed_formula():
    """Parabolic band, empty final states, no screening: Lundstrom, Fundamentals of Carrier Transport, Sec. 2.7."""
    s = te.carrier_state(PARABOLIC, 300.0, 1e18)
    e, w = s.energy[50:], PARABOLIC.polar_phonon_energy
    quanta = 1 / np.expm1(w / (K_B * 300))
    front = Q ** 2 * (w * Q / HBAR_J) * contrast() / (2 * np.pi * EPS_0 * HBAR_J * np.sqrt(2 * e * Q / MASS))
    emission = np.arcsinh(np.sqrt(np.maximum(e / w - 1, 0)))
    exact = front * (quanta * np.arcsinh(np.sqrt(e / w)) + (quanta + 1) * emission)
    away = np.abs(e / w - 1) > 0.01
    assert UNSCREENED.rate(s)[50:][away] == pytest.approx(exact[away], rel=2e-3)


def test_angles_against_direct_integration():
    """Nonparabolic band with screening and the softer phonons that go with it: average over the cosine itself."""
    s = te.carrier_state(GAAS, 300.0, 5e23)
    band, w = GAAS.band, GAAS.polar_phonon_energy
    (_, out, along), _ = te.PolarOpticalPhonons()._channels(s)
    screened = te.screening_length(band, 10.89, 5e23, 300.0) ** -2
    x, weight = np.polynomial.legendre.leggauss(4000)
    for i in (300, 900, 1500):
        e, f = s.energy[i], s.energy[i] + w
        k, k2, a = band.wavevector(e), band.wavevector(f), band.alpha
        q2 = k ** 2 + k2 ** 2 - 2 * k * k2 * x
        overlap = (np.sqrt((1 + a * e) * (1 + a * f)) + a * np.sqrt(e * f) * x) ** 2 / ((1 + 2 * a * e) * (1 + 2 * a * f))
        ratio = 10.89 / 12.9
        soft = np.sqrt(ratio + (1 - ratio) * q2 / (q2 + screened)) * w
        more = w / soft * (1 + 2 / np.expm1(soft / (K_B * 300))) / (1 + 2 / np.expm1(w / (K_B * 300)))
        angular = weight / 2 * overlap * q2 / (q2 + screened) ** 2 * more
        empty = (1 + np.exp((s.fermi_level - e) / (K_B * 300))) / (1 + np.exp((s.fermi_level - f) / (K_B * 300)))
        front = 2 * np.pi / HBAR_J * Q ** 2 * w * contrast() / (2 * EPS_0) / np.expm1(w / (K_B * 300)) * band.dos_per_valley(f)
        assert out[0, i] == pytest.approx(front * empty * angular.sum(), rel=1e-3)
        assert along[0, i] == pytest.approx(front * empty * (angular * x).sum(), rel=1e-3)


def test_low_temperature_mobility():
    """Far below the phonon energy, 1/tau = 2 alpha omega N with the Frohlich constant alpha."""
    omega = PARABOLIC.polar_phonon_energy * Q / HBAR_J
    coupling = Q ** 2 / (4 * np.pi * EPS_0 * HBAR_J) * contrast() * np.sqrt(MASS / (2 * HBAR_J * omega))
    assert coupling == pytest.approx(0.0704, abs=1e-3)
    t = np.array([10.0, 20.0])
    exact = Q / MASS * np.expm1(PARABOLIC.polar_phonon_energy / (K_B * t)) / (2 * coupling * omega)
    ratio = te.TransportModel(PARABOLIC, UNSCREENED).solve(t, 1e14).mobility / exact
    assert abs(ratio[0] - 1) < abs(ratio[1] - 1) < 0.1


def test_soft_phonons_scatter_elastically():
    """For a phonon energy far below k_B T the lifetime grows as the square root of the energy."""
    soft = PARABOLIC.with_(polar_phonon_energy=1e-4)
    r = te.TransportModel(soft, UNSCREENED).solve(300.0, 1e20)
    kt = K_B * 300 * Q
    k2 = 2 * MASS * kt / HBAR_J ** 2                                                 # at the energy k_B T
    states = MASS * np.sqrt(k2) / (2 * np.pi ** 2 * HBAR_J ** 2)                     # one spin, 1/(J m^3)
    # absorption and emission, with (1 - cos) / q^2 = 1 / (2 k^2) at every angle
    rate = 2 * (2 * np.pi / HBAR_J) * Q ** 2 * contrast() / (2 * EPS_0) * kt * states / (2 * k2)
    average = 8 / (3 * np.sqrt(np.pi))                                               # of sqrt(E / k_B T), as mobility needs it
    assert r.mobility == pytest.approx(Q / MASS / rate * average, rel=0.01)
    assert r.seebeck == pytest.approx(-(3 * K_B - r.fermi_level / 300), rel=0.003)
    assert r.lorenz == pytest.approx(3 * K_B ** 2, rel=0.01)


def test_screening_against_the_thermal_motion_of_the_lattice():
    """Classical limit: k_B T [1/eps_total without the ions - 1/eps_total with them] fixes how strong the field of the ions is."""
    material = te.lead_telluride(300).with_(band=te.EllipsoidalBand(0.09, 0.09, 4), polar_phonon_energy=1e-4)
    s = te.carrier_state(material, 300.0, 1e25)
    eps, eps_s, band = 34.85, 356.8, material.band
    screened = te.screening_length(band, eps, 1e25, 300.0) ** -2
    x, weight = np.polynomial.legendre.leggauss(400)
    i = 1000
    q2 = 2 * band.wavevector(s.energy[i]) ** 2 * (1 - x)
    square = Q * K_B * 300 / EPS_0 * (1 / (eps * (q2 + screened)) - 1 / (eps_s * q2 + eps * screened))                 # eV^2 m^3
    exact = 2 * np.pi / HBAR_J * Q * band.dos_per_valley(s.energy[i]) * np.sum(weight / 2 * square)
    assert te.PolarOpticalPhonons().rate(s)[i] == pytest.approx(exact, rel=5e-3)


@pytest.mark.parametrize("density, mass, exact", [(1e24, 0.0912, 2552), (1e25, 0.0912, 3715), (1e26, 0.15, 2608)])
def test_screening_against_electrons_that_follow_the_moving_lattice(density, mass, exact):
    """The mobility with the full dielectric function of electrons and lattice, from examples/polar_screening.py."""
    material = te.lead_telluride(300).with_(band=te.EllipsoidalBand(mass, mass, 4))
    r = te.TransportModel(material, te.PolarOpticalPhonons()).solve(300.0, density)
    assert r.mobility * 1e4 == pytest.approx(exact, rel=0.04)


# ------------------------------------------------------------------ elongated valleys
def test_elongated_valleys_against_the_elastic_solution():
    """Soft phonons scatter elastically, which the separate code for inclusions in ellipsoidal valleys also solves."""
    band = te.EllipsoidalBand(0.296, 0.0506, 4)
    material = PARABOLIC.with_(band=band, polar_phonon_energy=1e-4)
    s = te.carrier_state(material, 300.0, 1e25)
    screened, i = 3e17, [600, 1200]
    mechanism = te.PolarOpticalPhonons()
    original, phonons.screening_length = phonons.screening_length, lambda *args: screened ** -0.5
    try:
        axes = mechanism.axes(s)
    finally:
        phonons.screening_length = original
    eps, eps_s = material.high_frequency_dielectric_constant, material.dielectric_constant
    element = lambda q: Q * K_B * 300 / EPS_0 * (1 / (eps * (q ** 2 + screened)) - 1 / (eps_s * q ** 2 + eps * screened))
    exact = ellipsoid.born_rates(element, band, s.energy[i])
    for (leave, transfers), rate in zip(axes, exact):
        assert (leave - sum(along for _, along in transfers))[i] == pytest.approx(rate, rel=0.01)


def test_nearly_round_valleys_give_the_spherical_result():
    one, two = (te.TransportModel(GAAS.with_(band=te.EllipsoidalBand(0.063 * (1 + d), 0.063, 1, 0.62)), te.PolarOpticalPhonons())
                .solve(300.0, 1e23) for d in (0.0, 1e-4))
    for name in ("conductivity", "seebeck", "thermal_conductivity"):
        assert getattr(two, name) == pytest.approx(getattr(one, name), rel=1e-3)


def test_lead_telluride_against_measurements():
    """Lightly doped, 300 K: 1900 cm^2/Vs (Allgaier, quoted in the thesis of M. Wagner, TU Wien, Sec. 5.4)."""
    r = te.TransportModel(te.lead_telluride(300), [te.PolarOpticalPhonons(), te.AcousticPhonons()]).solve(300.0, 1e22)
    assert r.mobility * 1e4 == pytest.approx(1900, rel=0.1)


@pytest.mark.parametrize("temperature, hall", [(100, 7800), (150, 4700), (200, 2850), (300, 1442)])
def test_heavily_doped_lead_telluride_with_a_fitted_potential(temperature, hall):
    """1e19 per cm^3: Allgaier & Scanlon (1958), read from Fig. 4 of arXiv:1809.03799, with its Hall factor of 0.9."""
    material = te.lead_telluride(temperature).with_(acoustic_deformation_potential=22, valence_deformation_potential=22)
    model = te.TransportModel(material, [te.PolarOpticalPhonons(), te.AcousticPhonons(), te.IonizedImpurities()])
    assert 0.9 * model.solve(temperature, 1e25).mobility * 1e4 == pytest.approx(hall, rel=0.16)


@pytest.mark.parametrize("density", [1e21, 1e24])
def test_the_two_drives_obey_onsager(density):
    """The heat that a field drives equals the current that a temperature gradient drives."""
    model = te.TransportModel(GAAS, [te.PolarOpticalPhonons(), te.AcousticPhonons()])
    s = model.state(400.0, density)
    excess = s.energy - s.fermi_level
    field, heat = model._respond(s, model._systems(s), excess)
    base = s.dos * s.velocity ** 2 * s.window
    assert s.integrate(base * field * excess) == pytest.approx(s.integrate(base * heat), rel=2e-3)


def test_gallium_arsenide_against_measurements():
    """Measured at 300 K: 8200 to 8900 cm^2/Vs, as collected in arXiv:1608.03514."""
    r = te.TransportModel(GAAS, [te.PolarOpticalPhonons(), te.AcousticPhonons()]).solve(300.0, 1e20)
    assert 8200 < r.mobility * 1e4 < 9500


# ------------------------------------------------------------------ piezoelectric scattering
def test_piezoelectric_rate_against_the_published_formula():
    """Wolfe, Stillman & Lindley, J. Appl. Phys. 41, 3088 (1970): parabolic band, no screening; CGS units and V/cm."""
    s = te.carrier_state(PARABOLIC, 77.0, 1e17)
    c11, c12, c44 = 1.221e12, 0.566e12, 0.599e12
    stiffness = 4 / ((c11 - c12 + 3 * c44) / 5) + 3 / ((3 * c11 + 2 * c12 + 4 * c44) / 5)
    exact = 1.0524e7 * 1.41e7 ** 2 * stiffness * 0.063 ** 0.5 * 77 ** 0.5 * (s.energy[50:] / (K_B * 77)) ** -0.5
    assert te.PiezoelectricPhonons(screening=False).rate(s)[50:] == pytest.approx(exact, rel=2e-3)


def test_screened_piezoelectric_rate_against_direct_integration():
    s = te.carrier_state(GAAS, 77.0, 1e23)
    band, screened = GAAS.band, te.screening_length(GAAS.band, 12.9, 1e23, 77.0) ** -2
    x, weight = np.polynomial.legendre.leggauss(2000)
    for i in (400, 1200):
        a, e = band.alpha, s.energy[i]
        q2 = 2 * band.wavevector(e) ** 2 * (1 - x)
        overlap = ((1 + a * e) + a * e * x) ** 2 / (1 + 2 * a * e) ** 2
        square = Q * K_B * 77 * te.PiezoelectricPhonons.coupling(GAAS) / (12.9 * EPS_0) * q2 / (q2 + screened) ** 2 * overlap
        exact = 2 * np.pi / HBAR_J * Q * band.dos_per_valley(e) * np.sum(weight / 2 * (1 - x) * square)
        assert te.PiezoelectricPhonons().rate(s)[i] == pytest.approx(exact, rel=1e-3)


def test_cold_gallium_arsenide():
    """Lattice mobility at 77 K: 240 000 cm^2/Vs (Wolfe et al. 1970). It was twice that without piezoelectric scattering."""
    usual = [te.PolarOpticalPhonons(), te.AcousticPhonons()]
    without = te.TransportModel(GAAS, usual).solve(77.0, 1e19).mobility * 1e4
    full = te.TransportModel(GAAS, [*usual, te.PiezoelectricPhonons()]).solve(77.0, 1e19).mobility * 1e4
    assert full == pytest.approx(240e3, rel=0.27) and without > 1.6 * full


def test_strong_elastic_scattering_takes_over():
    pores = te.ConstantLifetime(1e-16)
    mixed = te.TransportModel(GAAS, [te.PolarOpticalPhonons(), pores]).solve(300.0, 1e24)
    alone = te.TransportModel(GAAS, pores).solve(300.0, 1e24)
    for name in ("conductivity", "seebeck", "thermal_conductivity"):
        assert getattr(mixed, name) == pytest.approx(getattr(alone, name), rel=2e-3)


def test_screening_matters_only_with_many_carriers():
    def ratio(n):
        return te.TransportModel(GAAS, te.PolarOpticalPhonons()).solve(300.0, n).mobility / te.TransportModel(
            GAAS, UNSCREENED).solve(300.0, n).mobility
    assert ratio(1e19) == pytest.approx(1, abs=1e-3)
    assert ratio(1e24) > 1.3


def test_two_bands_and_missing_parameters():
    holes = GAAS.with_(carrier="p", band=te.EllipsoidalBand(0.5, 0.5))
    rates = [te.PolarOpticalPhonons(), te.AcousticPhonons()]
    both = te.TwoBandModel(te.TransportModel(GAAS, rates), te.TransportModel(holes, rates)).solve(300.0, 1e23)
    one = te.TransportModel(GAAS, rates).solve(300.0, 1e23)
    assert both.conductivity == pytest.approx(one.conductivity)
    assert both.thermal_conductivity == pytest.approx(one.thermal_conductivity)
    with pytest.raises(ValueError, match="high_frequency_dielectric_constant"):
        te.TransportModel(te.silicon(), te.PolarOpticalPhonons()).solve(300.0, 1e24)
    with pytest.raises(ValueError, match="static"):
        te.TransportModel(GAAS.with_(high_frequency_dielectric_constant=20.0), te.PolarOpticalPhonons()).solve(300.0, 1e24)


# ------------------------------------------------------------------ soft phonons
def test_soft_phonons_in_a_round_valley_against_the_closed_form():
    """Equal mixing g and no dispersion: 1/tau = (2 pi / hbar) N_1 g^2 p^2 / 3 k_B T / (rho w^2)."""
    phonon = te.SoftPhonon(energy=1e-4, velocity=0.0, reduced_density=2000.0, mixing=(1e10, 1e10))
    material = te.lead_telluride(300).with_(band=te.EllipsoidalBand(0.07, 0.07, 4, 3.0), soft_phonon=phonon)
    s = te.carrier_state(material, 300.0, 1e25)
    i = np.searchsorted(s.energy, [0.03, 0.1, 0.3])
    x = 3.0 * s.energy[i]
    p2 = 4 * x * (1 + x) / (1 + 2 * x) ** 2
    motion = Q * K_B * 300 / (2000.0 * (1e-4 * Q / HBAR_J) ** 2)
    exact = 2 * np.pi * Q / HBAR_J * material.band.dos_per_valley(s.energy[i]) * 1e20 * p2 / 3 * motion
    assert te.SoftOpticalPhonons().rate(s)[i] == pytest.approx(exact, rel=1e-3)


def test_soft_phonons_against_the_matrices_of_the_two_band_model():
    """Sum over spins with 4 x 4 matrices, integrated over all directions, in the elongated valleys of PbTe."""
    material, energy = te.lead_telluride(300), 0.08
    band, phonon = material.band, material.soft_phonon
    x, y, z, unit = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]], [[1, 0], [0, 1]]])
    move = np.array([np.kron(y, x), -np.kron(x, x), np.kron(unit, y)])
    along, across = phonon.mixing
    mix = np.array([-across * np.kron(y, y), across * np.kron(x, y), along * np.kron(unit, x)])
    half = 0.5 / band.alpha
    c = half / (half + energy)

    def filled(n):
        return (np.eye(4) + c * np.kron(unit, z) + np.sqrt(1 - c ** 2) * np.einsum("...i,ijk->...jk", n, move)) / 2

    node, weight = np.polynomial.legendre.leggauss(16)
    c2, turn = (g.ravel() for g in np.meshgrid(node, (np.arange(24) + 0.5) * np.pi / 12, indexing="ij"))
    after = np.array([np.sqrt(1 - c2 ** 2) * np.cos(turn), np.sqrt(1 - c2 ** 2) * np.sin(turn), c2]).T
    scale = np.array(ellipsoid.scaled_axes(band))[[1, 1, 0]] * band.wavevector(energy)
    expected = np.zeros(2)
    for c1, part in zip(node, weight / 2):
        before = np.array([np.sqrt(1 - c1 ** 2), 0, c1])
        q = scale * (after - before)
        size = np.linalg.norm(q, axis=1)
        across_q = np.eye(3) - q[:, :, None] * q[:, None, :] / size[:, None, None] ** 2
        m = np.einsum("nab,ibc,cd,jda->nij", filled(after), mix, filled(before), mix).real / 2
        inner = np.einsum("nij,nij->n", m, across_q) * phonon.motion(size, 300.0) * np.repeat(weight, 24) / 48 * part
        expected += [3 * c1 * inner @ (c1 - c2), 1.5 * before[0] * inner @ (before[0] - after[:, 0])]
    s = te.carrier_state(material, 300.0, 1e25)
    found = [np.interp(energy, s.energy, r) for r, _ in te.SoftOpticalPhonons().axes(s)]
    assert found == pytest.approx(2 * np.pi * Q / HBAR_J * band.dos_per_valley(energy) * expected, rel=5e-3)


def test_soft_phonons_need_a_two_band_valley():
    parabolic = te.lead_telluride(300).with_(band=te.EllipsoidalBand(0.07, 0.07, 4))
    with pytest.raises(ValueError, match="alpha"):
        te.SoftOpticalPhonons().rate(te.carrier_state(parabolic, 300.0, 1e25))
