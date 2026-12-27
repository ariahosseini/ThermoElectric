import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import EPS_0, HBAR_J, K_B, M_E, Q


@pytest.mark.parametrize("order, eta, expected", [
    # Blakemore, Solid-State Electronics 25, 1067 (1982): F_j(0) = (1 - 2^-j) zeta(j + 1)
    (-0.5, 0.0, 0.6048986434), (0.5, 0.0, 0.7651470246), (1.5, 0.0, 0.8671998890), (0, 0.0, np.log(2)),
    (0, 5.0, np.log1p(np.exp(5.0))), (0.5, -20.0, np.exp(-20.0)),
])
def test_fermi_integral_known_values(order, eta, expected):
    assert te.fermi_integral(order, eta) == pytest.approx(expected, rel=1e-6)


def test_fermi_integral_degenerate_limit():
    eta = 60.0
    sommerfeld = 4 / (3 * np.sqrt(np.pi)) * eta ** 1.5 * (1 + np.pi ** 2 / (8 * eta ** 2))
    assert te.fermi_integral(0.5, eta) == pytest.approx(sommerfeld, rel=1e-5)


@pytest.mark.parametrize("mu", [-0.2, 0.0, 0.15])
@pytest.mark.parametrize("temperature", [100.0, 300.0, 1300.0])
def test_parabolic_density_equals_fermi_integral(mu, temperature):
    band = te.EllipsoidalBand(0.98, 0.19, 6)
    nc = 6 * 2 * (band.dos_mass * M_E * K_B * Q * temperature / (2 * np.pi * HBAR_J ** 2)) ** 1.5
    expected = nc * te.fermi_integral(0.5, mu / (K_B * temperature))
    assert te.carrier_density(band, mu, temperature) == pytest.approx(expected, rel=1e-5)


@pytest.mark.parametrize("density", [1e20, 1e24, 1e27])
def test_fermi_level_round_trip(density):
    band = te.silicon().band
    assert te.carrier_density(band, te.fermi_level(band, density, 700.0), 700.0) == pytest.approx(density, rel=1e-7)


def test_fermi_level_rejects_densities_that_do_not_fit():
    band = te.TabulatedBand([0, 0.5, 1.0], [0, 1e27, 1e27], [0, 1e5, 1e5])
    with pytest.raises(ValueError, match="units"):
        te.fermi_level(band, 1e30, 300.0)


def test_velocity_is_the_average_over_the_ellipsoid():
    """Integrate v^2 numerically over an anisotropic, nonparabolic energy surface."""
    ml, mt, alpha, e = 0.98, 0.19, 0.5, 0.3
    g = e * (1 + alpha * e) * Q
    c, w = np.polynomial.legendre.leggauss(50)
    # unit sphere in the scaled space where the ellipsoid is a sphere; equal solid angles hold equal numbers of states
    v2 = 2 * g / M_E * (c ** 2 / ml + (1 - c ** 2) / mt) / (1 + 2 * alpha * e) ** 2
    assert te.EllipsoidalBand(ml, mt, 6, alpha).velocity(e) ** 2 == pytest.approx(np.sum(w * v2) / 2, rel=1e-10)


def test_dos_is_the_derivative_of_the_number_of_states():
    band = te.EllipsoidalBand(0.98, 0.19, 6, 0.5)
    e, h = np.array([0.02, 0.1, 0.6]), 1e-5
    states = lambda x: band.valleys * band.wavevector(x) ** 3 / (3 * np.pi ** 2)
    np.testing.assert_allclose((states(e + h) - states(e - h)) / (2 * h), band.dos(e), rtol=1e-6)


def test_scattering_mass_of_a_kane_band():
    band = te.EllipsoidalBand(0.98, 0.19, 6, 0.5)
    np.testing.assert_allclose(band.scattering_mass(np.array([0.1, 0.4])) / M_E, band.dos_mass * np.array([1.1, 1.4]))


def test_tabulated_band_reproduces_the_analytic_one():
    kane = te.silicon().band
    e = np.linspace(0, np.sqrt(1.5), 600) ** 2
    table = te.TabulatedBand(e, kane.dos(e), kane.velocity(e), 6)
    x = np.array([0.01, 0.1, 0.7])
    np.testing.assert_allclose(table.wavevector(x), kane.wavevector(x), rtol=2e-3)
    a, b = (te.TransportModel(te.silicon().with_(band=band), [te.AcousticPhonons(), te.IonizedImpurities()]).solve(300, 1e26)
            for band in (kane, table))
    assert b.conductivity == pytest.approx(a.conductivity, rel=3e-3)
    assert b.seebeck == pytest.approx(a.seebeck, rel=3e-3)


@pytest.mark.parametrize("top", [0.7, 1.3, 1.99, 2.0])
def test_tabulated_band_accepts_any_last_energy(top):
    e = np.linspace(0, top, 50)
    band = te.TabulatedBand.from_dos(e, te.silicon().band.dos(e), 0.26, 0.5, 6)
    assert np.isfinite(band.wavevector(top)) and band.wavevector(top) > 0


def test_screening_length_limits():
    si = te.silicon(alpha=0)
    light = te.screening_length(si.band, 11.7, 1e20, 300.0)
    assert light == pytest.approx(te.debye_length(11.7, 1e20, 300.0), rel=1e-4)
    n = 5e27                                                 # degenerate: Thomas-Fermi, 1/L^2 = 3 e n / (2 eps E_F)
    mu = te.fermi_level(si.band, n, 20.0)
    assert te.screening_length(si.band, 11.7, n, 20.0) == pytest.approx((3 * Q * n / (2 * 11.7 * EPS_0 * mu)) ** -0.5, rel=1e-3)


def test_dft_density_of_states_agrees_with_the_six_valley_band():
    files = te.datasets.silicon_dft()
    e, dos = te.io.read_doscar(files["doscar"], files["volume"], gap_above=6.0)
    x = np.linspace(0.05, 0.15, 30)
    ratio = np.interp(x, e, dos) / te.silicon().band.dos(x)
    assert 0.8 < ratio.mean() < 1.1


def test_intrinsic_density_of_silicon():
    # 9.65e9 1/cm^3 at 300 K (Altermatt et al., J. Appl. Phys. 93, 1598 (2003)); the simple formula is good to a factor 2
    assert te.silicon().intrinsic_density(300.0) == pytest.approx(9.65e15, rel=0.5)
    assert te.total_density(1e20, 1e23) == pytest.approx(1e23, rel=1e-3)
