"""Hall coefficient, Hall factor and Hall mobility in a weak magnetic field."""
import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import HBAR_J, K_B, M_E, Q
from ThermoElectric.scattering.base import Mechanism

SPHERE = te.Material("test", te.EllipsoidalBand(0.3, 0.3), 12.0, mass_density=5000.0, sound_velocity=5000.0,
                     acoustic_deformation_potential=10.0)
VALLEYS = SPHERE.with_(band=te.EllipsoidalBand(0.98, 0.19, 6))
PHONONS = [te.AcousticPhonons(), te.IntervalleyPhonons()]
POLAR = [te.PolarOpticalPhonons(), te.AcousticPhonons(), te.PiezoelectricPhonons()]


def shape(ratio):
    """Factor of an ellipsoidal valley: Herring & Vogt (1956), with the ratio of the mobilities across and along the valley."""
    return 3 * ratio * (ratio + 2) / (2 * ratio + 1) ** 2


class TwoLifetimes(Mechanism):
    """A lifetime along the valley and another one across it."""

    def __init__(self, along, across):
        self.values = along, across

    def rate(self, state):
        return sum(a * r[0] for a, r in zip((0.5, 0.5), self.axes(state)))

    def axes(self, state):
        return [(np.full_like(state.energy, 1 / t), ()) for t in self.values]


# ------------------------------------------------------------------ exact limits
@pytest.mark.parametrize("material, factor", [(SPHERE, 1.0), (VALLEYS, shape(0.98 / 0.19))])
@pytest.mark.parametrize("mechanism, exact", [
    (te.ConstantLifetime(1e-14), 1.0),
    (te.AcousticPhonons(), 3 * np.pi / 8),                                                   # lifetime as E^(-1/2)
    (te.CustomRate(lambda s: 1e13 * np.maximum(s.energy / 0.025, 1e-9) ** -1.5), 315 * np.pi / 512),     # unscreened charges
])
def test_textbook_limits(material, factor, mechanism, exact):
    r = te.TransportModel(material, mechanism).solve(300.0, 1e20)
    assert r.hall_factor == pytest.approx(exact * factor, rel=1e-4)
    assert r.hall_coefficient == pytest.approx(-exact * factor / (Q * 1e20), rel=1e-4)
    assert r.hall_mobility == pytest.approx(r.mobility * r.hall_factor)
    assert r.hall_density == pytest.approx(1e20 / r.hall_factor)


def test_a_metal_keeps_only_the_shape_of_its_valleys():
    silicon = shape(0.98 / 0.19)
    for material, exact in ((SPHERE, 1.0), (VALLEYS, silicon), (te.silicon(), silicon)):        # nonparabolic or not
        assert te.TransportModel(material, te.AcousticPhonons()).solve(10.0, 1e27).hall_factor == pytest.approx(exact, rel=1e-3)


def test_different_lifetimes_along_and_across_the_valley():
    for along, across in ((3e-14, 1e-14), (1e-14, 2e-14), (1e-14, 1e-14)):
        r = te.TransportModel(VALLEYS, TwoLifetimes(along, across)).solve(300.0, 1e22)
        assert r.hall_factor == pytest.approx(shape(0.98 / 0.19 * across / along), rel=1e-6)


def test_soft_polar_phonons_scatter_elastically():
    """The lifetime grows as E^(1/2), so the factor is G(7/2) G(5/2) / G(3)^2 = 45 pi / 128."""
    soft = te.gallium_arsenide().with_(band=te.EllipsoidalBand(0.063, 0.063), polar_phonon_energy=1e-4)
    r = te.TransportModel(soft, te.PolarOpticalPhonons(screening=False)).solve(300.0, 1e20)
    assert r.hall_factor == pytest.approx(45 * np.pi / 128, rel=2e-3)


# ------------------------------------------------------------------ against another solution
def test_polar_phonons_against_a_solution_in_a_finite_field():
    """Solve (collisions + i omega_c(E)) x = v for carriers that circle in the field; the Hall effect is the imaginary part."""
    material, field = te.gallium_arsenide(), 1e-4
    model = te.TransportModel(material, [te.PolarOpticalPhonons(), te.AcousticPhonons()])
    s = model.state(300.0, 3e23)
    e, v, n = s.energy, s.velocity, s.energy.size
    matrix = np.diag(sum(m.rate(s) for m in model.scattering)).astype(complex)
    for shift, along in model.scattering[0].transfers(s):
        for i in np.flatnonzero((e + shift > 0) & (e + shift < e[-1])):
            j = np.searchsorted(e, e[i] + shift) - 1
            part = (e[i] + shift - e[j]) / (e[j + 1] - e[j])
            matrix[i, j] -= along[i] * (1 - part)
            matrix[i, j + 1] -= along[i] * part
    mass = 0.063 * M_E * (1 + 2 * 0.62 * e)
    matrix[np.arange(n), np.arange(n)] += 1j * Q * field / mass
    x = np.linalg.solve(matrix, v)
    sigma = Q * s.integrate(s.dos * v * x / 3 * s.window)
    found = model.solve(300.0, 3e23)
    assert found.conductivity == pytest.approx(sigma.real, rel=1e-3)
    assert abs(found.hall_coefficient) == pytest.approx(-sigma.imag / (field * sigma.real ** 2), rel=2e-3)


def test_nearly_round_valleys_give_the_spherical_result():
    """Two ways through the code: one equation, or one along and one across the valley."""
    gaas = te.gallium_arsenide()
    one, two = (te.TransportModel(gaas.with_(band=te.EllipsoidalBand(0.063 * (1 + d), 0.063, 1, 0.62)), te.PolarOpticalPhonons())
                .solve(300.0, 1e23).hall_factor for d in (0.0, 1e-4))
    assert two == pytest.approx(one, rel=1e-3)


# ------------------------------------------------------------------ against measurements
def test_gallium_arsenide():
    """Rode (1975), read from Fig. 2 of arXiv:2101.06457."""
    r = te.TransportModel(te.gallium_arsenide(), POLAR).solve([253.0, 305.0, 348.0, 404.0], 1e20)
    assert r.hall_factor == pytest.approx([1.22, 1.185, 1.145, 1.095], rel=0.03)


def test_lightly_doped_silicon():
    """Kirnas et al. at 300 K, read from Fig. 1 of arXiv:2101.06457."""
    density = np.array([3.5e19, 1.1e20, 3.5e20, 1.6e21])
    r = te.bulk_silicon_model().solve(300.0, density)
    assert r.hall_factor == pytest.approx([1.148, 1.144, 1.125, 1.095], rel=0.05)
    assert np.all(np.diff(r.hall_factor) < 0)


def test_heavily_doped_silicon():
    """About 0.9 above 1e20 per cm^3: del Alamo & Swanson, J. Appl. Phys. 57, 2314 (1985)."""
    assert te.bulk_silicon_model().solve(300.0, [1e26, 3e26]).hall_factor == pytest.approx(0.9, abs=0.05)


def test_holes_in_silicon():
    """Measured 0.7 to 0.8, collected in arXiv:2207.02520. The model gives 0.67."""
    r = te.TransportModel(te.silicon_holes(), PHONONS).solve(300.0, 1e20)
    assert r.hall_factor == pytest.approx(0.75, rel=0.12)
    assert r.hall_coefficient > 0


# ------------------------------------------------------------------ bands from tables and meshes
def test_hall_mass_of_a_table():
    band, e = te.silicon().band, np.linspace(0, np.sqrt(1.5), 400) ** 2
    e[-1] = 1.5
    inside = e[1:] * 0.999
    given = te.TabulatedBand(e, band.dos(e), band.velocity(e), 6, hall_mass=band.hall_mass(e) / M_E)
    assert given.hall_mass(inside) == pytest.approx(band.hall_mass(inside), rel=1e-4)
    guessed = te.TabulatedBand(e, band.dos(e), band.velocity(e), 6)
    assert guessed.hall_mass(inside) == pytest.approx(band.hall_mass(inside), rel=0.035)
    sphere = te.EllipsoidalBand(0.3, 0.3, 1, 0.4)
    assert te.Band.hall_mass(sphere, inside) == pytest.approx(sphere.hall_mass(inside), rel=1e-9)
    with pytest.raises(ValueError, match="each energy"):
        te.TabulatedBand(e, band.dos(e), band.velocity(e), 6, hall_mass=[0.3])


def test_hall_mass_from_the_energy_surfaces_of_a_mesh():
    """An ellipsoidal valley in the middle of the zone of a simple cubic crystal."""
    lattice, masses = 5.43e-10 * np.eye(3), np.array([0.98, 0.19, 0.19]) * M_E

    def energy(k):
        return 1 + np.minimum(np.sum((k - np.pi / 5.43e-10) ** 2 / masses, axis=1) * HBAR_J ** 2 / (2 * Q), 3)

    band = te.FullBand.from_function(energy, lattice, 0.5, mesh=(24, 24, 24), energy_max=0.5, levels=8, points=500, valleys=1)
    exact = te.EllipsoidalBand(0.98, 0.19).hall_mass(0.1)
    assert band.hall_mass([0.02, 0.1, 0.4]) == pytest.approx([exact] * 3, rel=0.01)


# ------------------------------------------------------------------ electrons and holes, and use with measurements
def test_electrons_and_holes_against_the_two_carrier_formula():
    r = te.two_band_silicon().solve([700.0, 1000.0], 1e22)
    e, h = r.electrons, r.holes
    top = h.hall_factor * h.density * h.mobility ** 2 - e.hall_factor * e.density * e.mobility ** 2
    exact = top / (Q * (e.density * e.mobility + h.density * h.mobility) ** 2)
    assert r.hall_coefficient == pytest.approx(exact)
    assert r.hall_density == pytest.approx(1 / (Q * abs(exact)))
    assert r.hall_mobility == pytest.approx(r.conductivity * abs(exact))
    assert te.combine_bands(e, h)["hall_coefficient"] == pytest.approx(exact)


def test_true_density_from_a_measured_hall_density():
    model, hall = te.bulk_silicon_model(), np.array([[1e24, 3e25], [1e26, 3e26]])
    density = model.density_from_hall(np.array([300.0, 800.0]), hall)
    r = model.solve(np.array([300.0, 800.0]), density)
    assert r.hall_density == pytest.approx(hall, rel=1e-4)
    assert density[1, 0] == pytest.approx(0.87e26, rel=0.01)
    assert r.conductivity == pytest.approx(Q * r.hall_density * r.hall_mobility)


def test_the_hall_effect_is_saved_and_refused_where_it_is_not_known(tmp_path):
    model = te.bulk_silicon_model()
    r = model.solve([300.0, 400.0], 1e26)
    r.save(tmp_path / "out.csv")
    table = np.genfromtxt(tmp_path / "out.csv", delimiter=",", names=True)
    assert table["hall_factor"] == pytest.approx(r.hall_factor, rel=1e-6)
    assert r.scaled(0.5).hall_mobility == pytest.approx(r.hall_mobility / 2)
    grains = te.PolycrystalModel(model, 100e-9, te.GrainBarrier(0.1, 5e-9)).solve(400.0, 1e26)
    with pytest.raises(ValueError, match="Hall"):
        grains.hall_factor  # noqa: B018
    grains.save(tmp_path / "grains.csv")
    assert te.combine_bands(grains, grains)["hall_coefficient"] is None


def test_typical_energy_of_the_textbook_limit():
    """The Hall factor of acoustic phonons falls from 3 pi / 8 towards 1 as the electrons become degenerate."""
    model = te.TransportModel(SPHERE, te.AcousticPhonons())
    factor = model.solve(300.0, [1e20, 1e25, 1e26, 1e27]).hall_factor
    assert np.all(np.diff(factor) < 0) and factor[-1] == pytest.approx(1, abs=5e-3)
    assert model.solve(300.0, 1e27).fermi_level > 20 * K_B * 300
