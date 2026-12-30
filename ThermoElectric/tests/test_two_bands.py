"""Electrons and holes together, and inclusions that act on one of them."""
import warnings

import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import K_B, Q

NARROW = te.Material("narrow gap", te.EllipsoidalBand(0.5, 0.5), 20.0, mass_density=5000.0, sound_velocity=5000.0,
                     acoustic_deformation_potential=10.0)


def pair(electrons=NARROW, holes=None, mechanisms=None, gap=0.3):
    mechanisms = mechanisms or [te.AcousticPhonons()]
    holes = holes or electrons.with_(carrier="p")
    return te.TwoBandModel(te.TransportModel(electrons, mechanisms), te.TransportModel(holes, mechanisms), gap)


@pytest.mark.parametrize("doping", [1e25, 1e22, 0.0, -1e22, -1e25])
def test_charge_neutrality(doping):
    r = pair().solve(500.0, doping)
    n, p = r.electrons.density, r.holes.density
    assert n - p == pytest.approx(doping, rel=1e-6, abs=1e-6 * (n + p))
    assert r.electrons.fermi_level + r.holes.fermi_level == pytest.approx(-0.3, abs=1e-6)


def test_undoped_symmetric_bands_against_the_closed_form():
    """Nondegenerate, acoustic phonons: S_e - S_h = -(E_g + 4 k_B T) / T and equal conductivities."""
    r = pair(gap=0.8).solve(400.0, 0.0)
    assert r.seebeck == pytest.approx(0, abs=1e-9)
    difference = (0.8 + 4 * K_B * 400) / 400
    assert r.electrons.seebeck - r.holes.seebeck == pytest.approx(-difference, rel=1e-4)
    assert r.bipolar_thermal_conductivity == pytest.approx(r.conductivity / 4 * difference ** 2 * 400, rel=1e-4)
    combined = te.combine_bands(r.electrons, r.holes)
    assert r.thermal_conductivity == pytest.approx(combined["thermal_conductivity"], rel=1e-9)


def test_one_band_is_left_at_low_temperature():
    both, one = te.two_band_silicon().solve(350.0, 1e25), te.bulk_silicon_model().solve(350.0, 1e25)
    assert both.conductivity == pytest.approx(one.conductivity, rel=1e-6)
    assert both.seebeck == pytest.approx(one.seebeck, rel=1e-6)
    assert both.zt(5.0) == pytest.approx(one.zt(5.0), rel=1e-6)


def test_intrinsic_silicon_against_measurements():
    """Fits of Morin & Maita, Phys. Rev. 96, 28 (1954), to their data below 700 K."""
    t = np.array([400.0, 500.0, 600.0])
    r = te.two_band_silicon().solve(t, 0.0)
    n = np.sqrt(1.5e33 * t ** 3 * np.exp(-1.21 / (K_B * t)))                          # 1/cm^3
    conductivity = 100 * Q * n * (4.0e9 * t ** -2.6 + 2.5e8 * t ** -2.3)
    assert r.electrons.density / 1e6 == pytest.approx(n, rel=0.2)
    assert r.conductivity == pytest.approx(conductivity, rel=0.2)


def test_bipolar_heat_of_silicon_against_first_principles():
    """Electronic thermal conductivity 0.20 W/(m K) at 800 K and 5.09 at 1500 K: Gu et al., arXiv:2003.02172."""
    r = te.two_band_silicon().solve([800.0, 1500.0], 0.0)
    assert r.thermal_conductivity == pytest.approx([0.20, 5.09], rel=0.2)
    assert np.all(r.bipolar_thermal_conductivity > 0.85 * r.thermal_conductivity)


def test_hole_mobility_of_silicon():
    model = te.TransportModel(te.silicon_holes(), [te.AcousticPhonons(), te.IntervalleyPhonons()])
    t = np.array([300.0, 500.0, 700.0])
    assert model.solve(t, 1e20).mobility == pytest.approx(2.5e4 * t ** -2.3, rel=0.25)      # Morin & Maita


def test_dopants_repel_minority_carriers_and_all_carriers_screen():
    rates = [te.IonizedImpurities(method="born", screening="thomas-fermi")]
    e, h = pair(mechanisms=rates).states(600.0, 2e23)
    length = (te.screening_length(NARROW.band, 20.0, e.density, 600.0) ** -2
              + te.screening_length(NARROW.band, 20.0, h.density, 600.0) ** -2) ** -0.5
    for s in (e, h):
        exact = te.brooks_herring_rate(s.band, s.energy, 2e23, length, 20.0)
        found = rates[0].rate(s)
        middle = (s.energy > 0.02) & (s.energy < 0.4)
        assert found[middle] == pytest.approx(exact[middle], rel=0.01)
    exact = te.IonizedImpurities()
    e, h = pair().states(600.0, 5e24)
    assert np.all(exact.cross_section(h)[1:200] < exact.cross_section(e)[1:200])             # slow electrons are attracted
    assert np.all(exact.rate(pair().states(600.0, 0.0)[0]) == 0)


def test_spheres_that_stop_only_holes():
    model = pair()
    plain, blocked = model.solve(600.0, 3e24), model.with_spheres(3e-9, 0.1, 0.0, 0.3).solve(600.0, 3e24)
    assert blocked.electrons.conductivity == plain.electrons.conductivity
    assert blocked.holes.conductivity < 0.95 * plain.holes.conductivity
    assert blocked.bipolar_thermal_conductivity < plain.bipolar_thermal_conductivity
    assert blocked.seebeck < plain.seebeck < 0
    mirrored = model.with_spheres(3e-9, 0.1, 0.3, 0.0).solve(600.0, -3e24)
    assert mirrored.seebeck == pytest.approx(-blocked.seebeck, rel=1e-6)


def test_trends_of_a_quantum_transport_simulation():
    """Cylinders of 3 nm that stop only holes, 12 %, gap 0.2 eV, mean free path 15 nm for m = 1 at 300 K: arXiv:1904.05603.

    That two-dimensional simulation lowers the bipolar heat at 300 K by about 60 % for a hole mass of 1 and 80 % for 0.5, and less
    at higher temperature. Independent cylinders in three dimensions should show the same order and trend.
    """
    cut = {}
    for mass in (1.0, 0.5):
        path = [te.CustomRate(lambda s, m=m: s.velocity * m * s.temperature / (15e-9 * 300)) for m in (1.0, mass)]
        electrons, holes = (te.Material("x", te.EllipsoidalBand(m, m), 30.0, carrier=c) for m, c in ((1.0, "n"), (mass, "p")))
        model = te.TwoBandModel(te.TransportModel(electrons, path[0]), te.TransportModel(holes, path[1]), 0.2)
        for t in (300.0, 600.0):
            doping = te.carrier_density(electrons.band, 0.0, t) - te.carrier_density(holes.band, -0.2, t)
            stop = model.with_(holes=[te.CylindricalInclusions(1.5e-9, 0.12, 0.2)])
            a, b = model.solve(t, doping), stop.solve(t, doping)
            assert a.electrons.fermi_level == pytest.approx(0, abs=1e-6)
            assert b.power_factor > a.power_factor
            cut[mass, t] = 1 - b.bipolar_thermal_conductivity / a.bipolar_thermal_conductivity
    assert cut[1.0, 300.0] == pytest.approx(0.6, abs=0.15)
    assert cut[0.5, 300.0] == pytest.approx(0.8, abs=0.15)
    assert cut[1.0, 600.0] < cut[1.0, 300.0] and cut[0.5, 600.0] < cut[0.5, 300.0]


# ------------------------------------------------------------------ bands that line up
def test_minority_carriers_at_an_aligned_inclusion():
    particles = te.AlignedInclusions(4e-9, 0.05, te.silicon_carbide(), -0.45)
    e, h = te.two_band_silicon().states(900.0, 1e25)
    major, minor = particles.bands(e), particles.for_minority(1.7).bands(h)
    outside = ~major.inside
    assert minor.band_edge[outside] == pytest.approx(-major.band_edge[outside])
    gap = 1.12                                                               # any gap: the edges of both bands stay parallel
    lower = -gap - minor.band_edge
    step = major.band_edge - lower
    assert step[outside] == pytest.approx(gap) and step[major.inside] == pytest.approx(gap + 1.7 - 0.45)
    with pytest.raises(ValueError, match="TwoBandModel"):
        particles.for_minority(1.7).rate(te.carrier_state(te.silicon_holes(), 900.0, 1e22))
    e, h = te.two_band_silicon().states(1400.0, 1e24)
    with pytest.warns(UserWarning, match="minority"):
        particles.for_minority(1.7).bands(h)


def test_without_bending_the_minority_carriers_see_a_flat_barrier():
    si = te.silicon()
    _, h = te.two_band_silicon().states(800.0, 1e25)
    same = te.AlignedInclusions(3e-9, 0.05, si, 0.0, doping=1e25).for_minority(0.2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = same.rate(h)
    flat = te.SphericalInclusions(3e-9, 0.05, 0.2).rate(h)
    middle = (h.energy > 0.01) & (h.energy < 0.8)
    assert found[middle] == pytest.approx(flat[middle], rel=0.02)


def test_wrong_input_is_refused():
    with pytest.raises(ValueError, match="carrier"):
        te.TwoBandModel(te.TransportModel(NARROW, te.AcousticPhonons()), te.TransportModel(NARROW, te.AcousticPhonons()))
