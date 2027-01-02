"""Bands on a mesh, and inclusions that scatter on their energy surfaces."""
from types import SimpleNamespace

import numpy as np
import pytest

import ThermoElectric as te
from ThermoElectric.constants import HBAR, HBAR_J, M_E, Q
from ThermoElectric.scattering.ellipsoid import born_rates, scaled_axes, sphere_rates
from ThermoElectric.scattering.oriented import _surface
from ThermoElectric.waves import Regions, scattering_strength

CELL = 5e-10 * np.eye(3)
ELLIPSOID = te.EllipsoidalBand(0.98, 0.19)
ENERGIES = np.array([0.01, 0.03, 0.1, 0.2, 0.35])


def valley(masses, sign=1):
    def energy(k):
        k = (k + np.pi / 5e-10) % (2 * np.pi / 5e-10) - np.pi / 5e-10
        return sign * HBAR_J ** 2 / (2 * M_E * Q) * (k ** 2 @ (1 / np.asarray(masses)))
    return energy


@pytest.fixture(scope="module")
def mesh():
    return te.FullBand.from_function(valley((0.98, 0.19, 0.19)), CELL, -1, mesh=(32, 32, 32), energy_max=0.4, levels=12,
                                     points=600)


def states(band, density=1e25):
    return te.carrier_state(te.Material("test", band, 11.7, carrier=getattr(band, "carrier", "n")), 300, density)


def at(state, values):
    return np.interp(ENERGIES, state.energy, values)


def test_mesh_gives_back_an_ellipsoidal_valley(mesh):
    assert mesh.valleys == 1
    assert mesh.edge_energy == pytest.approx(0, abs=1e-6)
    assert mesh.dos(ENERGIES) == pytest.approx(ELLIPSOID.dos(ENERGIES), rel=0.01)
    assert mesh.velocity(ENERGIES) == pytest.approx(ELLIPSOID.velocity(ENERGIES), rel=0.005)
    assert te.fermi_level(mesh, 1e25, 300) == pytest.approx(te.fermi_level(ELLIPSOID, 1e25, 300), abs=5e-4)


@pytest.mark.parametrize("shape, size", [("sphere", (4e-9,)), ("box", (5e-9, 8e-9, 3e-9))])
def test_weak_inclusions_agree_with_the_integral_over_the_ellipsoid(mesh, shape, size):
    s, exact = states(mesh), states(ELLIPSOID)
    found = at(s, te.SurfaceInclusions(shape, size, 0.05, 0.005).rate(s))
    assert found == pytest.approx(at(exact, te.BornInclusions(shape, size, 0.05, 0.005).rate(exact)), rel=0.025)


def test_rough_walls_on_an_ellipsoid(mesh):
    """A wall of area A and normal nu takes N v A (3/16 + 25/48 nu_i^2) of the momentum along i after the scaling."""
    pores = te.SurfaceInclusions("sphere", (4e-9,), 0.05, None)
    along, across = scaled_axes(ELLIPSOID)
    faces = _surface("sphere", (4e-9,), np.array([along, across, across]))
    weight = 1 / np.array([0.98, 0.19, 0.19])
    lost = 3 / 16 * faces.sum() + 25 / 48 * faces @ weight / weight.sum()
    exact = pores.number * lost * ELLIPSOID.scattering_velocity(ENERGIES)
    s = states(mesh)
    assert at(s, pores.rate(s)) == pytest.approx(exact, rel=0.01)


def test_rough_walls_on_a_sphere_take_13_ninths_of_the_smooth_ones():
    band = te.FullBand.from_function(valley((0.3, 0.3, 0.3)), CELL, -1, mesh=(24, 24, 24), energy_max=0.4, levels=8, points=500)
    s, smooth = states(band), te.ConvexPores(4e-9 / 3, 0.05)
    ratio = at(s, te.SurfaceInclusions("sphere", (4e-9,), 0.05, None).rate(s)) / at(s, smooth.rate(s))
    assert ratio == pytest.approx(13 / 9, rel=0.01)


def test_tensors_without_inclusions_follow_the_masses(mesh):
    model = te.TransportModel(te.Material("test", mesh, 11.7), te.ConstantLifetime(2e-14))
    tensors, scalar = te.transport_tensors(model, 300, 1e25), model.solve(300, 1e25)
    sigma = np.diag(tensors.conductivity)
    assert sigma.mean() == pytest.approx(scalar.conductivity, rel=1e-6)
    assert sigma[1] / sigma[0] == pytest.approx(0.98 / 0.19, rel=0.02)
    assert np.abs(tensors.conductivity - np.diag(sigma)).max() < 2e-3 * sigma.max()
    assert np.diag(tensors.seebeck) == pytest.approx(np.full(3, scalar.seebeck), rel=0.01)
    assert np.diag(tensors.thermal_conductivity).mean() == pytest.approx(scalar.thermal_conductivity, rel=1e-3)


def test_modes_solve_the_boltzmann_equation(mesh):
    surface, tau = mesh.surfaces[5], 3e-14
    pores = te.SurfaceInclusions("sphere", (4e-9,), 0.05, 0.01)
    k = pores.coupling(mesh, surface)
    matrix = np.diag(1 / tau + k @ surface.weight) - k * surface.weight
    path = np.linalg.solve(matrix, surface.velocity)
    direct = (surface.weight[:, None] * surface.velocity).T @ path
    from ThermoElectric.fullband import _spectra
    rates, modes = _spectra(mesh, (pores,))[5]
    assert (modes / (rates + 1 / tau)[:, None]).T @ modes == pytest.approx(direct, rel=1e-8, abs=1e-8 * direct.max())


def test_full_solution_conducts_at_least_as_well_as_the_average_rate(mesh):
    model = te.TransportModel(te.Material("test", mesh, 11.7),
                              [te.ConstantLifetime(1e-13), te.SurfaceInclusions("sphere", (3e-9,), 0.05, 0.02)])
    full = np.trace(te.transport_tensors(model, 300, 1e25).conductivity) / 3
    average = model.solve(300, 1e25).conductivity
    assert average < full < 1.5 * average


def test_holes_mirror_electrons(mesh):
    down = te.FullBand.from_function(valley((0.98, 0.19, 0.19), -1), CELL, 1, mesh=(32, 32, 32), energy_max=0.4, levels=12,
                                     points=600, carrier="p")
    mechanisms = [te.ConstantLifetime(1e-13), te.SurfaceInclusions("sphere", (4e-9,), 0.05, None)]
    n, p = (te.transport_tensors(te.TransportModel(te.Material("test", b, 11.7, carrier=b.carrier), mechanisms), 300, 1e25)
            for b in (mesh, down))
    assert p.conductivity == pytest.approx(n.conductivity, rel=1e-6, abs=1e-3)
    assert np.diag(p.seebeck) == pytest.approx(-np.diag(n.seebeck), rel=1e-6)


def test_wrong_input_is_refused(mesh):
    with pytest.raises(ValueError, match="crosses"):
        te.FullBand.from_function(valley((1, 1, 1)), CELL, 0.5, mesh=(8, 8, 8))
    with pytest.raises(TypeError, match="FullBand"):
        te.SurfaceInclusions("sphere", (4e-9,), 0.05, None).rate(states(ELLIPSOID))
    with pytest.raises(ValueError, match="carriers"):
        wrong = te.Material("test", mesh, 11.7, carrier="p")
        te.transport_tensors(te.TransportModel(wrong, te.ConstantLifetime(1e-14)), 300, 1e25)
    with pytest.warns(UserWarning, match="Born"):
        te.SurfaceInclusions("sphere", (4e-9,), 0.05, 1.0).rate(states(mesh))
    with pytest.warns(UserWarning, match="energy_max"):
        te.transport_tensors(te.TransportModel(te.Material("test", mesh, 11.7), te.ConstantLifetime(1e-14)), 900, 1e25)


# ------------------------------------------------------------------ barriers of any height
def momentum_loss(surface, squared):
    """Rate per inclusion, m^3/s, at which the current along each axis is lost."""
    w, v = surface.weight, surface.velocity
    lost = [w @ (squared * (x[:, None] - x) ** 2) @ w / np.sum(w * x ** 2) for x in v.T]
    return np.pi / HBAR * np.array(lost)


@pytest.mark.parametrize("barrier, energy", [(0.05, 0.08), (0.2, 0.02), (0.2, 0.25), (0.6, 0.08), (-0.1, 0.08)])
def test_waves_agree_with_partial_waves_on_an_ellipsoid(mesh, barrier, energy):
    """Partial waves in scaled coordinates are a separate solution, for spheres in ellipsoidal valleys only."""
    surface = mesh.surface(energy)
    found = momentum_loss(surface, scattering_strength(mesh, surface, "sphere", (4e-9,), barrier))
    along, across = sphere_rates(ELLIPSOID, 4e-9, barrier, np.array([energy]), None)[:, 0]
    assert found == pytest.approx([along, across, across], rel=0.045, abs=0)


def test_waves_at_a_weak_barrier_agree_with_the_golden_rule_for_cylinders(mesh):
    size, surface = ("cylinder", (2e-9, 8e-9)), mesh.surface(0.1)
    found = momentum_loss(surface, scattering_strength(mesh, surface, *size, 0.002))
    element = te.BornInclusions(*size, 0.05, 0.002).mean_square_element
    along, across = born_rates(element, ELLIPSOID, np.array([0.1]))[:, 0]
    assert found == pytest.approx([along, across, across], rel=0.05, abs=0)


def test_waves_in_a_transport_model(mesh):
    small = te.FullBand.from_function(valley((0.98, 0.19, 0.19)), CELL, -1, mesh=(24, 24, 24), energy_max=0.4, levels=4,
                                      points=300)
    s = states(small)
    waves = te.SurfaceInclusions("sphere", (3e-9,), 0.05, 0.3, method="waves")
    exact = states(ELLIPSOID)
    at_levels = [0.1, 0.225, 0.4]
    spheres = te.SphericalInclusions(3e-9, 0.05, 0.3).rate(exact)
    assert np.interp(at_levels, s.energy, waves.rate(s)) == pytest.approx(np.interp(at_levels, exact.energy, spheres), rel=0.05)
    with pytest.raises(ValueError, match="finite barrier"):
        te.SurfaceInclusions("sphere", (3e-9,), 0.05, None, method="waves")
    with pytest.raises(ValueError, match="method"):
        te.SurfaceInclusions("sphere", (3e-9,), 0.05, 0.3, method="exact")
    with pytest.raises(ValueError, match="lower cutoff"):
        scattering_strength(small, small.surfaces[1], "sphere", (60e-9,), 0.3)


# ------------------------------------------------------------------ silicon
A = 5.43e-10
DIAMOND = A / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])


def test_silicon_pseudopotential():
    x = np.linspace(0.75, 1, 251)
    line = te.silicon_pseudopotential(np.outer(x, [2 * np.pi / A, 0, 0]))
    top = te.silicon_pseudopotential(np.zeros((1, 3)))[3, 0]
    assert x[line[4].argmin()] == pytest.approx(0.85, abs=0.01)                      # measured: 0.85
    assert line[4].min() - top == pytest.approx(0.8, abs=0.1)
    assert line[4, -1] == pytest.approx(line[5, -1], abs=0.01)                       # the two bands meet at X
    shifted = te.silicon_pseudopotential(np.array([[0.3, 0.1, 0.2], [1.3, -0.9, 1.2]]) * 2 * np.pi / A)
    assert shifted[:, 0] == pytest.approx(shifted[:, 1], abs=1e-6)


@pytest.fixture(scope="module")
def silicon():
    return te.FullBand.from_function(te.silicon_pseudopotential, DIAMOND, 10.9, mesh=(24, 24, 24), energy_max=0.3, levels=6,
                                     points=800)


def test_silicon_has_six_valleys_that_meet_at_x(silicon):
    assert silicon.valleys == 6
    ellipsoid = te.EllipsoidalBand(0.87, 0.185, 6)
    assert silicon.dos(0.05) == pytest.approx(ellipsoid.dos(0.05), rel=0.15)
    assert silicon.dos(0.2) > 1.2 * ellipsoid.dos(0.2)                               # the next band joins at 0.13 eV


def test_regions_of_silicon(silicon):
    """Two valleys meet at each X point, so each band has three regions, equal by symmetry."""
    regions = Regions(silicon)
    assert [r.band for r in regions.all] == [0, 0, 0, 1, 1, 1]
    assert [r.source is None for r in regions.all] == [True, False, False] * 2
    for surface in silicon.surfaces:
        for band in (0, 1):
            label = regions.find(band, surface.k[surface.band == band] @ np.linalg.inv(silicon.reciprocal))[0]
            assert not len(label) or np.bincount(label, minlength=3) / len(label) == pytest.approx(np.full(3, 1 / 3), abs=0.02)
    open_surface = te.FullBand.from_function(lambda k: 1 - np.cos(k * 5e-10).sum(1) / 3, CELL, -1, mesh=(12,) * 3, energy_max=1.0,
                                             levels=3, points=200)
    with pytest.raises(ValueError, match="whole Brillouin zone"):
        Regions(open_surface)


def test_waves_at_a_weak_barrier_agree_with_the_golden_rule_in_silicon(silicon):
    surface = silicon.surface(0.06)
    waves = te.SurfaceInclusions("sphere", (3e-9,), 0.05, 0.002, method="waves").coupling(silicon, surface)
    born = te.SurfaceInclusions("sphere", (3e-9,), 0.05, 0.002).coupling(silicon, surface)
    assert momentum_loss(surface, waves) == pytest.approx(momentum_loss(surface, born), rel=0.03)


def test_overlaps(silicon):
    for surface, low in ((silicon.surfaces[1], 0.9), (silicon.surfaces[-1], 0.0)):
        o = te.silicon_overlap(silicon, surface)
        assert np.diag(o) == pytest.approx(1)
        assert o == pytest.approx(o.T) and o.min() >= 0 and o.max() < 1 + 1e-9
        near = np.linalg.norm(silicon.difference(surface.k, surface.k), axis=2) < 3e8
        assert o[near].min() > low - 1e-9
    assert o[near].min() < 0.1                                                       # states on both sides of the crossing


def test_boltztrap_interpolation():
    spglib = pytest.importorskip("spglib")
    pytest.importorskip("BoltzTraP2")
    from ase import Atoms
    from BoltzTraP2.units import Angstrom, eV
    atoms = Atoms("Si2", cell=DIAMOND * 1e10, scaled_positions=[[0, 0, 0], [0.25] * 3], pbc=True)
    n = 14
    mapping, grid = spglib.get_ir_reciprocal_mesh((n,) * 3, (atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers))
    k = grid[np.unique(mapping)] / n
    bands = te.silicon_pseudopotential(k @ (2 * np.pi * np.linalg.inv(DIAMOND).T))

    def keep(emin, emax):
        used = (data.ebands.min(1) < emax) & (data.ebands.max(1) > emin)
        data.ebands = data.ebands[used]

    data = SimpleNamespace(atoms=atoms, magmom=None, kpoints=k, ebands=bands * eV, dosweight=2.0, nelect=8, mommat=None,
                           get_lattvec=lambda: atoms.get_cell().T * Angstrom)
    data.bandana = keep
    band = te.FullBand.from_boltztrap(data, multiple=60, energy_max=0.2, levels=5, points=200)
    assert band.valleys == 6
    assert band.edge_energy == pytest.approx(11.306, abs=0.02)
    assert band.dos(0.08) == pytest.approx(te.EllipsoidalBand(0.87, 0.185, 6).dos(0.08), rel=0.15)
