"""Heat carried by the lattice, and what pores leave of it."""
import numpy as np
import pytest
from scipy.integrate import quad

import ThermoElectric as te

INF = np.inf


def long_pore(shape, porosity, spacing=1.0, **options):
    """Long pores that take ``porosity`` of a square cell."""
    area = porosity * spacing ** 2
    side = np.sqrt(area * 4 / np.sqrt(3))
    dimensions = {"cylinder": (np.sqrt(area / np.pi), INF), "box": (np.sqrt(area), np.sqrt(area), INF),
                  "prism": (side, side * np.sqrt(3) / 2, INF)}[shape]
    return te.PorousLattice(shape, dimensions, porosity, **options)


def close(walk, expected, relative=0.02):
    """Agreement within four standard errors and a small systematic part."""
    value, error = walk
    keep = np.isfinite(value)
    return np.all(np.abs(value - expected)[keep] < (4 * error + relative * np.abs(expected))[keep])


# ------------------------------------------------------------------ spectra
def test_silicon_against_measurements():
    """Handbook values of pure silicon, W/(m K). Four-phonon scattering is missing, so the model is too high when hot."""
    for t, measured, tolerance in ((300, 145, 0.06), (400, 98.9, 0.05), (600, 61.9, 0.05), (800, 42.2, 0.12), (1000, 31.2, 0.2)):
        assert te.silicon_phonons(t).total == pytest.approx(measured, rel=tolerance)


def test_half_of_the_heat_is_carried_by_long_paths():
    s = te.silicon_phonons(300)
    assert 0.3e-6 < np.interp(0.5, np.cumsum(s.conductivity) / s.total, s.mean_free_path) < 0.8e-6
    assert s.accumulation(1.0) == pytest.approx(s.total) and s.accumulation(1e-12) == 0


@pytest.mark.parametrize("germanium, transverse, longitudinal", [(0.2, 4.95, 6.1), (0.3, 5.85, 6.6)])
def test_slow_phonons_against_debye(germanium, transverse, longitudinal):
    """If the rate is 4 pi A f^2 and the speed v is constant, phonons below f carry k_B f / (3 v A) in each branch.

    A is that of ``examples/alloy_phonons.py`` at 1000 K. The mesh must not miss any of this heat.
    """
    s, border = te.silicon_germanium_phonons(1000, germanium), 1e12 * np.geomspace(0.05, 1, 9)[3]
    slow, expected = s.frequency < border, 0.0
    for branch, a in ((1, transverse), (2, transverse), (3, longitudinal)):
        use = slow & (s.branch == branch)
        speed = np.median(2 * np.pi * s.frequency[use] / s.wave_number[use])
        expected += te.constants.K_B * te.constants.Q * border / (3 * speed * a * 1e-16)
    assert s.conductivity[slow].sum() == pytest.approx(expected, rel=0.15)


def test_undoped_silicon_germanium_against_measurements():
    """Fit of Wang & Mingo, Appl. Phys. Lett. 97, 101903 (2010), to values measured by Steele & Rosi (1958).

    The forces are calculated and nothing is fitted. Published measurements at 300 K differ by a factor of two.
    """
    for germanium, values in ((0.2, (14.1, 9.9, 6.4)), (0.3, (12.4, 8.8, 5.7))):
        for t, measured in zip((300, 500, 1000), values):
            crystal = te.silicon_germanium_phonons(t, germanium).with_grains(1e-3)               # samples of about a millimetre
            assert crystal.total == pytest.approx(measured, rel=0.16)


def test_phonons_that_meet_as_often_as_in_measured_silicon():
    """``measured=True`` gives silicon its handbook values. The alloy, where nothing is fitted, then agrees at 1000 K as well."""
    for t, measured in ((300, 148), (600, 61.9), (1000, 31.2), (1200, 25.7)):
        assert te.silicon_phonons(t, measured=True).total == pytest.approx(measured, rel=1e-6)
    for germanium, measured in ((0.2, 6.4), (0.3, 5.7)):
        crystal = te.silicon_germanium_phonons(1000, germanium, measured=True).with_grains(1e-3)
        assert crystal.total == pytest.approx(measured, rel=0.03)
    # slow phonons only meet each other, so their rate changes by the factor; fast ones are stopped by the masses
    plain, fixed = te.silicon_germanium_phonons(1000, 0.2), te.silicon_germanium_phonons(1000, 0.2, measured=True)
    change = plain.mean_free_path / fixed.mean_free_path
    assert 1.15 < change[plain.frequency < 0.3e12].min() and change.max() < 1.3
    assert np.median(change[(plain.frequency > 3e12) & (plain.frequency < 6e12)]) < 1.05


def test_doped_silicon_germanium_against_a_measured_sample():
    """n-type alloy of space generators, Kallel et al., Mater. Sci. Eng. A 564, 65 (2013), read by Starrydata.

    The lattice part is 3.9 W/(m K) at 315 K and 3.2 at 1000 K. The size of the grains is not known: with 1 um, the model is
    slightly above, and dopant atoms hardly matter next to the germanium. See ``examples/hot_doped_alloy.py``.
    """
    alloy = te.silicon_germanium(0.2)
    model = te.TransportModel(alloy, [te.AcousticPhonons()])
    for t, density, measured in ((315, 1.4e26, 3.86), (1000, 1.07e26, 3.23)):
        phonons, electrons = te.silicon_germanium_phonons(t, 0.2, measured=True), model.state(t, density)
        doped = phonons.with_dopants(electrons, "P", 2.6e26)
        assert 1.0 < doped.with_grains(1e-6).total / measured < 1.12 < doped.with_grains(5e-6).total / measured < 1.4
        assert phonons.with_carriers(electrons).with_grains(5e-6).total == pytest.approx(doped.with_grains(5e-6).total, rel=0.01)


def test_grains_in_silicon_germanium_against_the_2021_paper():
    """Hosseini et al., Nanomaterials 11, 2591, Sec. 2: share of the single crystal that is left, read from the text.

    At 300 K the share is smaller here, because the single crystal includes phonons with paths of up to a millimetre.
    """
    def share(t, size):
        s = te.silicon_germanium_phonons(t, 0.2)
        return s.with_grains(size).total / s.total
    assert share(1100, 200e-9) == pytest.approx(0.40, abs=0.05)
    assert share(300, 200e-9) == pytest.approx(0.25, abs=0.08)
    assert share(1100, 20e-9) < 0.205 and share(300, 20e-9) < 0.105


def test_spectrum_input_and_bins():
    s = te.silicon_phonons(450)
    assert te.silicon_phonons(500).total < s.total < te.silicon_phonons(400).total
    few = s.binned(np.linspace(0, 1, 11))
    assert few.total == pytest.approx(s.total)
    assert np.sum(few.conductivity / few.mean_free_path) == pytest.approx(np.sum(s.conductivity / s.mean_free_path), rel=0.01)
    with pytest.raises(ValueError, match="300 to 1300"):
        te.silicon_phonons(200)
    with pytest.raises(ValueError, match="0.2 or 0.3"):
        te.silicon_germanium_phonons(300, 0.5)
    with pytest.raises(ValueError, match="positive"):
        te.PhononSpectrum([0.0, 1.0], [1.0, 1.0])


def test_phono3py_file(tmp_path):
    h5py = pytest.importorskip("h5py")
    with h5py.File(tmp_path / "kappa.hdf5", "w") as f:
        f["temperature"], f["mesh"] = [300.0, 400.0], [2, 1, 1]
        f["gamma"] = np.array([[[0.1, 0.0]], [[0.2, 0.0]]])                       # THz
        f["gamma_isotope"] = np.array([[0.1, 0.0]])
        f["frequency"], f["weight"] = np.array([[4.0, 9.0]]), [1]
        f["group_velocity"] = np.array([[[30.0, 40.0, 0.0], [0.0, 0.0, 0.0]]])    # THz Angstrom
        f["mode_kappa"] = np.full((2, 1, 2, 6), 6.0) * np.array([1, 0])[None, None, :, None]
    s = te.PhononSpectrum.from_phono3py(tmp_path / "kappa.hdf5", 310)
    assert s.temperature == 300 and s.total == pytest.approx(3)
    assert s.mean_free_path == pytest.approx([5000 / (4 * np.pi * 0.2e12)])


# ------------------------------------------------------------------ limits of the formula
def test_boundary_lengths():
    r, phi = 5e-9, 0.1
    inverse = 3 * phi / (r * (1 - phi))                                             # surface over solid volume
    for walls, factor in (("elastic", 36 / 13), ("thermal", 4)):
        p = te.PorousLattice("sphere", (r,), phi, walls=walls)
        assert p.boundary_length == pytest.approx(factor / inverse)
    assert te.PorousLattice("sphere", (r,), phi, specularity=1).boundary_length == pytest.approx(4 / inverse)
    cube = te.PorousLattice("box", (r,) * 3, phi)
    assert cube.boundary_length == pytest.approx(36 / 13 * (1 - phi) / phi * r / 6)
    film = te.PorousLattice("cylinder", (r, INF), 0.0, thickness=1.0)
    assert film.boundary_length[0] == pytest.approx(8 / 3)                          # Fuchs & Sondheimer for thick films


def test_boundary_length_against_direct_integration():
    """Momentum that a rough wall takes from phonons drifting along x, summed over the directions of flight."""
    p = te.PorousLattice("prism", (2.0, 1.0, 3.0), 0.05)
    normals, areas = p.surface["normals"], p.surface["areas"]
    c, w = np.polynomial.legendre.leggauss(400)
    phi = (np.arange(400) + 0.5) * 2 * np.pi / 400
    s = np.sqrt(1 - c ** 2)
    d = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.outer(c, np.ones(400))], -1).reshape(-1, 3)
    w = np.repeat(w, 400) / 800
    loss = 0
    for n, a in zip(normals, areas):
        towards = np.maximum(-d @ n, 0)
        loss = loss + a * np.sum((w * towards)[:, None] * d * (d - 2 / 3 * n), axis=0)
    assert p.boundary_length == pytest.approx(p.surface["volume"] * 0.95 / 0.05 / (3 * loss), rel=1e-3)


def test_large_pores_follow_fourier():
    p = te.PorousLattice("sphere", (1.0,), 0.1)
    assert p.suppression(1e-9)[()] == pytest.approx(te.effective_medium.spheres(0.1, "cubic"))
    for shape, strength in (("box", 2.188), ("prism", 2.581)):                      # exact for one square or triangle
        got = long_pore(shape, 0.01).diffusive_factor
        assert (0.99 / got[:2] - 1) / 0.01 + 1 == pytest.approx(strength, rel=0.04)
        assert got[2] == pytest.approx(0.99)
    for p in (long_pore("cylinder", 0.25), te.PorousLattice("sphere", ((0.6 / 4 / np.pi) ** (1 / 3),), 0.2)):
        assert p._fourier() == pytest.approx(p.diffusive_factor, rel=0.02)          # the grid against the closed formulas


# ------------------------------------------------------------------ random walk
def test_walk_without_pores_keeps_the_conductivity():
    s = te.PhononSpectrum([1e-8, 1e-7], [40.0, 60.0])
    assert close(te.PorousLattice("sphere", (2e-8,), 0.0).walk(s), np.full(3, 100.0))


def test_walk_in_a_film_against_fuchs_and_sondheimer():
    film = te.PorousLattice("cylinder", (0.4, INF), 0.0, thickness=1.0)
    for path in (0.5, 2.0):
        lost = quad(lambda t, path: (t ** -3 - t ** -5) * (1 - np.exp(-t / path)), 1, INF, args=(path,))[0]
        value, error = film.walk(path)
        assert np.isnan(value[2])
        assert close((value, error), 1 - 1.5 * path * lost)


@pytest.mark.parametrize("shape", ["cylinder", "box", "prism"])
def test_walk_against_the_formula_for_few_long_pores(shape):
    p = long_pore(shape, 0.05)
    for path in (0.3, 3.0):
        formula = np.array([p.suppression(path, axis) for axis in "xyz"])
        # for round pores, the average of many walks is 7 to 8 % below the formula at a mean free path of three cells
        assert close(p.walk(path), formula, relative=0.08 if shape == "cylinder" else 0.12)


@pytest.mark.parametrize("shape, dimensions", [("sphere", (0.2,)), ("box", (0.35, 0.35, 0.35)), ("cylinder", (0.2, 0.4)),
                                               ("right prism", (0.4, 0.4, 0.4))])
def test_walk_against_the_formula_for_closed_pores(shape, dimensions):
    p = te.PorousLattice(shape, dimensions, 1.0 * te.PorousLattice(shape, dimensions, 0.01).surface["volume"])
    assert p.cell == pytest.approx(np.ones(3))
    assert close(p.walk(1.0), np.array([p.suppression(1.0, axis) for axis in "xyz"]), relative=0.05)


def test_smooth_walls_do_not_hinder_flow_along_the_pores():
    p = long_pore("cylinder", 0.2, specularity=1.0)
    value, error = p.walk(1.0)
    assert value[2] == pytest.approx(0.8, abs=4 * error[2])
    assert value[0] < 0.45


def test_pores_against_the_effective_medium_paper():
    """Hosseini et al., arXiv:2105.10613, Table I: characteristic length over spacing and diffusive factor of long pores.

    The authors' solver has thermal walls. Their lengths come from a fixed Fourier temperature, which makes them an upper bound.
    """
    table = (("cylinder", 0.05, 3.92, 0.90), ("cylinder", 0.25, 1.82, 0.59), ("box", 0.05, 3.22, 0.90), ("box", 0.25, 1.58, 0.56),
             ("prism", 0.05, 2.74, 0.90), ("prism", 0.25, 1.14, 0.51))
    for shape, porosity, length, factor in table:
        p = long_pore(shape, porosity, walls="thermal")
        assert p.diffusive_factor[0] == pytest.approx(factor, abs=0.03)
        assert p.boundary_length[0] == pytest.approx(length, rel=0.22)


def test_porous_silicon_against_published_values():
    si = te.silicon_phonons(300)
    # "as low as ~30 W/m/K" for 8 nm pores at 5 %: Hosseini et al., arXiv:2008.05107
    assert te.PorousLattice("sphere", (4e-9,), 0.05).conductivity(si) == pytest.approx(30, rel=0.1)
    # films of 250 nm: the closed one conducts nearly half of the bulk; 280 nm holes at 400 nm leave a third of Fourier's value.
    # Duncan et al., arXiv:1912.06211
    film = te.PorousLattice("cylinder", (140e-9, INF), 0.0, thickness=250e-9)
    assert film.conductivity(si) / si.total == pytest.approx(0.5, abs=0.05)
    holes = te.PorousLattice("cylinder", (140e-9, INF), np.pi * 0.35 ** 2, thickness=250e-9)
    assert holes.conductivity(si) / si.total / holes.diffusive_factor[0] == pytest.approx(1 / 3, abs=0.05)


def test_wrong_input_is_refused():
    with pytest.raises(ValueError, match="touch"):
        te.PorousLattice("sphere", (1.0,), 0.6).walk(1.0)
    with pytest.raises(ValueError, match="film"):
        te.PorousLattice("sphere", (1.0,), 0.1, thickness=1.0)
    with pytest.raises(ValueError, match="shape"):
        te.PorousLattice("star", (1.0,), 0.1)
    with pytest.raises(ValueError, match="dimensions"):
        te.PorousLattice("box", (1.0,), 0.1)
    with pytest.raises(ValueError, match="walls"):
        te.PorousLattice("sphere", (1.0,), 0.1, walls="soft")
