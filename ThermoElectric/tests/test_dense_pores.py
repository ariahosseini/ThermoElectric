"""Closely packed pores: arrays, phonons and electrons followed through them, and dead layers."""
import numpy as np
import pytest
from scipy.integrate import quad

import ThermoElectric as te

INF, NM = np.inf, 1e-9


def pores(*args, walkers=3000, **options):
    out = te.PorousLattice(*args, **options)
    out.walkers = walkers
    return out


# ------------------------------------------------------------------ arrays
@pytest.mark.parametrize("shape, array, porosity", [("cylinder", "square", 0.6), ("cylinder", "hexagonal", 0.7),
                                                    ("sphere", "square", 0.4)])
def test_volume_factor_against_fouriers_law_on_a_grid(shape, array, porosity):
    p = pores(shape, (1.0, INF)[:2 if shape == "cylinder" else 1], porosity, array=array)
    assert p._fourier() == pytest.approx(p.diffusive_factor, rel=0.03)


def test_volume_factors_of_arrays():
    em = te.effective_medium
    for array in ("square", "hexagonal"):
        assert em.cylinders_across(0.05, array) == pytest.approx(em.cylinders_across(0.05), rel=1e-4)
    assert em.spheres(0.05, "cubic") == pytest.approx(em.spheres(0.05), rel=1e-4)
    with pytest.raises(ValueError, match="array"):
        em.spheres(0.1, "square")


@pytest.mark.parametrize("shape, array, touching", [("cylinder", "square", np.pi / 4), ("sphere", "square", np.pi / 6),
                                                    ("cylinder", "hexagonal", np.pi / np.sqrt(12)),
                                                    ("sphere", "fcc", np.pi / np.sqrt(18))])
def test_pores_touch_at_the_known_porosity(shape, array, touching):
    dimensions = (1.0, INF) if shape == "cylinder" else (1.0,)
    p = pores(shape, dimensions, touching - 1e-3, array=array)
    assert p.pitch == pytest.approx(2, rel=2e-3)
    count = {"square": 1, "hexagonal": 2, "fcc": 4}[array]
    volume = np.prod(p.cell[:2]) if p.long else np.prod(p.cell)
    assert count * p.surface["volume"] / volume == pytest.approx(p.porosity)
    points = (np.random.default_rng(0).random((40000, 3)) - 0.5) * p.cell
    assert np.mean(p._inside(points)) == pytest.approx(p.porosity, abs=0.01)
    with pytest.raises(ValueError, match="touch"):
        _ = pores(shape, dimensions, touching + 1e-3, array=array).cell


def test_flat_pores_touch():
    assert pores("box", (1.0, 1.0, INF), 0.99).cell[0] > 1
    # side by side, triangles of this size and orientation fit into a square cell up to half of its area
    assert pores("prism", (1.0, 1.0, INF), 0.49).cell[0] > 1
    with pytest.raises(ValueError, match="touch"):
        _ = pores("prism", (1.0, 1.0, INF), 0.51).cell


# ------------------------------------------------------------------ phonons
def test_two_ways_to_follow_phonons_agree():
    """One counts time and the other collisions. The lengths between them depend on both walls and collisions."""
    p = pores("cylinder", (1.0, INF), 0.5, array="hexagonal")
    value, error = p.walk(p.pitch, walkers=3000)
    kept = p._spread(p.pitch, 6000, np.random.default_rng(1))
    assert np.all(np.abs(kept - value) < 4 * error + 0.03 * value)


def test_walk_in_a_film_against_fuchs_and_sondheimer():
    film = pores("cylinder", (0.5, INF), 0.0, thickness=1.0, walkers=6000)
    for path in (0.2, 1.0, 10.0, 100.0):
        lost = quad(lambda t, path: (t ** -3 - t ** -5) * (1 - np.exp(-t / path)), 1, INF, args=(path,))[0]
        assert film.suppression(path, method="walk") == pytest.approx(1 - 1.5 * path * lost, rel=0.06)


def test_dense_pores_shade_each_other():
    """Few pores follow the formula. Dense ones let more of the long mean free paths pass."""
    few, many = pores("cylinder", (1.0, INF), 0.03), pores("cylinder", (1.0, INF), 0.5)
    assert few.suppression(few.pitch, method="walk") == pytest.approx(few.suppression(few.pitch), rel=0.04)
    assert 1.2 < many.suppression(30 * many.pitch, method="walk") / many.suppression(30 * many.pitch) < 2
    assert many.suppression(1e-6, method="walk") == pytest.approx(many.diffusive_factor[0], rel=1e-4)


def test_film_with_holes_against_published_calculation_and_measurement():
    """340 nm film, 135 nm holes at 206 nm: 19.7 W/(m K) by Monte Carlo with first-principles phonons, 16.5 measured.

    Vega-Flick et al., AIP Adv. 6, 121903 (2016), arXiv:1610.01530.
    """
    film = pores("cylinder", (67.5 * NM, INF), np.pi / 4 * (135 / 206) ** 2, thickness=340 * NM, walkers=6000)
    value = film.conductivity(te.silicon_phonons(300), method="walk")
    assert value == pytest.approx(19.7, rel=0.1)
    assert 1 < value / 16.5 < 1.35


# ------------------------------------------------------------------ dead layer
@pytest.mark.parametrize("shape, dimensions", [("sphere", (3.0,)), ("box", (3.0, 4.0, 5.0)), ("cylinder", (3.0, 4.0)),
                                               ("prism", (3.0, 4.0, 5.0)), ("right prism", (3.0, 4.0, 5.0))])
def test_dead_layer_moves_every_wall(shape, dimensions):
    p = pores(shape, dimensions, 0.01)
    larger = p.with_dead_layer(0.5)
    assert larger.pitch == pytest.approx(p.pitch)
    if shape in ("box", "cylinder"):
        assert larger.surface["offsets"] == pytest.approx(p.surface["offsets"] + 0.5)
    elif "prism" in shape:                                                   # the inscribed circle touches all three sides
        def inscribed(s):
            return s["volume"] / s["size"][2] * 2 / np.sum(s["areas"][:3] / s["size"][2])
        assert inscribed(larger.surface) == pytest.approx(inscribed(p.surface) + 0.5)
        assert larger.dimensions[2] == pytest.approx(6)
    else:
        assert larger.dimensions == (3.5,)


def test_dead_layer_of_a_film():
    film = te.PorousLattice("cylinder", (5.0, INF), 0.1, thickness=20.0).with_dead_layer(2.0)
    assert film.thickness == 16 and film.dimensions == (7.0, INF)
    assert film.porosity == pytest.approx(0.1 * 1.4 ** 2)
    assert film.suppression(1e-9) == pytest.approx(0.8 * te.effective_medium.cylinders_across(0.196, "square"), rel=1e-6)
    with pytest.raises(ValueError, match="depth"):
        film.with_dead_layer(8.0)
    with pytest.raises(ValueError, match="nothing"):
        te.PorousLattice("cylinder", (5.0, INF), 0.5).with_dead_layer(5.0)


# ------------------------------------------------------------------ electrons
@pytest.mark.parametrize("shape, dimensions", [("box", (20 * NM, 10 * NM, INF)), ("sphere", (10 * NM,))])
def test_few_smooth_pores_against_the_rate_on_ellipsoids(shape, dimensions):
    """``OrientedInclusions`` integrates over the walls in the stretched valley. A spherical valley would scatter less."""
    model = te.bulk_silicon_model()
    state = model.state(300, 1e26)
    band, i = state.band, state.energy.size // 2
    valley = tuple(np.sqrt(band.conductivity_mass / m) for m in (band.longitudinal_mass, *[band.transverse_mass] * 2))
    p = te.PorousLattice(shape, dimensions, 0.03, specularity=1.0)
    path = p.pitch
    kept = p._spread(path, 40000, np.random.default_rng(0), valley)
    for axis, name in enumerate("xyz"):
        rate = te.OrientedInclusions(shape, dimensions, 0.03, None, current=name).rate(state)[i]
        expected = p.diffusive_factor[axis] / (1 + path * rate / state.velocity[i])
        assert kept[axis] == pytest.approx(expected, rel=0.03)


def test_electrons_between_large_pores_lose_only_volume():
    """So do measured holey films: sigma follows (1 - phi)/(1 + phi) and S stays, Ma et al., arXiv:2010.01232."""
    model, density = te.bulk_silicon_model(), 3.6e25
    p = pores("cylinder", (2e-6, INF), 0.38)
    got, bulk = p.transport(model, 300, density), model.solve(300, density)
    assert got.conductivity / bulk.conductivity == pytest.approx(p.diffusive_factor[0], rel=0.01)
    assert got.conductivity / bulk.conductivity == pytest.approx(0.62 / 1.38, rel=0.03)
    assert got.seebeck == pytest.approx(bulk.seebeck, rel=1e-3)


def test_dense_pores_stop_heat_more_than_charge():
    model, density = te.bulk_silicon_model(), np.array([5e25, 1e26])
    p = pores("cylinder", (8 * NM, INF), 0.35, walkers=2000)
    got, bulk = p.transport(model, 800, density), model.solve(800, density)
    assert got.conductivity.shape == (2,)
    charge = got.conductivity / bulk.conductivity
    assert np.all(charge < p.diffusive_factor[0]) and np.all(charge > 0.6 * p.diffusive_factor[0])
    phonons = te.silicon_phonons(800).with_dopants(model.state(800, 1e26), "P")
    kept = p.conductivity(phonons, method="walk")
    assert kept / phonons.total < 0.5 * charge[1]
    assert got.zt(kept)[1] > 1.7 * bulk.zt(phonons.total)[1]


def test_wrong_input_is_refused():
    with pytest.raises(ValueError, match="array"):
        te.PorousLattice("sphere", (1.0,), 0.1, array="hexagonal")
    with pytest.raises(ValueError, match="array"):
        te.PorousLattice("cylinder", (1.0, INF), 0.1, array="fcc")
    with pytest.raises(ValueError, match="method"):
        te.PorousLattice("sphere", (1.0,), 0.1).suppression(1.0, method="guess")
    with pytest.raises(ValueError, match="thermal"):
        te.PorousLattice("sphere", (1.0,), 0.1, walls="thermal").suppression(1.0, method="walk")
    polar = te.TransportModel(te.gallium_arsenide(), [te.AcousticPhonons(), te.PolarOpticalPhonons()])
    with pytest.raises(ValueError, match="momentum"):
        te.PorousLattice("sphere", (1e-8,), 0.1).transport(polar, 300, 1e24)
