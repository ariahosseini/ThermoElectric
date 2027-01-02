"""Pores with a fixed orientation and long pores, against the equations of arXiv:2008.05107 and known limits."""
import warnings

import numpy as np
import pytest
from scipy.special import j1

import ThermoElectric as te
from ThermoElectric.constants import HBAR, HBAR_J, M_E, Q
from ThermoElectric.scattering.oriented import _surface

LONG = np.inf
U, LX, LY, LZ, R = 0.05, 3e-9, 2e-9, 5e-9, 2.5e-9
SHAPES = [("sphere", (R,)), ("box", (LX, LY, LZ)), ("cylinder", (R, LZ)), ("prism", (LX, LY, LZ)), ("right prism", (LX, LY, LZ))]
SILICON = te.EllipsoidalBand(0.98, 0.19, valleys=6)
ROUND = te.EllipsoidalBand(0.33, 0.33, valleys=6, alpha=0.5)


def state(band, temperature=300, density=1e26):
    return te.carrier_state(te.Material(name="test", band=band, dielectric_constant=11.7), temperature, density)


def middle(s):
    return (s.energy > 0.01) & (s.energy < 0.5)


def isosceles(x, y):
    """Bracket of Eqs. 9 and 14 divided by its denominator."""
    a, b = LX * x, LY * y
    top = a - 2 * b - 2 * a * np.exp(1j * (a / 2 + b)) + a * np.exp(1j * a) + 2 * b * np.exp(1j * a)
    return top / (LX ** 2 * x ** 3 - 4 * LY ** 2 * x * y ** 2)


def right(x, y):
    """Integral of exp(i q.r) over the triangle (0, 0), (LX, 0), (0, LY)."""
    a, b = LX * x, LY * y
    return -(x * LX * (1 - np.exp(1j * b)) - y * LY * (1 - np.exp(1j * a))) / (x * y * (a - b))


def paper(shape, q):
    """Matrix elements of the paper: finite pores (Eqs. 8-11), or long ones per length (Eqs. 12-14)."""
    x, y, z = np.moveaxis(q, -1, 0)
    size, across = np.linalg.norm(q, axis=-1), np.hypot(x, y)
    end = np.sin(LZ * z / 2) / z
    return {
        "sphere": 4 * np.pi * U / size ** 2 * (np.sin(R * size) / size - R * np.cos(R * size)),
        "box": 8 * U * np.sin(LX * x / 2) * np.sin(LY * y / 2) / (x * y) * end,
        "cylinder": 4 * np.pi * R * U * j1(R * across) / across * end,
        "prism": -4 * U * LY * isosceles(x, y) * end,
        "right prism": 2 * U * right(x, y) * end,
        "long box": 4 * U * np.sin(LX * x / 2) * np.sin(LY * y / 2) / (x * y),
        "long cylinder": 2 * np.pi * R * U * j1(R * across) / across,
        "long prism": -2 * U * LY * isosceles(x, y),
        "long right prism": U * right(x, y),
    }[shape]


@pytest.mark.parametrize("shape,dimensions", SHAPES)
def test_matrix_elements_of_the_paper(shape, dimensions):
    q = np.random.default_rng(0).normal(size=(200, 3)) * 1e9
    factor, volume = te.form_factor(shape, dimensions, q)
    np.testing.assert_allclose(np.abs(U * volume * factor), np.abs(paper(shape, q)), rtol=1e-6)
    if shape != "sphere":
        q[:, 2] = 0
        factor, area = te.form_factor(shape, dimensions[:-1] + (LONG,), q)
        np.testing.assert_allclose(np.abs(U * area * factor), np.abs(paper("long " + shape, q + [0, 0, 1e-9])), rtol=1e-6)


def on_surface(k, order=160):
    """Points of the ellipsoid through k (valley along x), weights dS and the gradient of E in eV m."""
    m = np.array([0.98, 0.19, 0.19]) * M_E
    energy = np.sum((HBAR_J * k) ** 2 / (2 * m)) / Q
    a = np.sqrt(2 * m * energy * Q) / HBAR_J
    c, w = np.polynomial.legendre.leggauss(order)
    phi = (np.arange(2 * order) + 0.5) * np.pi / order
    s = np.sqrt(1 - c[:, None] ** 2)
    n = np.stack(np.broadcast_arrays(s * np.cos(phi), s * np.sin(phi), c[:, None]), -1)
    surface = np.prod(a) * np.linalg.norm(n / a, axis=-1) * w[:, None] * np.pi / order
    return a * n, surface, np.linalg.norm(HBAR_J ** 2 * a * n / m / Q, axis=-1)


@pytest.mark.parametrize("shape,dimensions", SHAPES)
def test_lifetime_is_the_surface_integral_of_the_paper(shape, dimensions):
    """Eq. 7, integrated over the ellipsoid itself, with the angle between the group velocities."""
    mass = np.array([0.98, 0.19, 0.19])
    pores = te.OrientedInclusions(shape, dimensions, 0.05, U)
    for k in np.array([[1.1e9, 3e8, -2e8], [-4e8, 5e8, 4e8]]):
        final, surface, slope = on_surface(k)
        v, v0 = final / mass, k / mass
        cosine = v @ v0 / (np.linalg.norm(v, axis=-1) * np.linalg.norm(v0))
        element = np.abs(paper(shape, k - final)) ** 2
        rate = pores.number / (4 * np.pi ** 2 * HBAR) * np.sum(element / slope * (1 - cosine) * surface)
        assert pores.lifetime_at(k, SILICON) == pytest.approx(1 / rate, rel=1e-3, abs=0)


@pytest.mark.parametrize("shape,dimensions", SHAPES[1:])
def test_lifetime_of_long_pores_is_a_line_integral(shape, dimensions):
    """k along the pore is kept: Eq. 7 runs over an ellipse, and only the velocity across the pore turns."""
    pores = te.OrientedInclusions(shape, dimensions[:-1] + (LONG,), 0.05, U)
    k = np.array([7e8, 3e8, 4e8])
    m = np.array([0.98, 0.19]) * M_E
    a = np.sqrt(2 * m * np.sum((HBAR_J * k[:2]) ** 2 / (2 * m))) / HBAR_J
    t = (np.arange(4000) + 0.5) * 2 * np.pi / 4000
    final = np.stack([a[0] * np.cos(t), a[1] * np.sin(t), np.full(t.size, k[2])], -1)
    line = np.hypot(a[0] * np.sin(t), a[1] * np.cos(t)) * 2 * np.pi / t.size
    slope = np.hypot(*(HBAR_J ** 2 * final[:, :2] / m / Q).T)
    v, v0 = final[:, :2] / m, k[:2] / m
    cosine = v @ v0 / (np.linalg.norm(v, axis=1) * np.linalg.norm(v0))
    element = np.abs(paper("long " + shape, k - final + [0, 0, 1e-9])) ** 2
    rate = pores.number / (2 * np.pi * HBAR) * np.sum(element / slope * (1 - cosine) * line)
    assert pores.lifetime_at(k, SILICON) == pytest.approx(1 / rate, rel=1e-5, abs=0)
    assert np.isinf(pores.lifetime_at([0, 0, 5e8], SILICON))                        # moves along the pore


def test_lifetime_against_the_boltzmann_equation():
    """Lifetimes of single states give the mobility of the Boltzmann equation, solved on the ellipsoid, within 10 %."""
    pores, mass, energy, n = te.OrientedInclusions("sphere", (4e-9,), 0.05, 1e-3), np.array([0.98, 0.19, 0.19]), 0.1, 20
    c, w = np.polynomial.legendre.leggauss(n)
    phi = (np.arange(2 * n) + 0.5) * np.pi / n
    s = np.sqrt(1 - c[:, None] ** 2)
    sphere = np.stack(np.broadcast_arrays(s * np.cos(phi), s * np.sin(phi), c[:, None]), -1).reshape(-1, 3)
    share = np.repeat(w, 2 * n) / (4 * n)                                            # equal energy steps: dS/|grad E| is even
    k = sphere * np.sqrt(2 * mass * M_E * energy * Q) / HBAR_J
    v = HBAR_J * k / (mass * M_E)
    q = np.linalg.norm(k[:, None] - k[None], axis=-1) + 1.0
    element = 4 * np.pi * 1e-3 / q ** 3 * (np.sin(4e-9 * q) - 4e-9 * q * np.cos(4e-9 * q))
    jump = pores.number * 2 * np.pi / HBAR * element ** 2 * SILICON.dos_per_valley(energy) * share
    jump[np.diag_indices(len(k))] = 0                                                # no change of state
    out = jump.sum(1)
    path = np.linalg.solve(np.diag(out) - jump + out.mean() * share, v)
    exact = np.sum(share[:, None] * v * path)
    single = np.sum(share * np.sum(v ** 2, axis=1) * pores.lifetime_at(k, SILICON))
    assert single == pytest.approx(exact, rel=0.1)


@pytest.mark.parametrize("shape,dimensions", SHAPES)
def test_mean_over_directions_is_random_orientation(shape, dimensions):
    s = state(ROUND)
    pores = te.OrientedInclusions(shape, dimensions, 0.05, 1e-3)
    expected = te.BornInclusions(shape, dimensions, 0.05, 1e-3, valley="sphere").rate(s)
    np.testing.assert_allclose(pores.valley_rates(s).mean((0, 1))[middle(s)], expected[middle(s)], rtol=3e-3)


def test_sphere_has_no_orientation():
    s = state(SILICON)
    part = middle(s)
    for barrier, other in ((1e-3, te.BornInclusions("sphere", (4e-9,), 0.05, 1e-3)), (None, te.ConvexPores(4e-9 / 3, 0.05))):
        pores = te.OrientedInclusions("sphere", (4e-9,), 0.05, barrier)
        for one, two in zip(pores.axis_rates(s), other.axis_rates(s)):
            np.testing.assert_allclose(one[part], two[part], rtol=3e-3)
        np.testing.assert_allclose(pores.rate(s)[part], other.rate(s)[part], rtol=3e-3)


def test_long_round_pores_against_the_wave_equation():
    s = state(ROUND)
    weak = te.OrientedInclusions("cylinder", (3e-9, LONG), 0.05, 1e-4).rate(s)
    np.testing.assert_allclose(weak[middle(s)], te.CylindricalInclusions(3e-9, 0.05, 1e-4).rate(s)[middle(s)], rtol=0.02)
    hard = te.OrientedInclusions("cylinder", (60e-9, LONG), 0.05, None).rate(s)
    np.testing.assert_allclose(hard[middle(s)], te.CylindricalInclusions(60e-9, 0.05, None).rate(s)[middle(s)], rtol=0.03)


def test_long_pores_do_not_scatter_current_along_them():
    s = state(SILICON)
    for barrier in (1e-3, None):
        along, across = (te.OrientedInclusions("box", (LX, LY, LONG), 0.05, barrier, current=c).rate(s) for c in "zx")
        assert np.all(along == 0) and np.all(across[1:] > 0)


def test_long_limit_of_a_finite_pore():
    s = state(ROUND)
    long, finite = (te.OrientedInclusions("cylinder", (R, h), 0.05, 1e-3) for h in (LONG, 80e-9))
    e = np.array([0.03, 0.1])
    np.testing.assert_allclose(finite._born(ROUND, e, 0)[0], long._born(ROUND, e, 0)[0], rtol=0.03)
    hard = [te.OrientedInclusions("cylinder", (R, h), 0.05, None).rate(s)[-1] for h in (LONG, 1e-3)]
    assert hard[0] == pytest.approx(hard[1], rel=1e-5)


@pytest.mark.parametrize("shape,dimensions", SHAPES)
def test_impenetrable_pores_of_random_orientation(shape, dimensions):
    """The faces add up to the volume-to-surface ratio of ConvexPores."""
    s, pores = state(ROUND), te.OrientedInclusions(shape, dimensions, 0.05, None)
    surface = np.sum(_surface(shape, dimensions, np.ones(3)))
    exact = {"sphere": 4 * np.pi * R ** 2, "box": 2 * (LX * LY + LY * LZ + LX * LZ), "cylinder": 2 * np.pi * R * (R + LZ),
             "prism": LX * LY + (LX + 2 * np.hypot(LX / 2, LY)) * LZ,
             "right prism": LX * LY + (LX + LY + np.hypot(LX, LY)) * LZ}[shape]
    assert surface == pytest.approx(exact, rel=1e-4, abs=0)
    expected = te.ConvexPores(pores.volume / exact, 0.05, valley="sphere").rate(s)
    np.testing.assert_allclose(pores.valley_rates(s).mean((0, 1)), expected, rtol=1e-4)


def test_flat_pores_block_the_current_through_their_wide_side():
    model = te.bulk_silicon_model()
    through, past = (model.with_(te.OrientedInclusions("box", (3e-9, 30e-9, LONG), 0.05, None, current=c)).solve(300, 1e26)
                     for c in "xy")
    assert through.conductivity < past.conductivity < model.solve(300, 1e26).conductivity


def test_input_is_checked():
    s = state(SILICON)
    with pytest.raises(ValueError, match="unknown shape"):
        te.OrientedInclusions("star", (1e-9, 1e-9), 0.05, 0.1)
    with pytest.raises(ValueError, match="along z"):
        te.OrientedInclusions("box", (LONG, 1e-9, 1e-9), 0.05, 0.1)
    with pytest.raises(ValueError, match="axis"):
        te.OrientedInclusions("sphere", (R,), 0.05, 0.1, current="w")
    with pytest.raises(ValueError, match="OrientedInclusions"):
        te.BornInclusions("cylinder", (R, LONG), 0.05, 0.1)
    with pytest.raises(ValueError, match="barrier"):
        te.OrientedInclusions("sphere", (R,), 0.05, None).lifetime_at([1e9, 0, 0], SILICON)
    with pytest.warns(UserWarning, match="too high for the Born"):
        te.OrientedInclusions("box", (LX, LY, LONG), 0.05, 4.05).rate(s)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        te.OrientedInclusions("box", (LX, LY, LONG), 0.05, 0.01).rate(s)
        assert np.all(te.OrientedInclusions("sphere", (R,), 0.05, 0.0).rate(s) == 0)
        assert np.isinf(te.OrientedInclusions("sphere", (R,), 0.05, 0.01).lifetime_at([0, 0, 0], SILICON))
