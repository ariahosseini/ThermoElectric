"""Pores and nanoscale inclusions.

The inclusion is a region where the band edge is raised by ``barrier`` (eV). For a pore this is the electron
affinity; for a second phase it is the band offset, which may be negative (a well).

Which class to use
------------------
SphericalInclusions, CylindricalInclusions
    Exact for one inclusion at any barrier height and radius.
ConvexPores
    Any convex shape, in the limit where the wavelength is short and the barrier is high.
BornInclusions
    Any shape with a form factor, oriented at random, for weak barriers only. A warning is given outside that range.
OrientedInclusions
    The same shapes turned the same way everywhere, and long parallel pores with a round, rectangular or triangular
    cross-section. For weak barriers, or impenetrable and larger than the wavelength.

Ellipsoidal valleys
-------------------
With an ``EllipsoidalBand``, spheres, convex pores and Born inclusions scatter between states on the true ellipsoidal
energy surface; ``axis_rates`` gives the rates along and across a valley. See ``ThermoElectric.scattering.ellipsoid``.
Set ``valley="sphere"`` to replace each valley with a sphere that holds as many states. Cylinders always use that sphere.
"""
import warnings

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import ive, j1, jv, jvp, spherical_jn, spherical_yn, yv, yvp

from ..constants import HBAR_J, Q
from .base import Mechanism
from .boundaries import golden_rule
from .ellipsoid import (
    TINY,
    born_rates,
    cubic_average,
    geometric_factors,
    is_ellipsoidal,
    scaled_axes,
    sphere_rates,
)


def _check(volume_fraction):
    if not 0 <= volume_fraction < 1:
        raise ValueError("volume_fraction must be at least 0 and below 1")


def _wells(k, mass, barrier):
    """Squared wave vector inside the inclusion, 1/m^2 (negative under a barrier)."""
    return k ** 2 - 2 * mass * barrier * Q / HBAR_J ** 2


def _interpolated(function, energy, points=160):
    """Evaluate a slow function on a coarse grid in sqrt(E) and interpolate."""
    e = np.asarray(energy, dtype=float)
    top = e.max()
    grid = np.linspace(np.sqrt(top) / 400, np.sqrt(top), points) ** 2
    values = np.array([function(g) for g in grid])
    return np.interp(np.sqrt(np.clip(e, grid[0], None)), np.sqrt(grid), values)


def sphere_cross_section(k, inside_squared, radius):
    """Exact momentum-transfer cross-section (m^2) of a spherical step; ``inside_squared=None`` is a hard sphere."""
    x = k * radius
    l = np.arange(int(x + 14 + 5 * x ** (1 / 3)))
    j, y = spherical_jn(l, x), spherical_yn(l, x)
    if inside_squared is None:
        d = np.arctan2(j, y)
    else:
        dj, dy = spherical_jn(l, x, True), spherical_yn(l, x, True)
        z = np.sqrt(abs(inside_squared)) * radius
        if inside_squared < 0:
            g = z * ive(l + 1.5, z) / ive(l + 0.5, z) + l
            if z < 1e-6:
                g = l.astype(float)
            d = np.arctan2(x * dj - g * j, x * dy - g * y)
        else:
            a, da = spherical_jn(l, max(z, 1e-9)), max(z, 1e-9) * spherical_jn(l, max(z, 1e-9), True)
            d = np.arctan2(x * dj * a - da * j, x * dy * a - da * y)
    return 4 * np.pi / k ** 2 * np.sum((l[:-1] + 1) * np.sin(d[:-1] - d[1:]) ** 2)


def cylinder_cross_section(k, inside_squared, radius):
    """Exact momentum-transfer cross-section per length (m) of a cylindrical step, for motion across the axis."""
    x = k * radius
    m = np.arange(int(x + 14 + 5 * x ** (1 / 3)))
    j, y = jv(m, x), yv(m, x)
    if inside_squared is None:
        d = np.arctan2(j, y)
    else:
        dj, dy = jvp(m, x), yvp(m, x)
        z = max(np.sqrt(abs(inside_squared)) * radius, 1e-6)
        if inside_squared < 0:
            g = z * ive(m + 1, z) / ive(m, z) + m
            d = np.arctan2(x * dj - g * j, x * dy - g * y)
        else:
            a, da = jv(m, z), z * jvp(m, z)
            d = np.arctan2(x * dj * a - da * j, x * dy * a - da * y)
    return 4 / k * np.sum(np.sin(d[:-1] - d[1:]) ** 2)


class _InValleys(Mechanism):
    """Inclusions whose rate can follow the shape of the valleys."""

    def __init__(self, volume_fraction, valley):
        _check(volume_fraction)
        if valley not in ("ellipsoid", "sphere"):
            raise ValueError('valley must be "ellipsoid" or "sphere"')
        self.volume_fraction, self.valley = volume_fraction, valley

    def _spherical(self, state):
        raise NotImplementedError

    def _ellipsoidal(self, state):
        raise NotImplementedError

    def axis_rates(self, state):
        """Rates (1/s) at which momentum along and across the long axis of a valley is lost."""
        if self.valley == "ellipsoid" and is_ellipsoidal(state.band):
            along, across = self._ellipsoidal(state)
            return along, across
        rate = self._spherical(state)
        return rate, rate

    def rate(self, state):
        """Average of ``axis_rates`` with the weight each axis has in the conductivity, 1/s."""
        along, across = self.axis_rates(state)
        return cubic_average(state.band, along, across) if along is not across else along


class SphericalInclusions(_InValleys):
    """Spheres of one radius at a volume fraction, scattering independently. Full solution of the wave equation.

    Parameters
    ----------
    radius : float
        m.
    volume_fraction : float
    barrier : float or None
        eV, negative for a well; None makes the spheres impenetrable.
    valley : {"ellipsoid", "sphere"}
        Scatter on the ellipsoidal energy surfaces of the band, or on the equivalent spheres.
    """

    name = "spherical inclusions"

    def __init__(self, radius, volume_fraction, barrier, valley="ellipsoid"):
        super().__init__(volume_fraction, valley)
        self.radius, self.barrier = radius, barrier
        self.number = 3 * volume_fraction / (4 * np.pi * radius ** 3)

    def _cross_section(self, band, energy):
        k = float(band.wavevector(energy))
        inside = None if self.barrier is None else _wells(k, float(band.scattering_mass(energy)), self.barrier)
        return sphere_cross_section(k, inside, self.radius)

    def _spherical(self, state):
        sigma = _interpolated(lambda e: self._cross_section(state.band, e), state.energy)
        return self.number * state.band.scattering_velocity(state.energy) * sigma

    def _ellipsoidal(self, state):
        if self.barrier == 0:
            return np.zeros((2, state.energy.size))

        def spherical(e):
            if e.size == 1:
                return np.array([self._cross_section(state.band, e[0])])
            return _interpolated(lambda x: self._cross_section(state.band, x), e)

        return self.number * sphere_rates(state.band, self.radius, self.barrier, state.energy, spherical)


class CylindricalInclusions(Mechanism):
    """Long parallel cylinders, current perpendicular to their axes. Exact partial-wave solution.

    Only motion across the axis is scattered. The rate is averaged over directions with the weight that each
    direction has in the current, which is exact when other scattering dominates.
    """

    name = "cylindrical inclusions"

    def __init__(self, radius, volume_fraction, barrier):
        _check(volume_fraction)
        self.radius, self.volume_fraction, self.barrier = radius, volume_fraction, barrier

    def rate(self, state):
        band, number = state.band, self.volume_fraction / (np.pi * self.radius ** 2)
        c, w = np.polynomial.legendre.leggauss(24)
        sine = np.sqrt(1 - c ** 2)

        def mean(e):
            k, mass = float(band.wavevector(e)), float(band.scattering_mass(e))
            width = [cylinder_cross_section(k * s, None if self.barrier is None else _wells(k * s, mass, self.barrier),
                                            self.radius) for s in sine]
            return np.sum(w * sine ** 3 * width) / np.sum(w * sine ** 2)

        return number * band.scattering_velocity(state.energy) * _interpolated(mean, state.energy, 60)


class ConvexPores(_InValleys):
    """Impenetrable convex pores of any shape, random orientation, short-wavelength (geometric) limit.

    The mean projected area of a convex body is a quarter of its surface S, so rate = phi v S / (4 V) and the
    lifetime is 4 l_c / (phi v), with the characteristic length l_c = V / S. This holds for spherical valleys;
    ellipsoidal ones multiply the rate by a constant, 1.37 for silicon.
    """

    name = "convex pores"

    def __init__(self, characteristic_length, volume_fraction, valley="ellipsoid"):
        super().__init__(volume_fraction, valley)
        self.length = characteristic_length

    def _spherical(self, state):
        return self.volume_fraction * state.band.scattering_velocity(state.energy) / (4 * self.length)

    def _ellipsoidal(self, state):
        return np.outer(geometric_factors(state.band), self._spherical(state))


# ------------------------------------------------------------------ Born approximation
SHAPES = ("sphere", "box", "cylinder", "prism", "right prism")


def _half_sinc(length, q):
    """sin(q l / 2) / (q l / 2)"""
    return np.sinc(length * q / (2 * np.pi))


def _triangle(a, b):
    """Mean of exp(i q.r) over a triangle; a and b are the phases at two of its corners, relative to the third."""
    def edge(x):
        return np.exp(0.5j * x) * np.sinc(x / (2 * np.pi))

    close, middle = np.abs(b - a) < 1e-5, (a + b) / 2
    small = np.abs(middle) < 1e-2
    slope = np.where(small, 0.5j - middle / 3 - 0.125j * middle ** 2 + middle ** 3 / 30,
                     (np.exp(1j * middle) - edge(middle)) / np.where(small, 1, middle))
    return -2j * np.where(close, slope, (edge(b) - edge(a)) / np.where(close, 1, b - a))


def form_factor(shape, dimensions, q):
    """Fourier transform of a shape divided by its volume, so that it is 1 at q = 0.

    Parameters
    ----------
    shape : {"sphere", "box", "cylinder", "prism", "right prism"}
        The base of a prism is an isosceles triangle, that of a right prism a triangle with its right angle between
        base and height.
    dimensions : tuple
        (radius,), (lx, ly, lz), (radius, height) or (base, triangle height, length), in m. The base is along x and the
        triangle height along y; the last length is along z. ``np.inf`` makes it a long pore, for q across its axis.
    q : array, shape (..., 3)
        Momentum transfer in 1/m.

    Returns
    -------
    (array, float)
        Form factor (complex for the prisms) and volume in m^3, or cross-section in m^2 for a long pore.
    """
    q = np.asarray(q, dtype=float)
    qx, qy, qz = q[..., 0], q[..., 1], q[..., 2]
    if shape == "sphere":
        r, = dimensions
        x = np.sqrt(qx ** 2 + qy ** 2 + qz ** 2) * r
        small = x < 1e-2
        y = np.where(small, 1.0, x)
        return np.where(small, 1 - x ** 2 / 10, 3 * (np.sin(y) - y * np.cos(y)) / y ** 3), 4 / 3 * np.pi * r ** 3
    if shape not in SHAPES:
        raise ValueError(f"unknown shape {shape!r}")
    length = dimensions[-1]
    ends, length = (1.0, 1.0) if np.isinf(length) else (_half_sinc(length, qz), length)
    if shape == "box":
        a, b, _ = dimensions
        return _half_sinc(a, qx) * _half_sinc(b, qy) * ends, a * b * length
    if shape == "cylinder":
        r, _ = dimensions
        x = np.maximum(np.hypot(qx, qy) * r, 1e-9)
        return 2 * j1(x) / x * ends, np.pi * r ** 2 * length
    base, height, _ = dimensions
    x, y = qx * base, qy * height                                 # phases between the corners of the triangle
    area = _triangle(x, y) if shape == "right prism" else np.exp(-0.5j * x) * _triangle(x, x / 2 + y)
    return area * ends, base * height / 2 * length


def born_validity(barrier, size, energy, band):
    """Barrier height divided by the largest one the Born approximation tolerates for a region of this size (m).

    The approximation needs the result to be well below 1. The tolerance is hbar^2/(m a^2) for slow carriers and
    hbar v / a for fast ones.
    """
    m, v = band.scattering_mass(energy), band.scattering_velocity(energy)
    tolerated = np.maximum(HBAR_J ** 2 / (m * size ** 2), HBAR_J * v / size) / Q
    return np.abs(barrier) / tolerated


class BornInclusions(_InValleys):
    """Weak inclusions of any supported shape, random orientation, Born approximation.

    Parameters
    ----------
    shape, dimensions
        As in :func:`form_factor`.
    volume_fraction : float
    barrier : float
        eV. A warning is issued if it is too high for the Born approximation at the mean transport energy.
    valley : {"ellipsoid", "sphere"}
        Integrate over the ellipsoidal energy surfaces of the band, or over the equivalent spheres.
    """

    name = "Born inclusions"

    def __init__(self, shape, dimensions, volume_fraction, barrier, valley="ellipsoid"):
        super().__init__(volume_fraction, valley)
        if np.isinf(dimensions[-1]):
            raise ValueError("long pores are parallel, not oriented at random; use OrientedInclusions")
        self.shape, self.dimensions, self.barrier = shape, tuple(dimensions), barrier
        self.volume = form_factor(shape, dimensions, np.zeros(3))[1]

    def mean_square_element(self, q, order=20):
        """Squared matrix element averaged over the orientation of the shape, eV^2 m^6."""
        q = np.asarray(q, dtype=float)
        c, w = np.polynomial.legendre.leggauss(order)
        phi = np.arange(2 * order) * np.pi / order
        s = np.sqrt(1 - c ** 2)
        directions = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.outer(c, np.ones_like(phi))], -1)
        weights = np.outer(w, np.ones_like(phi)) / (2 * len(phi))
        f = np.array([np.sum(weights * np.abs(form_factor(self.shape, self.dimensions, x * directions)[0]) ** 2)
                      for x in q.ravel()]).reshape(q.shape)
        return (self.barrier * self.volume) ** 2 * f

    def _table(self, state, stretch=1.0):
        """Squared element against momentum transfer, up to the longest chord of the energy surface."""
        q = np.linspace(0, 2 * stretch * float(state.band.wavevector(state.energy[-1])), 600)
        table = self.mean_square_element(q)
        return lambda x: np.interp(x, q, table)

    def _spherical(self, state):
        return self.volume_fraction / self.volume * golden_rule(self._table(state), state.band, state.energy)

    def _ellipsoidal(self, state):
        band, table = state.band, self._table(state, scaled_axes(state.band)[0])
        root = np.linspace(np.sqrt(state.energy[-1]) / 400, np.sqrt(state.energy[-1]), 80)
        coarse = born_rates(table, band, root ** 2) / band.dos_per_valley(root ** 2)
        curve = PchipInterpolator(root, np.log(coarse + TINY), axis=1)
        smooth = np.exp(curve(np.clip(np.sqrt(state.energy), root[0], root[-1])))
        return self.volume_fraction / self.volume * smooth * band.dos_per_valley(state.energy)

    def axis_rates(self, state):
        size = (3 * self.volume / (4 * np.pi)) ** (1 / 3)
        typical = max(state.fermi_level, 0) + 0.0259 * state.temperature / 300
        if born_validity(self.barrier, size, typical, state.band) > 0.5:
            warnings.warn(f"a {self.barrier:g} eV barrier is too high for the Born approximation at this size; use "
                          "SphericalInclusions, CylindricalInclusions or ConvexPores", stacklevel=3)
        return super().axis_rates(state)
