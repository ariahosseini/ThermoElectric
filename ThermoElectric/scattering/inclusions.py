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
    Any shape with a form factor, for weak barriers only. A warning is given outside that range.
"""
import warnings

import numpy as np
from scipy.special import ive, j1, jv, jvp, spherical_jn, spherical_yn, yv, yvp

from ..constants import HBAR_J, Q
from .base import Mechanism
from .boundaries import golden_rule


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


class SphericalInclusions(Mechanism):
    """Spheres of one radius (m) at a volume fraction, scattering independently. Exact partial-wave solution.

    ``barrier=None`` makes them impenetrable.
    """

    name = "spherical inclusions"

    def __init__(self, radius, volume_fraction, barrier):
        _check(volume_fraction)
        self.radius, self.volume_fraction, self.barrier = radius, volume_fraction, barrier

    def rate(self, state):
        band, number = state.band, 3 * self.volume_fraction / (4 * np.pi * self.radius ** 3)

        def sigma(e):
            k = float(band.wavevector(e))
            inside = None if self.barrier is None else _wells(k, float(band.scattering_mass(e)), self.barrier)
            return sphere_cross_section(k, inside, self.radius)

        return number * band.scattering_velocity(state.energy) * _interpolated(sigma, state.energy)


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


class ConvexPores(Mechanism):
    """Impenetrable convex pores of any shape, random orientation, short-wavelength (geometric) limit.

    The mean projected area of a convex body is a quarter of its surface S, so rate = phi v S / (4 V) and the
    lifetime is 4 l_c / (phi v), with the characteristic length l_c = V / S.
    """

    name = "convex pores"

    def __init__(self, characteristic_length, volume_fraction):
        _check(volume_fraction)
        self.length, self.volume_fraction = characteristic_length, volume_fraction

    def rate(self, state):
        return self.volume_fraction * state.band.scattering_velocity(state.energy) / (4 * self.length)


# ------------------------------------------------------------------ Born approximation
def _half_sinc(length, q):
    """sin(q l / 2) / (q l / 2)"""
    return np.sinc(length * q / (2 * np.pi))


def form_factor(shape, dimensions, q):
    """Fourier transform of a shape divided by its volume, so that it is 1 at q = 0.

    Parameters
    ----------
    shape : {"sphere", "box", "cylinder", "prism"}
    dimensions : tuple
        (radius,), (lx, ly, lz), (radius, height) or (base, triangle height, length), in m.
    q : array, shape (..., 3)
        Momentum transfer in 1/m. Cylinder and prism axes are along z.

    Returns
    -------
    (array, float)
        Form factor (complex for the prism) and volume in m^3.
    """
    q = np.asarray(q, dtype=float)
    qx, qy, qz = q[..., 0], q[..., 1], q[..., 2]
    if shape == "sphere":
        r, = dimensions
        x = np.sqrt(qx ** 2 + qy ** 2 + qz ** 2) * r
        small = x < 1e-2
        y = np.where(small, 1.0, x)
        return np.where(small, 1 - x ** 2 / 10, 3 * (np.sin(y) - y * np.cos(y)) / y ** 3), 4 / 3 * np.pi * r ** 3
    if shape == "box":
        a, b, c = dimensions
        return _half_sinc(a, qx) * _half_sinc(b, qy) * _half_sinc(c, qz), a * b * c
    if shape == "cylinder":
        r, h = dimensions
        x = np.maximum(np.hypot(qx, qy) * r, 1e-9)
        return 2 * j1(x) / x * _half_sinc(h, qz), np.pi * r ** 2 * h
    if shape == "prism":
        base, height, length = dimensions
        # vertices (-b/2, 0), (b/2, 0), (0, h): integrate the width over y with Gauss-Legendre points
        t, w = np.polynomial.legendre.leggauss(48)
        y, wy = height * (t + 1) / 2, w / 2
        width = 1 - y / height
        area = np.sum(wy * width * _half_sinc(base * width, qx[..., None]) * np.exp(1j * qy[..., None] * y), axis=-1) * 2
        return area * _half_sinc(length, qz), base * height / 2 * length
    raise ValueError(f"unknown shape {shape!r}")


def born_validity(barrier, size, energy, band):
    """Barrier height divided by the largest one the Born approximation tolerates for a region of this size (m).

    The approximation needs the result to be well below 1. The tolerance is hbar^2/(m a^2) for slow carriers and
    hbar v / a for fast ones.
    """
    m, v = band.scattering_mass(energy), band.scattering_velocity(energy)
    tolerated = np.maximum(HBAR_J ** 2 / (m * size ** 2), HBAR_J * v / size) / Q
    return np.abs(barrier) / tolerated


class BornInclusions(Mechanism):
    """Weak inclusions of any supported shape, random orientation, Born approximation.

    Parameters
    ----------
    shape, dimensions
        As in :func:`form_factor`.
    volume_fraction : float
    barrier : float
        eV. A warning is issued if it is too high for the Born approximation at the mean transport energy.
    """

    name = "Born inclusions"

    def __init__(self, shape, dimensions, volume_fraction, barrier):
        _check(volume_fraction)
        self.shape, self.dimensions = shape, tuple(dimensions)
        self.volume_fraction, self.barrier = volume_fraction, barrier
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

    def rate(self, state):
        band = state.band
        size = (3 * self.volume / (4 * np.pi)) ** (1 / 3)
        typical = max(state.fermi_level, 0) + 0.0259 * state.temperature / 300
        if born_validity(self.barrier, size, typical, band) > 0.5:
            warnings.warn(f"a {self.barrier:g} eV barrier is too high for the Born approximation at this size; use "
                          "SphericalInclusions, CylindricalInclusions or ConvexPores", stacklevel=2)
        q = np.linspace(0, 2 * float(band.wavevector(state.energy[-1])), 600)
        table = self.mean_square_element(q)
        number = self.volume_fraction / self.volume
        return number * golden_rule(lambda x: np.interp(x, q, table), band, state.energy)
