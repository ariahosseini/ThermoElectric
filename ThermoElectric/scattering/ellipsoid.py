r"""Scattering by inclusions between states on an ellipsoidal energy surface.

In silicon each conduction valley is an ellipsoid, so the size of the momentum transfer q = k - k' depends on the
direction of k and k' and not only on the angle between them. The steps are

1. Scale the axes, k_i = (m_i / m_d)^(1/2) w_i with m_d = (m_l m_t^2)^(1/3) (Herring & Vogt, Phys. Rev. 101, 944 (1956)).
   The ellipsoid becomes a sphere of radius K, on which the states are spread evenly. A spherical inclusion of radius r
   becomes a spheroid with semi-axes r (m_i / m_d)^(1/2), stretched along the heavy axis; its volume stays the same.
2. Find the scattering between directions n and n' on that sphere, W(n, n').
3. Take the loss of momentum along each axis, which gives one rate along the valley and one across it:
   1/tau_i = < W (n_i - n'_i)^2 > / (2 < n_i^2 >).
4. Average over the valleys of a cubic crystal with the weight each axis has in the conductivity, 1/m_l and 2/m_t.

Two ways to do step 2 are here: the Born approximation, for weak barriers and any shape, and the full solution of the
wave equation for a sphere with any barrier or well.
"""
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import PchipInterpolator
from scipy.special import gammaln, spherical_jn, spherical_yn

from ..bands import EllipsoidalBand
from ..constants import HBAR, HBAR_J, Q

SIZE_LIMIT = 14.0           # K r up to which the wave equation is solved; the ratio to a sphere is constant above
TINY = 1e-300               # keeps the logarithm of a rate that is zero finite
ENERGY_LIMIT = 1.5          # eV, same role; well above the energies that carry current


def is_ellipsoidal(band):
    """True if the band has ellipsoidal valleys that differ from spheres."""
    return isinstance(band, EllipsoidalBand) and not np.isclose(band.longitudinal_mass, band.transverse_mass, rtol=1e-6)


def scaled_axes(band):
    """Semi-axes (along, across the valley) of a unit sphere after the scaling, (m_i / m_d)^(1/2)."""
    return np.sqrt(band.longitudinal_mass / band.dos_mass), np.sqrt(band.transverse_mass / band.dos_mass)


def cubic_average(band, along, across):
    """Average of the two rates over the valleys of a cubic crystal, weighted by the share in the conductivity."""
    a, b = 1 / band.longitudinal_mass, 2 / band.transverse_mass
    return (a * along + b * across) / (a + b)


# ------------------------------------------------------------------ Born approximation
def born_rates(mean_square_element, band, energy, order=48):
    """Rates along and across the valley per scatterer density, m^3/s, in the Born approximation.

    ``mean_square_element(q)`` is the squared matrix element (eV^2 m^6) for a momentum transfer of size q (1/m). This is
    the integral of dS' over the ellipsoid, divided by the gradient of E, written on the sphere of step 1.
    """
    x, w = leggauss(order)
    phi = (np.arange(order) + 0.5) * np.pi / order
    c, c1, p = np.meshgrid(x, x, phi, indexing="ij", sparse=True)
    s, s1 = np.sqrt(1 - c ** 2), np.sqrt(1 - c1 ** 2)
    weight = w[:, None, None] * w[None, :, None] / (4 * order)                       # averages over n and n'
    along, across = (c - c1) ** 2 * np.ones_like(p), s ** 2 + s1 ** 2 - 2 * s * s1 * np.cos(p)
    sl, st = scaled_axes(band)
    length = np.sqrt(sl ** 2 * along + st ** 2 * across)
    e = np.asarray(energy, dtype=float)
    out = np.empty((2, e.size))
    for i, k in enumerate(np.ravel(band.wavevector(e))):
        m2 = weight * mean_square_element(k * length)
        out[:, i] = np.sum(m2 * along) * 1.5, np.sum(m2 * across) * 0.75              # <n_i^2> = 1/3
    return 2 * np.pi / HBAR * band.dos_per_valley(e) * out.reshape((2,) + e.shape)


# ------------------------------------------------------------------ large, impenetrable pores
def geometric_factors(band):
    """Rates along and across the valley of a pore much larger than the wavelength, relative to a spherical valley.

    A specular wall with normal nu takes 2 (n.nu) nu from n, which gives 1/tau_i = (3/4) N v * integral of nu_i^2 over
    the scaled surface. If the orientation of the pores is random, the factors are the same for every convex shape.
    """
    c, a = scaled_axes(band)
    x, w = leggauss(200)
    root = np.sqrt(a ** 2 * x ** 2 + c ** 2 * (1 - x ** 2))
    surface, along = 2 * np.pi * a * np.sum(w * root), 2 * np.pi * a ** 3 * np.sum(w * x ** 2 / root)
    return 0.75 * along / np.pi, 0.375 * (surface - along) / np.pi


# ------------------------------------------------------------------ full solution for a sphere
def _legendre(m, top, x):
    """Associated Legendre functions of order m and degree m..top, normalized to 1 over -1 < x < 1."""
    p = np.zeros((top - m + 1, x.size))
    log = np.log(m + 0.5) + 2 * np.sum(np.log(np.arange(1, 2 * m, 2))) - gammaln(2 * m + 1)
    p[0] = np.exp(log / 2) * (1 - x ** 2) ** (m / 2)
    if top > m:
        p[1] = np.sqrt(2 * m + 3) * x * p[0]
    for l in range(m + 2, top + 1):
        up, down = np.sqrt((4 * l * l - 1) / (l * l - m * m)), np.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
        p[l - m] = up * (x * p[l - m - 1] - down * p[l - m - 2])
    return p


@lru_cache(maxsize=2048)
def _overlaps(m, parity, top, along, across, steps):
    """Fraction of each shell of radius rho that lies inside the spheroid, as a matrix between partial waves."""
    rho = np.linspace(across, along, steps + 1)
    u, w = leggauss(2 * top + 8)
    out = []
    for r in rho:
        edge = np.sqrt(np.clip((1 / across ** 2 - 1 / r ** 2) / (1 / across ** 2 - 1 / along ** 2), 0, 1))
        p = _legendre(m, top, edge + (1 - edge) * (u + 1) / 2)[parity::2]
        out.append((p * w * (1 - edge)) @ p.T)
    return rho, np.array(out)


def _start(l, q2, radius):
    """Logarithmic derivative of rho j_l(q rho) at ``radius``; q2 may be negative (under a barrier)."""
    z2 = np.asarray(q2) * radius ** 2
    ratio = np.zeros_like(z2)
    out = np.empty(z2.shape + l.shape)
    for n in range(int(l[-1] + np.sqrt(np.abs(z2).max()) + 40), -1, -1):
        ratio = z2 / (2 * n + 3 - ratio)
        if n in l:
            out[:, np.searchsorted(l, n)] = (1 + n - ratio) / radius
    return out


def _amplitudes(x, v, along, across, top, steps):
    """Scattering matrices T, with S = 1 + 2iT, for every m; one per value of x = K r and v = 2 m U r^2 / hbar^2.

    Partial waves are coupled only where the shell of radius rho cuts the spheroid. There the logarithmic derivative is
    carried outwards (Johnson, J. Comput. Phys. 13, 445 (1973)), which stays stable under high barriers.
    """
    out = []
    for m in range(top + 1):
        full = np.zeros((x.size, top - m + 1, top - m + 1), complex)
        for parity in range(min(2, top - m + 1)):
            l = np.arange(m + parity, top + 1, 2)
            one = np.eye(l.size)
            rho, inside = _overlaps(m, parity, top, along, across, steps)
            h = rho[1] - rho[0]

            centrifugal = l * (l + 1) / rho[:, None] ** 2
            free = -x[:, None, None] ** 2 * one

            z = h * _start(l, x ** 2 - v, rho[0])[:, :, None] * one
            z += h ** 2 / 3 * (free + np.diag(centrifugal[0]) + v[:, None, None] * inside[0])
            for i in range(1, steps + 1):
                term = free + np.diag(centrifugal[i]) + v[:, None, None] * inside[i]
                if i % 2:
                    term = 4 * np.linalg.solve(one - h ** 2 / 6 * term, term)
                elif i < steps:
                    term = 2 * term
                z = one - np.linalg.inv(one + z) + h ** 2 / 3 * term
            y, r = z / h, rho[-1]
            t = x[:, None] * r
            j, n, dj, dn = (f(l[None], t, d) for d in (False, True) for f in (spherical_jn, spherical_yn))
            f, df, g, dg = r * j, j + t * dj, r * n, n + t * dn
            scale = 1 / np.abs(dg)
            left = (y * g[:, None] - dg[:, :, None] * one) * scale[:, None]
            k = scale[:, :, None] * np.linalg.solve(left, y * f[:, None] - df[:, :, None] * one)
            k = (k + k.transpose(0, 2, 1)) / 2
            sign = (-1.0) ** (l // 2)                                                 # i^(l'-l) of the plane waves
            at = slice(parity, None, 2)
            full[:, at, at] = np.linalg.solve(one - 1j * k, k.astype(complex)) * np.outer(sign, sign)
        out.append(full)
    return out


def _cosine(m, size):
    """Matrix of cos(theta) between partial waves of order m."""
    l = np.arange(m + 1, m + size)
    off = np.sqrt((l * l - m * m) / (4.0 * l * l - 1))
    return np.diag(off, 1) + np.diag(off, -1)


def _raise(m, top):
    """Matrix of sin(theta) exp(i phi) from order m to m + 1."""
    out = np.zeros((top - m, top - m + 1))
    for l in range(m, top + 1):
        if l < top:
            out[l - m, l - m] = -np.sqrt((l + m + 1) * (l + m + 2) / ((2 * l + 1) * (2 * l + 3)))
        if l > m + 1:
            out[l - m - 2, l - m] = np.sqrt((l - m) * (l - m - 1) / ((2 * l - 1) * (2 * l + 1)))
    return out


def _partial_waves(size):
    """Highest order needed for this K r; at least 20, for the steep decay under high barriers."""
    return max(int(np.ceil(size + 8)), 20)


def spheroid_cross_sections(x, v, along, across, steps=40):
    """Momentum-transfer cross-sections along and across the axis of a prolate spheroid, averaged over all directions.

    Parameters
    ----------
    x : array
        Wave vector outside times the unit of length.
    v : array or float
        2 m U / hbar^2 times that unit squared; negative for a well.
    along, across : float
        Semi-axes in that unit, ``along`` > ``across``.

    Returns
    -------
    array, shape (2, len(x))
        In units of length squared. The rate along axis i is N v sigma_i.
    """
    x = np.atleast_1d(np.asarray(x, dtype=float))
    v = np.broadcast_to(np.asarray(v, dtype=float), x.shape)
    top = _partial_waves(x.max() * along)
    t = _amplitudes(x, v, along, across, top, steps)
    lost, kept = np.zeros((2, x.size)), np.zeros((2, x.size))
    for m in range(top + 1):
        both = 1 if m == 0 else 2                                                     # orders m and -m
        size, back = top - m + 1, t[m].conj().transpose(0, 2, 1)
        square = (_cosine(m, size + 1) @ _cosine(m, size + 1))[:size, :size]
        z = np.einsum("kij,kjl,li->k", t[m], back, square).real
        lost += both * np.array([z, np.einsum("kij,kji->k", t[m], back).real - z])
        c = _cosine(m, size)
        kept[0] += both * np.einsum("kij,kji->k", t[m] @ c, back @ c).real
        if m < top:
            up = _raise(m, top)
            kept[1] += 2 * np.einsum("kij,kji->k", t[m + 1] @ up, back @ up.T).real
    return 12 * np.pi / x ** 2 * (lost - kept) * np.array([[1.0], [0.5]])


@lru_cache(maxsize=4096)
def _table(band, radius, barrier, points):
    """Logarithm of the cross-sections on a grid in sqrt(E), and the energy where the grid ends."""
    top = ENERGY_LIMIT
    if band.wavevector(top) * radius > SIZE_LIMIT:
        fine = np.linspace(0, top, 4001)
        top = float(np.interp(SIZE_LIMIT, band.wavevector(fine) * radius, fine))
    root = np.linspace(np.sqrt(top) / 200, np.sqrt(top), points)
    x = band.wavevector(root ** 2) * radius
    along, across = scaled_axes(band)
    if barrier is None:                              # a wall: a very high barrier, moved out by the depth it lets through
        depth = 1 / 30
        v, along, across = np.full(points, depth ** -2.0) + x ** 2, along + depth, across + depth
    else:
        v = 2 * band.scattering_mass(root ** 2) * barrier * Q * radius ** 2 / HBAR_J ** 2
    few = np.count_nonzero(x * along <= 12)                                           # low energies need fewer partial waves
    groups = [i for i in (np.arange(few), *np.array_split(np.arange(few, points), 2)) if i.size]
    steps = 40 if np.abs(v).max() > 1 else 100                                        # a weak scatterer needs a finer path
    parts = [spheroid_cross_sections(x[i], v[i], along, across, steps) for i in groups]
    return PchipInterpolator(root, np.log(np.abs(np.hstack(parts)) * radius ** 2 + TINY), axis=1), top


def sphere_rates(band, radius, barrier, energy, spherical, points=None):
    """Rates along and across the valley per scatterer density, m^3/s, for spherical inclusions of any barrier.

    ``spherical`` gives the cross-section for a spherical valley; above the end of the table the ratio to it is kept.
    """
    if points is None:
        points = 48
        if barrier is not None and barrier < 0:                                       # deep wells have narrow resonances
            depth = radius * np.sqrt(-2 * band.scattering_mass(0.01) * barrier * Q) / HBAR_J
            points = int(min(48 + 18 * depth, 200))
    table, top = _table(band, float(radius), None if barrier is None else float(barrier), points)
    e = np.asarray(energy, dtype=float)
    sigma = np.exp(table(np.sqrt(np.clip(e, table.x[0] ** 2, top))))
    high = e > top
    if np.any(high):
        sigma[:, high] = np.exp(table(np.sqrt(top)))[:, None] / spherical(np.array([top])) * spherical(e[high])
    return band.scattering_velocity(e) * sigma
