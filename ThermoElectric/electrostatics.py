r"""Bands of a small inclusion, or of a thin layer, after its Fermi level lines up with that of the material around it.

Where two materials touch, carriers move until one Fermi level holds everywhere. The charge they leave behind and bring
along bends the bands. For a sphere this is Poisson's equation for the band edge E_c(r), the potential energy of a carrier:

.. math:: \frac{1}{r^2}\frac{d}{dr}\left(\varepsilon r^2\frac{dE_c}{dr}\right) = e^2\left[N_D(r) - n(r)\right],
          \qquad n(r) = n_\text{band}\left(E_F - E_c(r),\, T\right)

E_c is measured from the band edge of the matrix far from the inclusion, where the doping N_D equals the carrier density.
At the interface, E_c jumps by the band offset of the two materials. For a flat layer between two grains, the left side is
d/dz (eps dE_c/dz), with the distance z from the middle of the layer.

The carrier density is the one of a uniform crystal with the local band edge (Thomas-Fermi). This is good where the band
edge changes little over one electron wavelength; a layer thinner than that holds fewer carriers in reality. The
opposite band is not included, so the band edge must stay less than about one gap above the Fermi level.
"""
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve_banded

from .carriers import carrier_density, fermi_level, screening_length
from .constants import EPS_0, K_B, Q

CELLS = 600                 # on either side of the interface
REACH = 14.0                # screening lengths of the matrix that the solution covers outside the inclusion or layer


@dataclass(frozen=True, eq=False)
class AlignedBands:
    """Band edge and carriers in and around a spherical inclusion.

    Attributes
    ----------
    radius : float
        m.
    offset : float
        Step of the band edge at the interface, inclusion minus matrix, eV.
    fermi_level : float
        eV from the band edge of the matrix far away, like all energies here.
    r : array
        Distances from the center, m.
    band_edge : array
        Band edge at ``r``, eV.
    density : array
        Carrier density at ``r``, 1/m^3.
    rim : float
        Band edge of the matrix at the interface, eV. The inclusion starts at ``rim + offset``.
    """

    radius: float
    offset: float
    fermi_level: float
    r: np.ndarray
    band_edge: np.ndarray
    density: np.ndarray
    rim: float

    @property
    def center(self):
        """Band edge at the center of the inclusion, eV."""
        return float(self.band_edge[0])

    @property
    def inside(self):
        """True for the elements of ``r`` that lie in the inclusion."""
        return self.r < self.radius

    @property
    def carriers_inside(self):
        """Number of carriers in the inclusion."""
        edges = np.linspace(0, self.radius, np.count_nonzero(self.inside) + 1)
        return float(4 * np.pi / 3 * np.sum(self.density[self.inside] * np.diff(edges ** 3)))

    def at(self, r, inside):
        """Band edge at distances ``r``, continued from one side of the interface; 0 beyond the end of the solution."""
        r = np.asarray(r, dtype=float)
        if inside:
            x, y = np.append(self.r[self.inside], self.radius), np.append(self.band_edge[self.inside], self.rim + self.offset)
            return np.interp(r, x, y)
        x, y = np.append(self.radius, self.r[~self.inside]), np.append(self.rim, self.band_edge[~self.inside])
        return np.interp(r, x, y, right=0.0)


def _density_curve(band, temperature, highest):
    """Carrier density as a function of the Fermi level from the local band edge, and its derivative."""
    kt = K_B * temperature
    low = -8 * kt
    mu = np.linspace(low, max(highest, 0) + 4 * kt, 240)
    curve = PchipInterpolator(mu, np.log([carrier_density(band, x, temperature) for x in mu]))
    slope = curve.derivative()

    def density(x):
        inside = np.clip(x, mu[0], mu[-1])
        n = np.exp(curve(inside) + np.minimum(x - low, 0) / kt)                       # Boltzmann tail below the table
        return n, n * np.where(x < low, 1 / kt, slope(inside))
    return density


def _solve(edges, k, area, volume, offset, matrix, inner, temperature, density, doping, sheet):
    """Electrostatic part of the band edge and carrier density in cells of which the first ``k`` lie in the inner material.

    ``area`` belongs to the edges and ``volume`` to the cells. ``doping`` is that of the inner material, and ``sheet`` the number
    of carriers per m^2 that are trapped at the interface. Returns also the band edge of the matrix at the interface.
    """
    level, width = fermi_level(matrix.band, density, temperature), np.diff(edges)
    inside = np.arange(width.size) < k
    permittivity = np.where(inside, inner.dielectric_constant, matrix.dielectric_constant) * EPS_0
    doping = np.where(inside, doping, density)

    # finite volumes: the flux between two cells passes half of each; the last cell joins the undisturbed matrix
    half = width / (2 * permittivity)
    link = area[1:] / np.append(half[1:] + half[:-1], half[-1])
    sheet = -Q * sheet * area[k]                                                       # step of the flux at the interface
    share = half[k] / (half[k - 1] + half[k]) if k else 0.0
    source = np.zeros(width.size)
    source[k] = sheet * (1 - share)
    if k:
        source[k - 1] = sheet * share
    bands = np.zeros((3, width.size))
    bands[0, 1:], bands[2, :-1] = link[:-1], link[:-1]
    diagonal = -link - np.append(0, link[:-1])

    curves = [_density_curve(m.band, temperature, level - min(o, 0) + 0.5) for m, o in ((inner, offset), (matrix, 0.0))]

    def carriers(v):
        (a, da), (b, db) = curves[0](level - v[inside] - offset), curves[1](level - v[~inside])
        return np.concatenate([a, b]), np.concatenate([da, db])

    v = np.where(inside, max(level - offset, 0) * 0.8, 0.0)                             # electrostatic part, continuous
    for _ in range(500):
        n, slope = carriers(v)
        flux = link * (np.append(v[1:], 0) - v)
        miss = flux - np.append(0, flux[:-1]) - source - Q * volume * (doping - n)
        bands[1] = diagonal - Q * volume * slope
        change = solve_banded((1, 1), bands, -miss)
        size = np.abs(change).max()
        v = v + change * min(1, 0.2 / max(size, 1e-300))
        if size < 1e-9:
            break
    else:
        raise RuntimeError("Poisson's equation did not converge; check the units of the input")
    flux_out = (link[k - 1] * (v[k] - v[k - 1]) if k else 0.0) + sheet * (1 - share)
    return v, carriers(v)[0], float(v[k] - flux_out * half[k] / area[k])


def align_sphere(radius, offset, matrix, inclusion, temperature, density, inclusion_doping=0.0, interface_carriers=0.0):
    """Solve Poisson's equation for a spherical inclusion in a doped matrix.

    Parameters
    ----------
    radius : float
        m.
    offset : float
        Band edge of the inclusion minus that of the matrix where they touch, eV.
    matrix, inclusion : Material
        Only the band and the dielectric constant are used.
    temperature, density : float
        K; carriers per m^3 in the matrix far from the inclusion.
    inclusion_doping : float
        Ionized dopants in the inclusion that supply carriers, 1/m^3; negative if they take them away.
    interface_carriers : float
        Carriers trapped at the interface, 1/m^2. They raise the barrier.

    Returns
    -------
    AlignedBands
    """
    temperature, density = float(temperature), float(density)
    reach = REACH * screening_length(matrix.band, matrix.dielectric_constant, density, temperature)
    edges = np.concatenate([np.linspace(0, radius, CELLS + 1), radius + reach * np.linspace(0, 1, CELLS + 1)[1:] ** 1.5])
    r = (edges[1:] + edges[:-1]) / 2
    v, n, rim = _solve(edges, CELLS, edges ** 2, np.diff(edges ** 3) / 3, offset, matrix, inclusion,        # per solid angle
                       temperature, density, inclusion_doping, interface_carriers)
    step = np.where(r < radius, offset, 0.0)
    return AlignedBands(radius, offset, fermi_level(matrix.band, density, temperature), r, v + step, n, rim)


@dataclass(frozen=True, eq=False)
class AlignedLayer:
    """Band edge and carriers in and around a flat layer between two equal grains.

    Attributes
    ----------
    thickness : float
        m.
    offset : float
        Step of the band edge at both faces, layer minus grain, eV.
    fermi_level : float
        eV from the band edge in the grains far away, like all energies here.
    z : array
        Distances from the middle of the layer, m. The other half is the mirror image.
    band_edge : array
        Band edge at ``z``, eV.
    density : array
        Carrier density at ``z``, 1/m^3.
    rim : float
        Band edge of the grain at the interface, eV. The layer starts at ``rim + offset``.
    """

    thickness: float
    offset: float
    fermi_level: float
    z: np.ndarray
    band_edge: np.ndarray
    density: np.ndarray
    rim: float

    @property
    def inside(self):
        """True for the elements of ``z`` that lie in the layer."""
        return self.z < self.thickness / 2

    @property
    def height(self):
        """Top of the barrier, eV; 0 if there is none."""
        edge = self.rim + (max(self.offset, 0) if self.thickness else 0)
        return float(max(self.band_edge.max(), edge, 0))

    @property
    def width(self):
        """Full width at half of ``height``, m."""
        half, inside, a = self.height / 2, self.inside, self.thickness / 2
        if self.height == 0:
            return 0.0
        high = np.flatnonzero(self.band_edge > half)
        if self.rim <= half:                                                 # the edge of the barrier lies in the layer
            if not high.size:
                return 0.0
            x, y = np.append(self.z[inside], a), np.append(self.band_edge[inside], self.rim + self.offset)
        else:
            x, y = np.append(a, self.z[~inside]), np.append(self.rim, self.band_edge[~inside])
        last = np.flatnonzero(y > half).max()
        return 2 * float(x[last] if last + 1 == x.size else np.interp(-half, -y[last:last + 2], x[last:last + 2]))

    def at(self, z):
        """Band edge at distances ``z`` from the middle, eV; 0 beyond the end of the solution."""
        z, a = np.abs(np.asarray(z, dtype=float)), self.thickness / 2
        out = np.interp(z, np.append(a, self.z[~self.inside]), np.append(self.rim, self.band_edge[~self.inside]), right=0.0)
        if not a:
            return out
        x, y = np.append(self.z[self.inside], a), np.append(self.band_edge[self.inside], self.rim + self.offset)
        return np.where(z < a, np.interp(z, x, y), out)


def align_layer(thickness, offset, grain, layer, temperature, density, layer_doping=0.0, interface_carriers=0.0):
    """Solve Poisson's equation for a flat layer between two doped grains.

    Carriers from the grains enter a layer that has fewer dopants. Their charge bends the bands up, so the layer becomes a
    barrier even if it has the bands of the grains.

    Parameters
    ----------
    thickness : float
        m. Zero describes a boundary without a layer, where only trapped carriers make a barrier.
    offset : float
        Band edge of the layer minus that of the grains where they touch, eV.
    grain, layer : Material
        Only the band and the dielectric constant are used.
    temperature, density : float
        K; carriers per m^3 in the grains far from the layer.
    layer_doping : float
        Ionized dopants in the layer that supply carriers, 1/m^3; negative if they take them away.
    interface_carriers : float
        Carriers trapped at the boundary, 1/m^2, half of them at each face. They raise the barrier.

    Returns
    -------
    AlignedLayer

    Examples
    --------
    >>> import ThermoElectric as te
    >>> si = te.silicon()
    >>> bands = te.align_layer(5e-9, 0.0, si, si, temperature=500, density=3e26)          # 5 nm of undoped silicon
    >>> round(bands.height, 3), round(bands.width * 1e9, 1)
    (0.183, 4.7)
    """
    if thickness < 0:
        raise ValueError("thickness must not be negative")
    temperature, density, half = float(temperature), float(density), float(thickness) / 2
    k = CELLS if half else 0
    reach = REACH * screening_length(grain.band, grain.dielectric_constant, density, temperature)
    edges = np.concatenate([np.linspace(0, half, k + 1), half + reach * np.linspace(0, 1, CELLS + 1)[1:] ** 1.5])
    z = (edges[1:] + edges[:-1]) / 2
    v, n, rim = _solve(edges, k, np.ones(edges.size), np.diff(edges), offset, grain, layer, temperature, density, layer_doping,
                       interface_carriers / 2)
    step = np.where(z < half, offset, 0.0)
    return AlignedLayer(float(thickness), offset, fermi_level(grain.band, density, temperature), z, v + step, n, rim)
