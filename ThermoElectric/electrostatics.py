r"""Bands of a small inclusion after its Fermi level lines up with that of the matrix.

Where two materials touch, carriers move until one Fermi level holds everywhere. The charge they leave behind and bring
along bends the bands. For a sphere this is Poisson's equation for the band edge E_c(r), the potential energy of a carrier:

.. math:: \frac{1}{r^2}\frac{d}{dr}\left(\varepsilon r^2\frac{dE_c}{dr}\right) = e^2\left[N_D(r) - n(r)\right],
          \qquad n(r) = n_\text{band}\left(E_F - E_c(r),\, T\right)

E_c is measured from the band edge of the matrix far from the inclusion, where the doping N_D equals the carrier density.
At the interface, E_c jumps by the band offset of the two materials.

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
REACH = 14.0                # screening lengths of the matrix that the solution covers outside the inclusion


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
    level = fermi_level(matrix.band, density, temperature)
    reach = REACH * screening_length(matrix.band, matrix.dielectric_constant, density, temperature)
    edges = np.concatenate([np.linspace(0, radius, CELLS + 1), radius + reach * np.linspace(0, 1, CELLS + 1)[1:] ** 1.5])
    r, width = (edges[1:] + edges[:-1]) / 2, np.diff(edges)
    inside, step = r < radius, np.where(r < radius, offset, 0.0)
    volume, area = np.diff(edges ** 3) / 3, edges ** 2                                 # per solid angle
    permittivity = np.where(inside, inclusion.dielectric_constant, matrix.dielectric_constant) * EPS_0
    doping = np.where(inside, inclusion_doping, density)

    # finite volumes: the flux between two cells passes half of each; the last cell joins the undisturbed matrix
    half = width / (2 * permittivity)
    link = area[1:] / np.append(half[1:] + half[:-1], half[-1])
    sheet = -Q * interface_carriers * area[CELLS]                                      # step of the flux at the interface
    share = half[CELLS] / (half[CELLS - 1] + half[CELLS])
    source = np.zeros(r.size)
    source[CELLS - 1], source[CELLS] = sheet * share, sheet * (1 - share)
    bands = np.zeros((3, r.size))
    bands[0, 1:], bands[2, :-1] = link[:-1], link[:-1]
    diagonal = -link - np.append(0, link[:-1])

    curves = [_density_curve(m.band, temperature, level - min(o, 0) + 0.5) for m, o in ((inclusion, offset), (matrix, 0.0))]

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
    flux_out = link[CELLS - 1] * (v[CELLS] - v[CELLS - 1]) + sheet * (1 - share)
    rim = v[CELLS] - flux_out * half[CELLS] / area[CELLS]
    return AlignedBands(radius, offset, level, r, v + step, carriers(v)[0], float(rim))
