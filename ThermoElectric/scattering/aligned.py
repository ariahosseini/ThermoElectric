"""Inclusions whose bands are bent by the charge that flows until the Fermi levels line up.

``SphericalInclusions`` takes the height of a flat barrier as input. Here the input is the pair of materials, and the
barrier follows from Poisson's equation (``ThermoElectric.electrostatics``) at the temperature and carrier density of the
calculation. The scattering is then solved exactly for that shape, on the ellipsoidal valleys of the matrix.
"""
import warnings
from functools import lru_cache

import numpy as np
from scipy.interpolate import PchipInterpolator

from ..constants import HBAR_J, K_B, Q
from ..electrostatics import AlignedBands, align_sphere
from .ellipsoid import (
    ENERGY_LIMIT,
    SIZE_LIMIT,
    TINY,
    is_ellipsoidal,
    profile_cross_sections,
    radial_cross_section,
    scaled_axes,
)
from .inclusions import _InValleys

NEGLIGIBLE = 1e-3           # the tail of the potential is cut where it falls below this part of its highest value
POINTS = 40                 # energies at which the wave equation is solved, more if the inclusion can trap electrons
THERMAL = 12.0              # thermal energies above the Fermi level up to which it is solved; fewer carriers are beyond


class _Table:
    """Cross-sections of one aligned inclusion against energy."""

    def __init__(self, bands, band):
        self.band, self.radius = band, bands.radius
        self.height = float(np.abs(bands.band_edge).max())
        self.inner = lambda s: bands.at(np.asarray(s) * bands.radius, True)
        self.outer = lambda s: bands.at(np.asarray(s) * bands.radius, False)
        outside, tail = bands.r[~bands.inside], np.abs(bands.band_edge[~bands.inside])
        strong = outside[tail > NEGLIGIBLE * self.height]
        self.reach = max(strong[-1] / bands.radius if strong.size else 1.0, 1.05)
        decay = outside[tail > tail[0] / 10][-1] / bands.radius - 1
        self.step = min(0.06, 0.2 * max(decay, 0.02))                                 # resolves the bending outside

    def _units(self, energy):
        x = self.band.wavevector(energy) * self.radius
        return x, 2 * self.band.scattering_mass(energy) * Q * self.radius ** 2 / HBAR_J ** 2

    def spherical(self, energy):
        """Cross-section for a spherical valley, m^2."""
        x, strength = self._units(energy)
        step = min(0.01, self.step / 4, 0.2 / x.max())
        return self.radius ** 2 * radial_cross_section(x, strength, self.inner, self.outer, self.reach, step)

    def ellipsoidal(self, energy):
        """Cross-sections along and across the valley, m^2."""
        along, across = scaled_axes(self.band)
        parts = []
        for e in np.array_split(energy, min(4, len(energy))):                         # slow electrons need fewer partial waves
            x, strength = self._units(e)
            weak = strength.max() * self.height < 1                                   # small phases need a finer path
            step = min(self.step, 0.5 / x.max()) / (4 if weak else 1)
            parts.append(profile_cross_sections(x, strength, self.inner, self.outer, self.reach, along, across, step))
        return self.radius ** 2 * np.hstack(parts)


def _curve(function, top, points):
    """Interpolate the logarithm of ``function`` on an even grid in sqrt(E)."""
    root = np.linspace(np.sqrt(top) / 200, np.sqrt(top), points)
    curve = PchipInterpolator(root, np.log(np.abs(function(root ** 2)) + TINY), axis=-1)
    return lambda e: np.exp(curve(np.sqrt(np.clip(e, root[0] ** 2, top))))


@lru_cache(maxsize=512)
def _cross_sections(radius, offset, matrix, inclusion, temperature, density, doping, trapped, valley, opposite=None):
    """Function that gives the cross-sections along and across the valley (m^2) against energy.

    ``opposite`` is the band of the minority carriers, their Fermi level and their barrier at the contact.
    """
    band = matrix.band
    bands = align_sphere(radius, offset, matrix, inclusion, temperature, density, doping, trapped)
    if opposite is not None:
        band, level, barrier = opposite
        bands = mirror(bands, level, barrier)
    table = _Table(bands, band)
    top = min(ENERGY_LIMIT, getattr(band, "energy_max", np.inf))
    well = np.sqrt(2 * band.scattering_mass(0.01) * Q * np.clip(-bands.band_edge, 0, None)) / HBAR_J
    depth = np.sum(well[:-1] * np.diff(bands.r))                                      # waves that fit in the well, times 2 pi
    spherical = _curve(table.spherical, top, int(min(POINTS + 24 * depth, 240)) + 48)
    if valley == "sphere" or not is_ellipsoidal(band):
        return lambda e: np.stack([spherical(e)] * 2)
    limit = min(top, max(bands.fermi_level, 0) + THERMAL * K_B * temperature)
    if band.wavevector(limit) * radius > SIZE_LIMIT:
        fine = np.linspace(0, limit, 4001)
        limit = float(np.interp(SIZE_LIMIT, band.wavevector(fine) * radius, fine))
    curve = _curve(table.ellipsoidal, limit, int(min(POINTS + 12 * depth, 120)))

    def both(e):
        return curve(e) * np.where(e > limit, spherical(e) / spherical(limit), 1.0)      # beyond the limit, keep the ratio
    return both


def mirror(bands, fermi_level, barrier):
    """Band edge that the opposite carriers see: the bending changes sign, and their own barrier takes the place of the offset."""
    inside = bands.inside
    edge = np.where(inside, barrier + bands.offset, 0.0) - bands.band_edge
    return AlignedBands(bands.radius, barrier, fermi_level, bands.r, edge, np.full_like(edge, np.nan), -bands.rim)


class AlignedInclusions(_InValleys):
    """Spheres of a second material, with the bands that follow from Poisson's equation.

    The barrier is not an input. It changes with the temperature and with the carrier density of the matrix.

    Parameters
    ----------
    radius : float
        m.
    volume_fraction : float
    inclusion : Material
        Its band and dielectric constant are used, for example :func:`~ThermoElectric.silicon_carbide`.
    offset : float
        Band edge of the inclusion minus that of the matrix where they touch, eV.
    doping : float
        Ionized dopants in the inclusion that supply carriers, 1/m^3; negative if they take them away.
    interface_carriers : float
        Carriers trapped at the interface, 1/m^2.
    valley : {"ellipsoid", "sphere"}
        As in :class:`SphericalInclusions`.

    Notes
    -----
    The electron keeps the mass of the matrix inside the inclusion. The spheres scatter independently, so the volume
    fraction should be small and the bent bands of neighbours should not overlap.
    """

    name = "aligned inclusions"

    def __init__(self, radius, volume_fraction, inclusion, offset, doping=0.0, interface_carriers=0.0, valley="ellipsoid"):
        super().__init__(volume_fraction, valley)
        self.radius, self.inclusion, self.offset = radius, inclusion, offset
        self.doping, self.interface_carriers = doping, interface_carriers
        self.number = 3 * volume_fraction / (4 * np.pi * radius ** 3)

    def bands(self, state):
        """The :class:`~ThermoElectric.electrostatics.AlignedBands` at this temperature and carrier density."""
        return align_sphere(self.radius, self.offset, state.material, self.inclusion, state.temperature, state.density,
                            self.doping, self.interface_carriers)

    def axis_rates(self, state):
        sigma = _cross_sections(self.radius, self.offset, state.material, self.inclusion, state.temperature, state.density,
                                self.doping, self.interface_carriers, self.valley)
        return self._rates(state, sigma)

    def _rates(self, state, sigma):
        along, across = self.number * state.band.scattering_velocity(state.energy) * sigma(state.energy)
        return (along, along) if np.array_equal(along, across) else (along, across)

    def for_minority(self, barrier):
        """The same particles as the minority carriers of a :class:`~ThermoElectric.TwoBandModel` see them.

        Parameters
        ----------
        barrier : float
            Step of the other band at the contact, eV; positive if the inclusion is a barrier for the minority carriers. In
            n-type material it is the valence-band edge of the matrix minus that of the inclusion.
        """
        return AlignedMinorityInclusions(self, barrier)


class AlignedMinorityInclusions(AlignedInclusions):
    """Made by :meth:`AlignedInclusions.for_minority`. The majority carriers set the bending of the bands."""

    name = "aligned inclusions, minority carriers"

    def __init__(self, majority, barrier):
        super().__init__(majority.radius, majority.volume_fraction, majority.inclusion, majority.offset, majority.doping,
                         majority.interface_carriers, majority.valley)
        self.barrier = barrier

    def _majority(self, state):
        major = state.opposite
        if major is None:
            raise ValueError("minority carriers exist only in a TwoBandModel")
        if state.density > 0.1 * major.density:
            warnings.warn(f"at {state.temperature:g} K the minority carriers are more than 10 % of the majority; Poisson's "
                          "equation leaves them out, so the calculated barrier is not reliable", stacklevel=5)
        return major

    def bands(self, state):
        major = self._majority(state)
        return mirror(align_sphere(self.radius, self.offset, major.material, self.inclusion, major.temperature, major.density,
                                   self.doping, self.interface_carriers), state.fermi_level, self.barrier)

    def axis_rates(self, state):
        major = self._majority(state)
        sigma = _cross_sections(self.radius, self.offset, major.material, self.inclusion, major.temperature, major.density,
                                self.doping, self.interface_carriers, self.valley,
                                (state.band, state.fermi_level, self.barrier))
        return self._rates(state, sigma)
