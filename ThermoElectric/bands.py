"""Band models: density of states, wave vector and velocities as functions of energy.

Energies are measured from the band edge, in eV, and increase into the band for electrons and holes alike.
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator

from .constants import HBAR, HBAR_J, M_E, Q


class Band:
    """What every band model provides. Subclass this to add your own.

    A subclass defines ``valleys``, ``dos(energy)``, ``velocity(energy)`` and ``wavevector(energy)``.
    """

    valleys: int = 1

    def dos(self, energy):
        """Density of states of all valleys and both spins, 1/(eV m^3)."""
        raise NotImplementedError

    def velocity(self, energy):
        """Root-mean-square group velocity over the constant-energy surface, m/s.

        Conduction along any axis of a cubic crystal uses one third of its square.
        """
        raise NotImplementedError

    def wavevector(self, energy):
        """Radius of the sphere holding as many states as one valley does up to this energy, 1/m."""
        raise NotImplementedError

    def dos_per_valley(self, energy):
        """Density of states of one valley for one spin, 1/(eV m^3). Scattering that keeps valley and spin uses it."""
        return self.dos(energy) / (2 * self.valleys)

    def scattering_velocity(self, energy):
        """dE/dk/hbar of the equivalent sphere, m/s: the speed that enters rate = N v sigma."""
        k = self.wavevector(energy)
        with np.errstate(divide="ignore", invalid="ignore"):
            v = k ** 2 / (2 * np.pi ** 2 * HBAR * self.dos_per_valley(energy))
        return np.where(np.asarray(energy) > 0, v, 0.0)

    def hall_mass(self, energy):
        r"""Mass in the Hall conductivity, kg, for a lifetime that depends on the energy only.

        .. math:: \sigma_{xy} = \frac{e^3B}{3}\int D\,v^2\,\frac{\tau^2}{m_H}\left(-\frac{\partial f}{\partial E}\right)dE,\qquad
                  \frac{1}{m_H} = \frac{\langle v^2\,\mathrm{tr}\,M^{-1}-\mathbf v M^{-1}\mathbf v\rangle}{2\,\langle v^2\rangle}

        M is the tensor of effective masses at each point of the energy surface, and the brackets are averages over the surface.
        This default is hbar k / v, which holds for spherical valleys.
        """
        with np.errstate(divide="ignore", invalid="ignore"):
            mass = HBAR_J * self.wavevector(energy) / self.velocity(energy)
        return np.where(np.asarray(energy) > 0, mass, np.inf)

    def scattering_mass(self, energy):
        """hbar k / v of the equivalent sphere, kg."""
        with np.errstate(divide="ignore", invalid="ignore"):
            return HBAR_J * self.wavevector(energy) / self.scattering_velocity(energy)


@dataclass(frozen=True)
class EllipsoidalBand(Band):
    r"""Equivalent ellipsoidal valleys with Kane nonparabolicity.

    .. math:: E(1+\alpha E) = \frac{\hbar^2 k_l^2}{2 m_l} + \frac{\hbar^2 k_t^2}{2 m_t}

    Parameters
    ----------
    longitudinal_mass, transverse_mass : float
        Band-edge masses along and across the valley axis, in units of the free-electron mass.
        For one spherical valley give the same number twice.
    valleys : int
        Number of equivalent valleys (6 for the conduction band of silicon).
    alpha : float
        Nonparabolicity in 1/eV; 0 gives a parabolic band.
    """

    longitudinal_mass: float
    transverse_mass: float
    valleys: int = 1
    alpha: float = 0.0

    @property
    def dos_mass(self):
        """Density-of-states mass of one valley, in units of the free-electron mass."""
        return (self.longitudinal_mass * self.transverse_mass ** 2) ** (1 / 3)

    @property
    def conductivity_mass(self):
        """Conductivity (harmonic-mean) mass, in units of the free-electron mass."""
        return 3 / (1 / self.longitudinal_mass + 2 / self.transverse_mass)

    def _gamma(self, energy):
        e = np.clip(np.asarray(energy, dtype=float), 0, None)
        return e * (1 + self.alpha * e), 1 + 2 * self.alpha * e

    def dos(self, energy):
        g, slope = self._gamma(energy)
        m = self.dos_mass * M_E / Q                          # eV s^2 / m^2
        return self.valleys * np.sqrt(2 * g) * m ** 1.5 * slope / (np.pi ** 2 * HBAR ** 3)

    def velocity(self, energy):
        g, slope = self._gamma(energy)
        return np.sqrt(2 * g * Q / (self.conductivity_mass * M_E)) / slope

    def hall_mass(self, energy):
        ml, mt = self.longitudinal_mass * M_E, self.transverse_mass * M_E
        return (mt / ml + 2) / (1 / mt + 2 / ml) * self._gamma(energy)[1]

    def wavevector(self, energy):
        g, _ = self._gamma(energy)
        return np.sqrt(2 * self.dos_mass * M_E * g * Q) / HBAR_J


class TabulatedBand(Band):
    """Band read from a first-principles calculation or any other table.

    Parameters
    ----------
    energy : array
        Energies from the band edge in eV, increasing, starting at 0.
    dos : array
        Density of states of all valleys and both spins, 1/(eV m^3).
    velocity : array
        Root-mean-square group velocity at each energy, m/s, averaged over the whole constant-energy surface
        (all valleys, all directions). A slope taken along one line of the Brillouin zone is not this average
        when the valleys are anisotropic.
    valleys : int
        Number of equivalent valleys.
    hall_mass : array or None
        Mass in the Hall conductivity at each energy, in units of the free-electron mass, see :meth:`Band.hall_mass`. ``None``
        takes each valley as a sphere with the same number of states. That suits separate valleys (3 % off for the ellipsoids
        of silicon), but not several bands at one energy, such as the valence bands of most semiconductors.
    """

    def __init__(self, energy, dos, velocity, valleys=1, hall_mass=None):
        energy, dos, velocity = (np.asarray(a, dtype=float) for a in (energy, dos, velocity))
        if not (energy.ndim == 1 and energy.shape == dos.shape == velocity.shape):
            raise ValueError("energy, dos and velocity must be one-dimensional and equally long")
        if energy[0] != 0 or np.any(np.diff(energy) <= 0):
            raise ValueError("energy must start at 0 (the band edge) and increase")
        if np.any(dos < 0) or np.any(velocity < 0):
            raise ValueError("dos and velocity must not be negative")
        self.valleys = int(valleys)
        self.energy_max = float(energy[-1])
        self._dos = PchipInterpolator(energy, dos, extrapolate=False)
        self._velocity = PchipInterpolator(energy, velocity, extrapolate=False)
        fine = np.minimum(np.linspace(0, energy[-1] ** 0.5, 20001) ** 2, energy[-1])      # guard against rounding
        fine[-1] = energy[-1]
        states = cumulative_trapezoid(self._dos(fine) * 2 * np.sqrt(fine), np.sqrt(fine), initial=0)
        self._states = PchipInterpolator(fine, states, extrapolate=False)
        self._inverse_hall_mass = None
        if hall_mass is not None:
            inverse = 1 / np.asarray(hall_mass, dtype=float)
            if inverse.shape != energy.shape:
                raise ValueError("hall_mass needs one value for each energy")
            self._inverse_hall_mass = PchipInterpolator(energy, inverse, extrapolate=False)

    @classmethod
    def from_dos(cls, energy, dos, conductivity_mass, alpha=0.0, valleys=1):
        """Tabulated density of states with the velocity of a Kane band of the given conductivity mass (units of m_e)."""
        shape = EllipsoidalBand(conductivity_mass, conductivity_mass, 1, alpha)
        return cls(energy, dos, shape.velocity(energy), valleys)

    def _evaluate(self, spline, energy):
        e = np.asarray(energy, dtype=float)
        if np.any(e > self.energy_max * (1 + 1e-9)):
            raise ValueError(f"the band table ends at {self.energy_max:.3g} eV; a higher energy was requested")
        return np.where(e > 0, spline(np.clip(e, 0, self.energy_max)), 0.0)

    def dos(self, energy):
        return self._evaluate(self._dos, energy)

    def velocity(self, energy):
        return self._evaluate(self._velocity, energy)

    def wavevector(self, energy):
        return (3 * np.pi ** 2 * self._evaluate(self._states, energy) / self.valleys) ** (1 / 3)

    def hall_mass(self, energy):
        if self._inverse_hall_mass is None:
            return super().hall_mass(energy)
        with np.errstate(divide="ignore"):
            return M_E / self._inverse_hall_mass(np.clip(np.asarray(energy, dtype=float), 0, self.energy_max))
