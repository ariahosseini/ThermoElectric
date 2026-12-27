"""Grain boundaries and other limits on the mean free path."""
import numpy as np
from scipy.special import j1

from ..constants import EPS_0, HBAR, Q
from .base import Mechanism


class GrainBoundaries(Mechanism):
    """Mean free path limited by the grain size: rate = v / L.

    With a ``reflection`` probability R the rate becomes 1.5 (v/L) R/(1-R), the weak-scattering limit of
    Mayadas & Shatzkes, Phys. Rev. B 1, 1382 (1970).
    """

    name = "grain boundaries"

    def __init__(self, grain_size, reflection=None):
        if grain_size <= 0:
            raise ValueError("grain_size must be positive")
        if reflection is not None and not 0 <= reflection < 1:
            raise ValueError("reflection must be at least 0 and below 1")
        self.grain_size, self.reflection = grain_size, reflection

    def rate(self, state):
        factor = 1.0 if self.reflection is None else 1.5 * self.reflection / (1 - self.reflection)
        return factor * state.velocity / self.grain_size


class BoundaryPotential(Mechanism):
    r"""Golden-rule scattering by the potential around grain boundaries.

    Discs of radius r_0 cover the boundaries; the potential decays as U exp(-d/z_0) with the distance d from them
    (Minnich et al., Phys. Rev. B 80, 155327 (2009)):

    .. math:: M(q) = 4\pi U \frac{z_0}{1+(q_z z_0)^2}\, r_0^2\, \frac{J_1(q_r r_0)}{q_r r_0},\qquad N = \frac{4f}{L r_0^2}

    The rate is averaged over the orientation of the boundaries.
    """

    name = "grain-boundary potential"

    def __init__(self, grain_size, potential, disc_radius=1e-9, decay_length=1e-9, coverage=0.7):
        self.grain_size, self.potential = grain_size, potential
        self.r0, self.z0, self.coverage = disc_radius, decay_length, coverage

    def mean_square_element(self, q):
        """Squared matrix element averaged over directions of q, eV^2 m^6."""
        c, w = np.polynomial.legendre.leggauss(64)
        c, w = (c + 1) / 2, w / 2
        q = np.asarray(q)[..., None]
        qr = np.maximum(q * np.sqrt(1 - c ** 2) * self.r0, 1e-9)
        m = 4 * np.pi * self.potential * self.z0 / (1 + (q * c * self.z0) ** 2) * self.r0 ** 2 * j1(qr) / qr
        return np.sum(w * m ** 2, axis=-1)

    def rate(self, state):
        number = 4 * self.coverage / (self.grain_size * self.r0 ** 2)
        return number * golden_rule(self.mean_square_element, state.band, state.energy)


def golden_rule(mean_square_element, band, energy, points=200):
    """Momentum-relaxation rate per scatterer density, m^3/s, from an averaged squared matrix element (eV^2 m^6)."""
    x, w = np.polynomial.legendre.leggauss(points)
    e = np.asarray(energy, dtype=float)
    k = band.wavevector(e)[..., None]
    average = np.sum(w * (1 - x) * mean_square_element(k * np.sqrt(2 * (1 - x))), axis=-1) / 2
    return 2 * np.pi / HBAR * band.dos_per_valley(e) * average


def trap_barrier(trap_density, doping, dielectric_constant):
    """Height in eV of the barrier formed by charged traps at a grain boundary, e N_t^2 / (8 eps N_d).

    ``trap_density`` in 1/m^2, ``doping`` in 1/m^3; for grains wider than the depletion region, N_t / N_d.
    """
    return Q * np.asarray(trap_density) ** 2 / (8 * EPS_0 * dielectric_constant * np.asarray(doping))
