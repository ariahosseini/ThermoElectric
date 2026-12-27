"""Scattering by random alloy disorder."""
import numpy as np

from ..constants import HBAR
from .base import Mechanism


class AlloyDisorder(Mechanism):
    r"""Random-alloy scattering for a cubic crystal, after Harrison & Hauser, Phys. Rev. B 13, 5347 (1976).

    .. math:: \frac1\tau = \frac{3\pi^3}{8\hbar}\,x(1-x)\,U_A^2\,\Omega\,N_1(E),\qquad \Omega = a^3/4

    Published values of U_A go with a particular prefactor and cell volume, so compare the whole expression
    before you take one over. ``potential`` (eV) overrides the value stored with the material.
    """

    name = "alloy disorder"

    def __init__(self, potential=None):
        self.potential = potential

    def rate(self, state):
        m = state.material
        a, = m.need("lattice_constant")
        u = self.potential if self.potential is not None else m.need("alloy_potential")[0]
        x = m.alloy_fraction
        return 3 * np.pi ** 3 / (8 * HBAR) * x * (1 - x) * u ** 2 * a ** 3 / 4 * state.band.dos_per_valley(state.energy)
