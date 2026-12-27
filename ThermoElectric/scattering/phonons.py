"""Electron-phonon scattering."""
import numpy as np

from ..constants import HBAR, HBAR_J, K_B, Q
from .base import Mechanism


class AcousticPhonons(Mechanism):
    r"""Elastic acoustic deformation-potential scattering inside a valley.

    .. math:: \frac1\tau = \frac{2\pi}{\hbar}\frac{D_A^2 k_B T}{\rho u^2} N_1(E)

    with N_1 the density of states of one valley and one spin. If the material has a
    ``valence_deformation_potential``, the nonparabolic correction of Ravich is applied as well
    (it uses the ``alpha`` of the band).
    """

    name = "acoustic phonons"

    def rate(self, state):
        m = state.material
        d, rho, u = m.need("acoustic_deformation_potential", "mass_density", "sound_velocity")
        stiffness = rho * u ** 2 / Q                                     # eV/m^3
        out = 2 * np.pi / HBAR * d ** 2 * K_B * state.temperature / stiffness * state.band.dos_per_valley(state.energy)
        if m.valence_deformation_potential is not None:
            out = out * ravich_factor(state.energy, getattr(state.band, "alpha", 0.0), m.valence_deformation_potential / d)
        return out


def ravich_factor(energy, alpha, ratio):
    """Nonparabolic correction of the acoustic rate; ``ratio`` is D_v / D_A."""
    x = alpha * np.asarray(energy)
    return (1 - x / (1 + 2 * x) * (1 - ratio)) ** 2 - 8 / 3 * x * (1 + x) / (1 + 2 * x) ** 2 * ratio


class IntervalleyPhonons(Mechanism):
    """Absorption and emission of intervalley phonons, with the occupation of the final states.

    The scattering is isotropic, so the out-scattering rate is also the momentum-relaxation rate.
    Branches come from ``material.intervalley_phonons``.
    """

    name = "intervalley phonons"

    def rate(self, state):
        m = state.material
        branches, rho = m.need("intervalley_phonons", "mass_density")
        e, kt, mu, band = state.energy, K_B * state.temperature, state.fermi_level, state.band

        def empty_ratio(shift):          # (1 - f(E + shift)) / (1 - f(E)), finite far below the Fermi level
            return np.exp(np.logaddexp(0, (mu - e) / kt) - np.logaddexp(0, (mu - e - shift) / kt))

        def final_states(shift):
            top = getattr(band, "energy_max", np.inf)
            return band.dos_per_valley(np.clip(e + shift, 0, top))

        total = np.zeros_like(e)
        for b in branches:
            w = K_B * b.temperature                                       # phonon energy, eV
            occupation = 1 / np.expm1(b.temperature / state.temperature)
            # pi (D_t K)^2 Z / (rho omega), with energies in eV: D^2 [J^2/m^2] N1 [1/(J m^3)] = Q * eV units
            strength = np.pi * b.coupling ** 2 * Q * b.final_valleys / (rho * w * Q / HBAR_J)
            total += strength * (occupation * final_states(w) * empty_ratio(w)
                                 + (occupation + 1) * final_states(-w) * empty_ratio(-w))
        return total


__all__ = ["AcousticPhonons", "IntervalleyPhonons", "ravich_factor"]
