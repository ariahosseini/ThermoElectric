"""Electron-phonon scattering."""
import numpy as np

from ..carriers import screening_length
from ..constants import EPS_0, HBAR, HBAR_J, K_B, Q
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


def _empty_ratio(state, shift):
    """(1 - f(E + shift)) / (1 - f(E)), finite far below the Fermi level."""
    kt, above = K_B * state.temperature, state.fermi_level - state.energy
    return np.exp(np.logaddexp(0, above / kt) - np.logaddexp(0, (above - shift) / kt))


class IntervalleyPhonons(Mechanism):
    """Absorption and emission of intervalley phonons, with the occupation of the final states.

    The scattering is isotropic, so the out-scattering rate is also the momentum-relaxation rate.
    Branches come from ``material.intervalley_phonons``.
    """

    name = "intervalley phonons"

    def rate(self, state):
        m = state.material
        branches, rho = m.need("intervalley_phonons", "mass_density")
        e, band = state.energy, state.band

        def final_states(shift):
            top = getattr(band, "energy_max", np.inf)
            return band.dos_per_valley(np.clip(e + shift, 0, top))

        total = np.zeros_like(e)
        for b in branches:
            w = K_B * b.temperature                                       # phonon energy, eV
            occupation = 1 / np.expm1(b.temperature / state.temperature)
            # pi (D_t K)^2 Z / (rho omega), with energies in eV: D^2 [J^2/m^2] N1 [1/(J m^3)] = Q * eV units
            strength = np.pi * b.coupling ** 2 * Q * b.final_valleys / (rho * w * Q / HBAR_J)
            total += strength * (occupation * final_states(w) * _empty_ratio(state, w)
                                 + (occupation + 1) * final_states(-w) * _empty_ratio(state, -w))
        return total


class PolarOpticalPhonons(Mechanism):
    r"""Absorption and emission of polar (longitudinal) optical phonons, after Frohlich.

    .. math:: |M|^2 = \frac{e^2\hbar\omega}{2\varepsilon_0}\left(\frac{1}{\varepsilon_\infty}-\frac{1}{\varepsilon_s}\right)
              \frac{q^2}{(q^2+q_s^2)^2}\enspace G

    G is the overlap of the wave functions in a nonparabolic band (Kane). The material needs ``dielectric_constant``,
    ``high_frequency_dielectric_constant`` and ``polar_phonon_energy``.

    Parameters
    ----------
    screening : bool
        Screen the field of the phonons with the free carriers. The screening wave vector q_s follows from the density of
        states and the high-frequency dielectric constant.

    Notes
    -----
    These phonons change the energy of a carrier and mostly turn it by a small angle. No relaxation time describes that.
    ``rate`` is therefore the rate at which carriers leave a state, and :class:`~ThermoElectric.TransportModel` solves the
    Boltzmann equation with the carriers that arrive from other energies. Valleys are taken as spheres with the same
    number of states.
    """

    name = "polar optical phonons"

    def __init__(self, screening=True):
        self.screening = screening

    def _channels(self, state):
        """For absorption and emission: energy shift, rate out, and the same weighted with the cosine of the angle."""
        eps_s, eps, w = state.material.need("dielectric_constant", "high_frequency_dielectric_constant", "polar_phonon_energy")
        if not 0 < eps < eps_s:
            raise ValueError("the high-frequency dielectric constant must be positive and below the static one")
        e, band = state.energy, state.band
        alpha, top = getattr(band, "alpha", 0.0), getattr(band, "energy_max", np.inf)
        screened = screening_length(band, eps, state.density, state.temperature) ** -2 if self.screening else 0.0
        strength = np.pi / HBAR * Q * w / EPS_0 * (1 / eps - 1 / eps_s)                         # eV m/s
        quanta = 1 / np.expm1(w / (K_B * state.temperature))
        node, weight = np.polynomial.legendre.leggauss(40)
        k = np.maximum(band.wavevector(e), 1.0)
        for shift, number in ((w, quanta), (-w, quanta + 1)):
            final = np.clip(e + shift, 0, top)
            k2, open_ = np.maximum(band.wavevector(final), 1.0), e + shift > 0
            # integrate over ln q^2, in which the integrand is smooth, instead of over the cosine x
            low, high = 2 * np.log(np.maximum(np.abs(k - k2), 1e-9 * (k + k2))), 2 * np.log(k + k2)
            q2 = np.exp((high + low)[:, None] / 2 + (high - low)[:, None] / 2 * node)
            x = ((k ** 2 + k2 ** 2)[:, None] - q2) / (2 * k * k2)[:, None]
            measure = weight * ((high - low) / 2 / (2 * k * k2))[:, None] / 2                    # dx/2 = q^2 dln(q^2) / (4 k k')
            overlap = (np.sqrt((1 + alpha * e) * (1 + alpha * final))[:, None] + alpha * np.sqrt(e * final)[:, None] * x) ** 2
            overlap /= ((1 + 2 * alpha * e) * (1 + 2 * alpha * final))[:, None]
            inner = measure * overlap * (q2 / (q2 + screened)) ** 2
            front = strength * number * band.dos_per_valley(final) * _empty_ratio(state, shift) * open_
            yield shift, front * inner.sum(axis=1), front * (inner * x).sum(axis=1)

    def rate(self, state):
        return sum(out for _, out, _ in self._channels(state))

    def transfers(self, state):
        return [(shift, along) for shift, _, along in self._channels(state)]


__all__ = ["AcousticPhonons", "IntervalleyPhonons", "PolarOpticalPhonons", "ravich_factor"]
