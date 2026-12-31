"""Electron-phonon scattering."""
import numpy as np

from ..bands import EllipsoidalBand
from ..carriers import screening_length
from ..constants import EPS_0, HBAR, HBAR_J, K_B, Q
from .base import Mechanism
from .ellipsoid import cubic_average, is_ellipsoidal, scaled_axes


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

    def _channels(self, state):
        """For each branch: phonon energy, and the rates of absorption and emission."""
        m = state.material
        branches, rho = m.need("intervalley_phonons", "mass_density")
        e, band = state.energy, state.band

        def final_states(shift):
            top = getattr(band, "energy_max", np.inf)
            return band.dos_per_valley(np.clip(e + shift, 0, top))

        for b in branches:
            w = K_B * b.temperature                                       # phonon energy, eV
            occupation = 1 / np.expm1(b.temperature / state.temperature)
            # pi (D_t K)^2 Z / (rho omega), with energies in eV: D^2 [J^2/m^2] N1 [1/(J m^3)] = Q * eV units
            strength = np.pi * b.coupling ** 2 * Q * b.final_valleys / (rho * w * Q / HBAR_J)
            yield (w, strength * occupation * final_states(w) * _empty_ratio(state, w),
                   strength * (occupation + 1) * final_states(-w) * _empty_ratio(state, -w))

    def rate(self, state):
        return sum(absorbed + emitted for _, absorbed, emitted in self._channels(state))

    def exchange(self, state):
        return [(w, absorbed) for w, absorbed, _ in self._channels(state)]


def _overlap(alpha, before, after, cosine):
    """Overlap of the wave functions in a nonparabolic band (Kane)."""
    both = np.sqrt((1 + alpha * before) * (1 + alpha * after)) + alpha * np.sqrt(before * after) * cosine
    return both ** 2 / ((1 + 2 * alpha * before) * (1 + 2 * alpha * after))


class PolarOpticalPhonons(Mechanism):
    r"""Absorption and emission of polar (longitudinal) optical phonons, after Frohlich.

    .. math:: |M|^2 = \frac{e^2\hbar\omega}{2\varepsilon_0}\left(\frac{1}{\varepsilon_\infty}-\frac{1}{\varepsilon_s}\right)
              \frac{q^2}{(q^2+q_s^2)^2}\enspace G\enspace\frac{\omega\,(2n_q+1)}{\omega_q\,(2n+1)}

    G is the overlap of the wave functions in a nonparabolic band (Kane). The material needs ``dielectric_constant``,
    ``high_frequency_dielectric_constant`` and ``polar_phonon_energy``.

    The last factor counts for many carriers. They weaken the field that holds the phonon at the frequency w, so it softens
    towards that of the transverse phonons,

    .. math:: \omega_q^2 = \omega^2\left[\frac{\varepsilon_\infty}{\varepsilon_s}
              + \left(1-\frac{\varepsilon_\infty}{\varepsilon_s}\right)\frac{q^2}{q^2+q_s^2}\right]

    A softer phonon has a larger amplitude. Without this factor, screening is far too strong where the two dielectric constants
    differ much, as in PbTe.

    Parameters
    ----------
    screening : bool
        Screen the field of the phonons with the free carriers. The screening wave vector q_s follows from the density of
        states and the high-frequency dielectric constant.

    Notes
    -----
    These phonons change the energy of a carrier and mostly turn it by a small angle. No relaxation time describes that.
    ``rate`` is therefore the rate at which carriers leave a state, and :class:`~ThermoElectric.TransportModel` solves the
    Boltzmann equation with the carriers that arrive from other energies. In ellipsoidal valleys it does so for the current along
    and across the valley, with the momentum transfer of the real ellipsoid. In other bands, valleys are taken as spheres with
    the same number of states. The energy that a carrier gives or takes stays that of the phonon without carriers.
    """

    name = "polar optical phonons"

    def __init__(self, screening=True):
        self.screening = screening
        self._last = None, None

    def _channels(self, state):
        """For absorption and emission: energy shift, rate out, and the same weighted with the cosine of the angle.

        The rates have one row for each axis: one in a spherical valley, and along and across the axis of an ellipsoidal one.
        """
        if self._last[0] is state:
            return self._last[1]
        eps_s, eps, w = state.material.need("dielectric_constant", "high_frequency_dielectric_constant", "polar_phonon_energy")
        if not 0 < eps < eps_s:
            raise ValueError("the high-frequency dielectric constant must be positive and below the static one")
        e, band = state.energy, state.band
        alpha, top = getattr(band, "alpha", 0.0), getattr(band, "energy_max", np.inf)
        screened = screening_length(band, eps, state.density, state.temperature) ** -2 if self.screening else 0.0
        strength = np.pi / HBAR * Q * w / EPS_0 * (1 / eps - 1 / eps_s)                         # eV m/s
        half = w / (2 * K_B * state.temperature)
        quanta = 1 / np.expm1(2 * half)

        def field(q2):                                                                         # q^2 / (q^2 + q_s^2)^2, softened
            soft = np.sqrt(eps / eps_s + (1 - eps / eps_s) * q2 / (q2 + screened))
            return q2 / (q2 + screened) ** 2 * np.tanh(half) / (soft * np.tanh(half * soft))

        node, weight = np.polynomial.legendre.leggauss(40)
        k, channels = np.maximum(band.wavevector(e), 1.0), []
        for shift, number in ((w, quanta), (-w, quanta + 1)):
            final = np.clip(e + shift, 0, top)
            k2, open_ = np.maximum(band.wavevector(final), 1.0), e + shift > 0
            # integrate over ln q^2, in which the integrand is smooth, instead of over the cosine x
            low, high = 2 * np.log(np.maximum(np.abs(k - k2), 1e-9 * (k + k2))), 2 * np.log(k + k2)
            q2 = np.exp((high + low)[:, None] / 2 + (high - low)[:, None] / 2 * node)
            x = np.clip(((k ** 2 + k2 ** 2)[:, None] - q2) / (2 * k * k2)[:, None], -1, 1)
            measure = weight * ((high - low) / 2 / (2 * k * k2))[:, None] / 2 * q2               # dx/2 = dq^2 / (4 k k')
            measure = measure * _overlap(alpha, e[:, None], final[:, None], x)
            front = strength * number * band.dos_per_valley(final) * _empty_ratio(state, shift) * open_
            inner = measure * field(q2)
            leave, keep = inner.sum(axis=1)[None], (inner * x).sum(axis=1)[None]
            if is_ellipsoidal(band):                                    # relative to the sphere this is smooth in the energy
                here, few = np.arange(e.size), np.unique(np.append(np.arange(0, e.size, 8), e.size - 1))
                axes = _ellipsoid_axes(band, k[few, None], k2[few, None], x[few], measure[few], field)
                sphere = leave[0]
                leave, keep = (np.array([sphere * np.interp(here, few, y / sphere[few]) for y in both]) for both in axes)
            channels.append((shift, front * leave, front * keep))
        self._last = state, channels
        return channels

    def rate(self, state):
        out = sum(leave for _, leave, _ in self._channels(state))
        return out[0] if len(out) == 1 else (out[0] + 2 * out[1]) / 3

    def transfers(self, state):
        return [(shift, keep[0] if len(keep) == 1 else (keep[0] + 2 * keep[1]) / 3) for shift, _, keep in self._channels(state)]

    def exchange(self, state):
        shift, leave, _ = self._channels(state)[0]
        return [(shift, leave[0] if len(leave) == 1 else (leave[0] + 2 * leave[1]) / 3)]

    def axes(self, state):
        """Along and across the axis of an ellipsoidal valley: rate out and transfers. None for a spherical valley."""
        if not is_ellipsoidal(state.band):
            return None
        channels = self._channels(state)
        return [(sum(leave[i] for _, leave, _ in channels), [(shift, keep[i]) for shift, _, keep in channels]) for i in (0, 1)]


def _ellipsoid_axes(band, k, k2, x, measure, field):
    """Averages over an ellipsoidal valley, scaled to a sphere: 3 <W n_i^2> and 3 <W n_i n'_i>, for i along and across the axis.

    n and n' are the scaled directions before and after, x is the cosine between them, and ``measure`` its weight. The size of
    the real momentum transfer also depends on the angle between n and the axis, and on the side to which the carrier turns.
    """
    along, across = scaled_axes(band)
    node, weight = np.polynomial.legendre.leggauss(12)
    turns = (np.arange(8) + 0.5) * np.pi / 8
    leave, keep = np.zeros((2, len(k))), np.zeros((2, len(k)))
    sine = np.sqrt(1 - x ** 2)
    for c, part in zip(node[6:], weight[6:] / len(turns)):                                     # c and -c are equivalent
        s = np.sqrt(1 - c ** 2)
        for turn in turns:
            c2, s2 = c * x - s * sine * np.cos(turn), s * x + c * sine * np.cos(turn)           # n' along the axis, and along n
            q2 = along ** 2 * (k * c - k2 * c2) ** 2 + across ** 2 * ((k * s - k2 * s2) ** 2 + (k2 * sine * np.sin(turn)) ** 2)
            inner = part * measure * field(np.maximum(q2, 1.0))
            whole = inner.sum(axis=1)
            leave += 3 * whole * np.array([[c ** 2], [s ** 2 / 2]])
            keep += 3 * np.array([c * (inner * c2).sum(axis=1), s / 2 * (inner * s2).sum(axis=1)])
    return leave, keep


class PiezoelectricPhonons(Mechanism):
    r"""Acoustic phonons that polarize a crystal without inversion symmetry, with the structure of zinc blende.

    .. math:: |M|^2 = \frac{e^2 k_B T}{\varepsilon_s\varepsilon_0}\enspace K^2\enspace\frac{q^2}{(q^2+q_s^2)^2}\enspace G,\qquad
              K^2 = \frac{e_{14}^2}{\varepsilon_s\varepsilon_0}\left(\frac{12}{35\,c_l}+\frac{16}{35\,c_t}\right)

    K is the electromechanical coupling, averaged over the directions (Zook, Phys. Rev. 136, A869 (1964)), and G the overlap of
    the wave functions in a nonparabolic band. The scattering is elastic and counts at low temperature in pure crystals. The
    material needs ``piezoelectric_constant`` and ``elastic_constants``. Elongated valleys are taken as spheres with the same
    number of states.

    Parameters
    ----------
    screening : bool
        Screen the field of the phonons with the free carriers, with the static dielectric constant.
    """

    name = "piezoelectric phonons"

    def __init__(self, screening=True):
        self.screening = screening

    @staticmethod
    def coupling(material):
        """Square of the electromechanical coupling, averaged over all directions."""
        e14, (c11, c12, c44) = material.need("piezoelectric_constant", "elastic_constants")
        longitudinal, transverse = (3 * c11 + 2 * c12 + 4 * c44) / 5, (c11 - c12 + 3 * c44) / 5
        return e14 ** 2 / (material.dielectric_constant * EPS_0) * (12 / longitudinal + 16 / transverse) / 35

    def rate(self, state):
        m, band, e = state.material, state.band, state.energy
        eps, alpha = m.dielectric_constant, getattr(band, "alpha", 0.0)
        k2 = np.maximum(band.wavevector(e), 1.0)[:, None] ** 2
        screened = screening_length(band, eps, state.density, state.temperature) ** -2 if self.screening else 0.0
        node, weight = np.polynomial.legendre.leggauss(40)
        # u = ln(q^2 + q_s^2) is a smooth variable also where the screening is weak
        low, high = np.log(np.maximum(screened, 1e-12 * k2)), np.log(4 * k2 + screened)
        both = np.exp((high + low) / 2 + (high - low) / 2 * node)
        q2 = np.clip(both - screened, 0, 4 * k2)
        # (1 - x) dx/2 = q^2 dq^2 / (8 k^4), dq^2 = (q^2 + q_s^2) du
        inner = weight * (high - low) / 2 * q2 ** 2 / (8 * k2 ** 2 * both)
        inner = inner * _overlap(alpha, e[:, None], e[:, None], 1 - q2 / (2 * k2))
        strength = Q * K_B * state.temperature * self.coupling(m) / (eps * EPS_0)               # eV^2 m
        return 2 * np.pi / HBAR * strength * band.dos_per_valley(e) * inner.sum(axis=1)


class SoftOpticalPhonons(Mechanism):
    r"""Soft transverse optical phonons in a nearly ferroelectric crystal with a small gap and strong spin-orbit coupling.

    The phonon shifts the two sublattices against each other by u. This mixes the two band edges, which have opposite parity, and
    in a two-band (Kane) valley it moves the energies apart for the two spins, like the Rashba effect in a polar crystal. The
    squared matrix element between states of the same energy, summed over the final spin, is

    .. math:: |M|^2 = \frac12\sum_{ij} g_i g_j\left[(p^2+\mathbf{p\cdot p'})\enspace\delta_{ij}-p_ip'_j-p_jp'_i\right]
              \langle u_iu_j\rangle_q,\qquad p^2 = \frac{4\alpha E(1+\alpha E)}{(1+2\alpha E)^2}

    Here g is the energy per length by which the shift mixes the band edges, along and across the axis of the valley. The vector p
    has the direction of the wave vector in the coordinates in which the valley is a sphere. It vanishes at the band edge, where
    symmetry forbids this scattering, and grows with the energy. The thermal motion :math:`\langle u_iu_j\rangle_q` has two
    transverse directions and the frequency :math:`\omega_q^2=\omega_0^2+c^2q^2`.

    The phonon energy must be small against k_B T, because the scattering is taken as elastic. The material needs ``soft_phonon``
    (a :class:`~ThermoElectric.SoftPhonon`) and an ellipsoidal band with ``alpha`` = 1 / gap.
    """

    name = "soft optical phonons"

    def rate(self, state):
        along, across = self._rates(state)
        return cubic_average(state.band, along, across)

    def axes(self, state):
        return [(rate, ()) for rate in self._rates(state)] if is_ellipsoidal(state.band) else None

    @staticmethod
    def _rates(state):
        phonon, = state.material.need("soft_phonon")
        band, alpha = state.band, getattr(state.band, "alpha", 0.0)
        if not isinstance(band, EllipsoidalBand) or alpha <= 0:
            raise ValueError("soft optical phonons need an ellipsoidal band with alpha = 1 / gap")
        few = np.unique(np.append(np.arange(0, state.energy.size, 24), state.energy.size - 1))
        e = state.energy[few]
        k = np.maximum(band.wavevector(e), 1.0)[:, None]
        node, weight = np.polynomial.legendre.leggauss(12)
        turns = (np.arange(16) + 0.5) * np.pi / 8
        c2, turn = (x.ravel() for x in np.meshgrid(node, turns, indexing="ij"))
        s2 = np.sqrt(1 - c2 ** 2)
        after = np.array([s2 * np.cos(turn), s2 * np.sin(turn), c2])                           # directions on the scaled sphere
        axes, mixing = np.array(scaled_axes(band))[[1, 1, 0]], np.array(phonon.mixing)[[1, 1, 0]]
        out = np.zeros((2, few.size))
        for c, part in zip(node[6:], weight[6:]):                                              # c and -c are equivalent
            s = np.sqrt(1 - c ** 2)
            before = np.array([s, 0.0, c])
            change = axes[:, None] * (after - before[:, None])                                 # q / k
            size = np.sum(change ** 2, axis=0)
            inside = change / np.sqrt(size)                                                    # direction of q
            # sum over i, j with the projector on the two transverse directions, delta_ij - q_i q_j / q^2
            gb, ga = mixing * before, mixing[:, None] * after
            square = np.sum(mixing[:, None] ** 2 * (1 - inside ** 2), axis=0) * (1 + before @ after)
            square -= 2 * (np.sum(gb[:, None] * ga, axis=0) - (gb @ inside) * np.sum(ga * inside, axis=0))
            motion = phonon.motion(k * np.sqrt(size), state.temperature)
            inner = square / 2 * motion * np.repeat(weight, turns.size) / 2 / turns.size
            out += part * np.array([3 * c * inner @ (c - c2), 1.5 * s * inner @ (s - after[0])])
        x = alpha * e
        out *= 2 * np.pi / HBAR * band.dos_per_valley(e) * 4 * x * (1 + x) / (1 + 2 * x) ** 2
        # rate / E^(3/2) is smooth
        scale = np.maximum(state.energy, 1e-12) ** 1.5
        return [np.interp(state.energy, e, y / scale[few]) * scale for y in out]


__all__ = ["AcousticPhonons", "IntervalleyPhonons", "PiezoelectricPhonons", "PolarOpticalPhonons", "SoftOpticalPhonons",
           "ravich_factor"]
