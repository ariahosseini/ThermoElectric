"""Grain boundaries and other limits on the mean free path."""
import warnings

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import j1

from ..constants import EPS_0, HBAR, HBAR_J, M_E, Q
from .base import Mechanism
from .ellipsoid import is_ellipsoidal, normal_masses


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

    The rate is averaged over all directions of flight to the disc, and electrons keep their valley and spin. Equations 20 to 22
    of the paper count both spins and weigh all angles to the axis of the disc evenly. With D(E) for one valley, they give 1.7 to
    1.8 times this rate for its values, so a potential fitted with them is not the same number here.

    Small discs scatter to all sides. Discs much wider than the wavelength scatter like the closed layer of
    :class:`BornBoundaries` with the same potential, for L_layer = 3 L / (4 pi f).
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


def _transform(barrier, q):
    """Fourier integral of U(z) exp(i q z) over the flat slices of ``barrier.profile()``, J m."""
    heights, thickness = barrier.profile()
    q = np.asarray(q, dtype=float)
    z = (np.arange(heights.size) - (heights.size - 1) / 2) * thickness
    return Q * thickness * np.sinc(q * thickness / (2 * np.pi)) * (np.exp(1j * q[..., None] * z) @ heights)


def born_reflection(barrier, energy, mass):
    r"""Golden-rule probability that a flat barrier reflects an electron, for a parabolic band.

    .. math:: R = \left(\frac{|\tilde U(2k_z)|}{\hbar v_z}\right)^2
              = \left(\frac{Uw}{\hbar v_z}\right)^2\left[\frac{\sin k_zw}{k_zw}\right]^2

    The second form is for a height U and a width w. The result is not limited to 1: for a layer much thinner than the
    wavelength outside and the decay length inside, it equals the exact R / (1 - R), which is the same as R if R is small.

    Parameters
    ----------
    barrier : GrainBarrier
        Or another object with ``profile()``, which returns the heights (eV) of flat slices and their thickness (m).
    energy : float or array
        Kinetic energy of the motion across the barrier, eV.
    mass : float
        Mass across the barrier, in units of the free-electron mass.

    >>> import ThermoElectric as te
    >>> round(float(te.born_reflection(te.GrainBarrier(height=0.02, width=1e-9), energy=0.1, mass=0.26)), 4)
    0.0054
    """
    speed = np.sqrt(2 * np.asarray(energy, dtype=float) * Q / (mass * M_E))
    return np.abs(_transform(barrier, 2 * mass * M_E * speed / HBAR_J)) ** 2 / (HBAR_J * speed) ** 2


class BornBoundaries(Mechanism):
    r"""Golden-rule scattering by weak, flat barriers at grain boundaries, one every ``grain_size`` along the current.

    This is the method of :class:`BornInclusions` for a layer without end. Such a layer keeps the momentum along itself, so an
    electron passes or flies back with v_n reversed, where v_n is the velocity across the layer. With the potential U(z) of the
    layer,

    .. math:: R(v_n) = \left(\frac{|\tilde U(q)|}{\hbar v_n}\right)^2,\qquad \tilde U(q)=\int U(z)\,e^{iqz}\,dz,\qquad
              \frac{1}{\tau_b} = \frac{\langle v_n^2\;2|v_n|R/L\rangle}{\langle v_n^2\rangle}

    where q is the change of the wave vector, 2 m v_n / hbar in a parabolic band. An electron meets :math:`|v_n|/L` boundaries per
    second and loses twice its momentum at each reflection. The averages run over the directions of flight and over all
    orientations of the valleys to the boundary. A height U and a width w give in a spherical valley, with Cin(x) the integral
    of (1 - cos t)/t from 0 to x,

    .. math:: \frac{1}{\tau_b} = \frac{3U^2}{\hbar^2k^2\,vL}\,\mathrm{Cin}(2kw)
              \;\to\; \frac{3}{L}\,\frac{(Uw)^2}{\hbar^2v}\ \text{ for } kw\ll1

    Parameters
    ----------
    grain_size : float
        Mean distance between two boundaries along the current, m.
    barrier : GrainBarrier, GrainLayer or callable
        The same objects that :class:`~ThermoElectric.PolycrystalModel` takes, or a function of the carrier state that returns
        one. Only its potential counts. A share ``coverage`` of each boundary scatters.

    Notes
    -----
    The rate is good if U is well below hbar^2 / (m w^2). Against a solution of the wave equation and the Boltzmann equation it
    is 5 to 13 % too low at a quarter of that height and about 20 % at half of it. Above that, a warning is issued. The rate adds
    to others, and each electron keeps its energy. For higher or thicker barriers use :class:`~ThermoElectric.PolycrystalModel`.

    >>> import ThermoElectric as te
    >>> thin = te.BornBoundaries(grain_size=50e-9, barrier=te.GrainBarrier(height=0.1, width=0.5e-9))
    >>> result = te.bulk_silicon_model().with_(thin).solve(temperature=500, density=1e26)
    """

    name = "weak grain boundaries"

    def __init__(self, grain_size, barrier):
        if grain_size <= 0:
            raise ValueError("grain_size must be positive")
        self.grain_size, self.barrier = grain_size, barrier

    def _found(self, state):
        return self.barrier if hasattr(self.barrier, "profile") else self.barrier(state)

    def strength(self, state):
        """Height of the barrier over hbar^2 / (m w^2), which must be well below 1.

        A curved barrier counts with 3 m / hbar^2 times the integral of ``U(z) U(z') abs(z - z')`` over that of U, which is the
        same for a flat one.
        """
        heights, thickness = self._found(state).profile()
        u = np.abs(heights)
        if u.max() == 0:
            return 0.0
        place = np.arange(u.size) * thickness
        apart = np.abs(place[:, None] - place) + np.eye(u.size) * thickness / 3             # within one slice
        typical = max(state.fermi_level, 0) + 0.0259 * state.temperature / 300
        unit = HBAR_J ** 2 / (state.band.scattering_mass(typical) * Q)                      # eV m^2
        return float(3 / unit * thickness * (u @ apart @ u) / u.sum())

    def rate(self, state):
        barrier, band = self._found(state), state.band
        if self.strength(state) > 0.5:
            warnings.warn("this barrier is too high or too thick for the golden rule; use PolycrystalModel", stacklevel=2)
        energy = np.maximum(state.energy, 1e-9)
        wave, speed = band.wavevector(energy), band.scattering_velocity(energy)        # of a sphere with as many states
        if is_ellipsoidal(band):
            inverse, flux = normal_masses(band)
            stretch, share = np.sqrt(1 / (inverse * band.dos_mass)), flux * np.sqrt(inverse)
        else:
            stretch, share = np.ones(1), np.ones(1)
        heights, thickness = barrier.profile()
        top = 2 * stretch.max() * wave.max()
        q = np.linspace(0, top, 400 + int(20 * top * heights.size * thickness))
        square = np.abs(_transform(barrier, q)) ** 2
        mean = np.full(q.size, square[0])                                              # of |U(q)|^2 over the area of a disc
        mean[1:] = 2 * cumulative_trapezoid(q * square, q) / q[1:] ** 2
        rates = [3 * np.interp(2 * s * wave, q, mean) * s / (HBAR_J ** 2 * speed * self.grain_size) for s in stretch]
        return getattr(barrier, "coverage", 1.0) * (share / share.sum() @ np.array(rates))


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
