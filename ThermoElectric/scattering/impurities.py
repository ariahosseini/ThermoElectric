r"""Scattering by ionized impurities, in SI units.

An impurity of charge Ze in a solid with relative permittivity eps has the screened potential

.. math:: V(q) = \frac{Z e^2}{\varepsilon_r\varepsilon_0}\,\frac{1}{q^2 + G(q)/L^2}

where L is the screening length of all carriers in all valleys and G(q) (between 0 and 1) says how much weaker
the carriers screen at finite q. G = 1 is Thomas-Fermi (or Debye) screening; the default takes G from the
finite-temperature Lindhard function (random-phase approximation, RPA).

The cross-section is found either in the Born approximation or exactly, from the phase shifts of the radial
Schroedinger equation. RPA screening with phase shifts follows Sanborn, Allen & Mahan, Phys. Rev. B 46, 15123 (1992).
"""
from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.special import spherical_jn, spherical_yn, wrightomega

from ..carriers import carrier_state, screening_length
from ..constants import EPS_0, HBAR, HBAR_J, Q
from .base import Mechanism

_NM = 1e-9
_RANGE = 16.0           # the potential is followed out to this many screening lengths
_L_EXACT = 40           # partial waves above this one are taken in the Born approximation
_BORN_LENGTH = 40.0     # nm; above this screening length (below about 1e16 1/cm^3 at 300 K) Born is used throughout
_ENERGIES = 26          # energies at which the cross-section is computed before interpolation


# ------------------------------------------------------------------ screening
def lindhard_ratio(q, state):
    """G(q): static polarisability of the carriers at wave vector q (1/m) divided by its value at q = 0."""
    k = np.maximum(state.band.wavevector(state.energy), 1.0)
    weight = state.dos * state.window
    y = np.atleast_1d(q)[:, None] / (2 * k) + 1e-9
    shape = 0.5 + (1 - y * y) / (4 * y) * np.log(np.abs((1 + y) / (1 - y)) + 1e-300)
    return np.clip(state.integrate(weight * shape) / state.integrate(weight), 0, 1)


def _ratio_spline(states, shares):
    grid = np.concatenate([[1e-6], np.geomspace(1e-3, 400, 500)])            # 1/nm
    return CubicSpline(grid, sum(share * lindhard_ratio(grid / _NM, s) for s, share in zip(states, shares)))


# ------------------------------------------------------------------ exact cross-section
def phase_shifts(k, coupling, screened, r_max, l_max, step=0.1):
    """Phase shifts of the radial potential 2mV/hbar^2 = -coupling * screened(r) / r.

    Numerov integration of the radial equation on a grid that is logarithmic near the origin and even further out.

    Parameters
    ----------
    k, coupling : arrays of equal length
        Wave vectors and coupling strengths (positive attracts), both in 1/length.
    screened : callable
        Dimensionless screening function, 1 at the origin.
    r_max : float
        Radius beyond which the potential is neglected.
    l_max : int
        Highest angular momentum.

    Returns
    -------
    array, shape (len(k), l_max + 1)
        Absolute phase shifts (they vanish at high energy), so that sums over l may be used in the Friedel rule.
    """
    k, coupling = np.atleast_1d(k).astype(float), np.atleast_1d(coupling).astype(float)
    ls = np.arange(l_max + 1)
    h_max = min(step, 1.5 / (l_max + 0.5))
    r_min = 1e-7 * r_max
    # s = ln r + k r  is even in r where the wave oscillates and even in ln r near the origin
    s0, s1 = np.log(r_min) + k * r_min, np.log(r_max) + k * r_max
    n = int(np.ceil(np.max(s1 - s0) / h_max))
    h = (s1 - s0) / n
    # everything that depends on r, for all steps at once: arrays of shape (n + 1, len(k))
    r = np.real(wrightomega(s0 + np.arange(n + 1)[:, None] * h + np.log(k))) / k
    d = 1 + k * r
    slope = r / d                                                           # dr/ds, with u = sqrt(dr/ds) w
    c = h ** 2 / 12
    common = c * (0.25 / d ** 4 + slope * k / d ** 3 - (slope * k) ** 2)
    potential = c * -slope ** 2 * coupling * screened(r) / r
    centrifugal = c / d ** 2
    ll = ls * (ls + 1.0)

    def term(i):                                                            # h^2/12 times w''/w: with potential, free
        free = common[i][:, None] + centrifugal[i][:, None] * ll
        return np.stack([free + potential[i][:, None], free])

    ratio = np.full((2, len(k), l_max + 1), np.inf)                         # f(i+1)/f(i) of the Numerov variable
    nodes = np.zeros(ratio.shape, dtype=int)
    with np.errstate(divide="ignore", over="ignore"):
        for i in range(1, n):
            t = term(i)
            ratio = (2 + 10 * t) / (1 - t) - 1 / ratio
            nodes += ratio < 0
    ratio = ratio * (1 - term(n - 1)) / (1 - term(n)) * np.sqrt(slope[n] / slope[n - 1])[:, None]      # u(n)/u(n-1)
    r_a, r = r[n - 1], r[n]
    xa, xb = k * r_a, k * r
    ja, ya, jb, yb = (x[:, None] * f(ls, x[:, None]) for x in (xa, xb) for f in (spherical_jn, spherical_yn))
    phases = []
    angle = np.arctan2(jb, -yb)
    for j in range(2):
        shift = np.arctan((jb - ratio[j] * ja) / (yb - ratio[j] * ya))
        phases.append((np.mod(angle + shift, np.pi) + np.pi * nodes[j], shift))
    raw = phases[0][0] - phases[1][0]
    fine = phases[0][1] - phases[1][1]                                      # modulo pi, without rounding at a node
    return fine + np.pi * np.round((raw - fine) / np.pi)


def transport_cross_section(k, shifts):
    """Momentum-transfer cross-section from phase shifts, in the inverse square of the unit of ``k``."""
    l = np.arange(shifts.shape[1] - 1)
    return 4 * np.pi / np.asarray(k) ** 2 * np.sum((l + 1) * np.sin(shifts[:, 1:] - shifts[:, :-1]) ** 2, axis=1)


# ------------------------------------------------------------------ cached cross-section for one carrier state
@lru_cache(maxsize=2048)
def _cross_section(material, temperature, density, screening, method, charge, opposite=None):
    """Energies (eV), transport cross-sections (m^2) and Friedel sum (None for Born).

    ``opposite`` is the material and density of the carriers of the other band, which screen as well.
    """
    state = carrier_state(material, temperature, density)
    band, eps = state.band, material.dielectric_constant
    states = [state] + ([carrier_state(opposite[0], temperature, opposite[1])] if opposite else [])
    strength = np.array([screening_length(s.band, eps, s.density, temperature) for s in states]) ** -2.0
    length = strength.sum() ** -0.5 / _NM                                    # nm
    top = state.energy[-1]
    energies = np.geomspace(min(2e-3, top / 50), top, _ENERGIES)
    k = band.wavevector(energies) * _NM                                      # 1/nm
    mass = band.scattering_mass(energies)
    coupling = 2 * mass * charge * Q ** 2 / (4 * np.pi * EPS_0 * eps) / HBAR_J ** 2 * _NM      # 1/nm
    ratio = _ratio_spline(states, strength / strength.sum()) if screening == "rpa" else None

    # Born amplitude f(theta) on Gauss points in t = sin(theta/2), which resolve small angles
    x, w = np.polynomial.legendre.leggauss(400)
    t, wt = (x + 1) / 2, w / 2
    q = 2 * k[:, None] * t
    g = ratio(np.clip(q, 1e-6, 400)) if ratio is not None else 1.0
    amplitude = coupling[:, None] / (q ** 2 + g / length ** 2)
    born = 2 * np.pi * np.sum(wt * amplitude ** 2 * 8 * t ** 3, axis=1)
    if method == "born" or length > _BORN_LENGTH:
        return energies, born * _NM ** 2, None

    if ratio is None:
        screened = lambda r: np.exp(-r / length)
    else:                                       # Yukawa plus the part that q-independent screening removes in excess
        q = np.linspace(1e-5, 120, 20001)
        excess = q * (1 - ratio(q)) / length ** 2 / ((q ** 2 + ratio(q) / length ** 2) * (q ** 2 + 1 / length ** 2))
        r = np.concatenate([[0.0], np.geomspace(1e-4, _RANGE * 1.05 * length, 160)])
        correction = CubicSpline(r, 2 / np.pi * np.sin(r[:, None] * q) @ excess * (q[1] - q[0]))
        screened = lambda a: np.exp(-a / length) + correction(a)

    sigma, friedel = np.empty(len(k)), np.empty(len(k))
    for part in np.array_split(np.arange(len(k)), 5):
        l_max = min(int(12 + 4 * k[part].max() * length), _L_EXACT)
        l = np.arange(l_max + 1)
        d = phase_shifts(k[part], coupling[part], screened, _RANGE * length, l_max)
        # Born phase shifts delta_l = k/2 int f P_l d(cos theta); all higher waves stay inside ``born``
        legendre = np.polynomial.legendre.legvander(1 - 2 * t ** 2, l_max)
        d_born = k[part, None] / 2 * ((amplitude[part] * wt * 4 * t) @ legendre)
        difference = np.sin(d[:, 1:] - d[:, :-1]) ** 2 - (d_born[:, 1:] - d_born[:, :-1]) ** 2
        sigma[part] = born[part] + 4 * np.pi / k[part] ** 2 * np.sum((l[:-1] + 1) * difference, axis=1)
        # sum over all l of (2l+1) delta_l in the Born approximation is k f(0)
        friedel[part] = 2 * band.valleys / np.pi * (k[part] * coupling[part] * length ** 2
                                                     + np.sum((2 * l + 1) * (d - d_born), axis=1))
    weight = state.dos * state.window
    total = state.integrate(np.interp(state.energy, energies, friedel) * weight) / state.integrate(weight)
    return energies, sigma * _NM ** 2, float(total)


class IonizedImpurities(Mechanism):
    """Ionized dopants with self-consistent screening.

    Parameters
    ----------
    screening : {"rpa", "thomas-fermi"}
        Wave-vector-dependent (default) or simple screening.
    method : {"phase-shifts", "born"}
        Exact cross-section (default) or Born approximation.
    ionized_ratio : float
        Ionized impurities per free carrier. 1 for full ionization without compensation; with donors N_D and
        acceptors N_A it is (N_D + N_A) / (N_D - N_A).
    charge : float
        Charge number of the impurity. Positive attracts the carriers, as dopants do. In a ``TwoBandModel`` it is positive for
        impurities that attract the majority carriers; the same impurities then repel the minority carriers.
    empirical_factor : float
        Multiplies the rate. It is 1 by default and has no microscopic meaning: use it only as a fitted, clearly
        labelled parameter for a given sample, for example for defects that the model does not contain.
    """

    name = "ionized impurities"

    def __init__(self, screening="rpa", method="phase-shifts", ionized_ratio=1.0, charge=1.0, empirical_factor=1.0):
        if screening not in ("rpa", "thomas-fermi"):
            raise ValueError("screening must be 'rpa' or 'thomas-fermi'")
        if method not in ("phase-shifts", "born"):
            raise ValueError("method must be 'phase-shifts' or 'born'")
        self.screening, self.method, self.charge = screening, method, float(charge)
        self.ionized_ratio, self.empirical_factor = ionized_ratio, empirical_factor

    def _solve(self, state):
        charge, opposite = self.charge, None
        if state.opposite is not None:
            opposite = (state.opposite.material, state.opposite.density)
            if (state.net_doping > 0) != (state.material.carrier == "n"):
                charge = -charge
        return _cross_section(state.material, state.temperature, state.density, self.screening, self.method, charge, opposite)

    def friedel_sum(self, state):
        """Charge screened by the carriers according to the phase shifts. Near 1 for a consistent potential."""
        return self._solve(state)[2]

    def cross_section(self, state):
        """Momentum-transfer cross-section on ``state.energy``, m^2."""
        energies, sigma, _ = self._solve(state)
        x = np.log(np.clip(state.energy, energies[0], energies[-1]))        # constant below the first energy
        return np.exp(PchipInterpolator(np.log(energies), np.log(sigma))(x))

    def rate(self, state):
        dopants = state.density if state.net_doping is None else abs(state.net_doping)
        number = self.ionized_ratio * dopants * self.empirical_factor
        return number * state.band.scattering_velocity(state.energy) * self.cross_section(state)


# ------------------------------------------------------------------ closed forms, used as limits and for quick estimates
def brooks_herring_rate(band, energy, impurity_density, length, dielectric_constant, charge=1.0):
    """Brooks-Herring rate, 1/s: Born approximation with screening length ``length`` (m)."""
    k, v, m = band.wavevector(energy), band.scattering_velocity(energy), band.scattering_mass(energy)
    b = (2 * k * length) ** 2
    c = 2 * m * charge * Q ** 2 / (4 * np.pi * EPS_0 * dielectric_constant * HBAR_J ** 2)
    return impurity_density * v * np.pi * c ** 2 / (2 * k ** 4) * (np.log1p(b) - b / (1 + b))


def strongly_screened_rate(band, energy, impurity_density, length, dielectric_constant, charge=1.0):
    r"""Limit k L << 1 of Brooks-Herring, 1/s.

    .. math:: \frac1\tau = \frac{2\pi}{\hbar} N_i \left(\frac{Z e^2 L^2}{\varepsilon_r\varepsilon_0}\right)^2 N_1(E)
    """
    u = charge * Q * length ** 2 / (dielectric_constant * EPS_0)            # eV m^3
    return 2 * np.pi / HBAR * impurity_density * u ** 2 * band.dos_per_valley(energy)


def conwell_weisskopf_rate(band, energy, impurity_density, dielectric_constant, charge=1.0):
    """Conwell-Weisskopf rate, 1/s: bare Coulomb potential cut off at half the mean impurity distance."""
    k, v, m = band.wavevector(energy), band.scattering_velocity(energy), band.scattering_mass(energy)
    c = 2 * m * charge * Q ** 2 / (4 * np.pi * EPS_0 * dielectric_constant * HBAR_J ** 2)
    b = impurity_density ** (-1 / 3) / 2
    return impurity_density * v * np.pi * c ** 2 / (2 * k ** 4) * np.log1p((2 * b * k ** 2 / c) ** 2)
