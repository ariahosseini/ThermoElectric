"""How well does ``PolarOpticalPhonons`` screen? A check against electrons that follow the moving lattice.

``PolarOpticalPhonons`` screens the field of the phonons as if the electrons had time to rearrange, and lets the phonons soften.
Here the electrons get the time they really have. The dielectric function of the moving lattice, with a damped transverse phonon,
and that of the electrons (random-phase approximation at the temperature T) are added at each momentum transfer q and frequency w:

    eps(q, w) = eps_lattice(w) + eps_electrons(q, w),      scattering ~ Im(-1 / eps) / q^2

Part of these losses goes to the lattice, the share Im(eps_lattice) / Im(eps), and part to other electrons (Hauber & Fahy,
Phys. Rev. B 95, 045210 (2017)). Collisions between electrons keep the total momentum, so in a parabolic band they leave the
current as it is. Counting them as if all of it were lost gives a lower bound for the mobility.

The bands are parabolic spheres with the parameters of PbTe, so these are not mobilities of real PbTe.

    python examples/polar_screening.py                       # about 10 seconds
"""
import numpy as np
from scipy.optimize import brentq

import ThermoElectric as te
from ThermoElectric.constants import EPS_0, HBAR_J, K_B, M_E, Q

T, VALLEYS = 300.0, 4
KT = K_B * T * Q                                                              # J; energies below are in J
EPS_HIGH, EPS_STATIC = 34.85, 356.8                                           # PbTe, Cao et al., arXiv:1809.03799
LONGITUDINAL = 0.01323 * Q / HBAR_J                                           # rad/s
TRANSVERSE = LONGITUDINAL * np.sqrt(EPS_HIGH / EPS_STATIC)
DAMPING = 0.65 * TRANSVERSE                                                   # Hauber & Fahy


def electrons(density, mass):
    """Fermi level, wave numbers and occupation."""
    k = np.linspace(1e6, 3.2e9, 6001)
    energy = (HBAR_J * k) ** 2 / (2 * mass)

    def occupied(level):
        return 1 / (np.exp(np.clip((energy - level) / KT, -600, 600)) + 1)

    def excess(x):
        return np.trapezoid(occupied(x * KT) * k ** 2, k) * VALLEYS / np.pi ** 2 / density - 1

    level = KT * brentq(excess, -30, 60)
    return level, k, occupied(level)


def response(q, w, mass, level, k, occupied):
    """Dielectric function of the electrons at one q and all frequencies w (Lindhard, at finite temperature)."""
    def filled(kmin):
        return KT * np.logaddexp(0, (level - (HBAR_J * kmin) ** 2 / (2 * mass)) / KT)

    turn = mass * w / (HBAR_J * q)
    imag = mass ** 2 / (2 * np.pi * HBAR_J ** 4 * q) * (filled(np.abs(turn - q / 2)) - filled(np.abs(turn + q / 2)))
    k, occupied = k[::4], occupied[::4]
    real = 0
    for sign in (1, -1):
        z = (sign * turn + q / 2 + 1e-4 * q)[:, None]
        real = real + np.trapezoid(occupied * k * np.log(np.abs((z + k) / (z - k))), k, axis=1)
    real = mass / (2 * np.pi ** 2 * HBAR_J ** 2 * q) * real
    return VALLEYS * (real + 1j * imag) * Q ** 2 / (EPS_0 * q ** 2)


def mobility(density, mass_ratio, lost_to_electrons=False, points=140):
    """Mobility in cm^2/Vs with electrons that follow the moving lattice, from the Boltzmann equation over all energies."""
    mass = mass_ratio * M_E
    level, k, occupied = electrons(density, mass)
    e = np.linspace(np.sqrt(1e-5 * Q), np.sqrt(max(level, 0) + 14 * KT), points) ** 2
    ke, here = np.sqrt(2 * mass * e) / HBAR_J, np.arange(points)
    w = 2 * np.pi * 1e12 * np.linspace(0.01, 7, 350)
    q = np.geomspace(2e6, 2.02 * ke[-1], 70)
    lattice = EPS_HIGH + (EPS_STATIC - EPS_HIGH) * TRANSVERSE ** 2 / (TRANSVERSE ** 2 - w ** 2 - 1j * w * DAMPING)
    total = lattice + np.array([response(x, w, mass, level, k, occupied) for x in q])
    losses = (total if lost_to_electrons else lattice).imag / np.abs(total) ** 2

    def fermi(x):
        return 1 / (np.exp(np.clip((x - level) / KT, -600, 600)) + 1)

    node, weight = np.polynomial.legendre.leggauss(24)
    matrix = np.zeros((points, points))
    for i, frequency in enumerate(w):
        quanta = 1 / np.expm1(HBAR_J * frequency / KT)
        for sign, number in ((1, quanta), (-1, quanta + 1)):                                  # absorption, emission
            final = e + sign * HBAR_J * frequency
            k2 = np.sqrt(2 * mass * np.maximum(final, 1e-9 * Q)) / HBAR_J
            low, high = np.log(np.maximum(np.abs(ke - k2), 1e5)), np.log(ke + k2)
            logq = (high + low)[:, None] / 2 + (high - low)[:, None] / 2 * node
            q2, product = np.exp(2 * logq), (2 * ke * k2)[:, None]
            x = np.clip(((ke ** 2 + k2 ** 2)[:, None] - q2) / product, -1, 1)
            coupling = Q ** 2 * HBAR_J / (np.pi * EPS_0 * q2) * np.interp(logq, np.log(q), losses[:, i]) * (w[1] - w[0])
            inner = coupling * weight * (high - low)[:, None] / 2 * q2 / product
            front = mass * k2 / (np.pi * HBAR_J ** 3) * number * (1 - fermi(final)) / (1 - fermi(e)) * (final > 0)
            matrix[here, here] += front * inner.sum(axis=1)
            back = np.where(final <= e[-1], front * (inner * x).sum(axis=1), 0)
            j = np.clip(np.searchsorted(e, final) - 1, 0, points - 2)
            part = np.clip((final - e[j]) / (e[j + 1] - e[j]), 0, 1)
            np.add.at(matrix, (here, j), -back * (1 - part))
            np.add.at(matrix, (here, j + 1), -back * part)
    velocity = HBAR_J * ke / mass
    path = np.linalg.solve(matrix, velocity)
    states = VALLEYS * mass * ke / (np.pi * HBAR_J) ** 2
    window = fermi(e) * (1 - fermi(e)) / KT
    return np.trapezoid(states * window * velocity * path, e) / 3 * Q / density * 1e4


def package(density, mass_ratio, screening=True):
    """The same with ``PolarOpticalPhonons``."""
    material = te.lead_telluride(T).with_(band=te.EllipsoidalBand(mass_ratio, mass_ratio, VALLEYS))
    model = te.TransportModel(material, [te.PolarOpticalPhonons(screening=screening)])
    return model.solve(T, density).mobility * 1e4


if __name__ == "__main__":
    print(f"polar phonon of {LONGITUDINAL * HBAR_J / Q:.5f} eV; mobility in cm^2/Vs")
    for n, m in ((1e24, 0.0912), (1e25, 0.0912), (1e26, 0.15)):
        print(f"{n * 1e-6:.0e} per cm^3: electrons that follow the lattice {mobility(n, m):.0f}, package {package(n, m):.0f}, "
              f"package without screening {package(n, m, False):.0f}, "
              f"all momentum given to electrons lost {mobility(n, m, True):.0f}")
