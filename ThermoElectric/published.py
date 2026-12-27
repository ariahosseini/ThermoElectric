r"""The silicon model of S. A. Hosseini et al., arXiv:2110.13375 (2021), kept so that its curves can be reproduced.

It differs from the default model of this package in the parameterisation below, which works as a set. Use the
default model for new work, and do not mix pieces of the two.

========================  =============================================  ==========================================
Ingredient                2021 model (this module)                       Default model
========================  =============================================  ==========================================
Density of states         DFT (DOSCAR)                                   six ellipsoidal Kane valleys, or DFT
Velocity                  DFT, along Gamma-X                             average over all valleys and directions
Impurity screening        effective density of states of a 0.23 m_e      density of states of all six valleys,
                          band                                           wave-vector dependent
Impurity cross-section    strongly screened limit, Born approximation    exact phase shifts
Impurity prefactor        written with 4 pi eps                          SI form with eps (potential in q space)
Phonons                   acoustic (Ravich)                              acoustic and six intervalley branches
Grain boundaries          tabulated, included                            optional
Inclusions                tabulated lifetime for 5 % SiC                 exact solution for spheres and cylinders
========================  =============================================  ==========================================
"""
from functools import cache, lru_cache

import numpy as np
from scipy.interpolate import PchipInterpolator

from . import datasets
from .bands import TabulatedBand
from .constants import EPS_0, HBAR, HBAR_J, K_B, M_E, Q
from .fermi import fermi_integral
from .io import read_doscar, read_eigenval
from .materials import Material
from .scattering.base import CustomRate
from .scattering.phonons import ravich_factor
from .transport import TransportModel

ALPHA = 0.5              # 1/eV
EPS_R = 11.7
VALLEYS = 6
LATTICE = 5.401803661945516e-10
BULK_MODULUS = 98e9      # Pa; rho u^2 of the acoustic rate
D_A, D_V = 9.5, 2.94     # eV


def velocity_gamma_x(energy_max=1.0, points=400):
    """Slope of the lowest conduction band along Gamma-X in the DFT calculation: energies (eV) and speeds (m/s)."""
    k, bands = read_eigenval(datasets.silicon_dft()["eigenval"])
    cell = np.array([[1, 1, 0], [0, 1, 1], [1, 0, 1]]) * LATTICE / 2
    k = np.linalg.norm(2 * np.pi * k @ np.linalg.inv(cell).T, axis=1)[400:600]
    e = bands[400:600, 4]
    top, bottom = int(np.argmax(e)), int(np.argmin(e))
    k, e = k[top:bottom], e[top:bottom] - e[bottom]
    order = np.argsort(e)
    k, e = k[order], e[order]
    speed = np.abs(np.gradient(e, k)) / HBAR
    grid = np.linspace(0, np.sqrt(energy_max), points) ** 2
    return grid, np.interp(grid, np.concatenate([[0.0], e]), np.concatenate([[0.0], speed]))


@lru_cache(maxsize=1)
def band():
    """DFT density of states with the Gamma-X velocity, up to 1 eV."""
    files = datasets.silicon_dft()
    e, d = read_doscar(files["doscar"], files["volume"], band_edge=6.401)   # edge used in 2021
    grid, speed = velocity_gamma_x()
    return TabulatedBand(grid, np.interp(grid, e, d), speed, valleys=VALLEYS)


def screening_length(fermi_level, temperature):
    """Screening length of the 2021 model, m."""
    kt = K_B * temperature
    mass = 0.23 * M_E * (1 + 5 * ALPHA * kt)
    nc = 2 * (mass * kt * Q / (2 * np.pi * HBAR_J ** 2)) ** 1.5
    eta = fermi_level / kt
    bracket = fermi_integral(-0.5, eta) + 15 * ALPHA * kt / 4 * fermi_integral(0.5, eta)
    return (nc * Q / (EPS_R * EPS_0 * kt) * bracket) ** -0.5


def impurity_rate(state):
    """Strongly screened impurity rate of the 2021 model, 1/s."""
    u = Q * screening_length(state.fermi_level, state.temperature) ** 2 / (4 * np.pi * EPS_R * EPS_0)
    return np.pi / HBAR * state.density * u ** 2 * state.dos / VALLEYS


def phonon_rate(state):
    """Acoustic-phonon rate of the 2021 model, 1/s."""
    rate = np.pi / HBAR * D_A ** 2 * K_B * state.temperature / (BULK_MODULUS / Q) * state.dos / VALLEYS
    return rate * ravich_factor(state.energy, ALPHA, D_V / D_A)


@cache
def _table(name):
    e, tau = np.loadtxt(datasets.path("published_2021", name), delimiter=",", skiprows=3).T
    spline = PchipInterpolator(e, tau)
    return lambda energy: spline(np.clip(energy, e[0], e[-1]))


def grain_boundary_rate(state):
    """Grain-boundary rate of the 2021 model, 1/s."""
    return 1 / (_table("grain_lifetime.csv")(state.energy) * state.density / 1e25)


def inclusion_rate(state):
    """Rate of scattering by 5 % SiC inclusions in the 2021 model, 1/s."""
    return 1 / _table("inclusion_lifetime_5pct.csv")(state.energy)


def silicon_model(inclusions=False):
    """:class:`~ThermoElectric.TransportModel` with the 2021 parameterisation of phosphorus-doped silicon.

    ``inclusions=True`` adds the lifetime of 5 % SiC inclusions. For the published curves, also multiply the
    conductivity by the volume left to the matrix: ``result.scaled(0.95)``.
    """
    material = Material(name="Si (2021 model)", band=band(), dielectric_constant=EPS_R)
    rates = [CustomRate(impurity_rate, "ionized impurities"), CustomRate(phonon_rate, "acoustic phonons"),
             CustomRate(grain_boundary_rate, "grain boundaries")]
    if inclusions:
        rates.append(CustomRate(inclusion_rate, "SiC inclusions"))
    return TransportModel(material, rates)
