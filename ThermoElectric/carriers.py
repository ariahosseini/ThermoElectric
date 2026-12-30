"""Fermi level, carrier density and the energy grid on which transport is integrated."""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from .bands import Band
from .constants import EPS_0, K_B, Q
from .fermi import fermi_dirac, fermi_window

GRID_POINTS = 2001
TAIL = 25.0            # thermal energies kept on either side of the Fermi level


def _grid(band, mu, temperature):
    """Energies on which -df/dE is not negligible, in even steps of sqrt(E) to resolve the band edge."""
    reach = TAIL * K_B * temperature
    top = min(max(mu, 0) + reach, getattr(band, "energy_max", np.inf))
    root = np.linspace(np.sqrt(max(mu - reach, 0)), np.sqrt(top), GRID_POINTS)
    return root, root ** 2


_SIMPSON = np.ones(GRID_POINTS)                       # composite Simpson weights for an odd number of points
_SIMPSON[1:-1:2], _SIMPSON[2:-1:2] = 4, 2


def _integrate(y, root):
    """Integral over energy (last axis) of y sampled on the even grid ``root``, with E = root**2."""
    return (y * _SIMPSON * root).sum(axis=-1) * 2 * (root[1] - root[0]) / 3


def carrier_density(band, fermi_level, temperature):
    """Carrier density in 1/m^3 for a Fermi level in eV from the band edge (positive inside the band)."""
    root, e = _grid(band, fermi_level, temperature)
    # n = int D f dE = int N (-df/dE) dE, with N(E) the number of states below E
    states = band.valleys * band.wavevector(e) ** 3 / (3 * np.pi ** 2)
    full = states[-1] * fermi_dirac(e[-1], fermi_level, temperature)                 # matters where a table ends
    return float(_integrate(states * fermi_window(e, fermi_level, temperature), root) + full)


@lru_cache(maxsize=4096)
def fermi_level(band, density, temperature):
    """Fermi level in eV from the band edge that gives ``density`` (1/m^3) at ``temperature`` (K)."""
    if density <= 0 or temperature <= 0:
        raise ValueError("density and temperature must be positive")
    kt = K_B * temperature
    miss = lambda mu: np.log(carrier_density(band, mu, temperature) / density)
    low, high = -10 * kt, 10 * kt
    while miss(low) > 0:
        low -= 20 * kt
    limit = getattr(band, "energy_max", 50.0)
    while miss(high) < 0:
        high += 20 * kt
        if high > limit:
            raise ValueError("this density does not fit in the band; check its units (1/m^3)")
    return brentq(miss, low, high, xtol=1e-10)


@dataclass(frozen=True, eq=False)
class CarrierState:
    """Carriers at one temperature and density. This is what a scattering mechanism receives.

    Attributes
    ----------
    material : Material
    temperature : float
        K.
    density : float
        Carrier density, 1/m^3.
    fermi_level : float
        eV from the band edge.
    energy : array
        Energies in eV from the band edge, over the range that takes part in transport.
    window : array
        -df/dE on the grid, 1/eV.
    opposite : CarrierState or None
        Carriers of the other band, if a :class:`~ThermoElectric.TwoBandModel` made this state.
    net_doping : float or None
        Donors minus acceptors, 1/m^3, in that case. Without it, there is one dopant per carrier.
    """

    material: object
    temperature: float
    density: float
    fermi_level: float
    energy: np.ndarray
    root: np.ndarray
    window: np.ndarray
    opposite: object = None
    net_doping: float | None = None

    @property
    def band(self) -> Band:
        return self.material.band

    @property
    def dos(self):
        return self.band.dos(self.energy)

    @property
    def velocity(self):
        return self.band.velocity(self.energy)

    def integrate(self, y):
        """Integrate values given on the energy grid over energy (eV)."""
        return _integrate(y, self.root)


def carrier_state(material, temperature, density):
    """Solve for the Fermi level and build the energy grid."""
    temperature, density = float(temperature), float(density)
    mu = fermi_level(material.band, density, temperature)
    root, e = _grid(material.band, mu, temperature)
    return CarrierState(material, temperature, density, mu, e, root, fermi_window(e, mu, temperature))


def screening_length(band, dielectric_constant, density, temperature):
    r"""Static screening length in m, from the density of states of all valleys.

    .. math:: L^{-2} = \frac{e^2}{\varepsilon_r\varepsilon_0}\int D(E)\left(-\frac{\partial f}{\partial E}\right)dE

    It equals the Debye length at low density and the Thomas-Fermi length at high density.
    """
    mu = fermi_level(band, float(density), float(temperature))
    root, e = _grid(band, mu, temperature)
    dn_dmu = _integrate(band.dos(e) * fermi_window(e, mu, temperature), root)      # 1/(eV m^3)
    return float((Q * dn_dmu / (dielectric_constant * EPS_0)) ** -0.5)


def debye_length(dielectric_constant, density, temperature):
    """Non-degenerate limit of the screening length, m."""
    return np.sqrt(dielectric_constant * EPS_0 * K_B * temperature / (Q * density))


def total_density(net_doping, intrinsic):
    """Majority-carrier density for a net doping and an intrinsic density (charge neutrality), same units."""
    half = np.asarray(net_doping) / 2
    return half + np.sqrt(half ** 2 + np.asarray(intrinsic) ** 2)
