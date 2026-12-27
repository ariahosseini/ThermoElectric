"""Physical constants used across the package.

Convention: SI units everywhere, except energies, which are in electronvolts.
"""
from scipy import constants as _c

Q = _c.elementary_charge          #: elementary charge, C (also J per eV)
HBAR_J = _c.hbar                  #: reduced Planck constant, J s
HBAR = _c.hbar / Q                #: reduced Planck constant, eV s
K_B = _c.Boltzmann / Q            #: Boltzmann constant, eV/K
M_E = _c.electron_mass            #: electron rest mass, kg
EPS_0 = _c.epsilon_0              #: vacuum permittivity, F/m
LORENZ_DEGENERATE = _c.pi ** 2 / 3 * K_B ** 2      #: Sommerfeld value, V^2/K^2
LORENZ_NONDEGENERATE_ACOUSTIC = 2 * K_B ** 2       #: Boltzmann statistics with acoustic phonons, V^2/K^2
