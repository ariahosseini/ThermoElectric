"""Linear Boltzmann transport in the relaxation-time approximation."""
from dataclasses import dataclass, fields

import numpy as np

from .carriers import carrier_state
from .constants import Q
from .scattering.base import Mechanism


@dataclass(frozen=True)
class TransportResult:
    """Transport coefficients. Every field is an array with the shape of the (broadcast) input.

    Attributes
    ----------
    temperature : K
    density : carrier density, 1/m^3
    fermi_level : eV from the band edge
    conductivity : S/m
    seebeck : V/K, negative for electrons
    thermal_conductivity : electronic part only, at zero current, W/(m K)
    mean_energy : average carrier energy weighted by its share of the current, eV
    """

    temperature: np.ndarray
    density: np.ndarray
    fermi_level: np.ndarray
    conductivity: np.ndarray
    seebeck: np.ndarray
    thermal_conductivity: np.ndarray
    mean_energy: np.ndarray

    @property
    def power_factor(self):
        """sigma S^2, W/(m K^2)."""
        return self.conductivity * self.seebeck ** 2

    @property
    def mobility(self):
        """Drift mobility, m^2/(V s)."""
        return self.conductivity / (Q * self.density)

    @property
    def lorenz(self):
        """Lorenz number kappa_e / (sigma T), V^2/K^2."""
        return self.thermal_conductivity / (self.conductivity * self.temperature)

    def zt(self, lattice_thermal_conductivity):
        """Figure of merit for a given lattice thermal conductivity in W/(m K)."""
        return self.power_factor * self.temperature / (self.thermal_conductivity + lattice_thermal_conductivity)

    def scaled(self, electrical, thermal=None):
        """Apply effective-medium factors to the conductivity and the electronic thermal conductivity."""
        values = {f.name: getattr(self, f.name) for f in fields(self)}
        values["conductivity"] = self.conductivity * electrical
        values["thermal_conductivity"] = self.thermal_conductivity * (electrical if thermal is None else thermal)
        return TransportResult(**values)

    def save(self, path):
        """Write a CSV table with units in the header."""
        columns = [("T_K", self.temperature), ("n_m^-3", self.density), ("EF_eV", self.fermi_level),
                   ("sigma_S/m", self.conductivity), ("S_V/K", self.seebeck), ("PF_W/m/K^2", self.power_factor),
                   ("kappa_e_W/m/K", self.thermal_conductivity), ("L_V^2/K^2", self.lorenz),
                   ("mobility_m^2/V/s", self.mobility)]
        np.savetxt(path, np.column_stack([np.ravel(c) for _, c in columns]), delimiter=",",
                   header=",".join(name for name, _ in columns), comments="", fmt="%.8g")


def coefficients(energy, kernel, fermi_level, temperature, sign=-1, integrate=None):
    """Conductivity (S/m), Seebeck coefficient (V/K), electronic thermal conductivity (W/m/K) and mean energy (eV).

    ``kernel`` is D v^2 tau / 3 times -df/dE on ``energy``. Use this directly with a transport distribution from
    another code. ``sign`` is -1 for electrons and +1 for holes.
    """
    if integrate is None:
        integrate = lambda y: np.trapezoid(y, energy)
    m0 = integrate(kernel)
    m1 = integrate(kernel * energy) / m0
    variance = integrate(kernel * (energy - m1) ** 2) / m0
    sigma = Q * m0
    return sigma, sign * (m1 - fermi_level) / temperature, sigma * variance / temperature, m1


class TransportModel:
    """A material plus the scattering mechanisms that act in it.

    >>> import ThermoElectric as te
    >>> model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()])
    >>> result = model.solve(temperature=300, density=1e26)
    >>> round(float(result.seebeck * 1e6))
    -139
    """

    def __init__(self, material, scattering):
        self.material = material
        self.scattering = [scattering] if isinstance(scattering, Mechanism) else list(scattering)
        if not self.scattering:
            raise ValueError("give at least one scattering mechanism")

    def with_(self, *extra):
        """New model with extra mechanisms added."""
        return TransportModel(self.material, self.scattering + list(extra))

    def state(self, temperature, density):
        """Carrier state (Fermi level, energy grid) at one temperature (K) and density (1/m^3)."""
        return carrier_state(self.material, temperature, density)

    def rates(self, state):
        """Rate of every mechanism on ``state.energy``, 1/s, as a dictionary."""
        out = {}
        for m in self.scattering:
            name, i = m.name, 2
            while name in out:
                name, i = f"{m.name} {i}", i + 1
            out[name] = m.rate(state)
        return out

    def lifetime(self, state):
        """Total momentum-relaxation time (Matthiessen's rule at each energy), s."""
        total = sum(self.rates(state).values())
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(total > 0, 1 / total, 0.0)

    def kernel(self, state):
        """D v^2 tau / 3 * (-df/dE): how much each energy contributes to the conductivity, up to the charge."""
        return state.dos * state.velocity ** 2 / 3 * self.lifetime(state) * state.window

    def solve(self, temperature, density):
        """Transport coefficients for scalars or arrays of temperature (K) and carrier density (1/m^3).

        Arrays are broadcast: equal shapes are paired; use ``T[:, None], n`` for a full map.
        """
        t, n = np.broadcast_arrays(np.asarray(temperature, float), np.asarray(density, float))
        out = np.empty((5, t.size))
        sign = -1 if self.material.carrier == "n" else 1
        for i, (ti, ni) in enumerate(zip(t.ravel(), n.ravel())):
            s = self.state(ti, ni)
            out[:, i] = (s.fermi_level, *coefficients(s.energy, self.kernel(s), s.fermi_level, ti, sign, s.integrate))
        mu, sigma, seebeck, kappa, mean = (row.reshape(t.shape) for row in out)
        return TransportResult(t.copy(), n.copy(), mu, sigma, seebeck, kappa, mean)


def bulk_silicon_model(**impurity_options):
    """n-type silicon with acoustic and intervalley phonons and ionized impurities: a ready starting point."""
    from .materials import silicon
    from .scattering import AcousticPhonons, IntervalleyPhonons, IonizedImpurities
    return TransportModel(silicon(), [AcousticPhonons(), IntervalleyPhonons(), IonizedImpurities(**impurity_options)])


def combine_bands(*results):
    """Total coefficients of bands that conduct in parallel, including the bipolar thermal conductivity.

    Pass one :class:`TransportResult` per band, all for the same temperatures.
    """
    t = results[0].temperature
    sigma = sum(r.conductivity for r in results)
    seebeck = sum(r.conductivity * r.seebeck for r in results) / sigma
    bipolar = t * (sum(r.conductivity * r.seebeck ** 2 for r in results) - sigma * seebeck ** 2)
    kappa = sum(r.thermal_conductivity for r in results) + bipolar
    return {"temperature": t, "conductivity": sigma, "seebeck": seebeck, "power_factor": sigma * seebeck ** 2,
            "thermal_conductivity": kappa, "bipolar_thermal_conductivity": bipolar}
