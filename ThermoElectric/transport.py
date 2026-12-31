"""Linear Boltzmann transport: with a relaxation time, or solved over all energies if a mechanism needs it."""
from dataclasses import dataclass, fields

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from .carriers import carrier_state
from .constants import Q
from .scattering.base import Mechanism
from .scattering.ellipsoid import cubic_average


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
        """Total momentum-relaxation time (Matthiessen's rule at each energy), s.

        With polar optical phonons, carriers bring momentum from other energies. The Boltzmann equation is then solved for all
        energies together, and this is the time that gives the resulting current.
        """
        return self._respond(state, self._systems(state))[0]

    def _systems(self, state):
        """Boltzmann equations to solve: share in the conductivity, rate and transfers of each.

        There is one, or two for the current along and across the axis of an ellipsoidal valley if a mechanism tells them apart.
        """
        split = [(m, m.axes(state)) for m in self.scattering]
        if all(axes is None for _, axes in split):
            return [(1.0, sum(self.rates(state).values()), [t for m in self.scattering for t in m.transfers(state)])]
        axes = [axes or [(m.rate(state), m.transfers(state))] * 2 for m, axes in split]
        along = cubic_average(state.band, 1.0, 0.0)
        return [(share, sum(a[i][0] for a in axes), [t for a in axes for t in a[i][1]])
                for i, share in enumerate((along, 1 - along))]

    def _respond(self, state, systems, *forces):
        """Drift per unit of force, divided by the velocity, s: for an electric field, then for other ``forces`` on the grid."""
        parts = [(share, self._drift(state, total, transfers, *forces)) for share, total, transfers in systems]
        return [sum(share * times[i] for share, times in parts) for i in range(1 + len(forces))]

    @staticmethod
    def _drift(state, total, transfers, *forces):
        """Solve rate(E) x(E) - sum_i along_i(E) x(E + shift_i) = v(E) force(E), with x the mean free path; return x / v."""
        if not transfers:
            with np.errstate(divide="ignore", invalid="ignore"):
                time = np.where(total > 0, 1 / total, 0.0)
            return [time, *(time * f for f in forces)]
        e, v = state.energy, state.velocity
        n, here = e.size, np.arange(e.size)
        rows, columns, values = [here], [here], [total]
        for shift, along in transfers:
            along = np.where(e + shift <= e[-1], along, 0.0)         # above the grid, carriers fall back at once by emission
            there = np.clip(e + shift, e[0], e[-1])
            i = np.clip(np.searchsorted(e, there) - 1, 0, n - 2)
            part = (there - e[i]) / (e[i + 1] - e[i])
            rows += [here, here]
            columns += [i, i + 1]
            values += [-along * (1 - part), -along * part]
        matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns)))).tocsc()
        path = spsolve(matrix, np.column_stack([v, *(v * f for f in forces)]))
        with np.errstate(divide="ignore", invalid="ignore"):
            time = np.where(v > 0, np.reshape(path, (n, -1)).T / v, 0.0)
        return list(time)

    def coefficients(self, state):
        """Conductivity, Seebeck coefficient, electronic thermal conductivity and mean energy of one carrier state, SI units."""
        sign = -1 if self.material.carrier == "n" else 1
        systems, excess = self._systems(state), state.energy - state.fermi_level
        base = state.dos * state.velocity ** 2 / 3 * state.window
        if not any(transfers for _, _, transfers in systems):
            return coefficients(state.energy, base * self._respond(state, systems)[0], state.fermi_level, state.temperature, sign,
                                state.integrate)
        field, heat = self._respond(state, systems, excess)
        sigma, seebeck, _, mean = coefficients(state.energy, base * field, state.fermi_level, state.temperature, sign,
                                               state.integrate)
        # the current that a temperature gradient drives differs from the elastic one, so it is solved for separately
        kappa = Q * state.integrate(base * heat * excess) / state.temperature - sigma * seebeck ** 2 * state.temperature
        return sigma, seebeck, kappa, mean

    def kernel(self, state):
        """D v^2 tau / 3 * (-df/dE): how much each energy contributes to the conductivity, up to the charge."""
        return state.dos * state.velocity ** 2 / 3 * self.lifetime(state) * state.window

    def solve(self, temperature, density):
        """Transport coefficients for scalars or arrays of temperature (K) and carrier density (1/m^3).

        Arrays are broadcast: equal shapes are paired; use ``T[:, None], n`` for a full map.
        """
        t, n = np.broadcast_arrays(np.asarray(temperature, float), np.asarray(density, float))
        out = np.empty((5, t.size))
        for i, (ti, ni) in enumerate(zip(t.ravel(), n.ravel())):
            s = self.state(ti, ni)
            out[:, i] = (s.fermi_level, *self.coefficients(s))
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
