r"""A thermoelectric generator: one leg, or a pair of an n-type and a p-type leg, between a hot and a cold side.

Along a leg, the electric current density :math:`j` and the heat flux :math:`q` follow from the temperature and the voltage,

.. math:: q = -\kappa\frac{dT}{dx} + TSj, \qquad
          \frac{dq}{dx} = \rho j^2 + Sj\frac{dT}{dx}.

The second line keeps the energy: heat that is missing at the cold end has become electric power. Together they contain the Joule,
Peltier and Thomson heat, with all properties taken at the local temperature. The equations are solved by collocation on a mesh
that refines itself (``scipy.integrate.solve_bvp``).
"""
from dataclasses import dataclass, replace
from functools import partial

import numpy as np
from scipy.integrate import solve_bvp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize, minimize_scalar


def constant_property_efficiency(zt, hot, cold):
    """Best efficiency of a leg whose properties do not depend on temperature (Ioffe's formula).

    ``zt`` is the figure of merit at the mean temperature (hot + cold) / 2, without contact resistances.

    >>> round(float(constant_property_efficiency(zt=1.0, hot=800, cold=300)), 4)
    0.1447
    """
    root = np.sqrt(1 + np.asarray(zt, float))
    return (1 - cold / hot) * (root - 1) / (root + cold / hot)


def device_zt(efficiency, hot, cold):
    """Figure of merit of a whole device: the constant ZT that would give this best efficiency.

    The inverse of :func:`constant_property_efficiency`, as proposed by Snyder & Snyder, Energy Environ. Sci. 10, 2280 (2017).
    """
    efficiency = np.asarray(efficiency, float)
    return ((hot - cold * (1 - efficiency)) / (hot * (1 - efficiency) - cold)) ** 2 - 1


def _look_up(table, low, high, temperature):
    """Value of a table, held at its ends outside."""
    return table(np.clip(temperature, low, high))


@dataclass(frozen=True)
class DeviceResult:
    """Output of a generator. Arrays have the shape of the current.

    Attributes
    ----------
    hot, cold : temperatures of the two sides, K
    current : A, positive in the direction that the device drives by itself
    voltage : at the terminals, V
    heat_in : heat taken from the hot side, W
    heat_out : heat given to the cold side, W
    """

    hot: float
    cold: float
    current: np.ndarray
    voltage: np.ndarray
    heat_in: np.ndarray
    heat_out: np.ndarray

    @property
    def power(self):
        """Electric power delivered to the load, W."""
        return self.current * self.voltage

    @property
    def efficiency(self):
        """Electric power over the heat taken from the hot side."""
        return self.power / self.heat_in

    @property
    def load_resistance(self):
        """Resistance of the load that draws this current, Ohm."""
        with np.errstate(divide="ignore"):
            return self.voltage / self.current


class _Generator:
    """What a leg and a couple share. They define ``_legs``; the same current runs through all of them."""

    def _flows(self, hot, cold, current, check=False):
        """Voltage (V), heat taken in and heat given off (W)."""
        return np.sum([leg._terminals(hot, cold, current / leg.area, check) * (1, leg.area, leg.area)
                       for leg in self._legs], axis=0)

    def solve(self, hot, cold, current=0.0):
        """Voltage and heat for one current or an array of currents (A) between two temperatures (K).

        A current of zero gives the voltage of the open circuit.
        """
        current = np.asarray(current, float)
        flows = np.array([self._flows(hot, cold, i, check=True) for i in current.ravel()]).reshape(*current.shape, 3)
        return DeviceResult(float(hot), float(cold), current, *np.moveaxis(flows, -1, 0))

    def max_power(self, hot, cold):
        """Result at the current that gives the most power."""
        return self._best(hot, cold, lambda i, v, q: i * v)

    def max_efficiency(self, hot, cold):
        """Result at the current that gives the best efficiency."""
        return self._best(hot, cold, lambda i, v, q: i * v / q)

    def _best(self, hot, cold, value):
        voltage = self._flows(hot, cold, 0.0, check=True)[0]
        matched = voltage / (2 * sum(leg._resistance(hot, cold) for leg in self._legs))
        found = minimize_scalar(lambda x: -value(x, *self._flows(hot, cold, x * matched)[:2]), bracket=(0.0, 1.0), tol=1e-5)
        return self.solve(hot, cold, found.x * matched)


@dataclass(frozen=True)
class Leg(_Generator):
    """One leg of a thermoelectric generator, with heat and current along its length.

    Parameters
    ----------
    length : float
        m.
    conductivity, seebeck, thermal_conductivity : float, array or callable
        S/m, V/K and W/(m K). An array holds the values at ``temperature``, and a callable takes the temperature in K. The thermal
        conductivity is the total one, of carriers and lattice, at zero current.
    temperature : array, optional
        Increasing temperatures in K for the arrays. The leg must stay inside this range.
    area : float
        Cross-section, m^2.
    electrical_contact : float or (float, float)
        Contact resistance of the hot and the cold end, Ohm m^2. Its Joule heat appears at the junction.
    thermal_contact : float or (float, float)
        Thermal resistance between each side and the junction, m^2 K/W: solder, electrode and ceramic plate.

    Notes
    -----
    Heat flows along the leg only. Losses through the sides and through the gap between the legs are not included.

    >>> leg = Leg(length=5e-3, conductivity=1e5, seebeck=-2e-4, thermal_conductivity=2.0)
    >>> round(float(leg.max_efficiency(hot=800, cold=300).efficiency), 4)
    0.1539
    """

    length: float
    conductivity: object
    seebeck: object
    thermal_conductivity: object
    temperature: object = None
    area: float = 1e-6
    electrical_contact: object = 0.0
    thermal_contact: object = 0.0

    def __post_init__(self):
        if self.length <= 0 or self.area <= 0:
            raise ValueError("length and area must be positive")
        if np.any(np.less(self.electrical_contact, 0)) or np.any(np.less(self.thermal_contact, 0)):
            raise ValueError("contact resistances cannot be negative")
        if self.temperature is not None:
            object.__setattr__(self, "temperature", np.asarray(self.temperature, float))
            if self.temperature.ndim != 1 or self.temperature.size < 2 or np.any(np.diff(self.temperature) <= 0):
                raise ValueError("temperature must be a list of at least two increasing values")
        object.__setattr__(self, "_properties", tuple(
            self._function(name) for name in ("conductivity", "seebeck", "thermal_conductivity")))

    @classmethod
    def from_result(cls, result, lattice, length, **options):
        """Leg of a calculated material.

        Parameters
        ----------
        result : TransportResult or TwoBandResult
            From ``solve`` with an array of increasing temperatures.
        lattice : float or array
            Lattice thermal conductivity at these temperatures, W/(m K). It is added to the part of the carriers.
        length : float
            m.
        options
            ``area``, ``electrical_contact`` and ``thermal_contact``.
        """
        return cls(length, result.conductivity, result.seebeck, result.thermal_conductivity + np.asarray(lattice, float),
                   result.temperature, **options)

    def with_(self, **changes):
        """Copy of this leg with some fields replaced."""
        return replace(self, **changes)

    @property
    def _legs(self):
        return (self,)

    def _function(self, name):
        value = getattr(self, name)
        if callable(value):
            return value
        value = np.asarray(value, float)
        if value.ndim == 0:
            return partial(np.full_like, fill_value=float(value), dtype=float)
        if self.temperature is None or value.shape != self.temperature.shape:
            raise ValueError(f"{name}: give one value for each entry of temperature")
        return partial(_look_up, PchipInterpolator(self.temperature, value), self.temperature[0], self.temperature[-1])

    def _in_range(self, *temperatures):
        if self.temperature is None:
            return
        low, high = self.temperature[0], self.temperature[-1]
        if min(temperatures) < low - 1e-3 or max(temperatures) > high + 1e-3:
            raise ValueError(f"the leg reaches {min(temperatures):.0f} to {max(temperatures):.0f} K, but its properties are "
                             f"given from {low:.0f} to {high:.0f} K")

    def _resistance(self, hot, cold):
        """Electrical resistance with contacts for an even slope of the temperature, Ohm."""
        t = np.linspace(cold, hot, 101)
        bulk = np.trapezoid(1 / self._properties[0](t), t) / (hot - cold) * self.length
        return (bulk + np.sum(np.broadcast_to(self.electrical_contact, 2))) / self.area

    def _sign(self, hot, cold):
        """+1 if the leg drives the current from the hot to the cold side (p-type), -1 if the other way round."""
        t = np.linspace(cold, hot, 101)
        return 1 if np.trapezoid(self._properties[1](t), t) >= 0 else -1

    def _solution(self, hot, cold, density):
        """Solve for a current density (A/m^2) counted from the hot to the cold end.

        The unknowns are the temperature, the heat flux times the length, and the voltage, on a scale where all are near 1.
        """
        if not hot > cold > 0:
            raise ValueError("the hot side must be warmer than the cold side, in K")
        self._in_range(hot, cold)
        sigma, seebeck, kappa = self._properties
        mean = np.array([(hot + cold) / 2])
        scale = np.array([hot, kappa(mean)[0] * (hot - cold), max(abs(seebeck(mean)[0]), 1e-5) * hot])
        electrical, thermal = (np.broadcast_to(r, 2) for r in (self.electrical_contact, self.thermal_contact))
        flow = density * self.length

        def slope(x, y):
            t = y[0] * scale[0]
            rho, s = 1 / sigma(t), seebeck(t)
            dt = (t * s * flow - y[1] * scale[1]) / kappa(t)
            return np.array([dt, rho * flow ** 2 + s * flow * dt, -s * dt - rho * flow]) / scale[:, None]

        def ends(a, b):
            into = a[1] * scale[1] / self.length - electrical[0] * density ** 2
            out = b[1] * scale[1] / self.length + electrical[1] * density ** 2
            return np.array([a[0] - (hot - thermal[0] * into) / hot, b[0] - (cold + thermal[1] * out) / hot, a[2]])

        x = np.linspace(0, 1, 21)
        guess = np.array([1 - x * (1 - cold / hot), np.ones_like(x), x * 0.1])
        found = solve_bvp(slope, ends, x, guess, tol=1e-6, max_nodes=20000)
        if not found.success:
            raise RuntimeError(f"no steady temperature was found for {density:.3g} A/m^2: {found.message}")
        return found, scale

    def _terminals(self, hot, cold, density, check=False):
        """Voltage (V), heat flux in and heat flux out (W/m^2) for a current density that counts as in ``DeviceResult``."""
        sign = self._sign(hot, cold)
        found, scale = self._solution(hot, cold, sign * density)
        if check:
            self._in_range(*found.y[0] * scale[0])
        electrical = np.broadcast_to(self.electrical_contact, 2)
        into, out = found.y[1, [0, -1]] * scale[1] / self.length + (-electrical[0] * density ** 2, electrical[1] * density ** 2)
        return np.array([sign * found.y[2, -1] * scale[2] - electrical.sum() * density, into, out])

    def profile(self, hot, cold, current=0.0, points=101):
        """Position (m, from the hot end), temperature (K) and heat flux (W/m^2) along the leg."""
        found, scale = self._solution(hot, cold, self._sign(hot, cold) * current / self.area)
        x = np.linspace(0, 1, points)
        t, q, _ = found.sol(x) * scale[:, None]
        self._in_range(*t)
        return x * self.length, t, q / self.length

    def zt(self, temperature):
        """Figure of merit of the material at a temperature in K."""
        t = np.asarray(temperature, float)
        sigma, seebeck, kappa = (f(t) for f in self._properties)
        return sigma * seebeck ** 2 * t / kappa

    def efficiency_limit(self, hot, cold):
        r"""Best efficiency if the current density could be chosen anew at each temperature, without contact resistances.

        With :math:`M=\sqrt{1+ZT}` it is :math:`1-\exp\left(-\int\frac{M-1}{M+1}\frac{dT}{T}\right)`, see Snyder & Ursell, Phys.
        Rev. Lett. 91, 148301 (2003). No uniform leg of this material exceeds it.
        """
        self._in_range(hot, cold)
        t = np.geomspace(cold, hot, 2001)
        root = np.sqrt(1 + self.zt(t))
        loss = np.trapezoid((root - 1) / (root + 1), np.log(t))
        return 1 - np.exp(-loss)


@dataclass(frozen=True)
class Couple(_Generator):
    """An n-type and a p-type leg side by side: the heat flows through both together, the current through one after the other.

    >>> n = Leg(length=5e-3, conductivity=1e5, seebeck=-2e-4, thermal_conductivity=2.0)
    >>> couple = Couple(n, n.with_(seebeck=2e-4))
    >>> round(float(couple.solve(hot=800, cold=300).voltage), 3)
    0.2
    """

    first: Leg
    second: Leg

    @property
    def _legs(self):
        return self.first, self.second

    def _flows(self, hot, cold, current, check=False):
        if self.first._sign(hot, cold) == self.second._sign(hot, cold):
            raise ValueError("a couple needs one n-type and one p-type leg")
        return super()._flows(hot, cold, current, check)

    def with_best_areas(self, hot, cold):
        """Share the same total area between the legs so that the best efficiency is highest."""
        def ratio(logs):                                       # areas for a current of 1 A are 1 / current density
            areas = np.exp(-logs)
            voltage, heat, _ = np.sum([leg._terminals(hot, cold, 1 / a) * (1, a, a) for leg, a in zip(self._legs, areas)], axis=0)
            return -voltage / heat
        start = np.log([leg.max_efficiency(hot, cold).current / leg.area for leg in self._legs])
        areas = np.exp(-minimize(ratio, start, method="Nelder-Mead",
                                 options={"xatol": 1e-4, "fatol": 1e-9, "initial_simplex": start + 0.1 * np.eye(3, 2)}).x)
        areas *= (self.first.area + self.second.area) / areas.sum()
        return Couple(*(leg.with_(area=float(a)) for leg, a in zip(self._legs, areas)))
