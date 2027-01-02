r"""Electrons and holes together.

At high temperature or in a narrow gap, both bands carry current. Electrons and holes pull the Seebeck coefficient in opposite
directions, and pairs of them carry their energy down the temperature gradient, the bipolar heat:

.. math:: S = \frac{\sigma_eS_e+\sigma_hS_h}{\sigma_e+\sigma_h},\qquad
          \kappa_\text{bi} = T\,\frac{\sigma_e\sigma_h}{\sigma_e+\sigma_h}\,(S_e-S_h)^2

Both effects need the minority carriers. An inclusion whose band edges form a barrier for them, and none for the majority,
takes them out of the current. ``TwoBandModel`` finds the Fermi level from charge neutrality,

.. math:: n(E_F) - p(-E_g-E_F) = N_D - N_A,

and solves the Boltzmann equation for each band with its own list of mechanisms.
"""
from dataclasses import dataclass, replace

import numpy as np
from scipy.optimize import brentq

from .carriers import carrier_density, carrier_state
from .constants import K_B, Q
from .scattering.inclusions import SphericalInclusions
from .transport import TransportModel, TransportResult


@dataclass(frozen=True)
class TwoBandResult:
    """Transport coefficients of both bands together. Every field is an array with the shape of the (broadcast) input.

    Attributes
    ----------
    electrons, holes : TransportResult
        Each band on its own. Their Fermi levels count from their own band edges into the band.
    net_doping : donors minus acceptors, 1/m^3
    gap : eV
    """

    electrons: TransportResult
    holes: TransportResult
    net_doping: np.ndarray
    gap: np.ndarray

    @property
    def temperature(self):
        """K."""
        return self.electrons.temperature

    @property
    def conductivity(self):
        """S/m."""
        return self.electrons.conductivity + self.holes.conductivity

    @property
    def seebeck(self):
        """V/K."""
        e, h = self.electrons, self.holes
        return (e.conductivity * e.seebeck + h.conductivity * h.seebeck) / self.conductivity

    @property
    def hall_coefficient(self):
        """Of both bands together in a weak magnetic field, m^3/C. Electrons count as negative and holes as positive."""
        e, h = self.electrons, self.holes
        both = e.hall_coefficient * e.conductivity ** 2 + h.hall_coefficient * h.conductivity ** 2
        return both / self.conductivity ** 2

    @property
    def hall_mobility(self):
        """Conductivity times the Hall coefficient, m^2/(V s)."""
        return self.conductivity * np.abs(self.hall_coefficient)

    @property
    def hall_density(self):
        """1 / (e R_H), 1/m^3. With both bands at work this is not the density of either."""
        with np.errstate(divide="ignore"):
            return 1 / (Q * np.abs(self.hall_coefficient))

    @property
    def power_factor(self):
        """sigma S^2, W/(m K^2)."""
        return self.conductivity * self.seebeck ** 2

    @property
    def bipolar_thermal_conductivity(self):
        """Heat carried by pairs of electrons and holes, W/(m K)."""
        e, h = self.electrons, self.holes
        return self.temperature * e.conductivity * h.conductivity / self.conductivity * (e.seebeck - h.seebeck) ** 2

    @property
    def thermal_conductivity(self):
        """Electrons, holes and pairs, at zero current, W/(m K). The lattice is not included."""
        return self.electrons.thermal_conductivity + self.holes.thermal_conductivity + self.bipolar_thermal_conductivity

    def zt(self, lattice_thermal_conductivity):
        """Figure of merit for a given lattice thermal conductivity in W/(m K)."""
        return self.power_factor * self.temperature / (self.thermal_conductivity + lattice_thermal_conductivity)


class TwoBandModel:
    """Electrons and holes of one semiconductor, each with its own mechanisms.

    Parameters
    ----------
    electrons, holes : TransportModel
        Their materials need ``carrier="n"`` and ``carrier="p"``.
    gap : float, callable or None
        Band gap in eV, or a function of the temperature. ``None`` takes it from the material of the electrons.

    Notes
    -----
    All dopants are ionized. Scattering between electrons and holes, and the narrowing of the gap at heavy doping, are not
    included.

    >>> import ThermoElectric as te
    >>> model = te.two_band_silicon()
    >>> r = model.solve(temperature=1000, net_doping=1e24)          # n-type, 1e18 per cubic centimetre
    >>> bool(r.electrons.density > 1e24), bool(r.bipolar_thermal_conductivity > 0)
    (True, True)
    """

    def __init__(self, electrons, holes, gap=None):
        if electrons.material.carrier != "n" or holes.material.carrier != "p":
            raise ValueError("the material of the electrons needs carrier='n' and that of the holes carrier='p'")
        self.electrons, self.holes = electrons, holes
        self._gap = gap

    def gap(self, temperature):
        """Band gap in eV."""
        if self._gap is None:
            return float(self.electrons.material.band_gap(temperature))
        return float(self._gap(temperature) if callable(self._gap) else self._gap)

    def with_(self, electrons=(), holes=()):
        """New model with extra mechanisms for each band."""
        return TwoBandModel(self.electrons.with_(*electrons), self.holes.with_(*holes), self._gap)

    def with_spheres(self, radius, volume_fraction, conduction_barrier, valence_barrier, valley="ellipsoid"):
        """New model with spherical inclusions that have their own barrier for each carrier.

        Parameters
        ----------
        radius : float
            m.
        volume_fraction : float
        conduction_barrier : float
            Conduction-band edge of the inclusion minus that of the matrix, eV. Positive stops electrons.
        valence_barrier : float
            Valence-band edge of the matrix minus that of the inclusion, eV. Positive stops holes.
        """
        extra = [[SphericalInclusions(radius, volume_fraction, b, valley=valley)] if b else []
                 for b in (conduction_barrier, valence_barrier)]
        return self.with_(*extra)

    def states(self, temperature, net_doping):
        """Carrier states of the electrons and the holes at one temperature (K) and net doping N_D - N_A (1/m^3)."""
        t, doping = float(temperature), float(net_doping)
        bands, gap = (self.electrons.material.band, self.holes.material.band), self.gap(t)
        density = lambda mu: (carrier_density(bands[0], mu, t), carrier_density(bands[1], -gap - mu, t))

        def excess(mu):                                    # increases with mu; the logarithm keeps both ends well scaled
            n, p = density(mu)
            return np.log(n + max(-doping, 0)) - np.log(p + max(doping, 0))

        low, high = -gap, 0.0
        while excess(low) > 0:
            low -= 10 * K_B * t
        while excess(high) < 0:
            high += 10 * K_B * t
            if high > getattr(bands[0], "energy_max", 50.0):
                raise ValueError("this doping does not fit in the band; check its units (1/m^3)")
        n, p = density(brentq(excess, low, high, xtol=1e-12))
        e, h = carrier_state(self.electrons.material, t, n), carrier_state(self.holes.material, t, p)
        return replace(e, opposite=h, net_doping=doping), replace(h, opposite=e, net_doping=doping)

    def solve(self, temperature, net_doping):
        """Coefficients for scalars or arrays of temperature (K) and net doping N_D - N_A (1/m^3, negative for p-type)."""
        t, doping = np.broadcast_arrays(np.asarray(temperature, float), np.asarray(net_doping, float))
        out = np.empty((2, 7, t.size))
        for i, (ti, di) in enumerate(zip(t.ravel(), doping.ravel())):
            for band, (model, s) in enumerate(zip((self.electrons, self.holes), self.states(ti, di))):
                out[band, :, i] = (s.density, s.fermi_level, *model._all_coefficients(s))
        both = [TransportResult(t.copy(), *(row.reshape(t.shape) for row in part)) for part in out]
        return TwoBandResult(*both, doping.copy(), np.vectorize(self.gap, otypes=[float])(t))


def two_band_silicon(**impurity_options):
    """Silicon with electrons and holes, phonons and ionized dopants: a ready starting point."""
    from .materials import silicon, silicon_holes
    from .scattering import AcousticPhonons, IntervalleyPhonons, IonizedImpurities
    rates = [AcousticPhonons(), IntervalleyPhonons(), IonizedImpurities(**impurity_options)]
    return TwoBandModel(TransportModel(silicon(), rates), TransportModel(silicon_holes(), rates))
