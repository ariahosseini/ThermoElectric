"""The interface that every scattering mechanism follows."""
import numpy as np


class Mechanism:
    """A scattering mechanism: something with a ``rate(state)``.

    ``state`` is a :class:`~ThermoElectric.carriers.CarrierState`. ``rate`` returns the momentum-relaxation rate in
    1/s on ``state.energy``. Rates of several mechanisms are added at each energy (Matthiessen's rule).

    Scattering that changes the energy *and* prefers some directions has no such rate, because a carrier takes part of its
    momentum along to another energy. Such a mechanism returns the rate at which carriers leave a state from ``rate``, and
    what they take along from ``transfers``.
    """

    name = "mechanism"

    def rate(self, state):
        raise NotImplementedError

    def transfers(self, state):
        """Pairs (energy shift in eV, rate in 1/s times the mean cosine of the angle), one for each final energy. Usually none."""
        return ()

    def exchange(self, state):
        """Pairs (phonon energy in eV, rate of absorption in 1/s) for scattering that changes the energy. Usually none.

        Emission follows from detailed balance. :class:`~ThermoElectric.PolycrystalModel` uses this.
        """
        return ()

    def collisions(self, state, energy):
        """For collisions between carriers: matrices (exchange, drift) on the grid ``energy``. None for all other mechanisms.

        chi @ exchange @ chi is the rate at which they even out a departure chi(E) from equilibrium. tau @ drift @ tau is the
        rate at which they slow down a drift with the times tau(E), for the current along and across the axis of an ellipsoidal
        valley one after the other. Such a mechanism does not enter the sum of the rates.
        """
        return None

    def axes(self, state):
        """In ellipsoidal valleys, (rate, transfers) for the current along and across the axis. None if they are equal."""
        return None

    def lifetime(self, state):
        """Momentum-relaxation time in s."""
        with np.errstate(divide="ignore"):
            return 1 / self.rate(state)


class CustomRate(Mechanism):
    """Wrap your own function ``rate(state) -> array of 1/s``."""

    def __init__(self, function, name="custom"):
        self.function, self.name = function, name

    def rate(self, state):
        out = np.asarray(self.function(state), dtype=float)
        return np.broadcast_to(out, state.energy.shape)


class ConstantLifetime(Mechanism):
    """Energy-independent relaxation time in s."""

    def __init__(self, lifetime, name="constant"):
        self.value, self.name = lifetime, name

    def rate(self, state):
        return np.full_like(state.energy, 1 / self.value)
