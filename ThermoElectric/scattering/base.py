"""The interface that every scattering mechanism follows."""
import numpy as np


class Mechanism:
    """A scattering mechanism: something with a ``rate(state)``.

    ``state`` is a :class:`~ThermoElectric.carriers.CarrierState`. ``rate`` returns the momentum-relaxation rate in
    1/s on ``state.energy``. Rates of several mechanisms are added at each energy (Matthiessen's rule).
    """

    name = "mechanism"

    def rate(self, state):
        raise NotImplementedError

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
