"""Electron energy filtering."""
import numpy as np
from scipy.integrate import cumulative_trapezoid

from .constants import K_B, Q
from .scattering.base import Mechanism


class PhenomenologicalFilter(Mechanism):
    """Extra scattering with a constant lifetime (s) for carriers below ``threshold`` (eV) and none above."""

    name = "energy filter"

    def __init__(self, threshold, lifetime):
        self.threshold, self.value = threshold, lifetime

    def rate(self, state):
        return np.where(state.energy < self.threshold, 1 / self.value, 0.0)


def ideal_filtering(model, temperature, density, thresholds):
    """Conductivity, Seebeck coefficient and power factor if no carrier below each threshold (eV) contributes.

    This is the upper bound for what energy filtering can do at a given doping and temperature.
    Returns a dictionary of arrays with the shape of ``thresholds``.
    """
    s = model.state(temperature, density)
    u = np.sqrt(np.clip(np.asarray(thresholds, dtype=float), 0, s.energy[-1]))
    kernel = model.kernel(s) * 2 * s.root
    tail = []
    for power in (0, 1):
        c = cumulative_trapezoid(kernel * s.energy ** power, s.root, initial=0)
        tail.append(np.interp(u, s.root, c[-1] - c))
    sign = -1 if model.material.carrier == "n" else 1
    sigma = Q * tail[0]
    seebeck = sign * (tail[1] / tail[0] - s.fermi_level) / temperature
    return {"threshold": np.asarray(thresholds, dtype=float), "conductivity": sigma, "seebeck": seebeck,
            "power_factor": sigma * seebeck ** 2}


def best_threshold(model, temperature, density, points=400):
    """Threshold (eV) with the highest power factor under ideal filtering, and that power factor in W/(m K^2)."""
    top = max(model.state(temperature, density).fermi_level, 0) + 10 * K_B * temperature
    grid = np.linspace(0, top, points)
    pf = ideal_filtering(model, temperature, density, grid)["power_factor"]
    i = int(np.argmax(pf))
    return float(grid[i]), float(pf[i])
