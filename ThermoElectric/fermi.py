"""Fermi-Dirac statistics."""
import numpy as np
from scipy.special import expit, gamma

from .constants import K_B


def fermi_dirac(energy, fermi_level, temperature):
    """Occupation probability. Energies in eV, temperature in K."""
    return expit(-(np.asarray(energy) - fermi_level) / (K_B * temperature))


def fermi_window(energy, fermi_level, temperature):
    """Minus the energy derivative of the Fermi-Dirac function, -df/dE, in 1/eV (positive)."""
    f = fermi_dirac(energy, fermi_level, temperature)
    return f * expit((np.asarray(energy) - fermi_level) / (K_B * temperature)) / (K_B * temperature)


def fermi_integral(order, eta):
    r"""Complete Fermi-Dirac integral, normalised so that it tends to exp(eta) for eta << 0.

    .. math:: F_j(\eta) = \frac{1}{\Gamma(j+1)} \int_0^\infty \frac{x^j}{1+e^{x-\eta}} dx

    Valid for any order above -1, so it covers the usual -1/2, 1/2 and 3/2.

    Parameters
    ----------
    order : float
        Order j, larger than -1.
    eta : float or array
        Reduced Fermi level, (E_F - E_C) / k_B T.
    """
    if order <= -1:
        raise ValueError("order must be larger than -1")
    eta = np.asarray(eta, dtype=float)
    # integrate by parts: only -df/dx appears, and it is smooth and decays on both sides.
    # x = eta + s; F_j = 1/Gamma(j+2) * int x^(j+1) (-df/dx) dx,  with x = y^p to remove the end-point root
    p = max(2.0, 2.0 / (order + 1.0))
    t, w = np.polynomial.legendre.leggauss(400)
    top = np.maximum(eta, 0.0) + 45.0
    low = np.maximum(eta - 45.0, 0.0)
    a, b = low[..., None] ** (1 / p), top[..., None] ** (1 / p)
    y = a + (b - a) * (t + 1) / 2
    x = y ** p
    s = x - eta[..., None]
    integrand = x ** (order + 1) * expit(-s) * expit(s) * p * y ** (p - 1)
    out = np.sum(w * integrand, axis=-1) * (b - a)[..., 0] / 2 / gamma(order + 2)
    return out if out.ndim else float(out)
