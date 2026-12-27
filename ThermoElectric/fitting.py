"""Fit unknown sample parameters to measured data."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares


@dataclass(frozen=True)
class FitResult:
    """Fitted parameters, their standard errors, the model and its prediction at the data points."""

    parameters: np.ndarray
    errors: np.ndarray
    model: object
    prediction: object
    rms_relative_error: float


def fit_conductivity(build, guess, temperature, density, conductivity):
    """Fit positive parameters of a model to a measured conductivity.

    Only the conductivity is fitted, so the Seebeck coefficient stays a prediction that can test the model.

    Parameters
    ----------
    build : callable
        ``build(*parameters)`` returns a :class:`~ThermoElectric.TransportModel`.
    guess : sequence of float
        Positive starting values. The fit runs in the logarithm of the parameters.
    temperature, density, conductivity : arrays
        Measured data in K, 1/m^3 and S/m.
    """
    guess = np.atleast_1d(np.asarray(guess, dtype=float))
    t, n, measured = (np.asarray(a, dtype=float) for a in (temperature, density, conductivity))
    if np.any(guess <= 0):
        raise ValueError("starting values must be positive")
    residual = lambda x: np.log(build(*np.exp(x)).solve(t, n).conductivity / measured)
    fit = least_squares(residual, np.log(guess), x_scale=1.0, diff_step=1e-3)
    p = np.exp(fit.x)
    freedom = max(len(measured) - len(p), 1)
    covariance = np.linalg.pinv(fit.jac.T @ fit.jac) * 2 * fit.cost / freedom
    model = build(*p)
    return FitResult(p, p * np.sqrt(np.diag(covariance)), model, model.solve(t, n), float(np.sqrt(np.mean(fit.fun ** 2))))
