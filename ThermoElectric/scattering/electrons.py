r"""Collisions between the carriers themselves.

Two carriers collide, pass the energy :math:`\hbar\omega` and the momentum :math:`\hbar\mathbf q` from one to the other, and keep
the sum of both. The golden rule gives the rate for each pair (k1, k2), with f the Fermi function and the sum over all valleys
and both spins,

.. math:: W = \frac{2\pi}{\hbar}\left|\frac{e^2}{\varepsilon_0\varepsilon_r q^2\,\epsilon(\mathbf q,\omega)}\right|^2
          f_1 f_2 (1-f_3)(1-f_4)\,\delta(E_1+E_2-E_3-E_4)

:math:`\epsilon(\mathbf q,\omega)` is the screening by all carriers at the frequency of the collision, in the
random-phase approximation.

If the distribution departs from equilibrium by :math:`f + \phi\,(-\partial f/\partial E)`, collisions consume

.. math:: \phi\,C\phi = \frac{1}{4k_BT}\sum_{k_1k_2\mathbf q} W\,(\phi_1+\phi_2-\phi_3-\phi_4)^2

This symmetric matrix is all that transport needs. It is calculated for two kinds of departure: one that depends only on the
energy, chi(E), and a drift along one axis, v_i tau_i(E), with one time along and one across the axis of an ellipsoidal valley.

The double sum over pairs separates for given q and omega. With the number s of carriers that can take up (q, omega), and the mean
change of phi that each of them undergoes, it becomes s <(d phi)^2> - <d phi>^2, added up over the valleys. All valleys are
spheres in scaled coordinates, where the angle between k and q follows from the two energies, so one integral over the energy of
each carrier is left. Number, energy and crystal momentum of the two carriers together are conserved exactly, also on a grid.
"""
import numpy as np
from scipy.sparse import coo_matrix, diags

from ..bands import EllipsoidalBand
from ..constants import EPS_0, HBAR, HBAR_J, K_B, M_E, Q
from .base import Mechanism
from .ellipsoid import is_ellipsoidal, scaled_axes

REACH = 18.0                    # thermal energies around the Fermi level that take part
NODES = 40, 40, 24              # momenta, exchanged energies, energies of a carrier (twice)
GOLDEN = (5 ** 0.5 - 1) / 2
# axes of the valleys in a cubic crystal
_AXES = {3: np.eye(3), 6: np.eye(3), 4: np.array([[1, 1, 1], [1, 1, -1], [1, -1, 1], [-1, 1, 1]]) / 3 ** 0.5}
# one direction of q from each group of equivalent ones, and the weight of the group (rule of Lebedev with 50 points)
_DIRECTIONS = [((1, 0, 0), 8 / 105), ((1, 1, 0), 256 / 945), ((1, 1, 1), 27 / 160), ((1, 1, 3), 14641 / 30240)]


class ElectronElectronCollisions(Mechanism):
    """Collisions between the carriers of one band, in spherical or ellipsoidal valleys.

    >>> import ThermoElectric as te
    >>> model = te.bulk_silicon_model()
    >>> alone, together = (m.solve(300, 1e24) for m in (model, model.with_(te.ElectronElectronCollisions())))
    >>> round(float(together.mobility / alone.mobility), 2), round(float(together.lorenz / alone.lorenz), 2)
    (0.9, 0.84)

    Parameters
    ----------
    screening : {"dynamic", "static"}
        Screening at the frequency of each collision (default), or as for a charge at rest. Fast carriers outrun the static
        screening cloud, so they collide more often than it says.

    Notes
    -----
    These collisions have no relaxation time. They keep the total momentum, so in one spherical, parabolic valley they change the
    current only because other scattering treats fast and slow carriers differently. In ellipsoidal valleys, a collision between
    two valleys keeps the momentum but not the current. ``rate`` is the rate at which carriers leave a state; it does not limit
    the mobility. :class:`~ThermoElectric.TransportModel` uses ``collisions`` and solves for all energies and both axes together.
    :class:`~ThermoElectric.PolycrystalModel` also lets electrons exchange energy through them.

    Left out: the exchange term for two carriers with the same spin in the same valley, which makes these pairs collide less (one
    pair in 12 in silicon, one in two in a single valley), and the overlap of the wave functions in nonparabolic bands.
    Ellipsoidal valleys must lie along <100> (3 or 6 valleys) or <111> (4 valleys).
    """

    name = "electron-electron collisions"

    def __init__(self, screening="dynamic"):
        if screening not in ("dynamic", "static"):
            raise ValueError("screening must be 'dynamic' or 'static'")
        self.screening = screening
        self._last = None, None, None

    def _solve(self, state, energy):
        last, grid, found = self._last
        if last is not state or not np.array_equal(grid, energy):
            found = _matrices(state, energy, self.screening == "dynamic")
            self._last = state, energy, found
        return found

    def collisions(self, state, energy):
        return self._solve(state, energy)[:2]

    def rate(self, state):
        energy, root = state.energy[::5], state.root[::5]                       # the grid of TransportModel
        carriers = (state.dos * state.window)[::5] * 2 * root * (root[1] - root[0])
        smooth = lambda y: np.convolve(y, np.ones(13), "same")                  # the nodes do not hit all energies equally
        known = carriers > 1e-12 * carriers.max()
        rate = smooth(self._solve(state, energy)[2] * known) / np.maximum(smooth(carriers * known), 1e-300)
        return np.interp(state.energy, energy[known], rate[known])


def _valleys(band):
    """Axes of the valleys and carriers (valleys times spins) for each axis."""
    if not isinstance(band, EllipsoidalBand):
        raise ValueError("ElectronElectronCollisions needs an EllipsoidalBand")
    if not is_ellipsoidal(band):
        return np.eye(3)[:1], 2 * band.valleys
    if band.valleys not in _AXES:
        raise ValueError("ElectronElectronCollisions knows ellipsoidal valleys along <100> (3 or 6) and <111> (4) only")
    return _AXES[band.valleys], 2 * band.valleys / len(_AXES[band.valleys])


def _between(grid, x):
    """Sparse matrix that interpolates values on ``grid`` linearly at ``x``."""
    i = np.clip(np.searchsorted(grid, x) - 1, 0, grid.size - 2)
    part, row = (x - grid[i]) / (grid[i + 1] - grid[i]), np.arange(x.size)
    return coo_matrix((np.concatenate([1 - part, part]), (np.concatenate([row, row]), np.concatenate([i, i + 1]))),
                      shape=(x.size, grid.size)).tocsr()


def _lowest(gain, size, alpha):
    """Lowest energy from which a carrier can gain ``gain`` with a momentum whose kinetic energy is ``size``, eV; inf if none."""
    possible = size > alpha * gain ** 2                                         # slower than the fastest carriers of the band
    a = gain * (1 + alpha * gain) - size
    b = 4 * (size - alpha * a * gain)
    root = np.sqrt(np.maximum(b ** 2 - 16 * alpha * (alpha * gain ** 2 - size) * a ** 2, 0))
    return np.where(possible, 2 * a ** 2 / np.where(possible, b + root, 1), np.inf)


def _polarization(state, unit, k, gain):
    """Real part of the response to a field with the scaled momenta ``k`` and the frequencies ``gain`` (eV), 1/(eV m^3)."""
    e, step = state.energy[::10], 10 * (state.root[1] - state.root[0])
    weight = (state.dos * state.window * 2 * state.root)[::10] * step
    own = np.maximum(state.band.wavevector(e), 1.0)
    speed = own / unit / (1 + 2 * state.band.alpha * e)                         # hbar v
    y, u = k[:, None] / (2 * own), gain[:, None] / (k[:, None] * speed)
    part = lambda v: (1 - v ** 2) * np.log(np.abs((v + 1) / (v - 1)) + 1e-300)
    return (0.5 + (part(u + y) - part(u - y)) / (8 * y)) @ weight               # Lindhard


def _matrices(state, energy, dynamic=True, nodes=NODES, directions=None):
    """Matrices for a departure chi(E) and for a drift time tau_i(E), and the rate at which each energy loses carriers.

    chi @ exchange @ chi and tau @ drift @ tau have the unit of D (-df/dE) dE / s times the square of chi or of the drift
    v_i tau_i. ``drift`` is averaged over the directions of the current. It has one block for each axis of an ellipsoidal valley.
    """
    band, kt, mu, alpha = state.band, K_B * state.temperature, state.fermi_level, getattr(state.band, "alpha", 0.0)
    axes, copies = _valleys(band)
    elongated, n = is_ellipsoidal(band), energy.size
    unit = band.dos_mass * M_E * Q / HBAR_J ** 2                                # m / hbar^2, 1/(eV m^2)
    scale = np.array(scaled_axes(band)) if elongated else np.ones(2)            # wave vector = scale * scaled wave vector
    speed = HBAR_J * scale / (np.array([band.longitudinal_mass, band.transverse_mass]) * M_E)   # v_i = speed_i k / (1 + 2 a E)
    top = min(max(mu, 0) + REACH * kt, energy[-1])
    widest = band.wavevector(top)
    filled = lambda e: 1 / (1 + np.exp(np.clip((e - mu) / kt, -700, 700)))

    (x, wx), (y, wy), (z, wz) = (np.polynomial.legendre.leggauss(i) for i in nodes)
    coulomb = Q / (state.material.dielectric_constant * EPS_0)                  # eV m
    screened = np.sqrt(coulomb * state.integrate(state.dos * state.window))
    low, high = np.log(0.02 * min(screened, np.sqrt(2 * unit * kt))), np.log(2 * widest * scale.max())
    q = np.exp((low + high) / 2 + (high - low) / 2 * x)
    volume = wx * (high - low) / 2 * q ** 3 / (2 * np.pi ** 2)                  # d^3q / (2 pi)^3
    pairs = q.size * y.size

    exchange, drift, leave = np.zeros((n, n)), np.zeros((2 * n, 2 * n)), np.zeros(n)
    for direction, share in directions or (_DIRECTIONS if elongated else [((0.6, 0, 0.8), 1.0)]):
        direction = np.array(direction) / np.linalg.norm(direction)
        cosine = axes @ direction
        shrink = np.sqrt(cosine ** 2 / scale[0] ** 2 + (1 - cosine ** 2) / scale[1] ** 2)           # scaled q / q in each valley
        fastest = (widest + q * shrink.max()) ** 2 / (2 * unit)
        most = np.minimum(2 * fastest / (1 + np.sqrt(1 + 4 * alpha * fastest)) - top, REACH * kt)
        gain = most[:, None] * (y + 1) / 2
        number, response, groups = np.zeros(pairs), np.zeros(pairs), []
        mean, turned = np.zeros((pairs, n)), np.zeros((3, pairs, 2 * n))
        for axis, c, ratio in zip(axes, cosine, shrink):
            k = np.broadcast_to((q * ratio)[:, None], gain.shape)
            response += _polarization(state, unit, k.ravel(), gain.ravel() * dynamic) / len(axes)
            start = np.maximum(np.maximum(_lowest(gain, k ** 2 / (2 * unit), alpha), mu - gain - REACH * kt), energy[0])
            stop = np.minimum(np.maximum(mu, start) + REACH * kt, energy[-1] - gain)
            open_ = np.flatnonzero(np.isfinite(start) & (stop > start))
            if not open_.size:
                continue
            start, stop, k, w = (a.ravel()[open_, None] for a in (start, stop, k, gain))
            cut = ((np.arange(open_.size) + 0.5) * GOLDEN % 1)[:, None]         # spreads the nodes over the grid of energies
            at = np.hstack([cut * (z + 1) / 2, cut + (1 - cut) * (z + 1) / 2])
            before = start + (stop - start) * at
            after = before + w
            # carriers that can gain w with q, from the angle between k and q that the two energies fix
            able = (stop - start) * np.hstack([cut * wz, (1 - cut) * wz]) / 2 * (unit / (2 * np.pi)) ** 2 / k
            able = able * (1 + 2 * alpha * before) * (1 + 2 * alpha * after) * filled(before) * (1 - filled(after))
            k1, k2 = (2 * unit * e * (1 + alpha * e) for e in (before, after))
            along = (k2 - k1 - k ** 2) / (2 * k)
            across = np.maximum(k1 - along ** 2, 0).ravel()
            final, along = (along + k).ravel(), along.ravel()
            able, pair = able.ravel() * copies, np.repeat(open_, at.shape[1])
            first, second = _between(energy, before.ravel()), _between(energy, after.ravel())
            jump, pull = second - first, diags(final) @ second - diags(along) @ first
            total = coo_matrix((able, (pair, np.arange(able.size))), shape=(pairs, able.size)).tocsr()
            number += np.bincount(pair, able, pairs)
            mean += (total @ jump).toarray()
            pulled, tilt = (total @ pull).toarray(), c / (scale[0] * ratio)     # tilt: cosine between scaled q and the axis
            for i in range(3):
                turned[i][:, :n] += speed[0] * axis[i] * tilt * pulled
                turned[i][:, n:] += speed[1] * (direction[i] - axis[i] * c) / (scale[1] * ratio) * pulled
            groups.append((pair, able, first, second, jump, pull, across, tilt ** 2))

        w, size = gain.ravel(), np.repeat(q, y.size)
        bare = coulomb / size ** 2
        lost = np.pi * -np.expm1(-w / kt) * number if dynamic else 0.0          # imaginary part of the response
        potential = bare ** 2 / ((1 + bare * response) ** 2 + (bare * lost) ** 2)
        front = (2 * np.pi / (HBAR * kt) * share * np.repeat(volume, y.size) * (most[:, None] * wy / 2).ravel()
                 * potential * np.exp(-w / kt))                                 # exp: the partner that gives the energy away
        for pair, able, first, second, jump, pull, across, tilt2 in groups:
            weight = able * (front * number)[pair]
            exchange += (jump.T @ diags(weight) @ jump).toarray()
            straight = (pull.T @ diags(weight) @ pull).toarray()
            sideways = (jump.T @ diags(weight * across / 2) @ jump).toarray()
            drift[:n, :n] += speed[0] ** 2 * (tilt2 * straight + (1 - tilt2) * sideways)
            drift[n:, n:] += speed[1] ** 2 * ((1 - tilt2) * straight + (1 + tilt2) * sideways)
            leave += weight @ first + weight @ second
        root = np.sqrt(front)[:, None]
        exchange -= (mean * root).T @ (mean * root)
        for part in turned:
            drift -= (part * root).T @ (part * root)

    if not elongated:
        drift = drift[:n, :n] + drift[:n, n:] + drift[n:, :n] + drift[n:, n:]
    slope = np.tile(1 + 2 * alpha * energy, len(drift) // n)
    return exchange, drift / np.outer(slope, slope) / 3, leave


__all__ = ["ElectronElectronCollisions"]
