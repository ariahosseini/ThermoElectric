r"""Inclusions and pores that are all turned the same way, among them long pores that run through the whole material.

The axes x, y and z are those of the cubic crystal, and the valleys lie along them. The rate then depends on the
direction of the current and differs between valleys.

Weak barriers are treated in the Born approximation with the matrix elements of S. A. Hosseini, G. Romano and
P. A. Greaney, ACS Appl. Energy Mater. 4, 1915 (2021), Eqs. 7-14 (arXiv:2008.05107),

.. math:: \frac{1}{\tau(\mathbf k)} = \frac{N}{(2\pi)^2\hbar}\int_{E(\mathbf k')=E(\mathbf k)}
          \frac{|M_{\mathbf k\mathbf k'}|^2}{|\nabla_{\mathbf k'} E|}\,(1-\cos\theta)\,dS',

integrated over the ellipsoidal energy surface of the valley, with theta the angle between the group velocities before and
after. A long pore along z keeps k_z, so that only an ellipse of that surface is left, and theta is the angle between the
velocities across the pore. ``lifetime_at`` returns this lifetime for single wave vectors. ``rate`` needs the loss of momentum
along each axis. With the scaling of ``ThermoElectric.scattering.ellipsoid`` it is

.. math:: \frac{1}{\tau_i} = \tfrac32 \frac{2\pi}{\hbar} N D \langle |M(K s_i u_i)|^2 u_i^2 \rangle,\qquad
          \mathbf u=\mathbf n-\mathbf n',

where D is the density of states of the valley. For two independent directions n and n', u has a random direction and a
length c between 0 and 2 with the probability density c / 2, which leaves three integrals. If n_z is kept, u has a random
direction across the pore and all lengths from 0 to 2 are equally likely, which leaves two.

Impenetrable pores that are larger than the wavelength reflect electrons at their faces. A face of area A with the
normal nu takes 2 (n.nu) nu from n, so that 1/tau_i = (3/4) N v sum(A nu_i^2) over the faces of the scaled shape.
"""
import warnings

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import PchipInterpolator

from ..bands import EllipsoidalBand
from ..constants import HBAR, HBAR_J, M_E, Q
from .ellipsoid import TINY, is_ellipsoidal, scaled_axes
from .inclusions import SHAPES, _InValleys, born_validity, form_factor

AXES = {"x": 0, "y": 1, "z": 2}


def _axis(name):
    if name not in AXES:
        raise ValueError('an axis must be "x", "y" or "z"')
    return AXES[name]


def _points(order, low, high):
    x, w = leggauss(order)
    return low + (high - low) * (x + 1) / 2, w / 2


def _surface(shape, dimensions, scale):
    """Sum of A nu_i^2 over the faces of a shape stretched by ``scale``, m^2; per length of the pore if it is long."""
    sx, sy, sz = scale
    if shape == "sphere":
        (c, wc), phi = _points(120, -1, 1), (np.arange(240) + 0.5) * np.pi / 120
        s = np.sqrt(1 - c ** 2)
        n = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.outer(c, np.ones_like(phi))]).reshape(3, -1)
        n = n / np.reshape(scale, (3, 1))                                   # normal times area, for a unit volume factor
        return 4 * np.pi * dimensions[0] ** 2 * np.sum(np.repeat(wc, 240) / 240 * n ** 2 / np.linalg.norm(n, axis=0), axis=1)
    length = dimensions[-1]
    if shape == "cylinder":
        phi = np.linspace(0, 2 * np.pi, 721)
        corners = dimensions[0] * np.stack([np.cos(phi), np.sin(phi)], 1)
        base = np.pi * dimensions[0] ** 2
    else:
        a, b = dimensions[:2]
        corners = {"box": [(0, 0), (a, 0), (a, b), (0, b), (0, 0)], "prism": [(0, 0), (a, 0), (a / 2, b), (0, 0)],
                   "right prism": [(0, 0), (a, 0), (0, b), (0, 0)]}[shape]
        base = a * b if shape == "box" else a * b / 2
    edge = np.diff(np.array(corners) * (sx, sy), axis=0)
    across = np.sum(edge[:, ::-1] ** 2 / np.hypot(*edge.T)[:, None], axis=0) * sz
    if np.isinf(length):
        return np.append(across, 0.0)
    return np.append(across * length, 2 * base * sx * sy)


class OrientedInclusions(_InValleys):
    """Inclusions or pores of one shape and size with the same orientation, or long parallel pores.

    Parameters
    ----------
    shape, dimensions
        As in :func:`form_factor`. The axes of the shape are those of the crystal. ``np.inf`` as the last dimension
        makes a long pore along z with a round, rectangular or triangular cross-section.
    volume_fraction : float
    barrier : float or None
        eV. Give the height of a weak barrier or well, for the Born approximation; a warning is issued if it is too
        high at the mean transport energy. ``None`` makes the inclusions impenetrable and assumes that they are larger
        than the wavelength. Use this for pores.
    current : {"x", "y", "z"}
        Direction of the current. The rate describes the loss of momentum along it.
    valley : {"ellipsoid", "sphere"}
        Scatter on the ellipsoidal energy surfaces of the band, or on the equivalent spheres.

    The part of the momentum that a triangle without mirror symmetry turns from x to y is left out.
    """

    name = "oriented inclusions"

    def __init__(self, shape, dimensions, volume_fraction, barrier, current="x", valley="ellipsoid"):
        super().__init__(volume_fraction, valley)
        if shape not in SHAPES:
            raise ValueError(f"unknown shape {shape!r}")
        if np.isinf(dimensions[:-1]).any() or (shape == "sphere" and np.isinf(dimensions[0])):
            raise ValueError("only the last dimension, along z, can be infinite")
        self.shape, self.dimensions, self.barrier, self.current = shape, tuple(dimensions), barrier, current
        self.long, self._current = bool(np.isinf(dimensions[-1])), _axis(current)
        self.volume = form_factor(shape, dimensions, np.zeros(3))[1]         # cross-section of a long pore
        self.number = volume_fraction / self.volume

    # -------------------------------------------------------------- helpers
    def _scale(self, band, axis):
        """Factors s_i of the wave vector, k_i = s_i w_i, for a valley along the axis with this index."""
        scale = np.ones(3)
        if self.valley == "ellipsoid" and is_ellipsoidal(band):
            along, across = scaled_axes(band)
            scale[:], scale[axis] = across, along
        return scale

    def _element2(self, q):
        """Squared matrix element, eV^2 m^6, or eV^2 m^4 per squared length of a long pore."""
        return (self.barrier * self.volume) ** 2 * np.abs(form_factor(self.shape, self.dimensions, q)[0]) ** 2

    def _order(self, k, scale):
        """Quadrature order that follows the oscillations of the matrix element."""
        size = max(np.where(np.isfinite(self.dimensions), self.dimensions, 0)) * (2 if len(self.dimensions) < 3 else 1)
        return int(12 + (1.0 if self.long else 0.6) * k * max(scale) * size)

    def _born(self, band, energy, axis):
        """Rates along x, y and z in one valley, 1/s."""
        scale = self._scale(band, axis)
        wave = np.ravel(band.wavevector(energy))
        out = np.empty((3, wave.size))
        for i, k in enumerate(wave):
            n = self._order(k, scale)
            (c, wc), psi = _points(n, 0, 2), (np.arange(2 * n) + 0.5) * np.pi / n
            if self.long:
                psi = psi[:n]                                                   # q and -q scatter equally
                u = np.stack(np.broadcast_arrays(np.outer(c, np.cos(psi)), np.outer(c, np.sin(psi)), 0.0), -1)
                weight = wc[:, None] / n * np.pi / (k * scale[2])
            else:
                z, wz = _points(n, 0, 1)
                s = np.sqrt(1 - z[:, None] ** 2)
                turn = np.stack(np.broadcast_arrays(s * np.cos(psi), s * np.sin(psi), z[:, None]), -1)
                u = c[:, None, None, None] * turn
                weight = (wc * c)[:, None, None] * wz[:, None] / (2 * n)
            out[:, i] = 1.5 * np.sum((weight * self._element2(k * scale * u))[..., None] * u ** 2, axis=tuple(range(u.ndim - 1)))
        return self.number * 2 * np.pi / HBAR * band.dos_per_valley(energy) * out

    # -------------------------------------------------------------- rates
    def valley_rates(self, state):
        """Rates (1/s) at which momentum is lost: valleys along x, y and z, axes x, y and z, energies."""
        band, energy = state.band, state.energy
        out = np.zeros((3, 3, energy.size))
        if self.barrier is None:
            speed = band.scattering_velocity(energy)
            for axis in range(3):
                out[axis] = 0.75 * self.number * np.outer(_surface(self.shape, self.dimensions, self._scale(band, axis)), speed)
            return out
        if self.barrier == 0:
            return out
        self._check_barrier(state)
        root = np.linspace(np.sqrt(energy[-1]) / 100, np.sqrt(energy[-1]), 40)
        density = band.dos_per_valley(root ** 2)
        for axis in range(3):
            curve = PchipInterpolator(root, np.log(self._born(band, root ** 2, axis) / density + TINY), axis=1)
            out[axis] = np.exp(curve(np.clip(np.sqrt(energy), root[0], root[-1]))) * band.dos_per_valley(energy)
        return np.where(out < 1e-200, 0.0, out)

    def _check_barrier(self, state):
        size = np.sqrt(self.volume / np.pi) if self.long else (3 * self.volume / (4 * np.pi)) ** (1 / 3)
        typical = max(state.fermi_level, 0) + 0.0259 * state.temperature / 300
        if born_validity(self.barrier, size, typical, state.band) > 0.5:
            warnings.warn(f"a {self.barrier:g} eV barrier is too high for the Born approximation at this size; use "
                          "barrier=None for pores, or SphericalInclusions or CylindricalInclusions", stacklevel=4)

    def axis_rates(self, state):
        """Rates (1/s) along and across the long axis of a valley, averaged over the three directions of the valleys."""
        rates = self.valley_rates(state)
        along = np.mean([rates[i, i] for i in range(3)], axis=0)
        return along, (rates.sum((0, 1)) / 3 - along) / 2

    def rate(self, state):
        """Average over the valleys for the chosen direction of the current, with the weight each has in it, 1/s."""
        scale = np.array([self._scale(state.band, axis)[self._current] for axis in range(3)])
        weight = scale ** -2 / np.sum(scale ** -2)
        return weight @ self.valley_rates(state)[:, self._current]

    def lifetime_at(self, k, band, axis="x"):
        """Lifetime (s) of single states in the Born approximation, with the weight 1 - cos(theta).

        theta is the angle between the group velocities before and after. On an ellipsoid it differs from the angle between
        the wave vectors. Long pores leave the motion along them alone, so theta is then the angle between the velocities
        across the pores.

        Parameters
        ----------
        k : array, shape (..., 3)
            Wave vectors in 1/m, measured from the bottom of the valley.
        band : EllipsoidalBand
        axis : {"x", "y", "z"}
            Direction of the valley.
        """
        if self.barrier is None:
            raise ValueError("lifetime_at needs the height of the barrier")
        if not isinstance(band, EllipsoidalBand):
            raise TypeError("lifetime_at needs an EllipsoidalBand")
        k = np.asarray(k, dtype=float)
        scale = self._scale(band, _axis(axis))
        w = k.reshape(-1, 3) / scale
        size = np.linalg.norm(w, axis=1)
        gamma = (HBAR_J * size) ** 2 / (2 * band.dos_mass * M_E * Q)
        energy = 2 * gamma / (1 + np.sqrt(1 + 4 * band.alpha * gamma))
        rates = np.zeros(len(w))
        for i in np.flatnonzero(size):
            n = 2 * self._order(size[i], scale)
            phi = (np.arange(n) + 0.5) * 2 * np.pi / n
            if self.long:
                r = np.hypot(w[i, 0], w[i, 1])
                final = np.stack([r * np.cos(phi), r * np.sin(phi), np.full(n, w[i, 2])], -1)
                weight = np.pi / (size[i] * scale[2]) / n
            else:
                c, wc = _points(n, -1, 1)
                s = np.sqrt(1 - c[:, None] ** 2)
                final = size[i] * np.stack(np.broadcast_arrays(s * np.cos(phi), s * np.sin(phi), c[:, None]), -1)
                weight = wc[:, None] / n
            turned, before = final / scale, w[i] / scale                            # along the group velocities, k_i / m_i
            if self.long:
                turned, before = turned[..., :2], before[:2]
                if not before.any():                                                # moves along the pore
                    continue
            cosine = turned @ before / (np.linalg.norm(turned, axis=-1) * np.linalg.norm(before))
            rates[i] = np.sum(weight * self._element2((w[i] - final) * scale) * (1 - cosine))
        rates *= self.number * 2 * np.pi / HBAR * band.dos_per_valley(energy)
        with np.errstate(divide="ignore"):
            return (1 / rates).reshape(k.shape[:-1])
