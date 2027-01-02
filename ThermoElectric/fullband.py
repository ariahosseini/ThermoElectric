r"""First-principles bands on a mesh of k points, and scattering by inclusions on their true energy surfaces.

The other models describe a valley with two masses. Here the bands come from a calculation, for example through BoltzTraP2,
and inclusions and pores scatter electrons between the states of the calculated energy surface. That covers warped
valleys, valleys that merge, several bands at one energy, and crystals that are not cubic.

At the energy E the surface is cut into small pieces j with the wave vector k_j, the velocity v_j and the weight
``w_j = dS_j / ((2 pi)^3 |grad E|)``, the number of states per energy, volume and spin. Inclusions scatter elastically, so the
Boltzmann equation is a set of linear equations on that surface for the mean free path vectors F_j,

.. math:: \mathbf v_j = \frac{\mathbf F_j}{\tau_0(E)} + \sum_k K_{jk}\,w_k\,(\mathbf F_j-\mathbf F_k),

where tau_0 is the lifetime of all other mechanisms. The matrix is symmetric, so its eigenvalues are relaxation rates, and
one diagonalization per energy serves every temperature, density and tau_0. No relaxation-time approximation is made for
the inclusions. K comes from

* a weak barrier: Fermi's golden rule, ``K = (2 pi / hbar) N |M(k_j - k_k)|^2``, with the same matrix
  elements as ``BornInclusions``;
* a barrier or well of any height, with ``method="waves"``: the same with the scattering matrix T in place of M, from the
  full solution of the wave equation around one inclusion, see :mod:`ThermoElectric.waves`;
* rough impenetrable walls: an electron that arrives leaves in any state that moves away from the wall, with a probability
  proportional to its speed along the normal. This is averaged over the directions of the wall.
"""
import warnings
from copy import deepcopy
from dataclasses import dataclass
from itertools import permutations

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import map_coordinates, maximum_filter, minimum_filter, spline_filter
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .bands import TabulatedBand
from .constants import HBAR, HBAR_J, K_B, M_E, Q
from .fermi import fermi_dirac
from .scattering.base import Mechanism
from .scattering.inclusions import BornInclusions, born_validity, form_factor
from .scattering.oriented import _surface
from .waves import scattering_strength

_CORNERS = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)])
_TETRAHEDRA = np.array([np.cumsum([[0, 0, 0], *np.eye(3, dtype=int)[list(p)]], axis=0) for p in permutations(range(3))])


@dataclass(frozen=True, eq=False)
class EnergySurface:
    """States of one energy.

    Attributes
    ----------
    energy : float
        eV from the band edge.
    k : array, shape (n, 3)
        Wave vectors, 1/m.
    velocity : array, shape (n, 3)
        Group velocities, m/s.
    weight : array, shape (n,)
        States per energy, volume and spin, 1/(eV m^3). Their sum is the density of states of one spin.
    band : array, shape (n,)
        Number of the band that each state belongs to.
    """

    energy: float
    k: np.ndarray
    velocity: np.ndarray
    weight: np.ndarray
    band: np.ndarray


class FullBand(TabulatedBand):
    """Bands on a regular mesh of the whole Brillouin zone. It can replace the band of any ``Material``.

    All mechanisms accept it. They use its density of states, its mean velocity and the number of valleys. Use
    :class:`SurfaceInclusions` for scattering by inclusions on the energy surfaces themselves.

    Parameters
    ----------
    energy : array, shape (bands, n1, n2, n3)
        Energies in eV at k = (i1/n1) b1 + (i2/n2) b2 + (i3/n3) b3, with the reciprocal vectors b.
    lattice : array, shape (3, 3)
        Vectors of the primitive cell as rows, m.
    gap_energy : float
        Any energy inside the band gap, on the same scale. It separates the valence from the conduction bands.
    carrier : {"n", "p"}
        Use the conduction or the valence bands. Energies then count from that band edge into the band.
    energy_max : float
        Top of the table, eV from the band edge. It should lie at least 8 k_B T above the Fermi level.
    valleys : int or None
        Number of equivalent valleys. ``None`` counts the separate pockets just above the band edge.
    spin_degeneracy : int
        2 if each band holds both spins, 1 for a calculation with spin-orbit coupling or separate spins.
    levels, points : int
        Number of energies at which the surface is built, and roughly the number of states kept on each.
    """

    def __init__(self, energy, lattice, gap_energy, carrier="n", energy_max=1.0, valleys=None, spin_degeneracy=2,
                 levels=32, points=1000):
        energy, lattice = np.asarray(energy, dtype=float), np.asarray(lattice, dtype=float)
        if energy.ndim != 4 or lattice.shape != (3, 3):
            raise ValueError("energy needs the shape (bands, n1, n2, n3) and lattice the shape (3, 3)")
        if carrier not in ("n", "p"):
            raise ValueError("carrier must be 'n' or 'p'")
        above = energy.min(axis=(1, 2, 3)) > gap_energy
        below = energy.max(axis=(1, 2, 3)) < gap_energy
        if not np.all(above | below):
            raise ValueError("a band crosses gap_energy; choose an energy inside the gap")
        chosen = above if carrier == "n" else below
        if not chosen.any():
            raise ValueError("there is no band on that side of gap_energy")
        self.carrier, self.lattice, self.points, self.spin_degeneracy = carrier, lattice, int(points), int(spin_degeneracy)
        self.reciprocal = 2 * np.pi * np.linalg.inv(lattice).T                                    # rows, 1/m
        self._sign = 1 if carrier == "n" else -1
        self._values = [self._sign * e for e in energy[chosen]]
        self._splines = [spline_filter(e, order=3, mode="grid-wrap") for e in self._values]
        self._mesh = np.array(energy.shape[1:])
        self.edge, self._regions = 0.0, None                            # regions: see waves.py
        minima = self._minima()
        self.edge = min(value for value, _ in minima)                   # in the sense of the carrier; edge_energy is absolute
        self.edge_energy = self._sign * self.edge
        near = [i for i, (value, _) in enumerate(minima) if value - self.edge < energy_max]
        self._splines = [self._splines[i] for i in near]
        self._range = [(minimum_filter(self._values[i], 3, mode="wrap") - self.edge,
                        maximum_filter(self._values[i], 3, mode="wrap") - self.edge) for i in near]
        del self._values

        root = np.sqrt(energy_max) * np.arange(1, levels + 1) / levels
        self.surfaces = [self.surface(r ** 2) for r in root]
        self.valleys = int(valleys) if valleys else self._pockets(root[1] ** 2)
        dos = np.array([s.weight.sum() for s in self.surfaces]) * self.spin_degeneracy
        square = np.array([np.average(np.sum(s.velocity ** 2, axis=1), weights=s.weight) for s in self.surfaces])
        fine = np.linspace(0, root[-1], 600)
        at = np.clip(fine, root[0], root[-1])                           # both grow like sqrt(E) at the band edge
        table = [fine * PchipInterpolator(root, y / root)(at) for y in (dos, np.sqrt(square))]
        inverse = PchipInterpolator(root, [self._inverse_hall(s) for s in self.surfaces])(at)
        super().__init__(fine ** 2, *table, valleys=self.valleys, hall_mass=1 / inverse)

    # ------------------------------------------------------------------ sources of bands
    @classmethod
    def from_function(cls, function, lattice, gap_energy, mesh=(48, 48, 48), **options):
        """Sample ``function(k)`` on a mesh. k has the shape (n, 3) in 1/m; the result (bands, n) or (n,) in eV."""
        lattice = np.asarray(lattice, dtype=float)
        k = np.stack(np.meshgrid(*[np.arange(n) / n for n in mesh], indexing="ij"), -1).reshape(-1, 3)
        out = np.atleast_2d(function(k @ (2 * np.pi * np.linalg.inv(lattice).T)))
        return cls(out.reshape((-1,) + tuple(mesh)), lattice, gap_energy, **options)

    @classmethod
    def from_boltztrap(cls, calculation, multiple=10, derivatives=False, window=3.0, **options):
        """Interpolate a first-principles calculation with BoltzTraP2 (Madsen, Carrete & Verstraete, 2018).

        Parameters
        ----------
        calculation : str or BoltzTraP2.dft.DFTData
            Directory of the calculation (VASP, Quantum Espresso, Wien2k, ABINIT, CASTEP, ...), or the loaded data.
        multiple : int
            Points of the fine mesh per calculated k point.
        derivatives : bool
            Fit the momentum matrix elements too, if the calculation wrote them (``LOPTICS = .TRUE.`` in VASP). The band edge
            then converges with far fewer k points.
        window : float
            Bands farther than this from the gap are left out, eV.

        BoltzTraP2 is a separate program under the GPL: ``pip install BoltzTraP2``. Cite its paper as well,
        Comput. Phys. Commun. 231, 140 (2018).
        """
        try:
            from BoltzTraP2 import dft, fite, sphere
            from BoltzTraP2.units import eV
        except ImportError as error:
            raise ImportError("this needs BoltzTraP2: pip install BoltzTraP2") from error
        data = deepcopy(calculation) if hasattr(calculation, "ebands") else dft.DFTData(str(calculation), derivatives=derivatives)
        full = int(round(data.nelect / data.dosweight))
        order = np.sort(data.ebands, axis=0)
        if not 0 < full < len(order) or order[full - 1].max() >= order[full].min():
            raise ValueError("the calculation has no band gap on its k points")
        middle = (order[full - 1].max() + order[full].min()) / 2
        data.bandana(emin=order[full - 1].max() - window * eV, emax=order[full].min() + window * eV)
        stars = sphere.get_equivalences(data.atoms, data.magmom, multiple * len(data.kpoints))
        vectors = data.get_lattvec()
        energy = fite.getBTPenergies(stars, fite.fitde3D(data, stars), vectors)
        size = 2 * np.max(np.abs(np.vstack(stars)), axis=0) + 1
        lattice = np.asarray(data.atoms.get_cell()) * 1e-10
        options.setdefault("spin_degeneracy", int(round(data.dosweight)))
        return cls(energy.reshape((-1, *size)) / eV, lattice, middle / eV, **options)

    # ------------------------------------------------------------------ energies between the mesh points
    def _value(self, band, x):
        return map_coordinates(self._splines[band], (x * self._mesh).T, order=3, mode="grid-wrap", prefilter=False) - self.edge

    def _gradient(self, band, x):
        """Gradient over the reduced coordinates, from central differences of the spline."""
        h = 0.02 / self._mesh
        return np.stack([(self._value(band, x + d) - self._value(band, x - d)) / (2 * d.max()) for d in np.diag(h)], -1)

    def _cartesian(self, gradient):
        """Gradient over k in eV m from the gradient over the reduced coordinates."""
        return gradient @ self.lattice / (2 * np.pi)

    def _minima(self):
        """Lowest energy of each band and its position, between the mesh points."""
        out = []
        for i in range(len(self._splines)):
            best = (np.inf, None)
            for j in np.argsort(self._values[i], axis=None)[:3]:
                start = np.array(np.unravel_index(j, self._mesh)) / self._mesh
                step = lambda u, start=start, i=i: float(self._value(i, (start + u / self._mesh)[None])[0])
                found = minimize(step, np.zeros(3), method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-9})
                best = min(best, (found.fun, tuple(start + found.x / self._mesh)), key=lambda b: b[0])
            out.append(best)
        return out

    # ------------------------------------------------------------------ energy surfaces
    def _cells(self, band, energy, points):
        """Boxes that the surface may cross, halved until there are enough of them: lower corners and size."""
        size = 1 / self._mesh
        least, most = self._range[band]                                          # over the neighbours of each mesh point
        extra = (most - least) / 2                                               # a small pocket can lie between mesh points
        near = (least - extra <= energy) & (most + extra >= energy)
        near |= np.roll(near, -1, 0) | np.roll(near, -1, 1) | np.roll(near, -1, 2)
        low = np.argwhere(near) * size
        for _ in range(12):
            corner = np.stack([self._value(band, low + c * size) for c in _CORNERS])
            middle = self._value(band, low + size / 2)
            spread = np.maximum(corner.max(0), middle) - np.minimum(corner.min(0), middle)
            bend = np.abs(corner.mean(0) - middle)
            reach = 0.5 * spread + 2 * bend
            near = (np.minimum(corner.min(0), middle) - reach <= energy) & (np.maximum(corner.max(0), middle) + reach >= energy)
            low = low[near]
            crossed = np.count_nonzero((corner.min(0) < energy) & (corner.max(0) >= energy))
            if len(low) == 0 or crossed >= points / 2 / len(self._splines):
                break
            low, size = (low[:, None] + _CORNERS * size / 2).reshape(-1, 3), size / 2
        return low, size

    def _triangles(self, band, energy, points=None):
        """Triangles of the surface (reduced coordinates) and the box that each belongs to."""
        low, size = self._cells(band, energy, points or self.points)
        if len(low) == 0:
            return np.empty((0, 3, 3)), np.empty(0, int)
        corner = np.stack([self._value(band, low + c * size) for c in _CORNERS], 1)
        index = _TETRAHEDRA @ [4, 2, 1]
        value = corner[:, index].reshape(-1, 4)
        place = (low[:, None, None] + _TETRAHEDRA * size).reshape(-1, 4, 3)
        box = np.repeat(np.arange(len(low)), 6)
        order = np.argsort(value, axis=1)
        value, place = np.take_along_axis(value, order, 1), np.take_along_axis(place, order[..., None], 1)
        inside = np.count_nonzero(value < energy, axis=1)

        def cut(rows, a, b):
            t = ((energy - value[rows, a]) / (value[rows, b] - value[rows, a]))[:, None]
            return place[rows, a] + t * (place[rows, b] - place[rows, a])

        triangles, owner = [], []
        for count, sides in ((1, [((0, 1), (0, 2), (0, 3))]), (3, [((0, 3), (1, 3), (2, 3))]),
                             (2, [((0, 2), (0, 3), (1, 2)), ((0, 3), (1, 3), (1, 2))])):
            rows = np.flatnonzero(inside == count)
            for side in sides:
                triangles.append(np.stack([cut(rows, *edge) for edge in side], 1))
                owner.append(box[rows])
        return np.concatenate(triangles), np.concatenate(owner)

    def surface(self, energy, points=None):
        """States at ``energy`` (eV from the band edge) as an :class:`EnergySurface`, roughly ``points`` of them."""
        points, pieces = points or self.points, []
        for band in range(len(self._splines)):
            triangle, owner = self._triangles(band, energy, points)
            if len(triangle) == 0:
                continue
            corner = triangle @ self.reciprocal
            area = np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1) / 2
            center = triangle.mean(1)
            gradient = self._cartesian(self._gradient(band, center))
            slope = np.linalg.norm(gradient, axis=1)
            keep = (area > 0) & (slope > 0)
            pieces.append((band, area[keep] / slope[keep] / (2 * np.pi) ** 3, center[keep], owner[keep], gradient[keep] > 0))
        if not pieces:
            raise ValueError(f"there are no states {energy:.3g} eV from the band edge; use a finer mesh or a lower energy_max")
        # one state per box; on a large surface, per larger box and side of the surface
        groups = [owner for _, _, _, owner, _ in pieces]
        cells = 2 * self._mesh.max()
        while sum(len(np.unique(g, axis=0)) for g in groups) > 1.3 * points and cells > 4:
            cells = cells / 1.15
            groups = [np.column_stack([np.floor(center * cells * self._mesh / self._mesh.max()), side])
                      for _, _, center, _, side in pieces]
        parts = []
        for (band, weight, center, _, _), group in zip(pieces, groups):
            box = np.unique(group, axis=0, return_inverse=True)[1].ravel()
            total = np.bincount(box, weight)
            x = np.stack([np.bincount(box, weight * c) for c in center.T], 1) / total[:, None]
            for _ in range(3):                                                    # back to the surface along the gradient
                flat = self._cartesian(self._gradient(band, x))
                step = ((energy - self._value(band, x)) / np.sum(flat ** 2, axis=1))[:, None] * flat
                x = x + step @ np.linalg.inv(self.reciprocal)
            velocity = self._cartesian(self._gradient(band, x)) / HBAR
            parts.append((x @ self.reciprocal, velocity, total, np.full(len(x), band)))
        k, velocity, weight, number = (np.concatenate(p) for p in zip(*parts))
        return EnergySurface(float(energy), k, velocity, weight, number)

    def _inverse_hall(self, surface):
        """1 / m_H averaged over one energy surface, in units of 1 / m_e, see ``Band.hall_mass``. M comes from the spline."""
        x, curvature = surface.k @ np.linalg.inv(self.reciprocal), np.empty((len(surface.k), 3, 3))
        for band in np.unique(surface.band):
            here = surface.band == band
            for axis, h in enumerate(np.diag(0.1 / self._mesh)):
                change = self._gradient(band, x[here] + h) - self._gradient(band, x[here] - h)
                curvature[here, axis] = change / (2 * h.max())
        scale = self.lattice / (2 * np.pi)
        inverse = scale.T @ curvature @ scale * Q * M_E / HBAR_J ** 2
        v, w = surface.velocity, surface.weight
        square = np.sum(v ** 2, axis=1)
        turning = square * np.trace(inverse, axis1=1, axis2=2) - np.einsum("ni,nij,nj->n", v, inverse, v)
        return w @ turning / (2 * w @ square)

    def _pockets(self, energy):
        """Number of separate pieces of the surface in the Brillouin zone."""
        total = 0
        for band in range(len(self._splines)):
            triangle, _ = self._triangles(band, energy)
            if len(triangle) == 0:
                continue
            corner = np.round((triangle.reshape(-1, 3) % 1) * 1e8).astype(np.int64) % 10 ** 8
            _, node = np.unique(corner, axis=0, return_inverse=True)
            node = node.reshape(-1, 3)
            graph = coo_matrix((np.ones(2 * len(node)), (np.r_[node[:, 0], node[:, 1]], np.r_[node[:, 1], node[:, 2]])),
                               shape=(node.max() + 1,) * 2)
            total += connected_components(graph, directed=False)[0]
        return total

    def difference(self, k, other):
        """k - other for all pairs, 1/m, moved by a reciprocal lattice vector to the shortest reduced coordinates."""
        inverse = np.linalg.inv(self.reciprocal)
        d = (k @ inverse)[:, None] - (other @ inverse)[None]
        return (d - np.round(d)) @ self.reciprocal


class SurfaceInclusions(Mechanism):
    """Randomly oriented inclusions or pores that scatter between the states of a :class:`FullBand`.

    Parameters
    ----------
    shape, dimensions
        As in :func:`form_factor`, for example ``"sphere", (4e-9,)``.
    volume_fraction : float
    barrier : float or None
        eV, negative for a well. ``None`` makes the inclusions impenetrable with rough walls and assumes that they are
        larger than the wavelength. Smooth walls (``ConvexPores``) scatter less: for a spherical valley the rate is 9/13 of
        that of rough ones.
    method : {"born", "waves"}
        ``"born"`` is Fermi's golden rule, for weak barriers and wells; a warning is issued if the barrier is too high.
        ``"waves"`` solves the wave equation around the inclusion, for barriers and wells of any height. It takes seconds per
        energy of the band and longer for large inclusions. Bands scatter separately then, which needs no overlaps.
    cutoff, orientations
        Options of ``"waves"``, see :func:`ThermoElectric.waves.scattering_strength`. Raise them to test the result.
    overlap : callable or None
        The golden rule also contains the overlap of the lattice-periodic parts of the two states, ``|<u_j|u_k>|^2``. It is
        close to 1 within a valley, the default here, but not near a crossing of two bands, as at the X point of silicon
        0.13 eV above the band edge. If you know the wave functions, give a function ``overlap(band, surface)`` that returns
        these squares for all pairs of states, as :func:`silicon_overlap` does. Only the golden rule uses it.

    Notes
    -----
    In a ``TransportModel``, ``rate`` gives the momentum lost per time, averaged over the energy surface. For the solution
    without that average, and for crystals that are not cubic, pass the model to :func:`transport_tensors`.
    """

    name = "surface inclusions"

    def __init__(self, shape, dimensions, volume_fraction, barrier, overlap=None, method="born", cutoff=None, orientations=12):
        if not 0 <= volume_fraction < 1:
            raise ValueError("volume_fraction must be at least 0 and below 1")
        if np.any(np.isinf(dimensions)):
            raise ValueError("the dimensions must be finite; use OrientedInclusions for long pores")
        if method not in ("born", "waves"):
            raise ValueError("method must be 'born' or 'waves'")
        if method == "waves" and (barrier is None or overlap is not None):
            raise ValueError("method='waves' needs a finite barrier, and takes no overlap")
        self.method, self.cutoff, self.orientations = method, cutoff, orientations
        self.shape, self.dimensions, self.volume_fraction, self.barrier = shape, tuple(dimensions), volume_fraction, barrier
        self.volume = float(form_factor(shape, dimensions, np.zeros(3))[1])
        self.number = volume_fraction / self.volume
        self.overlap = overlap
        self._spectra = {}

    def coupling(self, band, surface):
        """K_jk for the states of an :class:`EnergySurface`, eV m^3/s: the rate from j to k is K_jk w_k."""
        if self.barrier is None:
            return self._walls(surface)
        if self.method == "waves":
            t2 = scattering_strength(band, surface, self.shape, self.dimensions, self.barrier, self.cutoff, self.orientations)
            return 2 * np.pi / HBAR * self.number * t2
        born = BornInclusions(self.shape, self.dimensions, self.volume_fraction, self.barrier)
        q = np.linalg.norm(band.difference(surface.k, surface.k), axis=2)
        grid = np.linspace(0, q.max(), max(400, int(12 * q.max() * max(self.dimensions))))
        k = 2 * np.pi / HBAR * self.number * np.interp(q, grid, born.mean_square_element(grid))
        return k if self.overlap is None else k * self.overlap(band, surface)

    def _walls(self, surface, order=20):
        c, weight = leggauss(order)
        phi = (np.arange(2 * order) + 0.5) * np.pi / order
        s = np.sqrt(1 - c ** 2)
        normal = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.outer(c, np.ones_like(phi))], -1).reshape(-1, 3)
        weight = np.repeat(weight, 2 * order) / (4 * order)
        along = surface.velocity @ normal.T
        leave, arrive = np.maximum(along, 0), np.maximum(-along, 0)
        wall = self.number * float(np.sum(_surface(self.shape, self.dimensions, np.ones(3))))     # surface per volume, 1/m
        k = wall * (arrive * weight / (surface.weight @ leave)) @ leave.T
        return (k + k.T) / 2

    def rate(self, state):
        band = _full_band(state.material)
        _check_barrier(self, state)
        return _loss_curve(band, _spectra(band, (self,)))(state.energy)


def _full_band(material):
    band = material.band
    if not isinstance(band, FullBand):
        raise TypeError("this needs a FullBand; for other bands use SphericalInclusions, BornInclusions or ConvexPores")
    if material.carrier != band.carrier:
        raise ValueError("the material and its FullBand have different carriers; set carrier in both")
    return band


def _check_barrier(mechanism, state):
    if mechanism.barrier is None or mechanism.method == "waves":
        return
    size = (3 * mechanism.volume / (4 * np.pi)) ** (1 / 3)
    typical = min(max(state.fermi_level, 0) + K_B * state.temperature, state.band.energy_max)
    if born_validity(mechanism.barrier, size, typical, state.band) > 0.5:
        warnings.warn(f"a {mechanism.barrier:g} eV barrier is too high for the Born approximation at this size; use "
                      "method='waves', or barrier=None for large pores", stacklevel=4)


def _spectra(band, mechanisms):
    """Relaxation rates (1/s) of the inclusions on each energy surface, and the share of the velocity in each mode."""
    key = (id(band), *(id(m) for m in mechanisms[1:]))
    store = mechanisms[0]._spectra
    if key not in store:
        out = []
        for s in band.surfaces:
            root = np.sqrt(s.weight)
            k = sum(m.coupling(band, s) for m in mechanisms)
            matrix = np.diag(k @ s.weight) - root[:, None] * k * root
            rates, modes = np.linalg.eigh(matrix)
            out.append((np.clip(rates, 0, None), modes.T @ (root[:, None] * s.velocity)))
        store[key] = (band, mechanisms, out)                                     # keeps both alive, so the ids stay theirs
    return store[key][2]


def _loss(spectrum):
    """Momentum lost per time, averaged over one energy surface, 1/s."""
    rates, modes = spectrum
    return np.sum(rates[:, None] * modes ** 2) / np.sum(modes ** 2)


def _loss_curve(band, spectra):
    """The averaged rate at any energy. Divided by the density of states it is smooth, so few surfaces are enough."""
    root = np.sqrt([s.energy for s in band.surfaces])
    values = np.array([_loss(s) for s in spectra]) / band.dos(root ** 2)
    if not np.any(values):
        return lambda energy: np.zeros_like(energy)
    curve = PchipInterpolator(root, np.log(values + 1e-300))
    return lambda energy: np.exp(curve(np.clip(np.sqrt(np.clip(energy, 0, None)), root[0], root[-1]))) * band.dos(energy)


@dataclass(frozen=True)
class TransportTensors:
    """Transport coefficients along the Cartesian axes; every array ends with the shape (3, 3).

    Attributes
    ----------
    conductivity : S/m
    seebeck : V/K
    thermal_conductivity : electronic part at zero current, W/(m K)
    """

    conductivity: np.ndarray
    seebeck: np.ndarray
    thermal_conductivity: np.ndarray


def transport_tensors(model, temperature, density):
    """Solve the Boltzmann equation on the energy surfaces of a :class:`FullBand`.

    Collisions with ``SurfaceInclusions`` are treated in full, state by state. The other mechanisms of the model enter through
    their relaxation time at each energy; at least one is needed, or the slowest modes of the inclusions decide alone.

    Parameters are those of :meth:`TransportModel.solve`, and so are the units.
    """
    band = _full_band(model.material)
    inclusions = tuple(m for m in model.scattering if isinstance(m, SurfaceInclusions))
    others = [m for m in model.scattering if not isinstance(m, SurfaceInclusions)]
    if inclusions:
        spectra = _spectra(band, inclusions)
    else:
        spectra = [(np.zeros(len(s.k)), np.sqrt(s.weight)[:, None] * s.velocity) for s in band.surfaces]
    curve, level = _loss_curve(band, spectra), np.sqrt([s.energy for s in band.surfaces])
    t, n = np.broadcast_arrays(np.asarray(temperature, float), np.asarray(density, float))
    out = np.empty((3, t.size, 3, 3))
    sign = -1 if band.carrier == "n" else 1
    for i, (ti, ni) in enumerate(zip(t.ravel(), n.ravel())):
        state = model.state(ti, ni)
        for m in inclusions:
            _check_barrier(m, state)
        if fermi_dirac(band.energy_max, state.fermi_level, ti) > 3e-4:
            warnings.warn(f"the table ends at {band.energy_max:g} eV, where electrons still carry current at {ti:g} K; "
                          "raise energy_max", stacklevel=2)
        position = np.interp(np.sqrt(state.energy), level, np.arange(len(level)))
        low = np.minimum(position.astype(int), len(level) - 2)
        share, mean = position - low, curve(state.energy)
        rest = np.zeros_like(state.energy) + sum(m.rate(state) for m in others)
        lifetime = np.zeros((state.energy.size, 3, 3))
        for c, (rates, modes) in enumerate(spectra):                               # mean rate at E, spread of a nearby surface
            unit = rates / _loss((rates, modes)) if inclusions else rates
            for near, part in ((low == c, 1 - share), (low == c - 1, share)):
                rows = np.flatnonzero(near & (part > 0) & (state.energy > 0))
                total = unit * mean[rows, None] + rest[rows, None]
                tau = np.einsum("em,ma,mb->eab", 1 / total, modes, modes, optimize=True) / (np.sum(modes ** 2) / 3)
                lifetime[rows] += part[rows, None, None] * tau
        kernel = (state.dos * state.velocity ** 2 / 3 * state.window)[:, None, None] * lifetime
        x = (state.energy - state.fermi_level)[:, None, None]
        m0, m1, m2 = (state.integrate(np.moveaxis(kernel * x ** p, 0, -1)) for p in range(3))
        inverse = np.linalg.inv(m0)
        out[:, i] = Q * m0, sign * inverse @ m1 / ti, Q / ti * (m2 - m1 @ inverse @ m1)
    return TransportTensors(*(o.reshape(t.shape + (3, 3)) for o in out))


#: Local form factors of silicon in Ry for ``|G|^2`` = 3, 8 and 11 (2 pi / a)^2: Cohen & Bergstresser, Phys. Rev. 141, 789 (1966).
SILICON_FORM_FACTORS = {3: -0.21, 8: 0.04, 11: 0.08}


def _silicon_waves(k, lattice_constant, cutoff=20.1):
    """Plane waves (units of 2 pi / a), shifts into the first Brillouin zone, energies (eV) and states at each k."""
    unit = 2 * np.pi / lattice_constant
    steps = np.array(np.meshgrid(*[np.arange(-4, 5)] * 3, indexing="ij")).reshape(3, -1).T
    g = steps @ np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]])
    g = g[np.sum(g ** 2, axis=1) <= cutoff]
    d = g[:, None] - g[None]
    size = np.sum(d ** 2, axis=2)
    start = np.atleast_2d(k) / unit
    k, near = start, g[np.sum(g ** 2, axis=1) <= 4]
    for _ in range(4):
        k = k - near[np.argmin(np.sum((k[:, None] - near) ** 2, axis=2), axis=1)]
    potential = 13.605693 * sum(v * (size == s) for s, v in SILICON_FORM_FACTORS.items()) * np.cos(np.pi / 4 * d.sum(2))
    kinetic = HBAR_J ** 2 * unit ** 2 / (2 * M_E * Q) * np.sum((k[:, None] + g) ** 2, axis=2)
    return g, np.rint(start - k).astype(int), potential, kinetic


def silicon_pseudopotential(k, lattice_constant=5.43e-10, bands=8):
    """Bands of silicon from the empirical pseudopotential of Cohen & Bergstresser (1966), without spin-orbit coupling.

    A quick stand-in for a first-principles calculation, for tests and examples. ``k`` in 1/m with the shape (n, 3); returns
    energies in eV with the shape (bands, n). The lowest four bands are full. The gap is 0.82 eV, with the band edge at 0.85
    of the way to X and masses of 0.87 and 0.185 m_e. The band edge is flat, so use a mesh of 40 points or more per direction.
    """
    out = []
    for part in np.array_split(np.atleast_2d(k), max(1, len(np.atleast_2d(k)) // 1000)):
        _, _, potential, kinetic = _silicon_waves(part, lattice_constant)
        out.append(np.linalg.eigvalsh(potential + kinetic[:, :, None] * np.eye(kinetic.shape[1]))[:, :bands])
    return np.concatenate(out).T


def silicon_overlap(band, surface):
    """Squared overlaps of the lattice-periodic parts, for a :class:`FullBand` made from :func:`silicon_pseudopotential`."""
    a = np.abs(np.linalg.det(band.lattice) * 4) ** (1 / 3)
    g, shift, potential, kinetic = _silicon_waves(surface.k, a)
    value, state = np.linalg.eigh(potential + kinetic[:, :, None] * np.eye(len(g)))
    pick = np.abs(value - band._sign * (surface.energy + band.edge)).argmin(axis=1)
    state = np.take_along_axis(state, pick[:, None, None], 2)[:, :, 0]
    unit = 2 * np.pi / a
    # k_j - k_k = q + G: compare the plane waves of j with those of k moved by G
    move = np.rint((surface.k[:, None] - surface.k[None] - band.difference(surface.k, surface.k)) / unit).astype(int)
    move = move - shift[:, None] + shift[None]
    kinds, which = np.unique(move.reshape(-1, 3), axis=0, return_inverse=True)
    which, out = which.reshape(move.shape[:2]), np.zeros(move.shape[:2])
    index = {tuple(v): i for i, v in enumerate(g)}
    for number, moved in enumerate(kinds):
        pairs = [(i, index[tuple(v)]) for i, v in enumerate(g + moved) if tuple(v) in index]
        if pairs:
            mine, other = np.array(pairs).T
            product = np.abs(state[:, mine] @ state[:, other].T) ** 2
            out = np.where(which == number, product, out)
    return (out + out.T) / 2
