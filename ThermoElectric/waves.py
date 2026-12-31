r"""Full solution of the wave equation for one inclusion on the bands of a :class:`~ThermoElectric.FullBand`.

A barrier of medium height is too strong for the Born approximation, and too low or too small for a wall. Then the electron
wave inside the inclusion has to be calculated. In a band E(k) it follows from the Lippmann-Schwinger equation

.. math:: \psi(\mathbf r)=e^{i\mathbf k\mathbf r}+\int G(\mathbf r-\mathbf r')\,U(\mathbf r')\,\psi(\mathbf r')\,d^3r',\qquad
          G(\mathbf r)=\int\frac{d^3k}{(2\pi)^3}\,\frac{e^{i\mathbf k\mathbf r}}{E-E(\mathbf k)+i0},

and the scattering between two states of the energy surface from ``T = <k'|U|psi>`` in place of the matrix element of Fermi's
golden rule. Nothing is assumed about the shape of E(k): it enters through G alone. Expanding the wave in the states of the
perfect crystal is known as the linear combination of bulk bands, Wang & Zunger, Phys. Rev. B 59, 15806 (1999).

Steps
-----
1. Each band is divided into regions, one around each separate piece of the energy surface at ``energy_max``. An inclusion of
   more than about 1 nm hardly scatters between regions, because the wave vectors lie too far apart. This is neglected, and
   so is scattering between bands. Regions that a symmetry of the bands maps onto each other are solved once.
2. States up to a cutoff energy are kept. Their largest wave vectors set the spacing of the points in r, along each axis.
3. The imaginary part of G is a sum over the energy surface. The real part is a Fourier sum over a mesh, where a smooth
   function takes out the pole. Its first moments vanish, so what it takes out integrates to nearly zero.
4. The equation is solved on the points inside the inclusion.
"""
from dataclasses import dataclass
from itertools import product
from math import gamma

import numpy as np

from .constants import HBAR, HBAR_J, Q
from .scattering.inclusions import form_factor

LARGEST = 8000              # rows of the matrix for one kind of wave, 0.5 GB
_NEIGHBOURS = [s * np.array(o) for s in (1, -1) for o in product((0, 1), repeat=3) if any(o)]
# 1 at the pole; the integrals of the function and of its second moment vanish
_POLE = np.r_[1, np.linalg.solve([[gamma(m + n + 0.5) for n in (1, 2)] for m in (0, 1)], [-gamma(m + 0.5) for m in (0, 1)])]


def _smooth_pole(x, width):
    """1/x without its pole; the principal value of an integral over a smooth function stays the same."""
    t2 = (x / width) ** 2
    small = t2 < 1e-12
    return np.where(small, 0, (1 - np.exp(-t2) * (_POLE[0] + t2 * (_POLE[1] + t2 * _POLE[2]))) / np.where(small, 1, x))


# ------------------------------------------------------------------ regions of the Brillouin zone
@dataclass(eq=False)
class _Region:
    """Part of one band. ``source`` and ``move`` (matrix, shift) map it onto an equivalent region."""

    band: int
    label: int
    deepest: np.ndarray                 # mesh point of lowest energy, reduced coordinates
    source: object = None
    move: tuple = None


class Regions:
    """Regions of every band of a FullBand that has states below ``energy_max``."""

    def __init__(self, band):
        self.band, self.mesh, self.all, self.maps = band, band._mesh, [], {}
        points = np.stack(np.meshgrid(*[np.arange(n) for n in self.mesh], indexing="ij"), -1)
        for n in range(len(band._splines)):
            value = band._value(n, points.reshape(-1, 3) / self.mesh).reshape(self.mesh)
            label, shift = self._divide(value, band.energy_max)
            near = [np.where(np.roll(label, o, (0, 1, 2)) != label, np.maximum(value, np.roll(value, o, (0, 1, 2))), np.inf).min()
                    for o in _NEIGHBOURS]
            self.maps[n] = value, label, shift, min(near)                               # last: the lowest pass to another region
            for label in range(self.maps[n][1].max() + 1):
                inside = np.argwhere(self.maps[n][1] == label)
                low = inside[value[tuple(inside.T)].argmin()]
                self.all.append(_Region(n, label, low / self.mesh + self.maps[n][2][tuple(low)]))
        self._join_equivalent()

    def _divide(self, value, top):
        """Label of the region of each mesh point, and the reciprocal lattice vector that makes the region connected."""
        label, shift = np.full(value.shape, -1), np.zeros(value.shape + (3,), int)
        index = np.stack(np.meshgrid(*[np.arange(n) for n in value.shape], indexing="ij"), -1)

        def grow(allowed):
            while True:
                before = np.count_nonzero(label < 0)
                for o in _NEIGHBOURS:
                    near = np.roll(label, o, (0, 1, 2))
                    new = allowed & (label < 0) & (near >= 0)
                    if new.any():
                        carry = -np.floor_divide(index[new] - o, value.shape)
                        shift[new] = np.roll(shift, o, (0, 1, 2))[new] + carry
                        label[new] = near[new]
                if np.count_nonzero(label < 0) == before:
                    return

        low = value < top
        while label.max() < 0 or np.any(low & (label < 0)):
            seed = np.unravel_index(np.where(label < 0, value, np.inf).argmin(), value.shape)
            label[seed] = label.max() + 1
            grow(low)
        for o in _NEIGHBOURS[:len(_NEIGHBOURS) // 2]:
            both = low & np.roll(low, o, (0, 1, 2)) & (np.roll(label, o, (0, 1, 2)) == label)
            carry = -np.floor_divide(index[both] - o, value.shape)
            if np.any(np.roll(shift, o, (0, 1, 2))[both] + carry != shift[both]):
                raise ValueError("the energy surface at energy_max runs through the whole Brillouin zone, so it cannot be "
                                 "divided into valleys; choose a lower energy_max for this FullBand")
        for level in np.linspace(top, value.max(), 25)[1:]:                    # the rest goes to the region it drains into
            grow(value <= level)
        return label, shift

    def find(self, n, x):
        """Label of the region of the points x (reduced), and the lattice vectors that move them into the connected region."""
        near = np.rint(x * self.mesh).astype(int)
        cell = np.floor_divide(near, self.mesh)
        at = tuple((near - cell * self.mesh).T)
        return self.maps[n][1][at], self.maps[n][2][at] - cell

    def _join_equivalent(self):
        """Find regions that differ only by a symmetry of the bands."""
        metric = self.band.reciprocal @ self.band.reciprocal.T
        w = np.array(list(product((-1, 0, 1), repeat=9))).reshape(-1, 3, 3)
        w = w[np.abs(w @ metric @ w.transpose(0, 2, 1) - metric).max(axis=(1, 2)) < 1e-6 * metric.max()]
        x = np.random.default_rng(0).integers(0, self.mesh, (100, 3)) / self.mesh
        for n in self.maps:
            energy = self.band._value(n, x)
            same = [m for m in w if np.abs(self.band._value(n, x @ m) - energy).max() < 1e-3]
            regions = [r for r in self.all if r.band == n]
            for i, r in enumerate(regions):
                for other in regions[:i]:
                    if other.source is not None or r.source is not None:
                        continue
                    for m in same:
                        start = other.deepest @ m
                        label, move = self.find(n, start[None])
                        if label[0] == r.label:
                            r.source, r.move = other, (m, move[0])
                            break


# ------------------------------------------------------------------ one energy
def _rotations(count):
    """Rotation matrices spread evenly over all orientations."""
    if count == 1:
        return [np.eye(3)]
    u = (np.outer(np.arange(count) + 0.5, 1 / 1.2207440846057596 ** np.arange(1, 4))) % 1         # quasi-random
    a, b = np.sqrt(1 - u[:, 0]), np.sqrt(u[:, 0])
    x, y, z, s = a * np.sin(2 * np.pi * u[:, 1]), a * np.cos(2 * np.pi * u[:, 1]), b * np.sin(2 * np.pi * u[:, 2]), \
        b * np.cos(2 * np.pi * u[:, 2])
    return list(np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * s), 2 * (x * z + y * s)],
                          [2 * (x * y + z * s), 1 - 2 * (x * x + z * z), 2 * (y * z - x * s)],
                          [2 * (x * z - y * s), 2 * (y * z + x * s), 1 - 2 * (x * x + y * y)]]).transpose(2, 0, 1))


def _axes(k):
    """Orthogonal axes along which the points k fill the smallest box: the crystal axes or the principal axes."""
    choices = [np.eye(3), np.linalg.eigh(np.cov(k.T))[1].T]
    return min(choices, key=lambda a: np.prod(np.ptp(k @ a.T, axis=0)) * (1 if a is choices[0] else 1.02))


def _mesh(count, spacing):
    axes = [2 * np.pi * np.fft.fftfreq(n, h) for n, h in zip(count, spacing)]
    return np.stack(np.meshgrid(*axes, indexing="ij"), -1)


def _inside(shape, dimensions, size, spacing, turn):
    """Points in the inclusion (integers) and the part of the potential at each of them.

    The potential is cut off at the largest wave vector of the mesh, so its matrix elements between slow waves are exact.
    """
    count = 2 * np.ceil(1.5 * size / spacing + 4).astype(int)
    q = _mesh(count, spacing)
    form, volume = form_factor(shape, dimensions, q @ turn)
    edge = np.sum((q * spacing / np.pi) ** 2, axis=-1)
    share = np.fft.ifftn(form * np.exp(-(edge / 0.9) ** 4)).real * volume / np.prod(spacing)
    use = np.abs(share) > 0.015
    points, share = np.argwhere(use), share[use]
    return np.where(points >= count // 2, points - count, points), share * volume / (share.sum() * np.prod(spacing))


def scattering_strength(band, surface, shape, dimensions, barrier, cutoff=None, orientations=12):
    """Squared scattering matrix ``|T|^2`` between the states of an energy surface, for one inclusion.

    Parameters
    ----------
    band : FullBand
    surface : EnergySurface
        From ``band.surface`` or ``band.surfaces``.
    shape, dimensions
        As in :func:`form_factor`.
    barrier : float
        eV, negative for a well.
    cutoff : float or None
        States up to this energy make up the wave, eV from the band edge. ``None`` chooses one that keeps the error at a few
        percent. States much above the lowest pass between two valleys are always left out.
    orientations : int
        The result is averaged over this many orientations; a sphere needs one.

    Returns
    -------
    array, shape (n, n)
        eV^2 m^6. In the Born approximation this is the squared matrix element.
    """
    if band._regions is None:
        band._regions = Regions(band)
    regions, energy = band._regions, surface.energy
    volume = float(form_factor(shape, dimensions, np.zeros(3))[1])
    size = 2 * dimensions[0] if shape == "sphere" else \
        np.hypot(2 * dimensions[0], dimensions[1]) if shape == "cylinder" else np.linalg.norm(dimensions)
    if cutoff is None:
        radius = (3 * volume / (4 * np.pi)) ** (1 / 3)
        smallest = HBAR_J ** 2 / (2 * band.scattering_mass(0.02) * radius ** 2 * Q)
        cutoff = 2 * energy + 2 * abs(barrier) + 100 * float(smallest)
    turns = _rotations(1 if shape == "sphere" else int(orientations))
    fine = band.surface(energy, points=8 * band.points)
    inverse = np.linalg.inv(band.reciprocal)
    out = np.zeros((len(surface.k),) * 2)

    def states(s, region):
        """Numbers and reduced coordinates of the states of a surface that lie in a region."""
        mine = np.flatnonzero(s.band == region.band)
        x = s.k[mine] @ inverse
        label, move = regions.find(region.band, x)
        mine = label == region.label
        return np.flatnonzero(s.band == region.band)[mine], (x + move)[mine]

    for region in regions.all:
        if region.source is not None:
            continue
        rows, places = [], []
        for r in regions.all:
            if r is region or r.source is region:
                number, x = states(surface, r)
                if r is not region:
                    x = (x - r.move[1]) @ np.linalg.inv(r.move[0])
                rows.append(number)
                places.append(x)
        source, x = states(fine, region)
        if len(source) and sum(map(len, rows)):
            t2 = _solve(band, regions, region, energy, cutoff, (shape, dimensions, size, barrier, turns),
                        (x, fine.weight[source], fine.velocity[source]), places)
            for number, part in zip(rows, t2):
                out[np.ix_(number, number)] = part
    return out


def _solve(band, regions, region, energy, cutoff, inclusion, surface, places):
    """|T|^2 within each group of states in ``places``, for one region."""
    shape, dimensions, size, barrier, turns = inclusion
    value, label, shift, border = regions.maps[region.band]
    cutoff = min(cutoff, max(1.25 * border, energy + 0.5))                      # states above belong to other valleys too
    kept = np.argwhere((label == region.label) & (value < 1.15 * cutoff))
    x, weight, velocity = surface
    k = np.concatenate([(kept / regions.mesh + shift[tuple(kept.T)]) @ band.reciprocal, x @ band.reciprocal])
    axes = _axes(k)
    center = weight @ x / weight.sum()
    symmetric = np.rint(2 * center) / 2                                          # k and -k are equivalent there
    if np.linalg.norm((center - symmetric) @ band.reciprocal) < 0.05 * np.ptp(k @ axes.T, axis=0).min():
        center = symmetric
    center = center @ band.reciprocal @ axes.T
    spacing = np.pi / (1.04 * np.abs(k @ axes.T - center).max(0))

    fewest = float(form_factor(shape, dimensions, np.zeros(3))[1]) / np.prod(spacing) / 8
    if fewest > LARGEST:
        _too_large(fewest)

    # real part of G on all distances within the inclusion
    width = np.clip(energy / 4, 0.003, 0.05)
    count = 2 * np.ceil((size + 6 * HBAR * np.abs(velocity @ axes.T).max(0) / width) / spacing / 2 + 1).astype(int)
    mesh = (_mesh(count, spacing).reshape(-1, 3) + center) @ axes @ np.linalg.inv(band.reciprocal)
    found, move = regions.find(region.band, mesh)
    here = np.flatnonzero((found == region.label) & ~move.any(axis=1))
    e = band._value(region.band, mesh[here])
    states = np.zeros(len(mesh))
    states[here] = _smooth_pole(energy - e, width) * 0.5 * (1 - np.tanh((e - cutoff) / (0.06 * cutoff)))
    states = states.reshape(count)
    group, real = _mirrors(states, shape), np.fft.ifftn(states) / np.prod(spacing)
    on_shell = x @ band.reciprocal @ axes.T - center

    parts = [0.0] * len(places)
    groups = [p @ band.reciprocal @ axes.T - center for p in places]
    for turn in turns:
        points, share = _inside(shape, dimensions, size, spacing, axes @ turn)
        reach = np.ptp(points, axis=0)
        steps = [np.arange(-n, n + 1) for n in reach]
        waves = [np.exp(1j * np.outer(on_shell[:, i], steps[i] * spacing[i])) for i in range(3)]
        plane = (weight[:, None, None] * waves[0][:, :, None] * waves[1][:, None]).reshape(len(x), -1)
        g = real[np.ix_(*[s % n for s, n in zip(steps, count)])] - 1j * np.pi * (plane.T @ waves[2]).reshape(2 * reach + 1)
        end = np.cumsum([0] + [len(p) for p in groups])
        t = _amplitudes(g, points, np.prod(spacing) * barrier * share, spacing, np.concatenate(groups), group)
        for i in range(len(groups)):
            t2 = np.abs(t[end[i]:end[i + 1], end[i]:end[i + 1]]).astype(float) ** 2      # too small for single precision
            parts[i] = parts[i] + (t2 + t2.T) / (2 * len(turns))                    # as many inclusions are turned by 180 degrees
    return parts


def _too_large(rows):
    raise ValueError(f"the wave equation for this inclusion needs a matrix of {rows:.0f} rows; for large inclusions use "
                     "barrier=None or SphericalInclusions, or set a lower cutoff")


def _mirrors(states, shape):
    """Changes of sign of the axes (rows of +-1) that keep the shape and, within 5 %, the states on the mesh; a group."""
    everything = [(1, 1, 1), (-1, -1, -1), *(s for s in product((1, -1), repeat=3) if abs(sum(s)) == 1)]
    turned = {s: states[np.ix_(*[i * np.arange(n) % n for i, n in zip(s, states.shape)])]
              for s in everything[:{"sphere": 8, "box": 2, "cylinder": 2}.get(shape, 1)]}
    group = [s for s, other in turned.items() if np.abs(other - states).sum() < 0.05 * np.abs(states).sum()]
    closed = all(tuple(np.multiply(a, b)) in group for a in group for b in group)
    return np.array(group if closed else [(1, 1, 1)])


def _amplitudes(g, points, potential, spacing, k, group):
    """<k'|U|psi_k> for all pairs of wave vectors; ``g`` holds G for all distances between the points.

    Waves that differ in their sign under a mirror or an inversion do not mix, so each kind has its own, smaller matrix.
    """
    g = np.mean([g[tuple(slice(None, None, i) for i in s)] for s in group], axis=0)
    stride = np.array([g.shape[1] * g.shape[2], g.shape[2], 1])
    images = (points[None] * group[:, None]) @ stride                                  # number of each mirror image
    first = np.flatnonzero(images[0] == images.max(0))
    points, images, potential = points[first], images[:, first], potential[first] / np.sum(images == images[0], axis=0)[first]
    if len(points) > LARGEST:
        _too_large(len(points))
    g, u = g.ravel().astype(np.complex64), potential.astype(np.float32)                # half the time, and exact enough
    blocks = [g[images[0][:, None] - i[None] + g.size // 2] for i in images]
    waves = [np.exp(1j * (points * s * spacing) @ k.T).astype(np.complex64) for s in group]
    kinds = np.unique([[np.prod(s ** power) for s in group] for power in np.array(list(product((0, 1), repeat=3)))], axis=0)
    out = 0
    for sign in kinds:
        use = np.all((images != images[0]) | (sign[:, None] == 1), axis=0)              # zero on a mirror plane otherwise
        matrix = -sum(c * b[np.ix_(use, use)] for c, b in zip(sign, blocks)) * u[use]
        matrix[np.diag_indices(len(matrix))] += 1
        wave = sum(c * w[use] for c, w in zip(sign, waves)) / len(group)
        out = out + len(group) * (wave.conj() * u[use, None]).T @ np.linalg.solve(matrix, wave)
    return out
