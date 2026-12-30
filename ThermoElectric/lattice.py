"""Heat carried by the lattice, and what pores leave of it.

Phonons carry most of the heat in a semiconductor. Their mean free paths range from a nanometre to many micrometres, so pores
stop the long ones and hardly touch the short ones. Two things describe the crystal and the pores:

PhononSpectrum
    how much of the lattice thermal conductivity each mean free path carries. :func:`silicon_phonons` and
    :func:`silicon_germanium_phonons` are ready to use, and ``PhononSpectrum.from_phono3py`` reads any other material.
PorousLattice
    pores of the shapes that also scatter electrons in :class:`~ThermoElectric.scattering.oriented.OrientedInclusions`.

Two methods give the conductivity of the porous crystal. ``conductivity`` uses a closed formula and takes no time.
``walk`` follows phonons from one collision to the next through a periodic array of pores, which solves the Boltzmann
transport equation in the relaxation-time approximation for that array. Use it to check the formula for your geometry.

Phonons are treated as particles. This holds while pores and their distances are larger than the wavelengths that carry
the heat, a few nanometres in silicon at room temperature.
"""
from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg

from . import effective_medium
from .datasets import path as data_path

AXES = {"x": 0, "y": 1, "z": 2}
SHAPES = ("sphere", "box", "cylinder", "prism", "right prism")


# ------------------------------------------------------------------ phonons of the crystal
@dataclass(frozen=True)
class PhononSpectrum:
    """Lattice thermal conductivity, split by the mean free path of the phonons.

    Parameters
    ----------
    mean_free_path : array
        m.
    conductivity : array
        Part of the lattice thermal conductivity that these phonons carry, W/(m K). The sum is the conductivity of the crystal.
    temperature : float
        K.
    """

    mean_free_path: np.ndarray
    conductivity: np.ndarray
    temperature: float = np.nan

    def __post_init__(self):
        path, part = (np.atleast_1d(np.asarray(x, dtype=float)) for x in (self.mean_free_path, self.conductivity))
        if path.shape != part.shape or path.ndim != 1 or np.any(path <= 0) or np.any(part < 0):
            raise ValueError("mean_free_path needs positive numbers, and conductivity as many that are not negative")
        order = np.argsort(path)
        object.__setattr__(self, "mean_free_path", path[order])
        object.__setattr__(self, "conductivity", part[order])

    @property
    def total(self):
        """Lattice thermal conductivity of the crystal, W/(m K)."""
        return float(self.conductivity.sum())

    def accumulation(self, mean_free_path):
        """Conductivity carried by phonons with a mean free path up to this one (m), W/(m K)."""
        steps = np.concatenate([[0], np.cumsum(self.conductivity)])
        return steps[np.searchsorted(self.mean_free_path, mean_free_path, side="right")]

    def with_grains(self, size):
        """The same crystal with grains of this size (m), whose boundaries scatter all phonons: 1/L' = 1/L + 1/size."""
        shorter = 1 / (1 + self.mean_free_path / size)
        return PhononSpectrum(self.mean_free_path * shorter, self.conductivity * shorter, self.temperature)

    @classmethod
    def from_phono3py(cls, path, temperature):
        """Read a ``kappa-m*.hdf5`` file of phono3py at the nearest temperature in it. Needs ``h5py``.

        Mean free paths and conductivities are those of the relaxation-time approximation, averaged over the three directions.
        """
        import h5py
        with h5py.File(path, "r") as f:
            i = int(np.argmin(np.abs(f["temperature"][:] - temperature)))
            rate = f["gamma"][i]                                                             # half the linewidth, THz
            for other in ("gamma_isotope", "gamma_boundary"):
                if other in f:
                    rate = rate + f[other][:]
            speed = np.linalg.norm(f["group_velocity"][:], axis=-1) * 100                    # THz Angstrom to m/s
            part = f["mode_kappa"][i][..., :3].mean(-1) / np.prod(f["mesh"][:])
            kelvin = float(f["temperature"][i])
        keep = (rate > 0) & (speed > 0) & (part > 0)
        return cls(speed[keep] / (4 * np.pi * rate[keep] * 1e12), part[keep], kelvin)

    def binned(self, edges):
        """Merge phonons into the shares of the conductivity between ``edges``, which run from 0 to 1."""
        share = np.concatenate([[0], np.cumsum(self.conductivity) / self.total])
        # integral of 1/L over the share, so that every bin keeps its part of the ballistic limit
        inverse = np.concatenate([[0], np.cumsum(self.conductivity / self.mean_free_path) / self.total])
        width = np.diff(edges)
        return PhononSpectrum(width / np.diff(np.interp(edges, share, inverse)), width * self.total, self.temperature)


def _tabulated(name, temperature):
    """A spectrum from the package data: the first row is the conductivity, the others are mean free paths in nm."""
    file = data_path("phonons", name)
    table = np.genfromtxt(file, delimiter=",", skip_header=1)
    with open(file) as f:
        header = f.readline().split(",")
    kelvin = np.array([float(x) for x in header[2:]])
    if not kelvin[0] <= temperature <= kelvin[-1]:
        raise ValueError(f"the table runs from {kelvin[0]:g} to {kelvin[-1]:g} K")
    width, values, at = np.diff(table[1:, :2], axis=1)[:, 0], np.log(table[:, 2:]), np.log(temperature)
    now = np.exp([np.interp(at, np.log(kelvin), row) for row in values])
    return PhononSpectrum(now[1:] * 1e-9, width * now[0], float(temperature))


def silicon_phonons(temperature):
    """Phonons of pure, single-crystalline silicon with natural isotopes, 300 to 1300 K, as a :class:`PhononSpectrum`.

    Calculated from first principles with phono3py, nothing fitted: see ``examples/phonon_spectra.py``. The conductivity is about
    10 % below the measured one at 300 K and 8 % above it at 800 K. Heavy doping, which lowers it further, is not included.
    """
    return _tabulated("silicon.csv", temperature)


def silicon_germanium_phonons(temperature, germanium=0.3):
    """Phonons of an undoped Si-Ge crystal with 20 or 30 % germanium, 300 to 1300 K, as a :class:`PhononSpectrum`.

    As :func:`silicon_phonons`, with the mean mass on every site and the mass difference as a scatterer. Long mean free
    paths carry most of the heat, so grains count even if they are large: use ``with_grains`` for a sintered sample.
    """
    if germanium not in (0.2, 0.3):
        raise ValueError("germanium must be 0.2 or 0.3")
    return _tabulated(f"silicon_germanium_{100 * germanium:.0f}.csv", temperature)


# ------------------------------------------------------------------ shapes
def _surface(shape, dimensions):
    """Flat faces (outward normals, distances from the centre, areas), round side (radius) or sphere, size, and volume.

    Long pores count per length: their ends are left out, and volume and areas are per metre.
    """
    if shape not in SHAPES:
        raise ValueError(f"unknown shape {shape!r}; choose from {', '.join(SHAPES)}")
    if len(dimensions) != {"sphere": 1, "cylinder": 2}.get(shape, 3) or min(dimensions) <= 0:
        raise ValueError(f"wrong dimensions for a {shape}")
    if shape == "sphere":
        r, = dimensions
        return dict(normals=np.zeros((0, 3)), offsets=np.zeros(0), areas=np.zeros(0), sphere=r, round=None,
                    size=np.full(3, 2 * r), volume=4 / 3 * np.pi * r ** 3)
    length = dimensions[-1]
    long = np.isinf(length)
    unit = 1.0 if long else length
    if shape == "cylinder":
        r = dimensions[0]
        normals, offsets, areas, base = [], [], [], np.pi * r ** 2
        size = [2 * r, 2 * r, length]
    else:
        a, b = dimensions[:2]
        size, r = [a, b, length], None
        if shape == "box":
            corners = np.array([[-a, -b], [a, -b], [a, b], [-a, b]]) / 2
        else:
            corners = np.array([[-a, -b], [a, -b], [0 if shape == "prism" else -a, b]]) / 2
        edges = np.roll(corners, -1, axis=0) - corners
        width = np.hypot(*edges.T)
        normals = np.column_stack([edges[:, 1], -edges[:, 0], np.zeros(len(edges))]) / width[:, None]
        offsets, areas = np.sum(normals[:, :2] * corners, axis=1), width * unit
        base = 0.5 * abs(np.sum(corners[:, 0] * np.roll(corners[:, 1], -1) - corners[:, 1] * np.roll(corners[:, 0], -1)))
    if not long:
        normals = np.concatenate([np.reshape(normals, (-1, 3)), [[0, 0, 1], [0, 0, -1]]])
        offsets, areas = np.append(offsets, [length / 2] * 2), np.append(areas, [base] * 2)
    return dict(normals=np.reshape(normals, (-1, 3)).astype(float), offsets=np.asarray(offsets, dtype=float),
                areas=np.asarray(areas, dtype=float), sphere=None, round=r, size=np.array(size, dtype=float), volume=base * unit)


def _directions(n, random):
    c, phi = 2 * random.random(n) - 1, 2 * np.pi * random.random(n)
    s = np.sqrt(1 - c ** 2)
    return np.stack([s * np.cos(phi), s * np.sin(phi), c], axis=1)


class PorousLattice:
    """Equal pores in a crystal, all turned the same way.

    Parameters
    ----------
    shape : {"sphere", "box", "cylinder", "prism", "right prism"}
    dimensions : tuple
        As in :func:`~ThermoElectric.scattering.inclusions.form_factor`: (radius,), (lx, ly, lz), (radius, height) or
        (base, triangle height, length), in m. ``np.inf`` as the last length makes long pores along z.
    porosity : float
        Volume fraction of the pores.
    thickness : float, optional
        Thickness in m of a film with long pores through it. Phonons also leave its two faces in random directions. Without
        it, the pores go on without end.
    specularity : float
        Share of the phonons that the walls reflect like a mirror. 0, the default, is a rough wall.
    walls : {"elastic", "thermal"}
        What a rough wall does to a phonon besides turning it. "elastic", the default, keeps its frequency and so its mean free
        path. "thermal" absorbs it and emits phonons of all frequencies, as in OpenBTE. The conductivity with thermal walls is
        usually 10 to 20 % higher.

    Examples
    --------
    >>> import ThermoElectric as te
    >>> pores = te.PorousLattice("sphere", (4e-9,), porosity=0.05)
    >>> silicon = te.silicon_phonons(300)
    >>> bool(pores.conductivity(silicon) < silicon.total / 4)
    True
    """

    def __init__(self, shape, dimensions, porosity, thickness=None, specularity=0.0, walls="elastic"):
        dimensions = tuple(float(x) for x in dimensions)
        if not 0 <= porosity < 1:
            raise ValueError("porosity must be at least 0 and below 1")
        if not 0 <= specularity <= 1:
            raise ValueError("specularity must be between 0 and 1")
        if walls not in ("elastic", "thermal"):
            raise ValueError('walls must be "elastic" or "thermal"')
        self.walls = walls
        self.shape, self.dimensions, self.porosity = shape, dimensions, float(porosity)
        self.thickness, self.specularity = thickness, float(specularity)
        self.surface = _surface(shape, dimensions)
        self.long = bool(np.isinf(self.surface["size"][2]))
        if thickness is not None and not self.long:
            raise ValueError("a film needs long pores: give np.inf as the last length")

    # -------------------------------------------------------------- formula
    @cached_property
    def boundary_length(self):
        """Mean free path between walls for heat flow along x, y and z, m.

        For a wall with the normal n that takes the area A of the solid volume V, and a share p of mirror reflection,

            1/L_i = A/V [ (1 - p) (3/16 + b n_i^2) + p 3/4 n_i^2 ],

        with b = 25/48 for elastic walls and 3/16 for thermal ones: a phonon that leaves an elastic wall carries heat back with
        its long mean free path. For rough walls in random directions this gives L = 36/13 V/A and 4 V/A.
        """
        s, p = self.surface, self.specularity
        back = 25 / 48 if self.walls == "elastic" else 3 / 16

        def loss(square):
            return (1 - p) * (3 / 16 + back * square) + p * 3 / 4 * square

        if s["sphere"] is not None:
            total = 4 * np.pi * s["sphere"] ** 2 * loss(np.full(3, 1 / 3))
        else:
            total = np.sum(s["areas"][:, None] * loss(s["normals"] ** 2), axis=0) if len(s["areas"]) else np.zeros(3)
            if s["round"] is not None:
                side = 2 * np.pi * s["round"] * (1 if self.long else s["size"][2])
                total = total + side * loss(np.array([0.5, 0.5, 0.0]))
        rate = self.porosity * total / (s["volume"] * (1 - self.porosity))
        if self.thickness is not None:
            rate = rate + 2 / self.thickness * loss(np.array([0.0, 0.0, 1.0]))
        with np.errstate(divide="ignore"):
            return 1 / rate

    @cached_property
    def diffusive_factor(self):
        """What large pores leave of a conductivity, for heat flow along x, y and z.

        Closed formulas for spheres and long cylinders (``effective_medium``). For other shapes, Fourier's law is solved on a grid
        for one pore in its cell.
        """
        phi = self.porosity
        if self.shape == "sphere":
            return np.full(3, effective_medium.spheres(phi))
        if self.shape == "cylinder" and self.long:
            return np.array([effective_medium.cylinders_across(phi)] * 2 + [1 - phi])
        if phi == 0:
            return np.ones(3)
        return self._fourier()

    def suppression(self, mean_free_path, current="x"):
        """Share of the conductivity that phonons with this mean free path (m) keep: factor / (1 + L / boundary_length)."""
        axis = AXES[current]
        return self.diffusive_factor[axis] / (1 + np.asarray(mean_free_path) / self.boundary_length[axis])

    def conductivity(self, spectrum, current="x"):
        """Lattice thermal conductivity of the porous crystal along ``current``, W/(m K), from the formula."""
        return float(np.sum(spectrum.conductivity * self.suppression(spectrum.mean_free_path, current)))

    # -------------------------------------------------------------- geometry of one cell
    @cached_property
    def cell(self):
        """Edges of the periodic cell that holds one pore, m: a cube, or a square across long pores."""
        if self.porosity == 0:
            edge = 2 * np.max(self.surface["size"][:2])
        else:
            edge = (self.surface["volume"] / self.porosity) ** (1 / 2 if self.long else 1 / 3)
            size = self.surface["size"][:2] if self.long else self.surface["size"]
            if np.any(size >= edge):
                raise ValueError(f"the pores touch: a cell of {edge:.3g} m cannot hold one of {np.max(size):.3g} m")
        return np.array([edge, edge, self.thickness or edge])

    def _inside(self, points):
        """Which points, relative to the centre of the cell, lie in the pore."""
        s = self.surface
        if self.porosity == 0:
            return np.zeros(len(points), dtype=bool)
        if s["sphere"] is not None:
            return np.sum(points ** 2, axis=1) < s["sphere"] ** 2
        out = np.all(points @ s["normals"].T < s["offsets"], axis=1)
        return out if s["round"] is None else out & (np.sum(points[:, :2] ** 2, axis=1) < s["round"] ** 2)

    def _hit(self, points, directions):
        """Distance to the pore (inf if the ray misses it) and the normal of the wall there."""
        s, n = self.surface, len(points)
        start, stop, normal = np.full(n, -np.inf), np.full(n, np.inf), np.zeros((n, 3))
        if self.porosity == 0:
            return stop, normal
        with np.errstate(divide="ignore", invalid="ignore"):
            for direction, offset in zip(s["normals"], s["offsets"]):
                speed, gap = directions @ direction, offset - points @ direction
                t = gap / speed
                stop = np.where(speed > 0, np.minimum(stop, t), stop)
                stop = np.where((speed == 0) & (gap < 0), -np.inf, stop)
                later = (speed < 0) & (t > start)
                start[later], normal[later] = t[later], direction
            radius = s["sphere"] or s["round"]
            if radius is not None:
                axes = slice(None) if s["sphere"] is not None else slice(2)
                x, d = points[:, axes], directions[:, axes]
                a, b = np.sum(d ** 2, axis=1), np.sum(x * d, axis=1)
                root = b ** 2 - a * (np.sum(x ** 2, axis=1) - radius ** 2)
                root = np.sqrt(np.where(root > 0, root, np.nan))
                first, last = (-b - root) / a, (-b + root) / a
                stop = np.where(np.isnan(root), -np.inf, np.minimum(stop, last))
                later = first > start
                start[later] = first[later]
                normal[later] = 0
                normal[later, axes] = (x[later] + d[later] * first[later, None]) / radius
        edge = self.cell[0]
        return np.where((start > -1e-9 * edge) & (stop > start), np.maximum(start, 0), np.inf), normal

    def _fourier(self):
        """Fourier's law on a grid, for one pore in a periodic cell."""
        n = np.array([160, 160, 1]) if self.long else np.array([40, 40, 40])
        grid = np.stack(np.meshgrid(*[(np.arange(m) + 0.5) / m - 0.5 for m in n], indexing="ij"), axis=-1)
        solid = ~self._inside((grid * self.cell).reshape(-1, 3)).reshape(n)
        index, open_, out = np.arange(solid.size).reshape(n), [], np.full(3, 1 - self.porosity)
        for axis in range(3):
            open_.append((solid & np.roll(solid, -1, axis)).ravel())
        rows, columns, values = [], [], []
        for axis in range(3):
            i, j = index.ravel()[open_[axis]], np.roll(index, -1, axis).ravel()[open_[axis]]
            w = np.full(i.size, float(n[axis]) ** 2)
            rows += [i, j, i, j]
            columns += [j, i, i, j]
            values += [-w, -w, w, w]
        matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns)))).tocsr()
        waves = np.stack(np.meshgrid(*[2 * m * np.sin(np.pi * np.arange(m) / m) for m in n], indexing="ij"))
        free = np.sum(waves ** 2, axis=0)                                     # the same problem without a pore, solved by FFT
        free[0, 0, 0] = np.inf
        guess = LinearOperator(matrix.shape, lambda b: np.fft.ifftn(np.fft.fftn(b.reshape(n)) / free).real.ravel())
        kept = 1 - solid.mean()
        for axis in range(2 if self.long else 3):
            flow = open_[axis].reshape(n) * float(n[axis])                             # flux of a unit gradient through each face
            solution, failed = cg(matrix, (flow - np.roll(flow, 1, axis)).ravel(), rtol=1e-5, maxiter=2000, M=guess)
            if failed:
                raise RuntimeError("Fourier's law did not converge for this pore")
            solution = solution.reshape(n)
            step = 1 + (np.roll(solution, -1, axis) - solution) * n[axis]
            factor = np.mean(open_[axis].reshape(n) * step)
            # the grid holds a slightly different porosity; carry the strength of the pore over to the true one
            strength = ((1 - kept) / factor - 1) / kept
            out[axis] = (1 - self.porosity) / (1 + strength * self.porosity)
        return out

    # -------------------------------------------------------------- random walk
    def walk(self, spectrum, walkers=4000, flights=None, seed=0):
        """Conductivity of a periodic array of these pores, from phonons followed from collision to collision.

        Between collisions a phonon flies straight. A collision in the crystal gives it a new direction and a new mean
        free path L, drawn from the spectrum with the weight K(L)/L^2; at a rough wall it leaves with Lambert's cosine
        law, and keeps L if the wall is elastic. From the mean squared distance after n collisions, the conductivity is

            kappa_i = 3/2 (1 - porosity) sum(K/L^2) d<x_i^2>/dn.

        This equals the solution of the Boltzmann equation of all phonons together, in the relaxation-time approximation.

        Parameters
        ----------
        spectrum : PhononSpectrum or float
            A single mean free path in m gives the suppression instead of the conductivity.
        walkers, flights : int
            Number of phonons, and of collisions each one makes. By default they make enough to pass many pores.
        seed : int

        Returns
        -------
        (array, array)
            Conductivity along x, y and z in W/(m K), and its standard error. z is nan for a film, whose faces no heat leaves.
        """
        if not isinstance(spectrum, PhononSpectrum):
            spectrum = PhononSpectrum([spectrum], [1.0])
        random, cell, solid = np.random.default_rng(seed), self.cell, 1 - self.porosity
        weight = spectrum.conductivity / spectrum.mean_free_path ** 2
        total = np.sum(weight)

        def draw(weight):
            chance = np.cumsum(weight)[:-1] / np.sum(weight)
            return lambda n: spectrum.mean_free_path[np.searchsorted(chance, random.random(n), side="right")]

        scattered, emitted = draw(weight), draw(spectrum.conductivity / spectrum.mean_free_path)
        length2 = float(np.sum(spectrum.conductivity * self.suppression(spectrum.mean_free_path))) / total
        # length2 is the typical squared step; the lag is long enough for a phonon to meet the pores
        lag = max(int(np.ceil(0.5 * cell[0] ** 2 / length2)), 1)
        lag = min(lag, 4000)
        every = max(lag // 2, 1)
        flights = int(flights or np.clip(12 * lag, 24, 20000))
        points = np.zeros((0, 3))
        while len(points) < walkers:
            new = (random.random((2 * walkers, 3)) - 0.5) * cell
            points = np.concatenate([points, new[~self._inside(new)]])[:walkers]
        position, track = np.zeros((walkers, 3)), []
        for flight in range(flights + 1):
            if flight % every == 0:
                track.append(position.copy())
            left = scattered(walkers) * random.exponential(size=walkers)
            self._fly(points, _directions(walkers, random), left, position, random, emitted)
        track = np.array(track)
        lag = max(lag // every, 1)
        lag = min(lag, (len(track) - 1) // 2)
        far, near = track[2 * lag:] - track[:-2 * lag], track[lag:] - track[:-lag]
        groups = np.array_split(np.arange(walkers), 20)
        slope = np.array([np.mean(far[:, g] ** 2, axis=(0, 1)) - np.mean(near[:, g] ** 2, axis=(0, 1)) for g in groups])
        values = 1.5 * solid * total * slope / (lag * every)
        value, error = values.mean(axis=0), values.std(axis=0, ddof=1) / np.sqrt(len(groups))
        if self.thickness is not None:
            value[2] = error[2] = np.nan
        return value, error

    def _fly(self, points, directions, left, position, random, emitted):
        """Move every phonon until its flight ends, in place. ``position`` is the distance covered without the periodic jumps."""
        cell, half, film = self.cell, self.cell / 2, self.thickness is not None
        active = np.arange(len(points))
        while active.size:
            x, d = points[active], directions[active]
            with np.errstate(divide="ignore", invalid="ignore"):
                faces = np.where(d == 0, np.inf, (np.where(d > 0, half, -half) - x) / d)
            axis = np.argmin(faces, axis=1)
            face = np.maximum(faces[np.arange(active.size), axis], 0)
            pore, normal = self._hit(x, d)
            step = np.minimum(np.minimum(face, pore), left[active])
            x += d * step[:, None]
            position[active] += d * step[:, None]
            left[active] -= step
            wall, border = (pore <= face) & (step == pore), (pore > face) & (step == face)
            side = np.sign(d[np.arange(active.size), axis])
            if film:                                                                      # the faces of the film are walls
                top = border & (axis == 2)
                normal[top] = 0
                normal[top, 2] = -side[top]
                wall, border = wall | top, border & ~top
            i = np.flatnonzero(border)
            x[i, axis[i]] = -side[i] * half[axis[i]]
            i = np.flatnonzero(wall)
            if i.size:
                n = normal[i]
                rough = n + _directions(i.size, random)
                rough /= np.linalg.norm(rough, axis=1)[:, None]
                absorbed = np.ones(i.size, dtype=bool)
                if self.specularity > 0:
                    absorbed = random.random(i.size) >= self.specularity
                    mirror = d[i] - 2 * np.sum(d[i] * n, axis=1)[:, None] * n
                    rough = np.where(absorbed[:, None], rough, mirror)
                if self.walls == "thermal":
                    j = active[i[absorbed]]
                    left[j] = emitted(j.size) * random.exponential(size=j.size)
                d[i] = rough
                x[i] += 1e-9 * cell[0] * n
            points[active], directions[active] = x, d
            active = active[wall | border]
