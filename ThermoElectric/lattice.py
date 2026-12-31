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
from dataclasses import dataclass, replace
from functools import cached_property

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, cg

from . import effective_medium
from .constants import HBAR, K_B, Q
from .datasets import path as data_path

AXES = {"x": 0, "y": 1, "z": 2}
SHAPES = ("sphere", "box", "cylinder", "prism", "right prism")


# ------------------------------------------------------------------ phonons of the crystal
#: Atomic masses in g/mol, and tetrahedral covalent radii in Angstrom (Pauling).
ATOMS = {"Si": (28.0855, 1.17), "Ge": (72.63, 1.22), "B": (10.81, 0.88), "Al": (26.982, 1.26), "Ga": (69.723, 1.26),
         "P": (30.974, 1.10), "As": (74.922, 1.18), "Sb": (121.76, 1.36)}

#: Weight of the strain around an impurity atom against its mass difference. Asheghi et al., J. Appl. Phys. 91, 5079 (2002),
#: use 31 for boron and phosphorus in silicon (from their Table II); Vining (1991) uses 39 for silicon-germanium.
STRAIN = 31.0

_MODES = ("frequency", "wave_number", "speed", "states", "branch")


def dopant_variance(element, density, material):
    r"""Strength with which dopant atoms scatter phonons, for :meth:`PhononSpectrum.with_point_defects`.

    .. math:: \Gamma = c\left[\left(\frac{\Delta M}{M}\right)^2 + 31\left(\frac{\Delta R}{R}\right)^2\right]

    c is the share of the atoms that are dopants, M the mass and R the covalent radius. In an alloy, M and R are the averages of
    the host.

    Parameters
    ----------
    element : str
        "B", "Al", "Ga", "P", "As" or "Sb".
    density : float
        Dopant atoms per volume, 1/m^3, whether ionized or not.
    material : Material
        Host with the structure of diamond. ``lattice_constant`` and ``alloy_fraction`` (germanium) are used.
    """
    if element not in ATOMS:
        raise ValueError(f"unknown dopant {element!r}; choose from {', '.join(ATOMS)}")
    a, = material.need("lattice_constant")
    host = (1 - material.alloy_fraction) * np.array(ATOMS["Si"]) + material.alloy_fraction * np.array(ATOMS["Ge"])
    mass, radius = np.array(ATOMS[element]) / host - 1
    return density * a ** 3 / 8 * (mass ** 2 + STRAIN * radius ** 2)


@dataclass(frozen=True)
class PhononSpectrum:
    """Lattice thermal conductivity, split by the mean free path of the phonons.

    The first three fields are enough for pores and grains. The others describe the phonons themselves. Dopants need them, because
    dopants stop some frequencies more than others.

    Parameters
    ----------
    mean_free_path : array
        m.
    conductivity : array
        Part of the lattice thermal conductivity that these phonons carry, W/(m K). The sum is the conductivity of the crystal.
    temperature : float
        K.
    frequency, wave_number, speed : array, optional
        Hz, 1/m (from the centre of the Brillouin zone) and m/s (group velocity).
    states : array, optional
        Density of phonon states of all branches at this frequency, normalized so that its integral over the frequency is 1, 1/Hz.
    branch : array of int, optional
        1 and 2 for transverse acoustic, 3 for longitudinal acoustic, and higher numbers for optical phonons.
    """

    mean_free_path: np.ndarray
    conductivity: np.ndarray
    temperature: float = np.nan
    frequency: np.ndarray | None = None
    wave_number: np.ndarray | None = None
    speed: np.ndarray | None = None
    states: np.ndarray | None = None
    branch: np.ndarray | None = None

    def __post_init__(self):
        path, part = (np.atleast_1d(np.asarray(x, dtype=float)) for x in (self.mean_free_path, self.conductivity))
        if path.shape != part.shape or path.ndim != 1 or np.any(path <= 0) or np.any(part < 0):
            raise ValueError("mean_free_path needs positive numbers, and conductivity as many that are not negative")
        order = np.argsort(path)
        object.__setattr__(self, "mean_free_path", path[order])
        object.__setattr__(self, "conductivity", part[order])
        for name in _MODES:
            value = getattr(self, name)
            if value is not None:
                value = np.atleast_1d(np.asarray(value))
                if value.shape != path.shape:
                    raise ValueError(f"{name} needs one number for each mean free path")
                object.__setattr__(self, name, value[order])

    @property
    def total(self):
        """Lattice thermal conductivity of the crystal, W/(m K)."""
        return float(self.conductivity.sum())

    def accumulation(self, mean_free_path):
        """Conductivity carried by phonons with a mean free path up to this one (m), W/(m K)."""
        steps = np.concatenate([[0], np.cumsum(self.conductivity)])
        return steps[np.searchsorted(self.mean_free_path, mean_free_path, side="right")]

    # -------------------------------------------------------------- more scattering
    def _need(self, *names):
        missing = [n for n in names if getattr(self, n) is None]
        if missing:
            raise ValueError(f"this spectrum has no {', '.join(missing)}, which this kind of scattering needs")
        return [getattr(self, n) for n in names]

    def with_scattering(self, rate):
        """The same crystal with one more way to scatter phonons: ``rate`` in 1/s for each entry of ``frequency``."""
        speed, = self._need("speed")
        return self._shorter(1 / (1 + self.mean_free_path * np.asarray(rate) / speed))

    def _shorter(self, factor):
        return replace(self, mean_free_path=self.mean_free_path * factor, conductivity=self.conductivity * factor)

    def with_grains(self, size):
        """The same crystal with grains of this size (m), whose boundaries scatter all phonons: 1/L' = 1/L + 1/size."""
        return self._shorter(1 / (1 + self.mean_free_path / size))

    def with_dopants(self, carriers, element, density=None):
        """The same crystal, doped: its phonons are scattered by the dopant atoms and by the free carriers.

        Parameters
        ----------
        carriers : CarrierState
            From ``model.state(temperature, density)``, at the temperature of this spectrum.
        element : str
            "P", "As" or "Sb" for electrons, "B", "Al" or "Ga" for holes.
        density : float, optional
            Dopant atoms per volume, 1/m^3. By default there is one for each carrier.

        Examples
        --------
        >>> import ThermoElectric as te
        >>> electrons = te.bulk_silicon_model().state(300, 1e26)
        >>> doped = te.silicon_phonons(300).with_dopants(electrons, "P")
        >>> 0.5 < doped.total / te.silicon_phonons(300).total < 0.7
        True
        """
        atoms = dopant_variance(element, carriers.density if density is None else density, carriers.material)
        rate = self.point_defect_rate(atoms) + self.carrier_rate(carriers)
        return self.with_scattering(rate)

    def with_point_defects(self, variance):
        """The same crystal with foreign atoms of this mass variance, see :meth:`point_defect_rate`."""
        return self.with_scattering(self.point_defect_rate(variance))

    def with_carriers(self, carriers):
        """The same crystal with free electrons or holes, see :meth:`carrier_rate`."""
        return self.with_scattering(self.carrier_rate(carriers))

    def point_defect_rate(self, variance):
        r"""Rate at which randomly placed foreign atoms scatter phonons, 1/s (Tamura, Phys. Rev. B 27, 858 (1983)).

        .. math:: \frac{1}{\tau} = \frac{\pi}{6}\Gamma\omega^2 g(\omega)

        with the number of phonon states per atom g and the variance :math:`\Gamma=\sum_i c_i(1-M_i/\bar M)^2`.
        ``dopant_variance`` gives it for dopants, with the strain around them. At low frequency the rate grows as the fourth
        power of the frequency.
        """
        frequency, states = self._need("frequency", "states")
        # an atom has three states, so g(omega) = 3 states / (2 pi)
        return np.pi / 6 * variance * (2 * np.pi * frequency) ** 2 * 3 * states / (2 * np.pi)

    def carrier_rate(self, carriers):
        r"""Rate at which free carriers absorb acoustic phonons, minus the rate at which they emit them, 1/s.

        For a phonon with the wave vector q and the frequency :math:`\omega`, the golden rule gives for each valley

        .. math:: \frac{1}{\tau} = \frac{D^2q^2}{2\pi\rho\omega q'}\int_{E_q}^\infty
                  \left[k\frac{dk}{dE}\right]_E\left[k\frac{dk}{dE}\right]_{E+\hbar\omega}[f(E)-f(E+\hbar\omega)]\,dE

        Below the energy :math:`E_q` a carrier cannot take up the momentum of the phonon, so carriers stop only phonons with
        wave numbers up to about twice their own. In an ellipsoidal valley, q' is the length of q after the valley is stretched
        to a sphere. The rate is averaged over all directions of q.

        The potential D is :math:`\Xi_d+\Xi_u\cos^2\theta` for longitudinal phonons and
        :math:`\Xi_u\sin\theta\cos\theta` for transverse ones (Herring & Vogt 1956), with the ``dilatation_potential`` and the
        ``shear_potential`` of the material. Without them, D is the ``acoustic_deformation_potential``, for longitudinal phonons
        only. That is the case for ``silicon_holes``, so the effect of holes is underestimated. Screening by the carriers, optical
        phonons, and phonons that move a carrier to another valley are left out.
        """
        frequency, wave, branch = self._need("frequency", "wave_number", "branch")
        if np.isfinite(self.temperature) and abs(carriers.temperature - self.temperature) > 0.5:
            raise ValueError(f"the carriers are at {carriers.temperature:g} K and the phonons at {self.temperature:g} K")
        material, band = carriers.material, carriers.band
        rho, = material.need("mass_density")
        dilatation, shear = material.dilatation_potential, material.shear_potential
        if dilatation is None or shear is None:
            dilatation, shear = *material.need("acoustic_deformation_potential"), 0.0
        long, wide = getattr(band, "longitudinal_mass", 1.0), getattr(band, "transverse_mass", 1.0)
        kt, mu = K_B * carriers.temperature, carriers.fermi_level
        top = getattr(band, "energy_max", np.inf)
        e = np.linspace(0, np.sqrt(min(max(mu, 0) + 25 * kt, top)), 1501)[1:] ** 2

        def curvature(energy):                                                               # k dk/dE, 1/(m^2 eV)
            return 2 * np.pi ** 2 * band.dos_per_valley(energy) / band.wavevector(energy)

        k, here = band.wavevector(e), curvature(e)
        cosine, weight = np.polynomial.legendre.leggauss(16)
        cosine, weight = cosine[8:] ** 2, weight[8:]                                         # squares, on one half of the sphere
        stretch = np.sqrt((long * wide ** 2) ** (1 / 3) * (cosine / long + (1 - cosine) / wide))
        potential = {3: (dilatation + shear * cosine) ** 2, 1: shear ** 2 * cosine * (1 - cosine) / 2}
        rate = np.zeros_like(frequency)
        for i in np.flatnonzero(branch <= 3):
            square = potential[3 if branch[i] == 3 else 1]
            quantum = 2 * np.pi * HBAR * frequency[i]                                        # eV
            final = np.minimum(e + quantum, top)
            k2 = band.wavevector(final)
            taken = 1 / (1 + np.exp((e - mu) / kt)) - 1 / (1 + np.exp((e + quantum - mu) / kt))
            y = here * curvature(final) * taken * (e + quantum <= top)
            area = np.diff(e) * (y[1:] + y[:-1]) / 2
            above = np.append(np.cumsum(area[::-1])[::-1], 0)                                # integral from each energy up
            q = wave[i] * stretch
            # both ends of the triangle rule |k - k'| < q < k + k'; k' - k falls and k' + k rises with the energy
            low = np.maximum(np.interp(q, k + k2, e, left=0, right=np.inf), np.interp(-q, k - k2, e, left=0, right=np.inf))
            part = np.interp(low, e, above, right=0)
            rate[i] = np.sum(weight * square * part / stretch) * wave[i] / (2 * np.pi * rho * 2 * np.pi * frequency[i])
        return rate * band.valleys * Q                       # D^2 in eV^2 and dE in eV, each k dk/dE per eV: one Q is left

    @classmethod
    def from_phono3py(cls, path, temperature):
        """Read a ``kappa-m*.hdf5`` file of phono3py at the nearest temperature in it. Needs ``h5py``.

        Mean free paths and conductivities are those of the relaxation-time approximation, averaged over the three directions.
        Foreign atoms can be added with ``with_point_defects``. Free carriers cannot, as the file has no wave numbers.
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
            modes = {}
            if "frequency" in f and "weight" in f:
                frequency, weight = f["frequency"][:], f["weight"][:][:, None] * np.ones(rate.shape)
                count, edges = np.histogram(frequency, bins=60, range=(0, frequency.max() * 1.001), weights=weight)
                states = np.interp(frequency, (edges[1:] + edges[:-1]) / 2, count / weight.sum() / np.diff(edges))
                modes = dict(frequency=frequency * 1e12, states=states * 1e-12, speed=speed,
                             branch=np.arange(1, rate.shape[1] + 1) * np.ones(rate.shape, dtype=int))
        keep = (rate > 0) & (speed > 0) & (part > 0)
        return cls(speed[keep] / (4 * np.pi * rate[keep] * 1e12), part[keep], kelvin, **{n: x[keep] for n, x in modes.items()})

    def binned(self, edges):
        """Merge phonons into the shares of the conductivity between ``edges``, which run from 0 to 1.

        The result has mean free paths and conductivities only, so add dopants first.
        """
        share = np.concatenate([[0], np.cumsum(self.conductivity) / self.total])
        # integral of 1/L over the share, so that every bin keeps its part of the ballistic limit
        inverse = np.concatenate([[0], np.cumsum(self.conductivity / self.mean_free_path) / self.total])
        width = np.diff(edges)
        return PhononSpectrum(width / np.diff(np.interp(edges, share, inverse)), width * self.total, self.temperature)


def _tabulated(name, temperature):
    """A spectrum from the package data: one row for each group of phonons, with a mean free path in nm at each temperature."""
    file = data_path("phonons", name)
    table = np.genfromtxt(file, delimiter=",", skip_header=1)
    with open(file) as f:
        kelvin = np.array([float(x) for x in f.readline().split(",")[6:]])
    if not kelvin[0] <= temperature <= kelvin[-1]:
        raise ValueError(f"the table runs from {kelvin[0]:g} to {kelvin[-1]:g} K")
    branch, frequency, wave, speed, number, states = table[:, :6].T
    path = 1e-9 * np.exp([np.interp(np.log(temperature), np.log(kelvin), row) for row in np.log(table[:, 6:])])
    z = 2 * np.pi * HBAR * frequency * 1e12 / (K_B * temperature)
    heat = K_B * Q * (z / (2 * np.sinh(z / 2))) ** 2                                         # J/K for each state
    return PhononSpectrum(path, heat * number * 1e27 * speed * path / 3, float(temperature), frequency=frequency * 1e12,
                          wave_number=wave * 1e9, speed=speed, states=states * 1e-12, branch=branch.astype(int))


#: Measured thermal conductivity of pure silicon, W/(m K) (handbook values after Ho, Powell & Liley).
SILICON = ((300, 400, 600, 800, 1000, 1200, 1500), (148, 98.9, 61.9, 42.2, 31.2, 25.7, 22.7))


def _mass_variance(amounts):
    """Variance of the mass for pairs of a share and a mass."""
    mean = sum(share * mass for share, mass in amounts)
    return sum(share * (1 - mass / mean) ** 2 for share, mass in amounts)


def _collide(spectrum, variance, factor):
    """Phonons that meet each other more often by this factor. The scattering by masses of this variance stays as it is."""
    speed, = spectrum._need("speed")
    collisions = np.maximum(speed / spectrum.mean_free_path - spectrum.point_defect_rate(variance), 0)
    return spectrum.with_scattering((factor - 1) * collisions)


def _as_measured(spectrum, variance):
    """Phonons that meet each other as often as in silicon with the measured conductivity."""
    silicon, t = silicon_phonons(spectrum.temperature), spectrum.temperature
    isotopes = _mass_variance(((0.92223, 27.977), (0.04685, 28.976), (0.03092, 29.974)))
    target = np.exp(np.interp(np.log(t), *np.log(SILICON)))
    factor = brentq(lambda x: _collide(silicon, isotopes, x).total - target, 0.5, 2)
    return _collide(spectrum, isotopes if variance is None else variance, factor)


def silicon_phonons(temperature, measured=False):
    """Phonons of pure, single-crystalline silicon with natural isotopes, 300 to 1300 K, as a :class:`PhononSpectrum`.

    Calculated from first principles with phono3py, nothing fitted: see ``examples/phonon_spectra.py``. The conductivity is about
    5 % below the measured one at 300 K and 11 % above it at 800 K. For doped silicon, add ``with_dopants``.

    With ``measured=True``, phonons meet each other more or less often by one factor for all of them, 0.93 at 300 K and 1.2 at
    1000 K, so that the conductivity is the measured one.
    """
    spectrum = _tabulated("silicon.csv", temperature)
    return _as_measured(spectrum, None) if measured else spectrum


def silicon_germanium_phonons(temperature, germanium=0.3, measured=False):
    """Phonons of an undoped Si-Ge crystal with 20 or 30 % germanium, 300 to 1300 K, as a :class:`PhononSpectrum`.

    As :func:`silicon_phonons`, with the forces between those of silicon and germanium and the mass difference as a scatterer.
    Slow phonons meet each other more often than in a crystal of equal masses, because light and heavy atoms sit in random
    places: see ``examples/alloy_phonons.py``. Long mean free paths, some above a millimetre, carry most of the heat, so grains
    count even if they are large: use ``with_grains`` for a sintered sample, and also for the size of a small crystal.

    First-principles silicon conducts 20 % too much heat at 1000 K, and the alloy inherits part of this. With ``measured=True``,
    phonons meet each other as often as in silicon with the measured conductivity. Nothing is fitted to the alloy. We recommend
    it above 700 K, see ``examples/hot_doped_alloy.py``.
    """
    if germanium not in (0.2, 0.3):
        raise ValueError("germanium must be 0.2 or 0.3")
    spectrum = _tabulated(f"silicon_germanium_{100 * germanium:.0f}.csv", temperature)
    if not measured:
        return spectrum
    return _as_measured(spectrum, _mass_variance(((1 - germanium, ATOMS["Si"][0]), (germanium, ATOMS["Ge"][0]))))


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
