"""Heat carried by the lattice, and what pores leave of it.

Phonons carry most of the heat in a semiconductor. Their mean free paths range from a nanometre to many micrometres, so pores
stop the long ones and hardly touch the short ones. Two things describe the crystal and the pores:

PhononSpectrum
    how much of the lattice thermal conductivity each mean free path carries. :func:`silicon_phonons` and
    :func:`silicon_germanium_phonons` are ready to use, and ``PhononSpectrum.from_phono3py`` reads any other material.
PorousLattice
    pores of the shapes that also scatter electrons in :class:`~ThermoElectric.scattering.oriented.OrientedInclusions`.

Two methods give the conductivity of the porous crystal. ``conductivity`` uses a closed formula and takes no time. It treats
every pore on its own. ``conductivity(..., method="walk")`` follows phonons through a periodic array of pores, which solves the
Boltzmann transport equation in the relaxation-time approximation for that array. Use it for closely packed pores.
``walk`` does this for one spectrum from collision to collision, also for walls that change the frequency, and gives the
statistical error. ``transport`` follows electrons through the same array.

Phonons are treated as particles. This holds while pores and their distances are larger than the wavelengths that carry
the heat, a few nanometres in silicon at room temperature. The same holds for electrons.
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
from .scattering.ellipsoid import is_ellipsoidal
from .transport import TransportResult, coefficients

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


#: Centres of the pores in one cell, in units of its edges. Pores that reach over the border are listed on both sides.
ARRAYS = {
    "square": np.zeros((1, 3)),
    "hexagonal": np.array([[0, 0, 0]] + [[x, y, 0] for x in (-0.5, 0.5) for y in (-0.5, 0.5)]),
    "fcc": np.array([[0, 0, 0]] + [np.roll([0, y, z], i) for i in range(3) for y in (-0.5, 0.5) for z in (-0.5, 0.5)]),
}
_NODES = np.array([0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0])                                   # mean free paths over the pitch


class PorousLattice:
    """Equal pores in a crystal, all turned the same way, for phonons and electrons.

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
    array : {"square", "hexagonal", "fcc"}
        How the pores are arranged. "square", the default, is a square lattice of long pores or a simple cubic one of closed ones.
        "hexagonal" is the closest packing of long pores and has one of its rows along x. "fcc" is the closest packing of spheres.

    Closely packed pores shade each other, which the closed formula leaves out. Above about 10 % porosity use
    ``method="walk"`` in ``suppression`` and ``conductivity``: it follows particles through the array once, for a few mean free
    paths, and keeps the result. This takes some seconds for each geometry, and nothing for each further spectrum.
    ``transport`` does the same for electrons.

    Examples
    --------
    >>> import ThermoElectric as te
    >>> pores = te.PorousLattice("sphere", (4e-9,), porosity=0.05)
    >>> silicon = te.silicon_phonons(300)
    >>> bool(pores.conductivity(silicon) < silicon.total / 4)
    True
    """

    #: Particles that ``method="walk"`` and ``transport`` follow. The statistical error is about 1 % with 12000.
    walkers = 12000

    def __init__(self, shape, dimensions, porosity, thickness=None, specularity=0.0, walls="elastic", array="square"):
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
        if array not in ARRAYS or array == ("fcc" if self.long else "hexagonal"):
            raise ValueError('array must be "square" or, for long pores, "hexagonal" and for closed ones "fcc"')
        self.array, self.film_share, self._tables = array, 1.0, {}
        if thickness is not None and not self.long:
            raise ValueError("a film needs long pores: give np.inf as the last length")

    def with_dead_layer(self, depth):
        """The same array, if a layer of this depth (m) under every surface conducts nothing.

        Oxide and the damage left by etching do this. They make the pores wider and a film thinner. The result still refers to the
        full thickness of the film, as in measurements. Transmission electron microscopy shows 1 to 3 nm of oxide on the walls of
        holes in silicon. The little heat that oxide conducts, about 1 W/(m K) times its share of the cross-section, is left out.
        """
        if depth < 0 or (self.thickness is not None and 2 * depth >= self.thickness):
            raise ValueError("the depth must be positive and leave a part of the film")
        if self.shape in ("sphere", "cylinder", "box"):
            grow = depth if self.shape == "sphere" else np.array([depth, 2 * depth]) if self.shape == "cylinder" else 2 * depth
            dimensions = np.array(self.dimensions) + grow
        else:                                                                                # every side moves out by the depth
            a, b = self.dimensions[:2]
            sides = 2 * np.hypot(a / 2, b) if self.shape == "prism" else b + np.hypot(a, b)
            larger = 1 + depth * (a + sides) / (a * b)
            dimensions = np.array([a * larger, b * larger, self.dimensions[2] + 2 * depth])
        volume = _surface(self.shape, tuple(dimensions))["volume"] / self.surface["volume"]
        if volume * self.porosity >= 1:
            raise ValueError("nothing is left between the pores")
        thickness = None if self.thickness is None else self.thickness - 2 * depth
        new = PorousLattice(self.shape, dimensions, volume * self.porosity, thickness, self.specularity, self.walls, self.array)
        new.film_share = self.film_share * (1.0 if thickness is None else thickness / self.thickness)
        return new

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

        Closed formulas for spheres and long cylinders (``effective_medium``). For other shapes and fcc arrays, Fourier's law is
        solved on a grid. A dead layer on the faces of a film counts as lost volume too.
        """
        phi = self.porosity
        if phi == 0:
            factor = np.ones(3)
        elif self.shape == "sphere" and self.array == "square":
            factor = np.full(3, effective_medium.spheres(phi, "cubic"))
        elif self.shape == "cylinder" and self.long:
            factor = np.array([effective_medium.cylinders_across(phi, self.array)] * 2 + [1 - phi])
        else:
            factor = self._fourier()
        return factor * self.film_share

    def suppression(self, mean_free_path, current="x", method="formula"):
        """Share of the conductivity that phonons with this mean free path (m) keep.

        ``method="formula"`` gives diffusive_factor / (1 + L / boundary_length). It treats every pore on its own.
        ``method="walk"`` keeps this form, with a length that depends on L and is taken from phonons followed through the array.
        """
        if method not in ("formula", "walk"):
            raise ValueError('method must be "formula" or "walk"')
        axis, path = AXES[current], np.asarray(mean_free_path, dtype=float)
        if method == "formula":
            return self.diffusive_factor[axis] / (1 + path / self.boundary_length[axis])
        if self.walls == "thermal":
            raise ValueError("thermal walls mix the mean free paths, so none has a conductivity of its own; use walk(spectrum)")
        return self._walked(path, axis)

    def conductivity(self, spectrum, current="x", method="formula"):
        """Lattice thermal conductivity of the porous crystal along ``current``, W/(m K). See ``suppression`` for ``method``."""
        if method == "walk" and self.walls == "thermal":
            return float(self.walk(spectrum)[0][AXES[current]])
        return float(np.sum(spectrum.conductivity * self.suppression(spectrum.mean_free_path, current, method)))

    # -------------------------------------------------------------- electrons
    def transport(self, model, temperature, density, current="x"):
        """Transport coefficients of electrons or holes in the porous crystal, with the lost volume included.

        At each energy, carriers with the mean free path of ``model`` are followed through the array, as phonons are with
        ``method="walk"``. They fly with the velocities of an ellipsoidal valley, change between the valleys when they are
        scattered in the crystal, and leave a rough wall in random directions with the same energy.

        The pores must be larger than the wavelength of the carriers, a few nm. Leave pores out of the ``model``. Mechanisms
        that carry momentum from one energy to another, such as polar optical phonons, are not supported.

        Parameters
        ----------
        model : TransportModel
            The crystal without pores.
        temperature, density : float or array
            As in ``TransportModel.solve``. ``density`` counts carriers per volume of the crystal between the pores. Traps on the
            walls may lower it.
        current : {"x", "y", "z"}

        Returns
        -------
        TransportResult
            Add the lattice with ``result.zt(pores.conductivity(phonons, method="walk"))``, without further factors.
        """
        band, axis, valley = model.material.band, AXES[current], None
        if is_ellipsoidal(band):
            valley = tuple(np.sqrt(band.conductivity_mass / m) for m in (band.longitudinal_mass, *[band.transverse_mass] * 2))
        t, n = np.broadcast_arrays(np.asarray(temperature, float), np.asarray(density, float))
        out = np.empty((5, t.size))
        for i, (ti, ni) in enumerate(zip(t.ravel(), n.ravel())):
            state = model.state(ti, ni)
            if any(len(m.transfers(state)) or m.collisions(state, state.energy[::5]) for m in model.scattering):
                raise ValueError("a mechanism of this model carries momentum between energies, which has no mean free path")
            kernel = model.kernel(state) * self._walked(state.velocity * model.lifetime(state), axis, valley)
            sign = -1 if model.material.carrier == "n" else 1
            out[:, i] = (state.fermi_level, *coefficients(state.energy, kernel, state.fermi_level, ti, sign, state.integrate))
        return TransportResult(t.copy(), n.copy(), *(row.reshape(t.shape) for row in out))

    # -------------------------------------------------------------- geometry of one cell
    @cached_property
    def pitch(self):
        """Distance between the centres of neighbouring pores, m."""
        if self.porosity == 0:
            return 2 * float(np.max(self.surface["size"][:2]))
        room = self.surface["volume"] / self.porosity                                        # for one pore
        if self.long:
            pitch = np.sqrt(room * (2 / np.sqrt(3) if self.array == "hexagonal" else 1))
        else:
            pitch = (4 * room) ** (1 / 3) / np.sqrt(2) if self.array == "fcc" else room ** (1 / 3)
        return float(pitch)

    @cached_property
    def cell(self):
        """Edges of the periodic box that holds one pore, or two of a hexagonal and four of an fcc array, m."""
        a = self.pitch
        edges = {"square": (a, a, a), "hexagonal": (a, np.sqrt(3) * a, a), "fcc": (np.sqrt(2) * a,) * 3}[self.array]
        cell = np.array([*edges[:2], self.thickness or edges[2]])
        if self.porosity > 0:
            box = cell * (1, 1, 0) if self.long else cell
            steps = np.stack(np.meshgrid(*[np.arange(-1, 2)] * 3, indexing="ij"), -1).reshape(-1, 3)
            apart = (steps[:, None] + ARRAYS[self.array]).reshape(-1, 3) * box
            apart = apart[np.linalg.norm(apart, axis=1) > 1e-9 * a]
            if self._overlap(apart).any():
                raise ValueError(f"the pores touch at this porosity: their centres are {a:.3g} m apart")
        return cell

    def _overlap(self, apart):
        """Whether two pores with their centres this far apart overlap."""
        s = self.surface
        if s["sphere"] is not None:
            return np.linalg.norm(apart, axis=1) < 2 * s["sphere"]
        if s["round"] is not None:
            side = np.hypot(apart[:, 0], apart[:, 1]) < 2 * s["round"]
            return side if self.long else side & (np.abs(apart[:, 2]) < s["size"][2])
        # convex shapes with flat sides are apart if one of their faces separates them
        along = apart @ s["normals"].T
        a, b = self.dimensions[:2]
        corners = {"box": [(-a, -b), (a, -b), (a, b), (-a, b)], "prism": [(-a, -b), (a, -b), (0, b)],
                   "right prism": [(-a, -b), (a, -b), (-a, b)]}[self.shape]
        ends = [0.0] if self.long else [-self.dimensions[2] / 2, self.dimensions[2] / 2]
        corners = np.array([(x / 2, y / 2, z) for x, y in corners for z in ends])
        reach = s["offsets"] + np.max(-corners @ s["normals"].T, axis=0)
        return np.all(np.abs(along) < reach * (1 - 1e-9), axis=1)

    def _inside(self, points):
        """Which points, relative to the centre of the cell, lie in a pore."""
        if self.porosity == 0:
            return np.zeros(len(points), dtype=bool)
        return np.any([self._inside_one(points - centre * self._shifts) for centre in ARRAYS[self.array]], axis=0)

    @property
    def _shifts(self):
        return self.cell * (1, 1, 0) if self.long else self.cell

    def _inside_one(self, points):
        s = self.surface
        if s["sphere"] is not None:
            return np.sum(points ** 2, axis=1) < s["sphere"] ** 2
        out = np.all(points @ s["normals"].T < s["offsets"], axis=1)
        return out if s["round"] is None else out & (np.sum(points[:, :2] ** 2, axis=1) < s["round"] ** 2)

    def _hit(self, points, directions):
        """Distance to the first pore (inf if the ray misses all) and the normal of the wall there."""
        if self.porosity == 0:
            return np.full(len(points), np.inf), np.zeros((len(points), 3))
        if self.surface["sphere"] is not None or (self.surface["round"] is not None and self.long):
            return self._hit_round(points, directions)
        distance, normal = self._hit_one(points, directions)
        for centre in ARRAYS[self.array][1:]:
            other, wall = self._hit_one(points - centre * self._shifts, directions)
            nearer = other < distance
            distance[nearer], normal[nearer] = other[nearer], wall[nearer]
        return distance, normal

    def _hit_round(self, points, directions):
        """The same for spheres and long cylinders, several times faster."""
        radius, axes = (self.surface["sphere"], 3) if self.surface["sphere"] is not None else (self.surface["round"], 2)
        x, d, centres = points.T[:axes], directions.T[:axes], ARRAYS[self.array][:, :axes] * self._shifts[:axes]
        square, along = sum(u * u for u in d), sum(u * v for u, v in zip(x, d))
        distance, which = np.full(len(points), np.inf), np.zeros(len(points), dtype=int)
        with np.errstate(divide="ignore", invalid="ignore"):
            for i, centre in enumerate(centres):
                b = along - sum(c * u for c, u in zip(centre, d) if c)
                root = b * b - square * (sum((u - c) ** 2 for c, u in zip(centre, x)) - radius ** 2)
                hit = (root > 0) & (b < 0)                                                   # ahead, and coming closer
                t = np.where(hit, (-b - np.sqrt(np.where(hit, root, 0))) / square, np.inf)
                nearer = (t > -1e-9 * self.cell[0]) & (t < distance)
                distance[nearer], which[nearer] = t[nearer], i
        distance, normal, wall = np.maximum(distance, 0), np.zeros((len(points), 3)), np.isfinite(distance)
        normal[wall, :axes] = ((x + d * np.where(wall, distance, 0)).T - centres[which])[wall] / radius
        return distance, normal

    def _hit_one(self, points, directions):
        """The same for one pore at the origin."""
        s, n = self.surface, len(points)
        start, stop, normal = np.full(n, -np.inf), np.full(n, np.inf), np.zeros((n, 3))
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
        """Fourier's law on a grid of one periodic cell."""
        edges = self.cell / self.cell[0]                       # one cell may be longer along y, with more points there
        n = np.array([160, 160 * round(np.ceil(edges[1])), 1]) if self.long else np.full(3, 56 if self.array == "fcc" else 40)
        fine = n / np.where([True, True, not self.long], edges, 1)
        grid = np.stack(np.meshgrid(*[(np.arange(m) + 0.5) / m - 0.5 for m in n], indexing="ij"), axis=-1)
        solid = ~self._inside((grid * self.cell).reshape(-1, 3)).reshape(n)
        index, open_, out = np.arange(solid.size).reshape(n), [], np.full(3, 1 - self.porosity)
        for axis in range(3):
            open_.append((solid & np.roll(solid, -1, axis)).ravel())
        rows, columns, values = [], [], []
        for axis in range(3):
            i, j = index.ravel()[open_[axis]], np.roll(index, -1, axis).ravel()[open_[axis]]
            w = np.full(i.size, fine[axis] ** 2)
            rows += [i, j, i, j]
            columns += [j, i, i, j]
            values += [-w, -w, w, w]
        matrix = coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
                            shape=(solid.size, solid.size)).tocsr()
        waves = np.stack(np.meshgrid(*[2 * f * np.sin(np.pi * np.arange(m) / m) for m, f in zip(n, fine)], indexing="ij"))
        free = np.sum(waves ** 2, axis=0)                                     # the same problem without a pore, solved by FFT
        free[0, 0, 0] = np.inf
        guess = LinearOperator(matrix.shape, lambda b: np.fft.ifftn(np.fft.fftn(b.reshape(n)) / free).real.ravel())
        kept = 1 - solid.mean()
        for axis in range(2 if self.long else 3):
            flow = open_[axis].reshape(n) * fine[axis]                                 # flux of a unit gradient through each face
            solution, failed = cg(matrix, (flow - np.roll(flow, 1, axis)).ravel(), rtol=1e-5, maxiter=2000, M=guess)
            if failed:
                raise RuntimeError("Fourier's law did not converge for this pore")
            solution = solution.reshape(n)
            step = 1 + (np.roll(solution, -1, axis) - solution) * fine[axis]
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
        lag = max(int(np.ceil(0.5 * self.pitch ** 2 / length2)), 1)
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
            self._fly(points, _directions(walkers, random), left, position, random, emitted if self.walls == "thermal" else None)
        track = np.array(track)
        lag = max(lag // every, 1)
        lag = min(lag, (len(track) - 1) // 2)
        far, near = track[2 * lag:] - track[:-2 * lag], track[lag:] - track[:-lag]
        groups = np.array_split(np.arange(walkers), 20)
        slope = np.array([np.mean(far[:, g] ** 2, axis=(0, 1)) - np.mean(near[:, g] ** 2, axis=(0, 1)) for g in groups])
        values = 1.5 * solid * self.film_share * total * slope / (lag * every)
        value, error = values.mean(axis=0), values.std(axis=0, ddof=1) / np.sqrt(len(groups))
        if self.thickness is not None:
            value[2] = error[2] = np.nan
        return value, error

    def _walked(self, path, axis, valley=None):
        """Suppression from the walk. ``valley`` holds the speeds along the axes of an ellipsoidal valley over the mean one."""
        if self.porosity == 0 and self.thickness is None:
            return np.ones_like(path)
        if valley not in self._tables:
            self._tables[valley] = self._tabulate(valley)
        lengths, factor = self._tables[valley][axis], self.diffusive_factor[axis]
        x, known = np.log(np.maximum(path, 1e-300) / self.pitch), np.log(_NODES)
        length = np.interp(x, known, lengths)
        # in long gaps between pores the length grows with the logarithm of the mean free path
        slope = max(np.polyfit(known[-3:], lengths[-3:], 1)[0], 0)
        length = np.where(x > known[-1], length + slope * (x - known[-1]), length)
        return factor / (1 + path / length)

    def _tabulate(self, valley, seed=0):
        """The length l in suppression = diffusive_factor / (1 + L / l), for each axis and each mean free path in ``_NODES``."""
        random, factor = np.random.default_rng(seed), self.diffusive_factor
        kept = np.array([self._spread(x * self.pitch, self.walkers, random, valley) for x in _NODES]).T * self.film_share
        round_ = self.shape in ("sphere", "cylinder")                                        # x and y, or all three, are alike
        if round_:
            alike = slice(3) if self.shape == "sphere" and self.array != "hexagonal" else slice(2)
            kept[alike] = kept[alike].mean(axis=0)
        lengths = _NODES * self.pitch / np.maximum(factor[:, None] / np.maximum(kept, 1e-12) - 1, 1e-9)
        # at the shortest mean free path the walls change little, and the length magnifies the noise of that little
        lengths[:, 0] = np.clip(lengths[:, 0], lengths[:, 1] / 1.5, lengths[:, 1] * 1.5)
        return lengths

    def _spread(self, path, walkers, random, valley=None):
        """Conductivity along x, y and z over that of the solid crystal, from walkers with one mean free path.

        The distance covered is recorded in steps of time rather than collisions. For long mean free paths, this takes far fewer
        steps. The speed is 1, on average over the directions.
        """
        # long enough to pass many pores and, as far as this matters, to forget the first direction
        lag = self.pitch * max(0.75 * self.pitch / path, min(3 * path / self.pitch, 40), 3)

        def turn(n):
            if valley is None:
                return _directions(n, random), None
            axes = (np.arange(3) + random.integers(3, size=n)[:, None]) % 3                  # a valley along x, y or z
            scale = np.array(valley)[axes]
            return _directions(n, random) * scale, scale

        points = np.zeros((0, 3))
        while len(points) < walkers:
            new = (random.random((2 * walkers, 3)) - 0.5) * self.cell
            points = np.concatenate([points, new[~self._inside(new)]])[:walkers]
        directions, scale = turn(walkers)
        left, position, track = path * random.exponential(size=walkers), np.zeros((walkers, 3)), [np.zeros((walkers, 3))]
        for _ in range(10):
            clock, active = np.full(walkers, lag / 2), np.arange(walkers)
            while active.size:
                step = np.minimum(left[active], clock[active])
                x, d, moved = points[active], directions[active], position[active]
                self._fly(x, d, step.copy(), moved, random, None, None if scale is None else scale[active])
                points[active], directions[active], position[active] = x, d, moved
                left[active] -= step
                clock[active] -= step
                active = active[clock[active] > 0]
                left[active] = path * random.exponential(size=active.size)
                new, size = turn(active.size)
                directions[active] = new
                if scale is not None:
                    scale[active] = size
            track.append(position.copy())
        track = np.array(track)
        far, near = track[6:] - track[:-6], track[2:] - track[:-2]                           # three lags and one
        slope = np.mean(far ** 2, axis=(0, 1)) - np.mean(near ** 2, axis=(0, 1))
        return (1 - self.porosity) * 3 * slope / (2 * 2 * lag * path)

    def _fly(self, points, directions, left, position, random, emitted, scale=None):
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
                if scale is not None:                                                        # as seen in the round valley
                    size = scale[active[i]]
                    n = n * size
                    n /= np.linalg.norm(n, axis=1)[:, None]
                    d[i] /= size
                rough = n + _directions(i.size, random)
                rough /= np.linalg.norm(rough, axis=1)[:, None]
                absorbed = np.ones(i.size, dtype=bool)
                if self.specularity > 0:
                    absorbed = random.random(i.size) >= self.specularity
                    mirror = d[i] - 2 * np.sum(d[i] * n, axis=1)[:, None] * n
                    rough = np.where(absorbed[:, None], rough, mirror)
                if emitted is not None:
                    j = active[i[absorbed]]
                    left[j] = emitted(j.size) * random.exponential(size=j.size)
                d[i] = rough if scale is None else rough * size
                x[i] += 1e-9 * cell[0] * normal[i]
            points[active], directions[active] = x, d
            active = active[wall | border]
