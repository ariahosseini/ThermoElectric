r"""Grains in series with their boundaries.

A boundary that blocks the current is not one more scatterer inside the grain. Electrons cross the grain, meet the barrier, pass
over or through it, and exchange energy with the lattice before they meet the next one. This is solved in three steps.

1. **The barrier** (:class:`GrainBarrier`). The wave equation gives the probability to pass a flat barrier, or the bent bands
   around trapped charge, including tunnelling. Only the energy of the motion across the boundary helps to pass. Its mass depends
   on how the valley is turned to the boundary, so the result is averaged over all orientations. :class:`GrainLayer` calculates
   the barrier of a thin layer from Poisson's equation instead of taking its height and width as input.
2. **The interface.** At each energy, a boundary conducts like an interface between two crystals (Landauer),

   .. math:: K(E) = \frac{D\,\langle|v_n|\rangle}{2}\,
             \frac{\bar{\mathcal T}}{1-\bar{\mathcal T}}\left(-\frac{\partial f}{\partial E}\right)

   This holds if electrons arrive from random directions. A barrier that lets most electrons pass stops mainly those that fly
   almost along it and carry little current. The Boltzmann equation around one boundary corrects K for this (:func:`_resistance`).

   Collisions inside a barrier of width w add the resistance w / G_b - w / G to 1 / K. G_b is the conductance of the crystal at
   the kinetic energy that electrons have left in the barrier.

3. **The grain** (:class:`PolycrystalModel`). Between two boundaries at a distance L, electrons diffuse and exchange energy with
   phonons. With G(E) = D v^2 tau / 3 (-df/dE) and the exchange operator M, the departure chi(E, x) from local equilibrium obeys

   .. math:: \frac{d}{dx}\left[G\,\frac{d\chi}{dx}\right] = M\chi,\qquad
             G\left(F-\frac{d\chi}{dx}\right)=2K\chi\quad\text{at } x=L/2

   where x = 0 is the middle of the grain and F(E) is 1 for a field and E - E_F for a temperature gradient. chi is positive where
   electrons pile up in front of a barrier. The modes of M give the solution in closed form (:class:`GrainEquation`).

   Collisions between electrons (:class:`~ThermoElectric.ElectronElectronCollisions`) add to M. They also hand momentum from one
   energy to another, so the current at one energy depends on the force at all others, and G becomes a symmetric matrix.

Without energy exchange this is a sum of resistances at each energy, 1/G + 1/(K L). With complete exchange it is one sum of
resistances for all electrons together, and the grain keeps its own Seebeck coefficient.
"""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss

from .bands import EllipsoidalBand
from .constants import EPS_0, HBAR_J, M_E, Q
from .electrostatics import AlignedLayer, align_layer
from .scattering.ellipsoid import normal_masses
from .transport import STEP, TINY, TransportModel, TransportResult, coefficients, grid_weight

SLICES = 32                 # flat steps that represent a curved barrier
EDGE = 2.5                  # how far electrons reach into the edges of a barrier; the tests solve the wave equation for this
SLICE = 0.125e-9            # m; the same for a barrier from Poisson's equation, or longer if it is wider than 200 of them
FLAT = 1e-3                 # eV; such a barrier ends where the bands of the grain are bent by less than this
DIRECTIONS = 32             # of electrons that fly to a boundary, for each orientation of the valleys
ORIENTATIONS = 4


@dataclass(frozen=True)
class GrainBarrier:
    """Potential barrier at a grain boundary.

    Parameters
    ----------
    height : float
        Top of the barrier above the band edge in the grain, eV.
    width : float
        Full width, m.
    shape : {"rectangular", "depletion"}
        A thin layer of another phase or of disordered material, or the parabolic band bending on both sides of trapped charge.
    coverage : float
        Share of the boundary that the barrier covers. The rest lets every electron pass. The open patches must be closer to each
        other than the mean free path, or the current has to squeeze through them, which adds a resistance that is not included.
    """

    height: float
    width: float
    shape: str = "rectangular"
    coverage: float = 1.0

    def __post_init__(self):
        if self.height < 0 or self.width <= 0:
            raise ValueError("height must not be negative and width must be positive")
        if self.shape not in ("rectangular", "depletion"):
            raise ValueError("shape must be 'rectangular' or 'depletion'")
        if not 0 <= self.coverage <= 1:
            raise ValueError("coverage must be between 0 and 1")

    @classmethod
    def from_traps(cls, trap_density, doping, dielectric_constant, coverage=1.0):
        """Barrier of ``trap_density`` electrons per m^2 at the boundary, facing ionized dopants of density ``doping`` (1/m^3).

        Height e N_t^2 / (8 eps N_d) and width N_t / N_d, for grains wider than that and all dopants bare within it.
        """
        height = Q * trap_density ** 2 / (8 * EPS_0 * dielectric_constant * doping)
        return cls(height, trap_density / doping, "depletion", coverage)

    def profile(self):
        """Heights (eV) of flat slices and their common thickness (m)."""
        if self.shape == "rectangular":
            return np.array([self.height]), self.width
        x = (np.arange(SLICES) + 0.5) / SLICES * 2 - 1
        return self.height * (1 - np.abs(x)) ** 2, self.width / SLICES

    def collisions(self, band, energy, conductance):
        """Resistance in m per ``conductance`` that collisions inside the barrier add to those in the same length of the grain.

        ``conductance`` gives D v^2 tau / 3 at a kinetic energy in eV. Electrons above the barrier have only the kinetic energy
        E - V there. Waves also reach a short way into the edges of the barrier, which keeps the resistance finite at its top.
        """
        e = np.maximum(np.atleast_1d(np.asarray(energy, dtype=float)), 1e-9)
        heights, thickness = self.profile()
        if self.height == 0:
            return np.zeros(e.size)
        reach = EDGE * HBAR_J * np.sqrt(self.height / (2 * band.conductivity_mass * M_E * Q)) / self.width
        out = np.zeros(e.size)
        for v, inside in zip(heights, self._materials(heights.size, thickness, conductance)):
            above = e > v
            out[above] += thickness / inside(e[above] - v + reach * max(v, 0) / self.height)
            out[above] -= thickness / conductance(e[above])
        return np.maximum(out, 0)

    def _materials(self, number, thickness, conductance):
        """``conductance`` of the material in each slice: that of the grain."""
        return [conductance] * number

    def transmission(self, band, energy, order=32, added=0.0):
        """Probability to pass, averaged over the directions of flight and the orientations of the boundary.

        ``added`` is a resistance in units of that of a contact which lets every electron pass: T becomes T / (1 + added T).
        """
        node, weight = leggauss(order)
        share, weight = (node + 1) / 2, weight / 2              # share of the energy in the motion across, even over the flux
        _check(band)
        inverse, flux = normal_masses(band)
        passed = np.einsum("emc,m,c->e", self._pass(band, energy, np.sqrt(share), inverse), flux / flux.sum(), weight)
        out = 1 - self.coverage * (1 - passed / (1 + added * passed))
        return out if np.ndim(energy) else float(out[0])

    def transmission_by_direction(self, band, energy, cosine, inverse_mass):
        """Probability to pass for every energy, orientation of the valley and direction of flight: an array with three axes.

        ``inverse_mass`` belongs to the motion across the boundary, in electron masses. ``cosine`` squared is the share of the
        energy in this motion, so in a spherical valley ``cosine`` is that of the angle to the normal.
        """
        return 1 - self.coverage * (1 - self._pass(band, energy, cosine, inverse_mass))

    def _pass(self, band, energy, cosine, inverse_mass):
        """The same from the wave equation alone, for a boundary that the barrier covers completely."""
        _check(band)
        e = np.maximum(np.atleast_1d(np.asarray(energy, dtype=float)), 1e-9)
        heights, thickness = self.profile()
        total = _gamma(band, e)[:, None]
        along = total * (1 - cosine ** 2)                       # part in the motion along the boundary, which is conserved
        passed = np.empty((e.size, len(inverse_mass), cosine.size))
        for i, one in enumerate(inverse_mass):
            scale = 2 * M_E * Q / (one * HBAR_J ** 2)           # k^2 per eV for the mass across the boundary
            outside = np.sqrt(scale * total) * cosine
            wave, slope = np.ones(along.shape, dtype=complex), 1j * outside
            for v in heights[::-1]:                             # from the transmitted wave back to the incoming one
                inside = np.sqrt(scale * (_gamma(band, e - v)[:, None] - along) + 1e-3j)
                c, s = np.cos(inside * thickness), np.sin(inside * thickness)
                wave, slope = wave * c - slope * s / inside, slope * c + wave * inside * s
            passed[:, i] = np.clip(4 / np.abs(wave + slope / (1j * outside)) ** 2, 0, 1)
        return passed


@dataclass(frozen=True)
class GrainLayer:
    """A thin layer between two grains. Its barrier follows from Poisson's equation at the temperature and density of the grains.

    Carriers from the grains spill into a layer that has fewer dopants, and their charge raises the band edge there. Pass the
    layer to :class:`PolycrystalModel` as ``boundary``. :meth:`bands` shows the barrier.

    >>> import ThermoElectric as te
    >>> crystal = te.bulk_silicon_model()
    >>> layer = te.GrainLayer(thickness=5e-9, scattering=[te.AcousticPhonons(), te.IntervalleyPhonons()])   # undoped silicon
    >>> bands = layer.bands(crystal.state(500, 3e26))
    >>> round(bands.height, 3), round(bands.width * 1e9, 1)                                                  # eV, nm
    (0.183, 4.7)
    >>> result = te.PolycrystalModel(crystal, grain_size=100e-9, boundary=layer).solve(temperature=500, density=3e26)

    Parameters
    ----------
    thickness : float
        m. Zero leaves only the carriers trapped at the boundary.
    offset : float
        Band edge of the layer minus that of the grains where they touch, eV.
    doping : float
        Ionized dopants in the layer that supply carriers, 1/m^3.
    interface_carriers : float
        Carriers trapped at the boundary, 1/m^2. Unlike :meth:`GrainBarrier.from_traps`, this also holds for heavy doping, where
        the trapped charge cannot empty its surroundings.
    material : Material or None
        Band and dielectric constant of the layer in Poisson's equation. None means those of the grains.
    scattering : sequence of Mechanism or None
        What electrons collide with in the layer. None means the same as in the grains, including their dopants.
    coverage : float
        As for :class:`GrainBarrier`.
    """

    thickness: float
    offset: float = 0.0
    doping: float = 0.0
    interface_carriers: float = 0.0
    material: object = None
    scattering: object = None
    coverage: float = 1.0

    def __post_init__(self):
        if self.thickness < 0 or (self.thickness == 0 and self.interface_carriers <= 0):
            raise ValueError("thickness must be positive, or 0 with interface_carriers above 0")

    def bands(self, state):
        """The :class:`~ThermoElectric.AlignedLayer` for one carrier state, ``model.state(temperature, density)``."""
        return align_layer(self.thickness, self.offset, state.material, self.material or state.material, state.temperature,
                           state.density, self.doping, self.interface_carriers)

    def __call__(self, state):
        """The barrier for one carrier state, with the methods of :class:`GrainBarrier`."""
        bands, inside = self.bands(state), None
        width = self.thickness
        if not width:                       # width of the parabola with the same height and slope; full depletion gives N_t / N_d
            width = 8 * EPS_0 * state.material.dielectric_constant * bands.height / (Q * self.interface_carriers)
        if self.scattering is not None:
            kernel = TransportModel(state.material, self.scattering).kernel(state)
            inside = _conductance(state.band, state.energy, kernel, state.dos * state.velocity * state.window)
        return _LayerBarrier(bands.height, width, "calculated", self.coverage, bands, inside)


@dataclass(frozen=True, eq=False)
class _LayerBarrier(GrainBarrier):
    """Barrier with the profile ``bands``. ``inside`` is the conductance of the layer, or None for that of the grain."""

    bands: AlignedLayer = None
    inside: object = None

    def __post_init__(self):
        if not 0 <= self.coverage <= 1:
            raise ValueError("coverage must be between 0 and 1")

    def profile(self):
        bands, half = self.bands, self.bands.thickness / 2
        bent = bands.z[~bands.inside & (np.abs(bands.band_edge) > FLAT)]
        end = max(half, bent.max() if bent.size else 0.0)
        step = max(SLICE, end / 100)
        if half:
            step = half / max(1, round(half / step))                            # slices end at the faces
        number = max(1, int(np.ceil(end / step - 1e-9)))
        points = (np.arange(8 * number) + 0.5) / 8 * step
        heights = bands.at(points).reshape(number, 8).mean(axis=1)
        return np.concatenate([heights[::-1], heights]), step

    def _materials(self, number, thickness, conductance):
        if self.inside is None:
            return [conductance] * number
        middle = np.abs(np.arange(number) + 0.5 - number / 2) * thickness
        return [self.inside if z < self.bands.thickness / 2 else conductance for z in middle]


def _conductance(band, energy, inside, flux):
    """D v^2 tau / 3 at any kinetic energy, from G = ``inside`` and D v (-df/dE) = ``flux`` at some energies."""
    known = inside > 10 * TINY * inside.max()
    path = inside[known] / flux[known]                          # v tau / 3
    return lambda e: band.dos(e) * band.velocity(e) * np.interp(e, energy[known], path)


def _gamma(band, energy):
    """E (1 + alpha E), also below the band edge as far as mid-gap in a two-band valley, where waves decay fastest."""
    e = np.maximum(energy, -1 / (2 * band.alpha)) if band.alpha > 0 else energy
    return e * (1 + band.alpha * e)


def _normal_speed(band):
    """Mean speed across a boundary, over half the rms speed; 1 for a spherical valley."""
    return normal_masses(band)[1].sum() * np.sqrt(band.conductivity_mass) if isinstance(band, EllipsoidalBand) else 1.0


def _check(band):
    if not isinstance(band, EllipsoidalBand):
        raise ValueError("GrainBarrier needs an EllipsoidalBand; for others pass an object with transmission(band, energy)")


def _masses(band):
    return (band.longitudinal_mass, band.transverse_mass) if isinstance(band, EllipsoidalBand) else (1.0, 1.0)


@lru_cache(maxsize=32)
def _flights(longitudinal, transverse):
    """Flight to a boundary: cosines, their weights, inverse masses across it, speeds across it over the total speed, all weights,
    and the inverse lengths k over which the crystal evens out the directions, times the mean free path.

    k follows from the mean of x^2 / (1 - k^2 x^2) = 0, where x are the speeds. These are the eigenvalues 1 / k^2 of x^2 in the
    space orthogonal to x.
    """
    c, w = leggauss(DIRECTIONS)
    cosine, part = (c + 1) / 2, w / 2
    number = ORIENTATIONS if longitudinal != transverse else 1
    c, w = leggauss(2 * number)
    c, w = c[number:], w[number:]
    inverse = c ** 2 / longitudinal + (1 - c ** 2) / transverse
    speed = (np.sqrt(3 * inverse / (1 / longitudinal + 2 / transverse))[:, None] * cosine).ravel()
    weight = (w[:, None] * part).ravel()
    along = np.sqrt(weight) * speed
    other = np.linalg.svd((along / np.linalg.norm(along))[None])[2][1:]
    return cosine, part, inverse, speed, weight, 1 / np.sqrt(np.linalg.eigvalsh((other * speed ** 2) @ other.T))


def _resistance(band, passed):
    r"""Resistance of a boundary with the probabilities ``passed`` (energy, orientation, direction), times D v (-df/dE) / 3.

    The Boltzmann equation at one energy around a single boundary, with collisions that send electrons in all directions. In front
    of the boundary, electrons with the speed x across it (negative: away from it) depart from equilibrium by

    .. math:: \psi = a - z + x + \sum_k A_k \frac{e^{kz}}{1 + k x}

    with z in mean free paths, and behind it by the same with the opposite sign. At the boundary, those who leave were reflected
    or have passed: psi(-x) = (1 - 2 T) psi(x). This fixes a and all A. The boundary adds the resistance of 2 a mean free paths.
    """
    _, _, _, x, _, k = _flights(*_masses(band))
    passed = np.clip(passed.reshape(len(passed), -1), 1e-300, 1 - 1e-12)
    kx = np.outer(x, k)
    system = np.empty((len(passed), x.size, x.size))
    system[:, :, 0] = 2 * passed
    system[:, :, 1:] = 2 * kx / (1 - kx ** 2) + 2 * passed[:, :, None] / (1 + kx)
    size = np.abs(system).max(axis=1, keepdims=True)
    found = np.linalg.solve(system / size, 2 * ((1 - passed) * x)[:, :, None])
    return 2 * found[:, 0, 0] / size[:, 0, 0]


@dataclass(frozen=True)
class GrainEquation:
    """The equation of a grain between two boundaries on a grid of energies, from :meth:`PolycrystalModel.equation`.

    Parameters
    ----------
    energy, excess : ndarray
        Energy above the band edge, and above the Fermi level, eV.
    weight : ndarray
        Width of each energy step in an integral, eV. Divide by it to get a quantity per eV,
        except at the band edge, where it is 0.
    grain : ndarray
        G times ``weight``: diffusion in the grain, without collisions between electrons.
    boundary : ndarray
        K times ``weight``: one boundary.
    exchange : ndarray
        Symmetric matrix M: ``exchange @ chi`` is the rate at which each energy loses electrons to the others through phonons and
        through collisions between electrons.
    size : float
        Distance between two boundaries, m.
    drag : ndarray or None
        Symmetric matrix N: collisions between electrons turn G into the matrix sqrt(G) N sqrt(G). None without them.
    """

    energy: np.ndarray
    excess: np.ndarray
    weight: np.ndarray
    grain: np.ndarray
    boundary: np.ndarray
    exchange: np.ndarray
    size: float
    drag: np.ndarray | None = None

    @property
    def conductance(self):
        """G as a matrix, also with collisions between electrons. Its sum times e is the conductivity of the crystal."""
        g = np.sqrt(self.grain)
        return np.diag(self.grain) if self.drag is None else self.drag * np.outer(g, g)

    def _root(self):
        """Matrix H with G = H H^T, and its inverse."""
        g = np.sqrt(self.grain)
        if self.drag is None:
            return np.diag(g), np.diag(1 / g)
        value, mode = np.linalg.eigh(self.drag)
        value = np.sqrt(np.maximum(value, 1e-12))
        return g[:, None] * mode * value, (mode / value).T / g

    def _modes(self):
        """Inverse decay lengths Q of chi, and the matrices H and H^-1 for which H^-1 M H^-T = Q^2 is diagonal."""
        root, back = self._root()
        decay, modes = np.linalg.eigh(back @ self.exchange @ back.T)
        return np.sqrt(np.clip(decay, 0, None)), root @ modes, modes.T @ back

    def _system(self, decay, back):
        """Q coth(Q L / 2) + 2 H^-1 K H^-T."""
        x = decay * self.size / 2
        stiff = np.where(x > 1e-6, x / np.tanh(np.maximum(x, 1e-6)), 1.0) * 2 / self.size
        return np.diag(stiff) + 2 * (back * self.boundary) @ back.T

    def response(self, exchange="phonons"):
        """Matrix Lambda: the flow at each energy, averaged over the grain, is Lambda @ F for a force F(E).

        "phonons" takes the matrix ``exchange``, including collisions between electrons if the model has them. "none" and "full"
        are the two limits in which electrons keep their energy or share one level at all energies. They bound F @ Lambda @ F
        from below and from above.
        """
        grain, size = self.conductance, self.size
        if exchange == "none" and self.drag is None:
            return np.diag(1 / (1 / self.grain + 1 / (self.boundary * size)))
        if exchange == "full":
            total = grain.sum(axis=1)
            return grain - np.outer(total, total) / (total.sum() + size * self.boundary.sum())
        if exchange not in ("phonons", "none"):
            raise ValueError("exchange must be 'phonons', 'none' or 'full'")
        decay, root, back = self._modes() if exchange == "phonons" else (np.zeros(self.grain.size), *self._root())
        return grain - 2 / size * root @ np.linalg.solve(self._system(decay, back), root.T)

    def profile(self, position, force=1.0):
        """Departure chi and flow G (F - dchi/dx) at positions between -L/2 and L/2, as two arrays (position, energy).

        ``force`` is F(E), for example 1 for a field or ``excess`` for a temperature gradient. The flow includes ``weight``.
        """
        x, half = np.atleast_1d(np.asarray(position, dtype=float))[:, None], self.size / 2
        if np.any(np.abs(x) > half * (1 + 1e-9)):
            raise ValueError("position must lie between -size/2 and size/2")
        force = np.broadcast_to(np.asarray(force, dtype=float), self.grain.shape)
        decay, root, back = self._modes()
        end = np.linalg.solve(self._system(decay, back), root.T @ force)            # modes of chi at the boundary
        q = np.maximum(decay, 1e-6 / half)                                          # slower modes are straight lines
        fade, norm = np.exp(q * (np.abs(x) - half)), 1 - np.exp(-2 * q * half)
        sinh = np.sign(x) * fade * (1 - np.exp(-2 * q * np.abs(x))) / norm          # sinh(q x) / sinh(q L / 2)
        cosh = fade * (1 + np.exp(-2 * q * np.abs(x))) / norm
        return (sinh * end) @ back, self.conductance @ force - (q * cosh * end) @ root.T


class PolycrystalModel:
    """Conductivity and Seebeck coefficient of grains in series with their boundaries.

    >>> import ThermoElectric as te
    >>> barrier = te.GrainBarrier(height=0.78, width=0.64e-9)         # phosphorus-doped polycrystalline silicon
    >>> model = te.PolycrystalModel(te.bulk_silicon_model(), grain_size=100e-9, boundary=barrier)
    >>> result = model.solve(temperature=300, density=2.4e26)

    Parameters
    ----------
    model : TransportModel
        The crystal inside the grains. Leave ``GrainBoundaries``, ``BornBoundaries`` and ``BoundaryPotential``
        out, or the boundaries count twice.
    grain_size : float
        Mean distance between two boundaries along the current, from the middle of one barrier to the middle of the next, m.
    boundary : GrainBarrier, GrainLayer or callable
        The barrier, or a function of the carrier state that returns one. A :class:`GrainLayer` calculates it. An object with
        ``transmission(band, energy)`` works too; its probability then holds for all directions.
    energy_exchange : bool
        Let electrons exchange energy with phonons, and with each other, on their way through a grain. The mechanisms of ``model``
        that define ``exchange`` or ``collisions`` do this: intervalley and polar optical phonons, and
        :class:`~ThermoElectric.ElectronElectronCollisions`. Without it, every electron keeps its energy through the whole
        crystal, which gives the upper limit for energy filtering.
    barrier_collisions : bool
        Let electrons collide inside a :class:`GrainBarrier` as often as electrons with the same kinetic energy do in the grain,
        or as the ``scattering`` of a :class:`GrainLayer` says.
        Without it, only the reflection by the barrier counts, which holds for barriers much thinner than the mean free path.
    boundary_temperature_drop : float
        Share of the temperature difference that falls at the boundaries instead of inside the grains: R k / (L + R k), with the
        thermal boundary resistance R and the thermal conductivity k of the grains. It raises the Seebeck coefficient only; the
        electronic thermal conductivity is calculated without it.
    directions : {"all", "random"}
        How electrons arrive at a boundary. "all" solves the Boltzmann equation for all directions around one boundary. "random"
        takes every direction as equally likely, the textbook formula, which makes weak barriers and fast electrons lose too much.

    Notes
    -----
    Both choices treat each boundary on its own and the grain as diffusive. The tests compare this with a solution that
    resolves the directions in the whole grain, and with exchange of energy.
    """

    def __init__(self, model, grain_size, boundary, energy_exchange=True, boundary_temperature_drop=0.0,
                 barrier_collisions=True, directions="all"):
        if grain_size <= 0:
            raise ValueError("grain_size must be positive")
        if not 0 <= boundary_temperature_drop < 1:
            raise ValueError("boundary_temperature_drop must be at least 0 and below 1")
        if directions not in ("all", "random"):
            raise ValueError("directions must be 'all' or 'random'")
        self.model, self.grain_size, self.boundary = model, grain_size, boundary
        self.energy_exchange, self.boundary_temperature_drop = energy_exchange, boundary_temperature_drop
        self.barrier_collisions, self.directions = barrier_collisions, directions

    def _grain(self, state):
        """Energies, weights and the conductance of the grain on the coarser grid, and the matrix N of :class:`GrainEquation`."""
        systems, weight = self.model._systems(state), grid_weight(state, STEP)
        flow = (state.dos * state.velocity ** 2 / 3 * state.window)
        parts = [share * flow * self.model._drift(state, total, transfers)[0] for share, total, transfers in systems]
        inside = weight * sum(parts)[::STEP]
        inside = np.maximum(inside, TINY * inside.max())
        between, drag = self.model._between_electrons(state), None
        if between is not None:                                 # 1 / (1 + C), where C compares them with the other collisions
            n, known = inside.size, sum(parts)[::STEP] * weight > TINY * inside.max()
            part = np.concatenate([np.where(known, weight * p[::STEP], 0.0) for p in parts])
            base = np.concatenate([share * weight * flow[::STEP] for share, _, _ in systems])
            slow = np.divide(part, base, out=np.zeros(part.size), where=base > 0)                               # lifetimes, s
            size = np.sqrt(np.divide(slow, base, out=np.zeros(part.size), where=base > 0))
            mixed = np.linalg.inv(np.eye(part.size) + between[1] * np.outer(size, size))
            share = np.sqrt(part / np.tile(inside, len(parts)))
            mixed = (share[:, None] * mixed * share).reshape(len(parts), n, len(parts), n).sum(axis=(0, 2))
            drag = mixed + np.diag(np.where(known, 0.0, 1.0))
        return state.energy[::STEP], weight, inside, drag

    def _interface(self, state, energy, weight, inside):
        """Conductance of one boundary at each energy."""
        found, band = self.boundary if hasattr(self.boundary, "transmission") else self.boundary(state), state.band
        open_contact = state.dos[::STEP] * _normal_speed(band) * state.velocity[::STEP] / 4
        mean = lambda **collisions: np.clip(found.transmission(band, energy, **collisions), 1e-300, 1 - 1e-12)
        passed = mean()
        alone = total = (1 - passed) / passed                                                 # times that of an open contact
        if self.barrier_collisions and hasattr(found, "collisions"):
            flux = weight * (state.dos * state.velocity * state.window)[::STEP]
            added = open_contact * found.collisions(band, energy, _conductance(band, energy, inside, flux))
            total = 1 / mean(added=added) - 1
        if self.directions == "all":                                   # the resistance of collisions inside the barrier is added
            cosine, _, inverse, *_ = _flights(*_masses(band))
            if hasattr(found, "transmission_by_direction"):
                passed = found.transmission_by_direction(band, energy, cosine, inverse)
            else:
                passed = np.broadcast_to(passed[:, None, None], (energy.size, inverse.size, cosine.size))
            total = total - alone + 3 / 4 * _normal_speed(band) * _resistance(band, passed)
        out = weight * state.window[::STEP] * open_contact / total
        return np.maximum(out, TINY * inside.max() / self.grain_size)

    def _exchange(self, state, energy, weight):
        """Symmetric matrix M: chi M chi is the rate at which phonons and collisions between electrons even out chi."""
        n, out, between = energy.size, np.zeros((energy.size,) * 2), self.model._between_electrons(state)
        occupied = weight * (state.dos * state.window)[::STEP]
        for mechanism in self.model.scattering:
            for shift, rate in mechanism.exchange(state):
                here = np.flatnonzero(energy + shift <= energy[-1])
                there = energy[here] + shift
                i = np.clip(np.searchsorted(energy, there) - 1, 0, n - 2)
                part = (there - energy[i]) / (energy[i + 1] - energy[i])
                change = np.zeros((here.size, n))
                rows = np.arange(here.size)
                change[rows, i] = 1 - part
                change[rows, i + 1] += part
                change[rows, here] -= 1
                out += change.T @ ((occupied * rate[::STEP])[here, None] * change)
        return out if between is None else out + between[0]

    def _equation(self, state):
        energy, weight, inside, drag = self._grain(state)
        exchange = self._exchange(state, energy, weight) if self.energy_exchange else np.zeros((energy.size,) * 2)
        return GrainEquation(energy, energy - state.fermi_level, weight, inside, self._interface(state, energy, weight, inside),
                             exchange, self.grain_size, drag)

    def equation(self, temperature, density):
        """The equation behind :meth:`solve` at one temperature and density, to look inside the grain: :class:`GrainEquation`."""
        return self._equation(self.model.state(temperature, density))

    def lifetimes(self, temperature, density):
        r"""The boundaries as a scattering rate: energies (eV), lifetime in the crystal and lifetime from the boundaries (s).

        In an electric field, the current J(E) at each energy is that of a crystal with the lifetime tau_eff, where J_0 and tau
        belong to the crystal without boundaries:

        .. math:: \frac{1}{\tau_\mathrm{eff}}=\frac{1}{\tau}+\frac{1}{\tau_b},\qquad \tau_\mathrm{eff}=\tau\frac{J(E)}{J_0(E)}

        If electrons keep their energy (``energy_exchange=False``), tau_b depends only on the band, the barrier and the distance
        L. With random directions, a spherical band gives 1/tau_b = (4/3) (v/L) (1 - T)/T with the share T of electrons that pass.
        With exchange, tau_b describes this crystal at this temperature and density only.

        tau_eff gives the conductivity and the Seebeck coefficient of :meth:`solve`, also in another Boltzmann code that takes
        a lifetime at each energy. It does not give the heat that electrons conduct: a temperature gradient needs other lifetimes.

        >>> import ThermoElectric as te
        >>> model = te.PolycrystalModel(te.bulk_silicon_model(), 100e-9, te.GrainBarrier(0.15, 5e-9))
        >>> energy, crystal, boundary = model.lifetimes(temperature=500, density=3e26)
        >>> together = 1 / (1 / crystal + 1 / boundary)
        """
        state = self.model.state(temperature, density)
        eq = self._equation(state)
        known = eq.grain > 10 * TINY * eq.grain.max()
        share = (eq.response().sum(axis=1) / eq.conductance.sum(axis=1))[known]
        crystal = np.broadcast_to(self.model.lifetime(state), state.energy.shape)[::STEP][known]
        with np.errstate(divide="ignore"):
            return eq.energy[known], crystal, crystal * share / (1 - share)

    def _response(self, state):
        """Matrix of the currents of charge and heat driven by a field and by a temperature gradient, in particles, eV and m."""
        eq = self._equation(state)
        inside, crossing, size, one, excess = eq.conductance, eq.boundary, eq.size, np.ones(eq.energy.size), eq.excess
        decay, root, back = eq._modes()
        drop = self.boundary_temperature_drop
        # each force acts inside the grain and as a step at the boundary
        forces = [(one, 0 * one), ((1 - drop) * excess, drop * excess), (excess, 0 * one)]
        sources = np.array([root.T @ f - size * back @ (crossing * b) for f, b in forces]).T
        found = np.linalg.solve(eq._system(decay, back), sources)
        flow = lambda i, j: (forces[i][0] @ inside @ forces[j][0] + size * forces[i][1] @ (crossing * forces[j][1])
                             - 2 / size * sources[:, i] @ found[:, j])
        return flow(0, 0), flow(0, 1), flow(0, 2), flow(2, 2)

    def energy_relaxation_length(self, temperature, density):
        """Distance in m over which electrons even out the energy that a boundary has filtered, at one temperature and density.

        Boundaries filter if they are closer than this. The value is infinite if no mechanism exchanges energy.
        """
        state = self.model.state(temperature, density)
        eq = self._equation(state)
        total = eq.conductance.sum(axis=1)
        excess = eq.energy - total @ eq.energy / total.sum()
        lost = excess @ eq.exchange @ excess
        return float(np.sqrt(excess @ eq.conductance @ excess / lost)) if lost > 0 else np.inf

    def solve(self, temperature, density):
        """Transport coefficients for scalars or arrays, like :meth:`TransportModel.solve`."""
        t, n = np.broadcast_arrays(np.asarray(temperature, float), np.asarray(density, float))
        out, sign = np.empty((5, t.size)), -1 if self.model.material.carrier == "n" else 1
        for i, (ti, ni) in enumerate(zip(t.ravel(), n.ravel())):
            state = self.model.state(ti, ni)
            charge, seebeck, even, heat = self._response(state)
            # polar phonons carry momentum to other energies, which changes the heat current of the crystal; keep that ratio
            alone = TransportModel(self.model.material, [m for m in self.model.scattering
                                                         if m.collisions(state, state.energy[::STEP]) is None])
            local = coefficients(state.energy, alone.kernel(state), state.fermi_level, ti, sign, state.integrate)[2]
            correct = alone.coefficients(state)[2] / local
            out[:, i] = (state.fermi_level, Q * charge, sign * seebeck / charge / ti,
                         Q * (heat - even ** 2 / charge) / ti * correct, state.fermi_level + even / charge)
        mu, sigma, s, kappa, mean = (row.reshape(t.shape) for row in out)
        return TransportResult(t.copy(), n.copy(), mu, sigma, s, kappa, mean)


__all__ = ["GrainBarrier", "GrainEquation", "GrainLayer", "PolycrystalModel"]
