"""Material parameters. Presets carry their sources; build a ``Material`` to study something else."""
from dataclasses import dataclass, field, replace
from functools import lru_cache
from importlib import resources

import numpy as np

from .bands import Band, EllipsoidalBand, TabulatedBand
from .constants import HBAR, HBAR_J, K_B


@dataclass(frozen=True)
class IntervalleyPhonon:
    """One intervalley phonon branch.

    coupling : D_t K in eV/m; temperature : phonon energy / k_B in K; final_valleys : equivalent valleys reached.
    """

    coupling: float
    temperature: float
    final_valleys: int


@dataclass(frozen=True)
class SoftPhonon:
    """A soft transverse optical phonon that mixes the two band edges of a valley.

    energy : at the zone centre, eV; velocity : c in w^2 = w_0^2 + (c q)^2, m/s; reduced_density : reduced mass of the two atoms
    over the volume of the primitive cell, kg/m^3; mixing : energy per length (eV/m) by which a shift of the two sublattices
    against each other mixes the band edges, along and across the axis of the valley. Equal signs mean the Rashba form
    u . (k x spin) of an isotropic crystal.
    """

    energy: float
    velocity: float
    reduced_density: float
    mixing: tuple[float, float]

    def motion(self, q, temperature):
        """Mean square shift in one direction at the wave vector q (1/m), times the volume, m^5."""
        w = np.hypot(self.energy, HBAR * self.velocity * np.asarray(q))
        return HBAR_J * HBAR / (2 * self.reduced_density * w) / np.tanh(w / (2 * K_B * temperature))


@dataclass(frozen=True)
class Material:
    """Everything the scattering models need to know about a semiconductor.

    Only ``band`` and ``dielectric_constant`` are always needed. The other fields are read by the mechanism that
    uses them, which raises a clear error if one is missing.

    Attributes
    ----------
    name : str
    band : Band
        Band that carries the current.
    dielectric_constant : float
        Static relative permittivity.
    carrier : {"n", "p"}
        Sets the sign of the Seebeck coefficient.
    mass_density : float
        kg/m^3.
    sound_velocity : float
        Longitudinal sound velocity, m/s.
    acoustic_deformation_potential : float
        eV.
    valence_deformation_potential : float
        Optional second deformation potential (eV) of the Ravich nonparabolic correction.
    intervalley_phonons : tuple of IntervalleyPhonon
    lattice_constant : float
        Conventional cubic cell edge, m.
    high_frequency_dielectric_constant : float
        Relative permittivity above the frequencies of the lattice, for polar optical phonons.
    polar_phonon_energy : float
        Energy of the longitudinal optical phonons, eV.
    piezoelectric_constant : float
        e14 of a crystal with the structure of zinc blende, C/m^2.
    elastic_constants : (float, float, float)
        c11, c12 and c44 of a cubic crystal, Pa.
    soft_phonon : SoftPhonon
    dilatation_potential, shear_potential : float
        Deformation potentials of an ellipsoidal valley (Herring & Vogt), eV. ``PhononSpectrum.carrier_rate`` uses them.
    alloy_fraction, alloy_potential : float
        Atomic fraction x and alloy scattering potential in eV.
    gap : (float, float, float)
        Varshni parameters E_g(0) in eV, A in eV/K, B in K.
    hole_dos_mass : float
        Density-of-states mass of the opposite band (units of m_e), used for the intrinsic density only.
    """

    name: str
    band: Band
    dielectric_constant: float
    carrier: str = "n"
    mass_density: float | None = None
    sound_velocity: float | None = None
    acoustic_deformation_potential: float | None = None
    valence_deformation_potential: float | None = None
    intervalley_phonons: tuple[IntervalleyPhonon, ...] = field(default=())
    lattice_constant: float | None = None
    alloy_fraction: float = 0.0
    alloy_potential: float | None = None
    gap: tuple[float, float, float] | None = None
    hole_dos_mass: float | None = None
    high_frequency_dielectric_constant: float | None = None
    polar_phonon_energy: float | None = None
    piezoelectric_constant: float | None = None
    elastic_constants: tuple[float, float, float] | None = None
    dilatation_potential: float | None = None
    shear_potential: float | None = None
    soft_phonon: SoftPhonon | None = None

    def __post_init__(self):
        if self.carrier not in ("n", "p"):
            raise ValueError("carrier must be 'n' or 'p'")

    def with_(self, **changes):
        """Copy of this material with some fields replaced."""
        return replace(self, **changes)

    def need(self, *names):
        """Return the named fields; raise if one is not set."""
        missing = [n for n in names if getattr(self, n) is None or (isinstance(getattr(self, n), tuple) and not getattr(self, n))]
        if missing:
            raise ValueError(f"material {self.name!r} needs {', '.join(missing)} for this scattering mechanism")
        return tuple(getattr(self, n) for n in names)

    def band_gap(self, temperature):
        """Varshni band gap in eV."""
        (e0, a, b), = self.need("gap")
        t = np.asarray(temperature, dtype=float)
        return e0 - a * t ** 2 / (t + b)

    def intrinsic_density(self, temperature):
        """Intrinsic carrier density in 1/m^3, parabolic bands and Boltzmann statistics.

        Band-gap narrowing at heavy doping is not included.
        """
        from .constants import HBAR_J, M_E, Q
        mh, = self.need("hole_dos_mass")
        t = np.asarray(temperature, dtype=float)
        mc = self.band.scattering_mass(1e-4) / M_E * self.band.valleys ** (2 / 3)
        nc, nv = (2 * (m * M_E * K_B * Q * t / (2 * np.pi * HBAR_J ** 2)) ** 1.5 for m in (mc, mh))
        return np.sqrt(nc * nv) * np.exp(-self.band_gap(t) / (2 * K_B * t))


#: Six f- and g-type branches for electrons in silicon: Jacoboni & Reggiani, Rev. Mod. Phys. 55, 645 (1983), Table VI.
SILICON_INTERVALLEY = (
    IntervalleyPhonon(0.5e10, 140, 1), IntervalleyPhonon(0.8e10, 215, 1), IntervalleyPhonon(11e10, 720, 1),
    IntervalleyPhonon(0.3e10, 220, 4), IntervalleyPhonon(2e10, 550, 4), IntervalleyPhonon(2e10, 685, 4),
)


def silicon(alpha=0.5):
    """n-type silicon.

    Masses 0.98 and 0.19 m_e, six valleys. Phonons: Jacoboni & Reggiani, Rev. Mod. Phys. 55, 645 (1983)
    (9.0 eV acoustic potential, 9.0 km/s, six intervalley branches). Gap: Varshni fit 1.17 eV, 4.73e-4 eV/K, 636 K.
    Dilatation and shear potential, for phonons scattered by electrons: 1.01 and 8.84 eV, calculated from first principles by
    Li, Graziosi & Neophytou, arXiv:2104.08998.
    """
    return Material(
        name="Si", band=EllipsoidalBand(0.98, 0.19, 6, alpha), dielectric_constant=11.7, mass_density=2329.0,
        sound_velocity=9.0e3, acoustic_deformation_potential=9.0, intervalley_phonons=SILICON_INTERVALLEY,
        lattice_constant=5.431e-10, gap=(1.17, 4.73e-4, 636.0), hole_dos_mass=1.0,
        dilatation_potential=1.01, shear_potential=8.84,
    )


@lru_cache(maxsize=1)
def _silicon_valence_band():
    data = resources.files("ThermoElectric").joinpath("data")
    energy, dos, velocity = np.loadtxt(data.joinpath("si_pseudopotential", "valence_band.csv"), delimiter=",", skiprows=1).T
    hall = np.loadtxt(data.joinpath("si_luttinger", "hall_mass.csv"), delimiter=",", skiprows=1).T
    return TabulatedBand(energy, dos, velocity, hall_mass=np.interp(energy, *hall))


def silicon_holes():
    """p-type silicon, or the holes of n-type silicon in a :class:`~ThermoElectric.TwoBandModel`.

    The density of states and the velocity of the three valence bands come from the pseudopotential of Cohen & Bergstresser
    (1966), see ``examples/silicon_valence_band.py``. Spin-orbit coupling is left out, so use it from room temperature up.
    Phonons: acoustic potential 5.48 eV and optical coupling 10.45 eV/Angstrom at 62.08 meV, calculated from first principles
    by Li, Graziosi & Neophytou, Phys. Rev. B 104, 195201 (2021). Nothing is fitted.

    The Hall effect depends on the curvature of the bands, where spin-orbit coupling counts also at 300 K. Its mass comes from the
    k.p model with that coupling, see ``examples/silicon_hole_hall_mass.py``.
    """
    return Material(
        name="Si holes", band=_silicon_valence_band(), carrier="p", dielectric_constant=11.7, mass_density=2329.0,
        sound_velocity=9.04e3, acoustic_deformation_potential=5.48,
        intervalley_phonons=(IntervalleyPhonon(10.45e10, 62.08e-3 / K_B, 1),), lattice_constant=5.431e-10,
        gap=(1.17, 4.73e-4, 636.0))


def silicon_germanium(x, alloy_potential=1.17, alpha=0.5):
    """n-type relaxed Si(1-x)Ge(x) with silicon-like valleys, for x below 0.85.

    Composition formulas for density, permittivity and lattice constant follow Hosseini et al., Nanomaterials 11,
    2591 (2021), and the references there. The default alloy potential, 1.17 eV, is a one-parameter fit to 15 measured
    conductivities of Si0.7Ge0.3 (Vining 1991, see ``datasets.sige_vining``). It belongs to the prefactor and cell
    volume of ``AlloyDisorder``; with the prefactor used in that paper the same strength is about 0.7 eV.
    """
    if not 0 <= x < 0.85:
        raise ValueError("the silicon-like conduction band holds for 0 <= x < 0.85")
    return silicon(alpha).with_(
        name=f"Si{1 - x:.2f}Ge{x:.2f}", dielectric_constant=11.7 + 4.5 * x,
        mass_density=2329.0 + 3493.0 * x - 499.0 * x ** 2,
        lattice_constant=(5.431 + 0.2 * x + 0.027 * x ** 2) * 1e-10,
        alloy_fraction=x, alloy_potential=alloy_potential, gap=None, hole_dos_mass=None,
    )


def gallium_arsenide():
    """n-type gallium arsenide: one valley, polar optical phonons.

    Mass 0.063 m_e, optical phonons of 8.55 THz (35.4 meV), density and longitudinal sound velocity from the Ioffe semiconductor
    database, https://www.ioffe.ru/SVA/NSM/Semicond/GaAs/. Dielectric constants 12.9 and 10.89 (the infrared refractive index
    squared). Nonparabolicity (1 - m)^2 / E_g = 0.62 1/eV (Kane). Acoustic potential 7.0 eV: Wolfe, Stillman & Lindley, J. Appl.
    Phys. 41, 3088 (1970), as are the piezoelectric constant (1.41e9 V/m times the permittivity) and the elastic constants at
    77 K. The L valleys, which electrons reach above about 500 K, are not included.
    """
    return Material(
        name="GaAs", band=EllipsoidalBand(0.063, 0.063, 1, 0.62), dielectric_constant=12.9, mass_density=5317.0,
        sound_velocity=5.24e3, acoustic_deformation_potential=7.0, lattice_constant=5.65e-10, gap=(1.519, 5.405e-4, 204.0),
        high_frequency_dielectric_constant=10.89, polar_phonon_energy=0.0354, piezoelectric_constant=0.161,
        elastic_constants=(122.1e9, 56.6e9, 59.9e9))


def lead_telluride(temperature=300.0):
    """n-type lead telluride at one temperature in K: four elongated valleys, polar optical phonons.

    All parameters are calculated from first principles by Cao et al., arXiv:1809.03799, Table I: masses 0.216 and 0.037 m_e at
    0 K, gap 0.237 eV + 2.9e-4 eV/K, dielectric constants 356.8 and 34.85, optical phonons of 3.2 THz, elastic constants. In a
    two-band Kane model the masses grow with the gap, and the nonparabolicity is one over the gap. So this function needs the
    temperature: make one material for each. The acoustic potential of 6.6 eV gives the average over all directions and the
    three acoustic branches for their dilatation and shear potentials, 0.37 and 7.03 eV, with the elastic constants.

    The soft phonon has 1 THz at 300 K. Its square follows the measured static dielectric constant, as T^0.6 (thesis of M. Wagner,
    TU Wien, Eq. 5.2). It mixes the band edges by 1.77 eV per Angstrom along the valley and -0.25 across, from
    ``examples/soft_phonons.py``. ``SoftOpticalPhonons`` uses them.

    With more than about 1e18 electrons per cm^3, these parameters give a mobility well above the measured one. An acoustic
    potential of 22 eV, fitted to measurements at 1e19 per cm^3, corrects that:
    ``.with_(acoustic_deformation_potential=22, valence_deformation_potential=22)``.
    """
    gap = 0.237 + 2.9e-4 * float(temperature)
    grown = gap / 0.237
    return Material(
        name="PbTe", band=EllipsoidalBand(0.216 * grown, 0.037 * grown, 4, 1 / gap), dielectric_constant=356.8,
        mass_density=8160.0, sound_velocity=3.45e3, acoustic_deformation_potential=6.6, lattice_constant=6.46e-10,
        gap=(0.237, -2.9e-4, 0.0), high_frequency_dielectric_constant=34.85, polar_phonon_energy=0.01323,
        elastic_constants=(136.4e9, 3.8e9, 17.1e9), dilatation_potential=0.37, shear_potential=7.03,
        soft_phonon=SoftPhonon(energy=4.14e-3 * (temperature / 300) ** 0.3, velocity=3.44e3, reduced_density=1945.0,
                               mixing=(1.77e10, -0.25e10)))


def silicon_carbide():
    """n-type cubic silicon carbide, 3C-SiC, for use as an inclusion.

    Masses 0.677 and 0.247 m_e from cyclotron resonance (Kaplan et al. 1985), three valleys, dielectric constant 9.72
    (Patrick & Choyke 1970), lattice constant 4.3596 Angstrom, all as listed in the Ioffe semiconductor database,
    https://www.ioffe.ru/SVA/NSM/Semicond/SiC/. The band is taken as parabolic.
    """
    return Material(name="3C-SiC", band=EllipsoidalBand(0.677, 0.247, 3), dielectric_constant=9.72, lattice_constant=4.3596e-10)
