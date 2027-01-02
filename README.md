# ThermoElectric

[![CI](https://github.com/ariahosseini/ThermoElectric/actions/workflows/ci.yml/badge.svg)](https://github.com/ariahosseini/ThermoElectric/actions/workflows/ci.yml)
[![Documentation](https://readthedocs.org/projects/thermoelectric/badge/?version=latest)](https://thermoelectric.readthedocs.io)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ariahosseini/ThermoElectric/blob/master/ElectronTransport.ipynb)
[![PyPI](https://img.shields.io/pypi/v/ThermoElectric)](https://pypi.org/project/ThermoElectric/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3355782.svg)](https://doi.org/10.5281/zenodo.3355782)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Transport of electrons and heat in bulk and nanostructured thermoelectric materials.

Give it a material, a carrier density and a list of scattering mechanisms. It solves the Boltzmann transport equation in
the relaxation-time approximation and returns the conductivity, Seebeck coefficient, power factor, electronic thermal
conductivity, Lorenz number, mobility and [Hall factor](#hall-effect). You can use it to

- interpret your own measurements, with a [notebook made to be adapted](ElectronTransport.ipynb),
- find the best doping and the most that energy filtering could add,
- study how pores, inclusions, grain boundaries and alloying change transport,
- calculate how much heat the lattice still carries around the same pores, and so $ZT$,
- predict the [efficiency and power of a generator](#from-the-material-to-a-generator) made of the material, with its contacts,
- solve electrons and holes together, and find out what inclusions that stop only the minority carriers would bring,
- calculate the barrier that an inclusion forms once the Fermi levels line up (Poisson's equation),
- compute scattering by inclusions on ellipsoidal energy surfaces, as in silicon, or on the energy surfaces of a
  first-principles calculation,
- add a scattering mechanism of your own in a few lines.

Silicon and silicon-germanium are ready to use, and any material with a nonparabolic or tabulated band can be added.

**Contents:** [Applications](#applications) · [Other packages](#other-packages) · [Install](#install) · [Quick start](#quick-start) · [Your own project](#your-own-project) ·
[Models](#models) · [Theory](#theory) · [Validation](#how-well-does-it-work) · [2021 model](#reproduce-the-2021-silicon-model) ·
[Data](#data-included) · [Citing](#citing)

## Applications

Thermoelectric materials turn heat directly into electricity. Their performance at a temperature $T$ is measured by the
figure of merit $ZT=\sigma S^2T/\kappa$, with the electrical conductivity $\sigma$, the Seebeck coefficient $S$ and the
thermal conductivity $\kappa$. The three depend on each other: more carriers raise $\sigma$ but lower $S$, so the power
factor $\sigma S^2$ is largest in a narrow window of doping. ThermoElectric was written to find ways around this tradeoff
by designing how electrons scatter. The figures in this section come from the papers and use the models given there.

### Electron energy filtering

If slow electrons are held back and fast ones pass, the Seebeck coefficient rises. With perfect filtering, the best doping
is no longer confined to the usual window: the power factor keeps growing as the Fermi level moves deep into the conduction
band, so even a metal-like material could perform well. Hosseini et al. ([arXiv:2110.13375](https://arxiv.org/abs/2110.13375))
studied this for silicon with SiC nanoinclusions, in experiment and model.

<p align="center"><img src="docs/images/paper_sic_filtering.png" alt="Silicon with SiC inclusions: micrograph, band diagram, and power factor with and without filtering" width="640"></p>

The band diagram in the figure shows the idea: the Fermi levels of SiC and silicon line up, and the SiC becomes a barrier.
ThermoElectric calculates this barrier; see [Band alignment](#band-alignment-of-an-inclusion) and
[SiC in silicon](#sic-in-silicon-from-the-barrier-to-the-current).

### The shape and size of pores

Pores lower the thermal conductivity, but also the power factor. Hosseini, Romano and Greaney
([ACS Appl. Energy Mater. 2021](https://doi.org/10.1021/acsaem.0c02640)) compared pores of several shapes in silicon and
showed how a higher carrier concentration can win back part of the loss. They also found that long pores, which run through
the whole material, scatter electrons far less than dopants and phonons do. [Long pores](#long-pores-and-pores-with-a-fixed-orientation)
shows both calculations.

<p align="center"><img src="docs/images/paper_pores.png" alt="Power factor of porous silicon against carrier concentration for several pore shapes" width="520"></p>

### Inclusions in a crystal with ellipsoidal bands

In silicon, the energy surfaces of the electrons are ellipsoids, not spheres. How strongly an inclusion scatters an electron
then depends on the direction of motion as well as the energy. Both papers above treat this by integrating the scattering
rate over the ellipsoidal surface. ThermoElectric does the same for any material with ellipsoidal valleys, for weak
barriers as in the papers and also for high ones. The method is explained under
[Scattering on ellipsoidal energy surfaces](#scattering-on-ellipsoidal-energy-surfaces).

### Alloys with pores and grain boundaries

In Si₀.₈Ge₀.₂, alloying, grain boundaries and pores act together. The same authors
([Nanomaterials 2021](https://doi.org/10.3390/nano11102591)) studied how they combine and where the best doping then lies.

<p align="center"><img src="docs/images/paper_sige.png" alt="Figure of merit of silicon-germanium with pores and grain boundaries against carrier concentration" width="520"></p>

## Other packages

Several good codes calculate transport in a perfect or doped crystal. ThermoElectric starts where they stop, with electrons that
meet pores and inclusions of a given shape, size and barrier. It can take over the bands of the others.

| Package | What it is best at | Pores and inclusions |
|---|---|---|
| [BoltzTraP2](https://arxiv.org/abs/1712.07946) | interpolates first-principles bands; constant lifetime or mean free path, or lifetimes you supply | no. ThermoElectric [uses it](#first-principles-energy-surfaces) to read VASP, Quantum Espresso, Wien2k, ABINIT and other calculations |
| [AMSET](https://hackingmaterials.lbl.gov/amset/) | first-principles rates for acoustic, polar optical and piezoelectric phonons and ionized impurities | no; one constant mean free path |
| [ElecTra](https://arxiv.org/abs/2208.00745) (MATLAB) | full bands with phonon, impurity and alloy scattering | not described |
| [LanTraP](https://arxiv.org/abs/1806.08888) (MATLAB) | full bands with a constant mean free path or a rate that follows the density of states | not described |
| [Phoebe](https://www.osti.gov/servlets/purl/1979473) (C++) | electron–phonon and phonon–phonon scattering from first principles; phonon drag as a beta feature | not described; one length for boundaries |
| [elphbolt](https://arxiv.org/abs/2109.08547) (Fortran) | electrons and phonons that drag each other along, from first principles | not described; nanowires, ribbons and films |
| [OpenBTE](https://arxiv.org/abs/2106.02764) | heat carried by phonons through porous structures | yes, for phonons, on a mesh and for any geometry. ThermoElectric [does this](#heat-carried-by-the-lattice) for simple shapes, together with the electrons |

**Phonon drag is not in ThermoElectric.** Phonons that flow from hot to cold push electrons along, which raises the Seebeck coefficient. This matters most in clean, lightly doped crystals and below room
temperature ([when to expect it](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/limits.md#phonon-drag)). If you need it, use [elphbolt](https://github.com/nakib/elphbolt) or the coupled solver of
[Phoebe](https://github.com/phoebe-team/phoebe). Both are programs of their own, not Python libraries. They start from first-principles calculations of the electrons, the phonons and the coupling between them.

Polar optical phonons, which matter in compounds such as GaAs and PbTe, are also [included](#polar-optical-phonons), and solved without assuming a relaxation time.

## Install

```bash
pip install "ThermoElectric[notebook]"
```

It needs Python 3.10 or later, NumPy 2 and SciPy. Leave out `[notebook]` if you do not want Jupyter and Matplotlib.
For changes that are not in a release yet, install the newest code instead:

```bash
pip install "ThermoElectric[notebook] @ git+https://github.com/ariahosseini/ThermoElectric.git"
```

## Quick start

```python
import numpy as np
import ThermoElectric as te

model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()])
result = model.solve(temperature=np.arange(300, 1201, 100), density=1e26)      # 1e20 per cubic centimetre

result.conductivity, result.seebeck, result.power_factor                       # S/m, V/K, W/(m K^2)
result.save("silicon.csv")

# add 5 % SiC particles of 4 nm radius; their barrier follows from the alignment of the bands
particles = te.AlignedInclusions(radius=4e-9, volume_fraction=0.05, inclusion=te.silicon_carbide(), offset=-0.45)
particles.bands(model.state(600, 1e26)).center                                 # barrier at the center, eV
model.with_(particles).solve(600, 1e26).seebeck

# or give the height of a flat barrier yourself
model.with_(te.SphericalInclusions(radius=4e-9, volume_fraction=0.05, barrier=0.1)).solve(600, 1e26).seebeck
```

Everything is in SI units, except energies, which are in eV from the band edge. So 10²⁰ cm⁻³ is `1e26`.

## Your own project

Start from [`ElectronTransport.ipynb`](ElectronTransport.ipynb), or
[open it in Colab](https://colab.research.google.com/github/ariahosseini/ThermoElectric/blob/master/ElectronTransport.ipynb)
without installing anything. Change three marked cells and run it:

1. **The material.** Pick a preset or describe your own:

   ```python
   material = te.Material(
       name="my material",
       band=te.EllipsoidalBand(longitudinal_mass=0.98, transverse_mass=0.19, valleys=6, alpha=0.5),   # m_e, 1/eV
       dielectric_constant=11.7,
       mass_density=2329.0,                       # kg/m^3
       sound_velocity=9.0e3,                      # m/s
       acoustic_deformation_potential=9.0,        # eV
   )
   ```

2. **The measurements.** Load a table with temperature, conductivity, Seebeck coefficient and Hall density:

   ```python
   data = te.datasets.si_sic(sic_percent=5, sweep="cooling")       # or te.io.read_measurements("my_data.csv", ...)
   ```

3. **The scattering mechanisms.** Choose from the table below, or write one:

   ```python
   def neutral_impurities(state):                                  # any rate in 1/s at the energies state.energy
       return 1e12 * np.ones_like(state.energy)

   my_model = te.TransportModel(material, [te.AcousticPhonons(), te.IonizedImpurities(),
                                           te.CustomRate(neutral_impurities, "neutral impurities")])
   my_model.solve(data["temperature"][::10], data["density"][::10]).seebeck
   ```

The notebook then predicts, fits, finds the best doping, tests nanostructures and estimates the uncertainty. For a polycrystal, a fourth marked cell takes the
size of the grains and the barrier at their boundaries. It ends with a checklist to go through before you publish.

## Models

| Ingredient | Class | Method |
|---|---|---|
| Band | `EllipsoidalBand`, `TabulatedBand` | nonparabolic (Kane) valleys, or a first-principles table |
| Acoustic phonons | `AcousticPhonons` | deformation potential, optional Ravich correction |
| Intervalley phonons | `IntervalleyPhonons` | absorption and emission, six branches for silicon |
| Polar optical phonons | `PolarOpticalPhonons` | Fröhlich coupling with screening, spherical and elongated valleys; the Boltzmann equation solved over all energies |
| Piezoelectric scattering | `PiezoelectricPhonons` | acoustic phonons in crystals such as GaAs, with screening |
| Soft optical phonons | `SoftOpticalPhonons` | crystals close to a ferroelectric one, such as PbTe: a transverse phonon that acts through the spin of the electrons |
| Ionized impurities | `IonizedImpurities` | screening by all valleys (RPA) and exact phase shifts; Born and Thomas–Fermi as options |
| [Collisions between electrons](#collisions-between-electrons) | `ElectronElectronCollisions` | golden rule for all pairs in spherical or ellipsoidal valleys, screened at the frequency of each collision; exchange of energy and momentum between all energies and valleys |
| Alloy disorder | `AlloyDisorder` | Harrison–Hauser |
| Spheres and cylinders | `SphericalInclusions`, `CylindricalInclusions` | full solution of the wave equation, any barrier or well; ellipsoidal valleys for spheres |
| Inclusions of a second material | `AlignedInclusions`, `align_sphere` | barrier from Poisson's equation, then the full solution for that shape on ellipsoidal valleys |
| Pores of other shapes | `ConvexPores` | geometric limit from the volume-to-surface ratio, ellipsoidal valleys |
| Weak inclusions | `BornInclusions` | form factors of spheres, boxes, cylinders and prisms on ellipsoidal valleys, with a validity warning |
| Inclusions on first-principles bands | `FullBand`, `SurfaceInclusions`, `transport_tensors` | any energy surface, from BoltzTraP2 or a table; barriers and wells of any height, or pores with rough walls; solved state by state |
| Electrons and holes | `TwoBandModel`, `two_band_silicon` | charge neutrality at a given doping, bipolar heat, a separate barrier for each carrier |
| Long pores, fixed orientation | `OrientedInclusions` | the same shapes turned one way, and long parallel pores; weak barriers or impenetrable, any direction of the current |
| Grain boundaries as weak scatterers | `BornBoundaries`, `GrainBoundaries`, `BoundaryPotential` | golden rule for thin layers on ellipsoidal valleys, mean free path, or discs with a decaying potential |
| [Barriers at grain boundaries](docs/grain_boundaries.md) | `PolycrystalModel`, `GrainBarrier`, `GrainLayer` | grains and barriers in series: tunnelling, trapped charge, thin layers with a barrier from Poisson's equation, partly covered boundaries, and electrons that exchange energy with phonons in between |
| Lattice thermal conductivity | `PorousLattice`, `silicon_phonons`, `silicon_germanium_phonons` | first-principles phonons, scattered by dopants, free carriers and grains; closed formula or random walk around pores and through films |
| Closely packed pores | `PorousLattice.transport`, `method="walk"` | electrons and phonons followed through the same square, hexagonal or fcc array, with ellipsoidal valleys for the electrons and an optional dead layer under the walls |
| Volume taken by pores | `effective_medium` | factors for spheres, and for cylinders along and across |
| Energy filtering | `ideal_filtering`, `best_threshold`, `PhenomenologicalFilter` | upper bound, or a constant extra rate |
| [Hall effect](#hall-effect) | `hall_factor`, `hall_mobility`, `TransportModel.density_from_hall` | weak field, elongated valleys, polar phonons, electrons and holes together; turns a Hall density into the true one |
| [Generators](#from-the-material-to-a-generator) | `Leg`, `Couple` | one leg or an n-p pair with properties that change along the leg, electrical and thermal contact resistances; efficiency, power and the best current |
| Fitting | `fit_conductivity` | fits the conductivity only, so the Seebeck coefficient stays a prediction |
| Your own | `CustomRate` | any function that returns a rate |

The [theory section](#theory) gives the equations and sources.

## Theory

<!-- theory-start -->

Energies $E$ are measured from the band edge. $N_1(E)$ is the density of states of one valley and one spin, because most
scattering keeps both. The figures in this section are drawn by
[`examples/readme_figures.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/readme_figures.py) with the
default model.

### Transport coefficients

The conductivity and Seebeck coefficient of independent carriers follow from the Boltzmann transport equation by adding the
contributions of all carrier states. In the relaxation-time approximation, they are integrals over the energy:

$$
\sigma = \frac{e^2}{3}\int \chi\thinspace \tau\thinspace dE, \qquad
S = \mp\frac{1}{eT}\thinspace \frac{\int \gamma\thinspace \tau\thinspace dE}{\int \chi\thinspace \tau\thinspace dE}, \qquad
\kappa_e = \frac{1}{3T}\left(\int \zeta\thinspace \tau\thinspace dE - \frac{\left(\int \gamma\thinspace \tau\thinspace dE\right)^2}{\int \chi\thinspace \tau\thinspace dE}\right)
$$

The upper sign is for electrons. The function $\chi$ combines the density of states $D(E)$ of all valleys and spins, the
velocity $v(E)$ and the derivative of the Fermi–Dirac function $f$. The other two contain the distance to the Fermi level
$E_f$:

$$
\chi = v^2 D\left(-\frac{\partial f}{\partial E}\right), \qquad \gamma = (E-E_f)\thinspace \chi, \qquad \zeta = (E-E_f)^2\thinspace \chi
$$

The moments $\Delta_n$ describe how the conductivity is spread over energy:

$$
\Delta_n = \frac{\int E^n\thinspace \chi\thinspace \tau\thinspace dE}{\int \chi\thinspace \tau\thinspace dE}, \qquad
S = \mp\frac{\Delta_1-E_f}{eT}, \qquad
\kappa_e = \frac{\sigma}{e^2T}\left(\Delta_2-\Delta_1^2\right)
$$

So the Seebeck coefficient is large when the center of the current, $\Delta_1$, lies far from the Fermi level. That takes an
asymmetry of $D\thinspace v^2\thinspace \tau$ about $E_f$. The lifetime $\tau(E)$ is where nanostructure comes in. Rates of different
mechanisms add at each energy: $1/\tau=\sum_i 1/\tau_i$.

### Band structure

`EllipsoidalBand` describes equivalent ellipsoidal valleys, with a nonparabolicity $\alpha$:

$$
E(1+\alpha E) = \frac{\hbar^2k_l^2}{2m_l}+\frac{\hbar^2k_t^2}{2m_t}
$$

Two averages of the longitudinal mass $m_l$ and the transverse mass $m_t$ matter:

$$
m_d = \left(m_l\thinspace m_t^2\right)^{1/3}, \qquad \frac{3}{m_c} = \frac{1}{m_l}+\frac{2}{m_t}
$$

The first gives the density of states per valley. The second gives $v^2$ averaged over all directions and valleys, and so the
conductivity. For silicon they are 0.33 and 0.26 $m_e$.

`TabulatedBand` takes the density of states and the root-mean-square velocity from a first-principles calculation. The velocity
must be averaged over the whole energy surface; a slope along one line of the Brillouin zone gives the velocity in that
direction only.

![Band structure and density of states of silicon](docs/images/readme_bands.png)

The silicon calculation that comes with the package was made with VASP: PBE functional, projector augmented waves, 700 eV
plane-wave cutoff, a 12×12×12 k-point grid for the ground state and 45×45×45 for the density of states.

### Fermi level

The carrier density $n$ is an input, usually from the Hall effect. The Fermi level is the energy that gives this density in the
band:

$$
n = \int_0^\infty D(E)\thinspace f(E)\thinspace dE
$$

Energies are counted from the conduction-band edge, so the underestimated band gap of density-functional theory does not enter.
Dopants can precipitate and dissolve again as a sample is heated, so $n$ may change with temperature in a way that no simple
formula gives. Use the measured value at each temperature. `te.io.smooth` smooths noisy data. A Hall density differs from the true
one by the Hall factor, which the model can [calculate](#hall-effect).

![Measured carrier density and calculated Fermi level of silicon with SiC](docs/images/readme_fermi_level.png)

*Phosphorus-doped silicon with SiC inclusions; densities from [arXiv:2110.13375](https://arxiv.org/abs/2110.13375).*

```python
te.fermi_level(te.silicon().band, density=1e26, temperature=500)        # eV
```

### Screening

Mobile carriers screen the charge of the dopants over the length $L$:

$$
\frac{1}{L^2} = \frac{e^2}{\varepsilon_r\varepsilon_0}\int D(E)\left(-\frac{\partial f}{\partial E}\right)dE
$$

$D(E)$ includes all valleys, since all of them screen. At low doping, this becomes the Debye length
$L^2=\varepsilon_r\varepsilon_0k_BT/(e^2n)$. At high doping, only electrons near the Fermi level can respond, and the Debye
formula gives a length that is too short.

![Screening length against carrier density, compared with the Debye formula](docs/images/readme_screening.png)

### Ionized impurities

In doped semiconductors, ionized dopants are often the main source of scattering. A dopant of charge $Ze$ has the screened
potential

$$
V(q) = \frac{Ze^2}{\varepsilon_r\varepsilon_0}\thinspace \frac{1}{q^2+G(q)/L^2}
$$

$G(q)$ says how well the carriers screen at the wave vector $q$. It comes from the Lindhard function at finite temperature (the
random-phase approximation, RPA); $G=1$ is Thomas–Fermi screening. `IonizedImpurities` then solves the radial Schrödinger
equation for the phase shifts $\delta_l$ and gets the rate from $N_i$ dopants per volume:

$$
\sigma_{tr} = \frac{4\pi}{k^2}\sum_{l=0}^{\infty}(l+1)\sin^2(\delta_l-\delta_{l+1}), \qquad \frac{1}{\tau_i} = N_i\thinspace v\thinspace \sigma_{tr}
$$

This follows Sanborn, Allen & Mahan, Phys. Rev. B 46, 15123 (1992). It does not rely on the Born approximation, which is
inaccurate for slow electrons. `method="born"` uses that approximation, and `friedel_sum` checks that the potential is
consistent: the phase shifts should account for about one screening electron per dopant.

Closed forms serve as limits and quick estimates. For strong screening ($kL\ll1$, `strongly_screened_rate`) and for any
Thomas–Fermi screening length in the Born approximation (Brooks–Herring, `brooks_herring_rate`), with $\gamma=4k^2L^2$:

$$
\frac{1}{\tau_i} = \frac{2\pi}{\hbar}N_i\left(\frac{Ze^2L^2}{\varepsilon_r\varepsilon_0}\right)^2N_1(E), \qquad
\frac{1}{\tau_i} = \frac{2\pi}{\hbar}N_i\left(\frac{Ze^2L^2}{\varepsilon_r\varepsilon_0}\right)^2N_1(E)\enspace 
\frac{2}{\gamma^2}\left[\ln(1+\gamma)-\frac{\gamma}{1+\gamma}\right]
$$

`conwell_weisskopf_rate` is the limit without screening (Lundstrom, *Fundamentals of Carrier Transport*). All forms are in SI
units.

### Phonons

**Acoustic phonons** scatter electrons inside a valley. With the deformation potential $D_A$, density $\rho$ and sound velocity
$u$:

$$
\frac{1}{\tau_p} = \frac{2\pi}{\hbar}\thinspace \frac{D_A^2\thinspace k_BT}{\rho u^2}\thinspace N_1(E)
$$

In a nonparabolic band, Ravich's correction multiplies this rate if you give the second deformation potential $D_v$:

$$
\left[1-\frac{\alpha E}{1+2\alpha E}\left(1-\frac{D_v}{D_A}\right)\right]^2-\frac{8}{3}\thinspace \frac{\alpha E(1+\alpha E)}{(1+2\alpha E)^2}\thinspace \frac{D_v}{D_A}
$$

**Intervalley phonons** of energy $\hbar\omega$ move electrons into $Z$ other valleys. With the coupling $D_tK$ and the phonon
number $n_q$:

$$
\frac{1}{\tau_{iv}} = \frac{\pi(D_tK)^2Z}{\rho\thinspace \omega}\left[n_q\thinspace N_1(E+\hbar\omega)\thinspace \frac{1-f(E+\hbar\omega)}{1-f(E)}
+(n_q+1)\thinspace N_1(E-\hbar\omega)\thinspace \frac{1-f(E-\hbar\omega)}{1-f(E)}\right]
$$

They matter in silicon from room temperature up. The constants are those of Jacoboni & Reggiani, Rev. Mod. Phys. 55, 645
(1983).

### Polar optical phonons

In compounds, optical phonons displace atoms of opposite charge and set up an electric field that scatters carriers. For the phonon energy $\hbar\omega$ and the momentum
transfer $q$, Fröhlich's matrix element is

$$
|M|^2 = \frac{e^2\hbar\omega}{2\varepsilon_0}\left(\frac{1}{\varepsilon_\infty}-\frac{1}{\varepsilon_s}\right)\frac{q^2}{(q^2+q_s^2)^2}\enspace G
$$

with the static and high-frequency dielectric constants $\varepsilon_s$ and $\varepsilon_\infty$, the screening by free carriers $q_s$, and the overlap $G$ of the wave functions in a
nonparabolic band. Many carriers also weaken the field that keeps the phonon at the frequency $\omega$. The phonon becomes softer and swings with a larger amplitude, which
cancels part of the screening. The code includes this. It hardly matters in GaAs, where the two dielectric constants are close, but a lot in PbTe.

These phonons change the energy of a carrier by tens of meV, but turn it only a little. It keeps much of its momentum and takes it along to another energy, so no
relaxation time exists. `TransportModel` then solves the Boltzmann equation for all energies together (Rode's method):

$$
\frac{\ell(E)}{\tau_\text{out}(E)} - \sum_\pm \frac{\ell(E\pm\hbar\omega)}{\tau_\text{in}^\pm(E)} = v(E)
$$

Here $\ell$ is the mean free path along the field, and $1/\tau_\text{in}$ contains the cosine of the scattering angle. This happens by itself as soon as a model contains
`PolarOpticalPhonons`, also next to pores, inclusions and impurities:

```python
phonons = [te.PolarOpticalPhonons(), te.AcousticPhonons(), te.PiezoelectricPhonons()]
gaas = te.TransportModel(te.gallium_arsenide(), [*phonons, te.IonizedImpurities()])
gaas.solve(temperature=300, density=1e23).mobility * 1e4                                       # cm^2/(V s)
gaas.with_(te.SphericalInclusions(radius=10e-9, volume_fraction=0.02, barrier=None)).solve(300, 1e23).seebeck
```

![Mobility of GaAs against temperature, and lifetimes against energy](docs/images/readme_polar_phonons.png)

*Pure GaAs. The bar shows measured mobilities at 300 K, 8200 to 8900 cm²/Vs, as collected in [arXiv:1608.03514](https://arxiv.org/abs/1608.03514).*

The model gives 8900 cm²/Vs at 300 K, with nothing fitted here. If every collision counted as a full loss of momentum, it would be 5000 (dashed). The right panel shows why:
above 35 meV, electrons can emit a phonon and leave their state much faster, but the current they carry decays far more slowly.

For another compound, give its `Material` a `high_frequency_dielectric_constant` and a `polar_phonon_energy` in eV.

**Lead telluride** has four elongated valleys, and its masses grow with the temperature. So `lead_telluride` takes the temperature:

```python
pbte = te.TransportModel(te.lead_telluride(300), [te.PolarOpticalPhonons(), te.AcousticPhonons(), te.IonizedImpurities()])
pbte.solve(temperature=300, density=1e25).seebeck * 1e6                                        # microvolts per kelvin
```

![Mobility of cold GaAs, and of PbTe against the density of electrons](docs/images/readme_compounds.png)

*Left: the circle is the purest sample of Wolfe et al. (1970). Right: parameters from [first principles](https://arxiv.org/abs/1809.03799). The left circle is the measured mobility of
[lightly doped PbTe](https://www.iue.tuwien.ac.at/phd/mwagner/node66.html), drawn at an arbitrary low density. The bar and the right circle are measured Hall mobilities from that
study, divided by its Hall factor of 0.9; the circle is read from its figure.*

Lightly doped PbTe comes out close to the measured mobility at 300 K. With many electrons the model conducts too well, by 1.8 times at 10¹⁹ cm⁻³. The screening is not to blame: it agrees
within 4 % with a calculation in which the electrons follow the moving lattice
([`examples/polar_screening.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/polar_screening.py)). The scattering that is missing grows with the temperature
and with the number of electrons, as acoustic phonons do. So for heavily doped PbTe, use an acoustic potential fitted to measurements:

```python
fitted = te.lead_telluride(300).with_(acoustic_deformation_potential=22, valence_deformation_potential=22)
pbte = te.TransportModel(fitted, [te.PolarOpticalPhonons(), te.AcousticPhonons(), te.IonizedImpurities()])
pbte.solve(temperature=300, density=1e25).mobility * 1e4                                       # 1510 cm^2/(V s)
```

This one number gives the measured mobility at 10¹⁹ cm⁻³ within 15 % from 100 to 300 K. It is at the upper end of the 12 to 22 eV that others fitted, but three times the first-principles
value, so it stands for scattering that is not understood. The [validation page](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/validation.md#lead-telluride) shows what we ruled out.

### Soft phonons

PbTe is almost ferroelectric. Its transverse optical phonon is soft, near 1 THz, so lead and tellurium move far against each other. This mixes the two band edges, and because the
spin-orbit coupling is strong, it splits the band for the two spins, as the Rashba effect does in polar crystals. `SoftOpticalPhonons` adds the scattering that results. The strength
comes from first principles ([`examples/soft_phonons.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/soft_phonons.py)), with nothing fitted:

```python
phonons = [te.PolarOpticalPhonons(), te.AcousticPhonons(), te.SoftOpticalPhonons()]
pbte = te.TransportModel(te.lead_telluride(300), [*phonons, te.IonizedImpurities()])
pbte.solve(temperature=300, density=1e25).mobility * 1e4                                       # 2520 cm^2/(V s), 2800 without soft phonons
```

It lowers the mobility by 10 % at 10¹⁹ cm⁻³ and by 25 % at 10²⁰ cm⁻³, which is about 15 % of the scattering that is missing at 300 K. Two soft phonons at once, a process
[proposed for SrTiO₃](https://arxiv.org/abs/2007.14947), are far too weak in PbTe. Do not add `SoftOpticalPhonons` to the fitted potential of 22 eV above, which already
stands for all that is missing. Together with them, 20 eV fits.

### Piezoelectric scattering

In crystals without inversion symmetry, such as GaAs, acoustic phonons also set up an electric field. `PiezoelectricPhonons` adds this scattering, averaged over the
directions of a crystal with the structure of zinc blende:

$$
|M|^2 = \frac{e^2 k_BT}{\varepsilon_s\varepsilon_0}\enspace K^2\enspace\frac{q^2}{(q^2+q_s^2)^2}\enspace G, \qquad
K^2 = \frac{e_{14}^2}{\varepsilon_s\varepsilon_0}\left(\frac{12}{35\thinspace c_l}+\frac{16}{35\thinspace c_t}\right)
$$

Here $e_{14}$ is the piezoelectric constant, and $c_l$ and $c_t$ are the averaged elastic constants for longitudinal and transverse waves. It counts in pure and cold crystals: in
GaAs it lowers the mobility by 40 % at 77 K, but by only 3 % at 300 K. Silicon, germanium and PbTe have inversion symmetry and no such scattering. For another compound, give its
`Material` a `piezoelectric_constant` in C/m² and `elastic_constants` ($c_{11}$, $c_{12}$, $c_{44}$) in Pa.

### Collisions between electrons

Two electrons that collide pass energy $\hbar\omega$ and momentum $\hbar\mathbf q$ from one to the other. Their total momentum stays the same, so these collisions have no relaxation time
and cannot be added to the other rates. They act in three ways:

- Electrons of different energy drift at different speeds, because impurities slow down fast electrons less than slow ones. Collisions even this out, which lowers the mobility.
- In ellipsoidal valleys, a collision between two valleys keeps the momentum but not the current, because the masses differ.
- They stop the flow of heat more than that of charge, so the Lorenz number falls.

If the distribution departs from equilibrium by $\phi\thinspace(-\partial f/\partial E)$, the collisions consume

$$
\frac{1}{4k_BT}\sum_{\mathbf k_1\mathbf k_2\mathbf q}\frac{2\pi}{\hbar}\left|\frac{e^2}{\varepsilon_0\varepsilon_r\thinspace q^2\thinspace\epsilon(\mathbf q,\omega)}\right|^2
f_1f_2(1-f_3)(1-f_4)\enspace(\phi_1+\phi_2-\phi_3-\phi_4)^2\enspace\delta(E_1+E_2-E_3-E_4)
$$

Here 1 and 2 are the electrons before the collision, 3 and 4 after it, and $\epsilon(\mathbf q,\omega)$ is the screening by all valleys at the frequency of the collision (RPA). `TransportModel` adds this matrix to the
Boltzmann equation and solves it for all energies and for both axes of the valleys together:

```python
silicon = te.bulk_silicon_model().with_(te.ElectronElectronCollisions())                       # not part of bulk_silicon_model itself
silicon.solve(temperature=300, density=1e24).mobility * 1e4                                    # 446 cm^2/(V s), 495 without these collisions
```

![Mobility and Lorenz number of silicon with and without collisions between electrons](docs/images/readme_electron_collisions.png)

In silicon, they matter most near 10¹⁸ cm⁻³, where they lower the mobility by 10 % at 300 K and the Lorenz number by 16 %. In light doping the electrons rarely meet. In heavy doping most collisions are forbidden, because
the final states are full: 1 % of the mobility is lost at 10²⁰ cm⁻³. The Seebeck coefficient changes by about 1 % at most. Measured mobilities near 10¹⁸ cm⁻³ are still much lower than the model, so these collisions explain only a part of that gap.

Three checks have known answers. In a thin hydrogen plasma, collisions between electrons leave 58 % of the conductivity (Spitzer & Härm, 1953), and the code approaches this within 1 %. In a cold metal, the lifetime
follows Fermi-liquid theory within 1 %. Random pairs of electrons in the valleys of silicon and PbTe give the same sums. More is on the [validation page](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/validation.md#collisions-between-electrons).

`PolycrystalModel` uses the same collisions between two [barriers at grain boundaries](#barriers-at-grain-boundaries), where they help phonons to even out the energy. The band must be an `EllipsoidalBand`. One state takes about a second.

### Alloy disorder

The random arrangement of atoms in an alloy with atomic fraction $x$ and cubic lattice constant $a$ scatters electrons at the
rate (Harrison & Hauser, Phys. Rev. B 13, 5347 (1976))

$$
\frac{1}{\tau_a} = \frac{3\pi^3}{8\hbar}\thinspace x(1-x)\thinspace U_A^2\thinspace \frac{a^3}{4}\thinspace N_1(E)
$$

The alloy potential $U_A$ is usually fitted. Papers use different prefactors, so a value belongs to the expression it was fitted
with.

### Pores and inclusions

A pore or inclusion acts as a region with a different potential:

$$
U(\mathbf r) = U_0 \enspace \text{ inside}, \qquad U(\mathbf r) = 0 \enspace \text{ outside}
$$

For a pore, $U_0$ is the electron affinity. For a second phase it is the height of the barrier, negative for a well. The
[next section](#band-alignment-of-an-inclusion) calculates that height, and the bending of the bands that the step leaves out.

**Any barrier height.** `SphericalInclusions` and `CylindricalInclusions` solve the wave equation inside and outside the
inclusion and sum all partial waves. This is exact for one inclusion. The rate is $N\thinspace v\thinspace \sigma_{tr}$ for $N$ inclusions per volume, so the volume
fraction should stay small.

**Weak barriers.** Fermi's golden rule gives the rate from the matrix element of the potential:

$$
\frac{1}{\tau_{np}} = \frac{2\pi}{\hbar}\thinspace N\int\frac{d^3k'}{(2\pi)^3}\thinspace |M_{\mathbf{kk}'}|^2(1-\cos\theta)\thinspace \delta(E-E'), \qquad
M_{\mathbf{kk}'} = \int e^{i(\mathbf k-\mathbf k')\cdot\mathbf r}\thinspace U(\mathbf r)\thinspace d^3r
$$

Here $\theta$ is the angle between the velocities of the electron before and after. With $\mathbf q=\mathbf k-\mathbf k'$, the matrix
elements of a sphere of radius $r_0$ and a cylinder of radius $r_0$ and height $h$ are

$$
M_\text{sphere} = \frac{4\pi U_0}{q^3}\left[\sin(qr_0)-qr_0\cos(qr_0)\right], \qquad
M_\text{cylinder} = 2\pi r_0U_0h\enspace \frac{J_1(q_rr_0)}{q_r}\enspace \frac{\sin(q_zh/2)}{q_zh/2}
$$

and that of a box with the sides $l_x$, $l_y$ and $l_z$ is

$$
M_\text{box} = 8\thinspace U_0\enspace \frac{\sin(q_xl_x/2)}{q_x}\enspace \frac{\sin(q_yl_y/2)}{q_y}\enspace \frac{\sin(q_zl_z/2)}{q_z}
$$

`BornInclusions` uses these and the ones of triangular prisms, averaged over orientation. For fast electrons, they hold
while $U_0$ is well below $\hbar v$ divided by the size. For higher barriers the class warns you and names the alternatives.

**High barriers and pores much larger than the wavelength.** The rate then depends only on the ratio of volume to surface, for
any convex shape (`ConvexPores`):

$$
\tau_{np} = \frac{4\thinspace l_c}{\phi\thinspace v}, \qquad l_c = \frac{\text{volume}}{\text{surface}}
$$

**Volume.** Pores also take away conducting volume. If they are farther apart than the mean free path, they multiply $\sigma$,
$\kappa_e$ and the lattice thermal conductivity by the same factor (`effective_medium`):

| Porosity φ | Factor |
|---|---|
| spherical pores | 2(1 − φ)/(2 + φ) |
| parallel cylinders, current across them | (1 − φ)/(1 + φ) |
| parallel pores of any shape, current along them | 1 − φ |

For pores closer than the mean free path, see [Closely packed pores](#closely-packed-pores).

![Power factor of porous silicon against doping and pore radius](docs/images/readme_pores.png)

*Silicon at 500 K with a pore barrier of 4.05 eV. Scattering and the lost volume are both included.*

Pores of a few nanometres at 5 % porosity lower the highest power factor by 15 to 25 %, and the best doping moves up by about
10 % (left). The radius matters as much as the porosity (right). Large pores cost little more than the volume they take. Small ones
scatter more, because the same volume then has more surface: at 5 % porosity, the loss grows from 8 % at 30 nm to 34 % at 1 nm.

**Shape of the pores.** The next figure compares separate pores of four shapes with the same volume:

![Lifetimes for spherical, cylindrical, cubic and prismatic pores, and the change of the power factor against their size](docs/images/readme_pore_shapes.png)

*Solid lines: impenetrable pores much larger than the wavelength (`ConvexPores`). Dashed line: the full solution for spheres with a barrier
of 4.05 eV (`SphericalInclusions`). The volume lost to the pores is not included.*

A sphere has the least surface for its volume and scatters least. A cylinder as high as it is wide has 14 % more surface, a cube 24 % and
a triangular prism with equal edges 40 %, and their scattering rates grow by the same factors. Size matters more than shape: for the volume of a 4 nm sphere, the
power factor falls by 8 % with spheres and by 10 % with prisms, and for that of a 10 nm sphere by 3 % and 4 %. The dashed line shows where the simple formula ends: slow
electrons have a wavelength longer than the pore, and the full solution gives them up to twice the scattering rate.

### Long pores and pores with a fixed orientation

Etched or templated pores often run through the whole material, all in one direction. An electron then keeps its motion along the
pores, here the $z$ axis, and can only scatter to states with the same $k_z$. On the ellipsoidal energy surface, an ellipse of such
states is left. The matrix element per length of pore is an integral over the cross-section $A$:

$$
M_\text{long} = U_0\int_A e^{i(q_xx+q_yy)}\thinspace dx\thinspace dy, \qquad q_z=0, \qquad
\frac{1}{\tau_{np}(\mathbf k)} = \frac{\phi}{2\pi\hbar A}\oint\frac{|M_\text{long}|^2}{|\nabla_\perp E|}\thinspace(1-\cos\theta)\thinspace dl'
$$

Here $\nabla_\perp E$ is the gradient across the pores, $dl'$ a step along the ellipse, and $\theta$ the angle between the velocities
across the pores before and after.

For a rectangle, a circle and a triangle, these are the matrix elements of Hosseini, Romano and Greaney
([ACS Appl. Energy Mater. 2021](https://doi.org/10.1021/acsaem.0c02640), Eqs. 12 to 14). `OrientedInclusions` has them, and also
those of boxes, cylinders and triangular prisms of finite length (Eqs. 8 to 11). The axes of the pores are those of the crystal, and
`current` sets the direction of the current. The rate of each valley and axis is in `valley_rates`.

These equations are for weak barriers. The barrier of a real pore is several eV high, so use `barrier=None`. The pores are then
impenetrable and reflect electrons at their faces. In the coordinates that make the energy surface
[a sphere](#scattering-on-ellipsoidal-energy-surfaces), a face of area $A_f$ with the normal $\boldsymbol\nu$ adds

$$
\frac{1}{\tau_i} = \frac{3}{4}\thinspace N\thinspace v\sum_f A_f\thinspace \nu_{f,i}^2, \qquad i = x, y, z
$$

![Lifetimes for long pores, and the conductivity with flat pores for three directions of the current](docs/images/readme_long_pores.png)

*Left: lifetimes for long pores of three cross-sections. Right: long pores with a flat, rectangular cross-section, for current in three
directions. The volume lost to the pores is not included.*

Long pores of 10 nm radius scatter electrons 20 to 60 times less often than phonons and dopants do (left, between 0.05 and 0.3 eV),
whatever their cross-section.
Such pores hardly change the Seebeck coefficient, and the conductivity falls mostly by the volume they take. Thin, flat pores do
affect the current that has to pass their wide side (right).

```python
model = te.bulk_silicon_model()
square = te.OrientedInclusions("box", (10e-9, 10e-9, np.inf), volume_fraction=0.05, barrier=None, current="x")
flat = te.OrientedInclusions("box", (3e-9, 15e-9, np.inf), 0.05, None)          # current along x, onto the wide side
model.with_(flat).solve(300, 1e26).conductivity

# lifetime of single wave vectors, measured from the bottom of a valley along x, for a weak barrier
weak = te.OrientedInclusions("right prism", (4e-9, 3e-9, np.inf), 0.05, barrier=0.02)
weak.lifetime_at([[5e8, 2e8, 0], [0, 4e8, 1e8]], te.silicon().band)
```

### Band alignment of an inclusion

Where two materials touch, electrons move until one Fermi level holds everywhere. The charge that has moved bends the bands.
Around a spherical inclusion, the conduction-band edge $E_c(r)$ follows from Poisson's equation:

$$
\frac{1}{r^2}\frac{d}{dr}\left(\varepsilon\thinspace r^2\thinspace\frac{dE_c}{dr}\right) = e^2\left[N_D(r)-n(r)\right], \qquad
n(r) = \int D(E)\thinspace f\left(E+E_c(r)-E_f\right)dE
$$

$N_D$ is the density of ionized dopants, $n$ the density of electrons and $\varepsilon$ the permittivity, each with the values of the
material at $r$. Far away, $E_c=0$ and $n=N_D$. At the contact, $E_c$ jumps by the offset $\Delta E_c$ between the two materials.
Electrons and bands depend on each other, so `align_sphere` solves both together.

For SiC in silicon, internal photoemission gave offsets of 0.45 eV for the conduction band and 1.7 eV for the valence band (Afanas'ev
et al., quoted in [this paper](https://www.nature.com/articles/s41598-017-17985-9)). The band gaps, 2.36 and 1.12 eV, fit these numbers only if
the conduction band of SiC lies below that of silicon at the contact: $\Delta E_c=-0.45$ eV.

![Band edge in and around a SiC particle, and the height of the barrier against the size of the particle](docs/images/readme_aligned_bands.png)

*Left: the aligned bands of a particle. Right: the band edge at its center, for* $\Delta E_c=-0.45$ *eV.*

- **SiC becomes a barrier.** Electrons flow from the doped silicon into the SiC and raise its band. In a particle of 8 nm, about 50 electrons
  are enough. The band edge at the center ends up 0.12 eV above that of silicon, at the Fermi level.
- **The contact has a structure of its own.** The silicon next to the particle loses electrons, which leaves a thin rim, here 0.21 eV high.
  Just inside the SiC a narrow dip remains.
- **The barrier grows with size and doping.** The band bends only where there are electrons. Once it rises above the Fermi level,
  few are left to bend it further. In a large, undoped particle the Fermi level would end up near the middle of the gap, with a barrier of about half
  the gap. Particles of a few nanometres are too small for that: even at 100 nm the barrier is still below 0.4 eV at this doping.
- **The offset matters less than one might expect.** Without any step at the contact, the center is at 0.15 eV instead of 0.12 eV.

```python
sic = te.silicon_carbide()
bands = te.align_sphere(radius=4e-9, offset=-0.45, matrix=te.silicon(), inclusion=sic, temperature=500, density=2.8e26)
bands.center, bands.rim, bands.fermi_level                              # eV from the band edge of silicon
bands.r, bands.band_edge, bands.density                                 # the profile, m, eV and 1/m^3

# acceptors in the SiC, or electrons trapped at its surface, make the barrier higher
te.align_sphere(4e-9, -0.45, te.silicon(), sic, 500, 2.8e26, inclusion_doping=-1e26).center
te.align_sphere(4e-9, -0.45, te.silicon(), sic, 500, 2.8e26, interface_carriers=3e17).rim          # 3e13 per cm^2
```

`AlignedInclusions` uses the calculated profile, rim and dip included, as the potential that scatters. It solves the wave equation for it at
the temperature and carrier density of each calculation. The model treats the density of electrons at each point like that of a uniform crystal.
That is a rough description of the dip, which is only about 1 nm wide.

### The filtering valley

Energy filtering needs a mechanism that scatters slow electrons more than fast ones. Inclusions with a low barrier do this: the lifetime
has a valley, with its lowest point close to the height of the barrier.

![Lifetime against energy for flat barriers and for SiC with aligned bands, and the energy of the shortest lifetime](docs/images/readme_valley.png)

*The dots mark the lowest point of each valley. Middle: SiC in silicon with 2.8 × 10²⁰ carriers per cm³, for three steps at the contact.*

Three things shape the curves of a flat barrier (left):

- **Below the barrier,** an electron cannot enter the inclusion and bounces off. A faster electron meets more inclusions per second, so
  the lifetime falls as the energy rises.
- **Above the barrier,** the electron passes through and is turned only a little, less and less as its energy grows. The lifetime
  rises again. For a barrier of 0.1 eV it is 4.5 times longer at 0.5 eV than at the bottom of the valley.
- **With a high barrier,** all electrons that carry current are below it. The valley moves out of reach, and the inclusions act like hard walls (dashed line).

To filter, the barrier should therefore lie within the energies that carry the current, close to the Fermi level. The alignment
of the bands puts it there by itself, because electrons keep flowing into a small particle until its band edge has risen to about the Fermi level.
The aligned SiC (middle) has its valley between 0.10 and 0.24 eV. With the measured offset, the dip at the contact lets some slow electrons pass, which
gives the peak near 0.04 eV.

A valley alone is not enough. It must also be deep compared with the other mechanisms, because the shortest lifetime decides.
An electron travels $4r_0/3\phi$ between two spheres, about 100 nm for a radius of 4 nm and a volume fraction of 5 %. In silicon with
3 × 10²⁰ carriers per cm³ at 500 K, phonons and dopants limit the lifetime to about 10 fs, against 380 fs at the bottom of
the 0.1 eV valley. The Seebeck coefficient then changes by about 1 % at most. A larger volume fraction or a matrix with less scattering makes
the effect larger, and so does a structure in which electrons cannot go around the barrier. The next section compares the two cases.

To find the valley for your own material:

```python
matrix = te.bulk_silicon_model()
state = matrix.state(temperature=500, density=3e26)
rate = te.SphericalInclusions(radius=4e-9, volume_fraction=0.05, barrier=0.1).rate(state)       # or AlignedInclusions(...)
print("strongest scattering at", state.energy[rate.argmax()], "eV")
print("share of all scattering there", (rate / (rate + 1 / matrix.lifetime(state))).max())
```

### SiC in silicon: from the barrier to the current

How much a barrier filters depends on whether electrons can avoid it. Two limits frame the answer:

1. **Separate particles.** Electrons go around them and are only scattered. This is `AlignedInclusions`.
2. **Barriers across every path,** for example along the grain boundaries. Only electrons above the barrier carry current. This is
   `ideal_filtering` with the calculated barrier as its threshold.

![Conductivity and Seebeck coefficient of silicon with 5 % SiC, measured and calculated for both limits](docs/images/readme_sic_filtering.png)

*Circles: 5 % SiC, heating, from [arXiv:2110.13375](https://arxiv.org/abs/2110.13375). The particles are 8 nm wide, as measured there. The lines use the
measured carrier density and the mean free path fitted to the sample without SiC (2.5 nm). Nothing is fitted to the sample with SiC. The
gray line lies under the blue one.*

Separate particles hardly change the current, because phonons, dopants and grains scatter far more often. If every electron has to cross
the barrier, the conductivity falls and the Seebeck coefficient rises by about as much as in the experiment. The low barrier from the
aligned bands therefore explains both changes at once, provided that it lies across the paths of the electrons.

It must also do so often. `ideal_filtering` lets electrons keep their energy after a barrier, but phonons even it out within about 7 nm in this
silicon. With this [exchange of energy](#barriers-at-grain-boundaries), the calculated barrier at the boundaries of
the 88 nm crystallites gives an rms difference of 9 % or 13 % for the conductivity, and of 17 % or 5 % for the Seebeck coefficient, depending on the model of the
silicon. This counts collisions inside the 8 nm wide barrier as if it were silicon.

This is an explanation of the trend, not a fit. The numbers shift with the offset at the contact and with the model of the silicon around the
particles; [Validation](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/validation.md#silicon-with-sic) shows by how much.

```python
matrix = te.bulk_silicon_model().with_(te.GrainBoundaries(2.5e-9))
barrier = te.align_sphere(4e-9, -0.45, te.silicon(), te.silicon_carbide(), 500, 2.8e26).center
separate = matrix.with_(te.AlignedInclusions(4e-9, 0.05, te.silicon_carbide(), -0.45)).solve(500, 2.8e26)
across = te.ideal_filtering(matrix, 500, 2.8e26, np.array([0, barrier]))         # without and with the barrier
```

**Which inclusions raise the Seebeck coefficient?** The map covers a range of radii and of steps at the contact for separate particles in an
ideal crystal:

![Change of the Seebeck coefficient and power factor against radius and step at the contact](docs/images/readme_inclusion_map.png)

*Silicon with 5 % undoped SiC-like spheres at 600 K. Only scattering is included. Blue is a gain, red a loss.*

Small particles whose band edge lies well below that of silicon raise the Seebeck coefficient most, here by up to 6 %. They are too small for
the band to rise to the Fermi level, so they stay wells, which scatter slow electrons more than fast ones. Around a step of zero, a low barrier
gives a faint gain at all sizes. The power factor of separate particles hardly gains anywhere (0.1 % at best), since the conductivity
falls too. The best combination depends on the material, doping and temperature, so draw this map for your own case with `inclusion_map` in
`examples/readme_figures.py`. Treat radii near 1 nm as a guide only: such an inclusion has few atoms, and its potential has no sharp edge.

### Electrons and holes, and inclusions that stop one of them

When a semiconductor gets hot, electrons are lifted across the gap $E_g$ and leave holes behind. The holes push the Seebeck coefficient the other
way, and pairs of both carry heat. Each band has its own conductivity and Seebeck coefficient, $\sigma_e$, $S_e$ and $\sigma_h$, $S_h$, and

$$
S = \frac{\sigma_eS_e+\sigma_hS_h}{\sigma_e+\sigma_h}, \qquad
\kappa_\text{bi} = T\thinspace\frac{\sigma_e\sigma_h}{\sigma_e+\sigma_h}\thinspace(S_e-S_h)^2
$$

`TwoBandModel` takes the net doping $N_D-N_A$ and finds the Fermi level at which the crystal is neutral, $n-p=N_D-N_A$. Both kinds of carriers
screen the dopants, which attract the majority carriers and repel the minority carriers.

Both losses vanish if the minority carriers cannot move. An inclusion does this if its valence band forms a barrier for holes while its conduction
band lines up with that of the matrix. `with_spheres` takes one barrier for each carrier:

```python
silicon = te.two_band_silicon()
silicon.solve(temperature=1000, net_doping=1e24).bipolar_thermal_conductivity           # W/(m K)
silicon.with_spheres(radius=3e-9, volume_fraction=0.05, conduction_barrier=0, valence_barrier=0.3).solve(1000, 1e24).seebeck

# SiC in n-type silicon: the bands line up for the electrons, and the bending acts on the holes the other way round
particles = te.AlignedInclusions(radius=4e-9, volume_fraction=0.05, inclusion=te.silicon_carbide(), offset=-0.45)
both = silicon.with_(electrons=[particles], holes=[particles.for_minority(barrier=1.7)])
both.solve(900, 1e25).bipolar_thermal_conductivity
```

![Conductivity of undoped silicon, and change of the power factor by inclusions that stop holes](docs/images/readme_two_bands.png)

*Left: measured conductivity after Morin & Maita, Phys. Rev. 96, 28 (1954). Right: a semiconductor with masses of 1 (electrons) and 0.5 (holes), a
Fermi level at the conduction-band edge and 10 % spheres of 3 nm radius.*

- **Which carriers are stopped matters most.** In the example on the right, spheres that stop both cost 9 to 25 % of the power factor. The same spheres raise it by
  up to 5 % if they stop holes only.
- **Separate particles stop part of the holes.** They lower the bipolar heat by 44 % at 300 K and by 24 % at 600 K. The dashed line is the limit in which every hole has
  to cross a barrier, as in closed films around the grains: 17 % more power factor at 600 K and 80 % less bipolar heat.
- **The holes need a long mean free path.** In silicon at 900 to 1100 K, phonons stop them after a few nanometres anyway. Separate SiC particles (5 %, 4 nm radius) then
  lower the bipolar heat by only 2 to 4 %.

### Scattering on ellipsoidal energy surfaces

An inclusion scatters an electron from $\mathbf k$ to any $\mathbf k'$ of the same energy. In silicon these states lie on an
ellipsoid, about 2.3 times longer along the valley than across it. The golden rule becomes an integral over that surface, as
in both silicon papers:

$$
\frac{1}{\tau(\mathbf k)} = \frac{N}{(2\pi)^2\hbar}\int_{E(\mathbf k')=E(\mathbf k)}
\frac{|M_{\mathbf{kk}'}|^2}{|\nabla_{\mathbf k'} E|}\thinspace(1-\cos\theta)\enspace dS'
$$

The size of $\mathbf q=\mathbf k-\mathbf k'$, and so the matrix element, now depends on both directions and not only on the
angle between them. The angle $\theta$ is the one between the velocities, which on an ellipsoid do not point along $\mathbf k$.
The factor $1-\cos\theta$ is exact for a spherical band, where all states of one energy have the same speed. On an
ellipsoid, ThermoElectric replaces it with the momentum lost along each axis (step 3). The calculation has four steps.

**1. Scale the axes.** With $k_i=\sqrt{m_i/m_d}\enspace w_i$, the ellipsoid becomes a sphere of radius $K$, with
$\hbar^2K^2/2m_d=E(1+\alpha E)$ (Herring & Vogt, Phys. Rev. 101, 944 (1956)). The weight $dS'/|\nabla E|$ then is the same in every direction
$\mathbf n'$ of that sphere, and

$$
q^2 = K^2\left[\frac{m_l}{m_d}\thinspace(n_l-n_l')^2+\frac{m_t}{m_d}\thinspace(\mathbf n_t-\mathbf n_t')^2\right]
$$

In real space the same step stretches a sphere of radius $r_0$ into a spheroid with the semi-axes $r_0\sqrt{m_l/m_d}$ and
$r_0\sqrt{m_t/m_d}$. Its volume does not change. Scattering of an electron with an ellipsoidal band by a sphere is therefore the same problem as
scattering of an electron with a spherical band by a spheroid.

**2. Find the scattering $W$ between two directions.** `BornInclusions` puts $q$ into the matrix elements above. `SphericalInclusions`
solves the wave equation for the spheroid. Its partial waves are coupled, because the spheroid is not round.

**3. Take the momentum lost along each axis.** For a spherical band, this gives back the factor $1-\cos\theta$.

$$
\frac{1}{\tau_i} = \frac{\left\langle W\thinspace(n_i-n_i')^2\right\rangle}{2\left\langle n_i^2\right\rangle}, \qquad i = l, t
$$

**4. Average over the valleys.** In a cubic crystal each axis counts with its share in the conductivity:

$$
\frac{1}{\tau_{np}} = \frac{m_l^{-1}\thinspace\tau_l^{-1}+2\thinspace m_t^{-1}\thinspace\tau_t^{-1}}{m_l^{-1}+2\thinspace m_t^{-1}}
$$

![Ellipsoidal energy surface, scaled inclusion, and scattering rates along and across the valley](docs/images/readme_ellipsoid.png)

*Silicon. Left: a transition on the energy surface. Middle: a sphere of 4 nm radius after the scaling. Right: the rates for SiC with aligned
bands at 500 K and 2.8 × 10²⁰ cm⁻³. Dashed: a spherical valley with the same number of states.*

Electrons lose their motion across the valley faster than their motion along it: 3 to 4 times faster for a flat barrier of 0.3 eV, and 1 to 3
times for the aligned SiC. For a flat barrier, the average rate is about a third higher
than for a spherical valley. For pores much larger than the wavelength, step 3 can be done by hand and gives a factor of 1.37 for silicon, whatever
the shape of the pores, if they are oriented at random. `ConvexPores` includes it.

```python
s = te.carrier_state(te.silicon(), temperature=300, density=1e26)
spheres = te.SphericalInclusions(radius=4e-9, volume_fraction=0.05, barrier=0.3)
along, across = spheres.axis_rates(s)                                   # 1/s on s.energy
average = spheres.rate(s)                                               # what TransportModel uses
round_valley = te.SphericalInclusions(4e-9, 0.05, 0.3, valley="sphere").rate(s)     # for comparison
```

For another material, give its two masses to `EllipsoidalBand`. `AlignedInclusions` has the same `axis_rates` and `valley` options.

### First-principles energy surfaces

Two masses describe silicon well only near the band edge. At 0.13 eV its valleys meet at the X point, and other materials have warped or
several bands from the start. `FullBand` takes energies on a mesh of $\mathbf k$ points and cuts the surface of each energy into pieces $j$ with
the velocity $\mathbf v_j$ and the number of states $w_j=dS_j/(8\pi^3|\nabla_{\mathbf k}E|)$. `SurfaceInclusions` then scatters electrons between these pieces.
The scattering is elastic, so the Boltzmann equation becomes a set of linear equations for the mean free paths $\mathbf F_j$:

$$
\mathbf v_j = \frac{\mathbf F_j}{\tau_0(E)}+\sum_k K_{jk}\thinspace w_k\thinspace(\mathbf F_j-\mathbf F_k)
$$

$\tau_0$ is the lifetime of all other mechanisms. `transport_tensors` solves these equations and returns the conductivity, the Seebeck
coefficient and the electronic thermal conductivity as 3 × 3 tensors, so the crystal does not have to be cubic. There is no relaxation-time
approximation for the inclusions. There are three choices for $K$:

- **Weak barriers:** $K_{jk}=\frac{2\pi}{\hbar}N\thinspace|M(\mathbf k_j-\mathbf k_k)|^2$, with the matrix elements of
  [Pores and inclusions](#pores-and-inclusions).
- **Barriers and wells of any height** (`method="waves"`): the same with the scattering matrix $T$ of the [wave equation](#barriers-of-medium-height-on-real-bands) in place of $M$.
- **Pores with rough walls** (`barrier=None`), larger than the wavelength: an electron that hits the wall leaves in any state that moves away from it, with a
  probability proportional to its speed along the normal. In a spherical valley this takes 13/9 of the momentum that smooth walls take.

![Density of states of silicon, and scattering rates of weak inclusions, for the full band and for six ellipsoids](docs/images/readme_full_band.png)

*Silicon from an empirical pseudopotential, with the masses of the same calculation for the ellipsoids. 300 K, 10²⁰ cm⁻³.*

Up to 0.1 eV, the ellipsoids give the rate within about 15 %. Above the meeting point the full band scatters twice as strongly at 0.2 eV. Between the two sides
of a band crossing, the wave functions hardly overlap. With the overlap left out (pale line), the rate at 0.2 eV is about 40 % too high.

```python
a = 5.43e-10
cell = a / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])              # vectors of the primitive cell, m
band = te.FullBand.from_function(te.silicon_pseudopotential, cell, gap_energy=10.9, mesh=(32, 32, 32),
                                 energy_max=0.6, levels=16)
full = te.TransportModel(te.silicon().with_(band=band),
                         [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()])
rough = te.SurfaceInclusions("sphere", (4e-9,), volume_fraction=0.05, barrier=None)
te.transport_tensors(full.with_(rough), temperature=300, density=1e26).conductivity         # S/m, 3 x 3
```

For your own calculation, install [BoltzTraP2](https://gitlab.com/sousaw/BoltzTraP2) (Python 3.12 or later, `pip install "ThermoElectric[boltztrap]"`) and give the
folder:

```py
band = te.FullBand.from_boltztrap("my_vasp_run", derivatives=True)      # derivatives need LOPTICS = .TRUE. in VASP
```

BoltzTraP2 is a separate program under the GPL. Please cite [its paper](https://doi.org/10.1016/j.cpc.2018.05.010) too. `FullBand` also takes a
plain array of energies, for example from Wannier interpolation.

### Barriers of medium height on real bands

A barrier of 0.1 to 1 eV is too strong for the golden rule and too low for a wall. Partial waves solve the problem for a sphere in an
[ellipsoidal valley](#scattering-on-ellipsoidal-energy-surfaces), but calculated bands have no such simple shape. `method="waves"` therefore solves
the wave equation in its integral form, where the band enters only through the energies $E(\mathbf k)$:

$$
\psi_{\mathbf k}(\mathbf r)=e^{i\mathbf k\cdot\mathbf r}+\int G(\mathbf r-\mathbf r')\thinspace U(\mathbf r')\thinspace\psi_{\mathbf k}(\mathbf r')\thinspace d^3r', \qquad
G(\mathbf r)=\int\frac{d^3k}{(2\pi)^3}\thinspace\frac{e^{i\mathbf k\cdot\mathbf r}}{E-E(\mathbf k)+i0}
$$

The matrix element of the golden rule is then replaced by $T_{\mathbf k'\mathbf k}=\int e^{-i\mathbf k'\cdot\mathbf r}\thinspace U\thinspace\psi_{\mathbf k}\thinspace d^3r$. To build
the wave from the states of the perfect crystal is an established method for quantum dots
([Wang & Zunger, 1999](https://doi.org/10.1103/PhysRevB.59.15806)). Here it gives scattering rates.

![Scattering rates of spheres with barriers of 0.1 and 0.25 eV in silicon, from the golden rule, from six ellipsoids and from the full band](docs/images/readme_medium_barriers.png)

*Silicon from an empirical pseudopotential, with the masses of the same calculation for the ellipsoids.*

- **The golden rule fails.** For electrons of 0.05 to 0.1 eV, it gives 2 to 5 times the rate for a barrier of 0.1 eV, and 9 to 22 times for 0.25 eV.
- **Ellipsoids are good up to about 0.15 eV,** where they give the rate within 12 %. Above the energy where the valleys meet, the
  full band has more states: at 0.3 eV it scatters 2.2 times as strongly for the lower barrier and 1.2 times for the higher one.
- **Doped silicon hardly notices the difference.** At 300 K, 10²⁰ cm⁻³ and with phonons and dopants, these spheres lower the conductivity by 3 to 5 % in both
  descriptions, and change the Seebeck coefficient by less than 1 %.

```py
medium = te.SurfaceInclusions("sphere", (4e-9,), volume_fraction=0.05, barrier=0.25, method="waves")
te.transport_tensors(full.with_(medium), temperature=300, density=1e26).seebeck             # one to two minutes
```

The bands scatter separately, since a table of energies does not contain the wave functions.
[`examples/two_band_inclusions.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/two_band_inclusions.py) tests this with the wave functions of the two
bands that cross at X: the rate changes by at most 4 % for a barrier of 0.2 eV and 11 % for 0.05 eV.

### Grain boundaries

`GrainBoundaries` limits the mean free path to the grain size, $1/\tau_g=v/L_g$. With a reflection probability it uses the
weak-scattering limit of Mayadas & Shatzkes, Phys. Rev. B 1, 1382 (1970).

`BoundaryPotential` follows Minnich et al., Phys. Rev. B 80, 155327 (2009). The boundary is made of discs of radius $r_0$ with a
potential $U_g$ that decays over the distance $z_0$:

$$
M = 4\pi U_g\thinspace \frac{z_0}{1+(q_zz_0)^2}\enspace r_0^2\enspace \frac{J_1(q_rr_0)}{q_rr_0}
$$

`BornBoundaries` applies the golden rule of [weak inclusions](#pores-and-inclusions) to a layer that covers the whole boundary. A flat layer keeps the momentum along itself, so an electron passes
or flies straight back, with the velocity $v_n$ across the layer reversed. For a layer of height $U$ and width $w$, the golden rule gives the probability of the latter,

$$
R = \left(\frac{Uw}{\hbar v_n}\right)^2\left[\frac{\sin(qw/2)}{qw/2}\right]^2
$$

where $q$ is the change of the wave vector, $2mv_n/\hbar$ in a parabolic band. An electron meets $|v_n|/L$ boundaries per second and loses $2v_n$ at each reflection, so that

$$
\frac1{\tau_b} = \frac{\left\langle v_n^2\enspace 2|v_n|R/L\right\rangle}{\left\langle v_n^2\right\rangle} \enspace\longrightarrow\enspace \frac{3}{L}\thinspace\frac{(Uw)^2}{\hbar^2v} \enspace\text{ for thin layers in a spherical valley}
$$

The averages run over the directions of flight and, for ellipsoidal valleys, over all orientations of the boundary. `BornBoundaries` takes the same `GrainBarrier` or `GrainLayer` as the next section.

![Probability of reflection, lifetime from the boundaries, and map of the golden rule against the exact rate over width and height](docs/images/grain_golden_rule.png)

*Spherical valley with 0.26 electron masses. Left and middle: barriers of 0.15 eV that are 5 and 0.5 nm wide. Dotted: the textbook formula for electrons that arrive from random directions.*

**Where it holds.** $U$ has to stay well below $\hbar^2/mw^2$. At a quarter of that height, the rate is 5 to 13 % too low, at half of it about 20 %, and above that a warning appears. For this mass, a quarter
means 0.3 eV for a width of 0.5 nm, 0.07 eV for 1 nm and only 3 meV for 5 nm. Thicker or higher barriers need the next section.

```python
crystal = te.bulk_silicon_model()
thin = te.BornBoundaries(grain_size=20e-9, barrier=te.GrainBarrier(height=0.15, width=0.5e-9))
crystal.with_(thin).solve(temperature=500, density=1e26).conductivity           # 6 % below the crystal
thin.strength(crystal.state(500, 1e26))                                         # 0.17; must be well below 1
```

**Discs or a layer.** Both classes use the same potential across the boundary. Small discs scatter electrons to all sides, a layer only straight back, and very wide discs become the layer.
[The comparison](docs/grain_boundaries.md#discs-or-a-closed-layer-the-model-of-minnich-et-al) shows that the discs scatter slow electrons less and fast ones more.

All three classes treat a boundary as one more weak scatterer inside the crystal. That fits boundaries that let most electrons pass. [More on the golden rule](docs/grain_boundaries.md#weak-barriers-the-golden-rule).

### Barriers at grain boundaries

A boundary with a barrier is not a weak scatterer: every electron has to cross it, and grain and boundary conduct in series.
[Kuo et al. (2018)](https://doi.org/10.1039/c7ee03326e) showed for Mg₃Sb₂ that adding rates (Matthiessen's rule) cannot describe this.
`PolycrystalModel` solves it in three steps.

**What passes.** The wave equation gives the probability $\mathcal T$ to pass, over the barrier or through it. Only the energy of the motion across the boundary counts, with
the mass that the valley has in that direction. $\bar{\mathcal T}(E)$ is the average over all directions of flight and all orientations of the boundary.
`GrainBarrier` takes a height and a width, or the density $N_t$ of charge trapped at the boundary, which bends the bands up by $e^2N_t^2/8\varepsilon N_D$
over a width of $N_t/N_D$. With `coverage`, the barrier covers only a part of the boundary. `GrainLayer` needs neither height nor width: it takes a thin layer between the grains, for example 5 nm without dopants, and
[calculates its barrier](docs/grain_boundaries.md#a-barrier-from-poissons-equation) from Poisson's equation at each doping and temperature.

**What a boundary conducts.** This is the Landauer formula for an interface at each energy:

$$
K(E) = \frac{D\thinspace\langle|v_n|\rangle}{2}\enspace\frac{\bar{\mathcal T}}{1-\bar{\mathcal T}}\left(-\frac{\partial f}{\partial E}\right)
$$

Here electrons arrive from random directions. In a crystal, a barrier stops mainly those that fly almost along it and carry little current, so $K$ is larger: up to twice as large for thin barriers and fast electrons.
`PolycrystalModel` therefore solves the Boltzmann equation around the boundary [for all directions](docs/grain_boundaries.md#electrons-from-all-directions). `directions="random"` keeps the formula above.

Electrons also collide inside a barrier that is not much thinner than their mean free path. A barrier of width $w$ then adds $w/G_b-w/G$ to $1/K$, where $G_b$ is the
conductance $G$ of the crystal (next step) at the kinetic energy that is left in the barrier. The [tests](https://github.com/ariahosseini/ThermoElectric/blob/master/ThermoElectric/tests/test_polycrystal.py)
compare this with the wave equation for electrons that collide inside the barrier: over ten barriers, the interface conducts within 20 % of it, while reflection alone lets up to four times too much through.

**What happens in the grain.** Between two boundaries at a distance $L$, electrons diffuse with $G(E)=\tfrac13Dv^2\tau\thinspace(-\partial f/\partial E)$. They also absorb and emit
phonons, which pulls their distribution back to equilibrium. With $\chi$ for the departure from equilibrium, positive where electrons pile up in front of a barrier, and $M$ for the exchange of energy,

$$
\frac{d}{dx}\left[G\frac{d\chi}{dx}\right] = M\chi, \qquad G\left(F-\frac{d\chi}{dx}\right) = 2K\chi \enspace\text{ at } x=L/2
$$

where $x=0$ is the middle of the grain, and $F$ is 1 for an electric field and $E-E_f$ for a temperature gradient. $M$ follows from the same intervalley and polar optical phonons that limit the
mobility, and from [collisions between electrons](#collisions-between-electrons) if the model has them, so no relaxation length has to be guessed. Two limits are simple. Electrons that keep their energy add resistances at each energy, $1/G+1/KL$, and filtering works
fully. Electrons that exchange it at once add one resistance for all, and the grain keeps its own Seebeck coefficient. For the same grains and boundaries, these two limits are also exact bounds on the conductivity:
exchange can only raise it.

![Share of electrons that pass three barriers, and Seebeck coefficient and power factor against the distance between boundaries](docs/images/readme_grain_barriers.png)

*Middle and right: silicon with 3 × 10²⁰ carriers per cm³ at 500 K and a barrier of 0.15 eV, 5 nm wide, at every boundary.*

**Filtering needs small grains.** In this example, phonons even out the energy within 11 nm. Grains of 100 nm then raise the Seebeck coefficient by 26 % instead of 83 %, and
the power factor falls by 5 % instead of rising by 55 %. At 4 to 5 × 10²⁰ cm⁻³ a gain of 25 to 42 % is left if the barriers are about 20 nm apart, but a crystal with less doping is still better. [Bachmann et al. (2012)](https://doi.org/10.1103/PhysRevB.86.115320) also found
little gain, for another reason: at heavy doping, charge trapped at the boundaries forms only small barriers.

![Map of the current over energy and position with and without exchange of energy, and mean energy of the current between two barriers](docs/images/grain_flow.png)

*The current through two grains of 100 nm. With exchange (left), it climbs over each barrier and sinks back within a few tens of nanometres. Without (middle), slow electrons stay blocked everywhere.*

**More on a page of its own.** [Barriers at grain boundaries in detail](docs/grain_boundaries.md) derives and solves the equation, proves the bounds, and maps the conductivity, the Seebeck coefficient and the power factor
over spacing, doping, height, width and temperature, also as surfaces. It writes the boundaries as a lifetime at each energy for other codes, and ends with tests against a quantum simulation and a direct solution of the Boltzmann equation.

**Earlier work.** The ingredients are known. [Popescu & Haney](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=915037) put Landauer barriers in series with
grains, without exchange of energy. [Moyzhes & Nemchinsky (1998)](https://pubs.aip.org/aip/apl/article-abstract/73/13/1895/519732/Thermoelectric-figure-of-merit-of-metal) set the spacing of barriers by the energy relaxation length, and
[Vargiamidis et al. (2019)](https://arxiv.org/abs/1908.01090) give formulas for the Seebeck coefficient with that length as an input. Quantum simulations such as
[Kim & Lundstrom (2012)](https://docs.lib.purdue.edu/nanopub/1264) treat barriers and phonons together in one dimension. Here the exchange of energy follows from the
phonon rates of the material, and it is solved together with the resistance of the boundaries.

```python
crystal = te.bulk_silicon_model()
layer = te.GrainBarrier(height=0.78, width=0.64e-9)                             # P-doped polycrystalline silicon, 0.66 eV above the Fermi level (Mandurah et al., 1981)
polycrystal = te.PolycrystalModel(crystal, grain_size=100e-9, boundary=layer)
polycrystal.solve(temperature=300, density=2.4e26).mobility
polycrystal.energy_relaxation_length(300, 2.4e26)                               # m; boundaries filter if they are closer
polycrystal.equation(300, 2.4e26).response("none")                              # the matrices of the equation, and its limits

charged = te.GrainBarrier.from_traps(trap_density=3e17, doping=1e26, dielectric_constant=11.7, coverage=0.8)
te.PolycrystalModel(crystal, 20e-9, charged).solve(300, 1e26).seebeck

undoped = te.GrainLayer(5e-9, scattering=[te.AcousticPhonons(), te.IntervalleyPhonons()])          # silicon without dopants between the grains
undoped.bands(crystal.state(500, 3e26)).height                                                     # 0.18 eV, from Poisson's equation
te.PolycrystalModel(crystal, 100e-9, undoped).solve(500, 3e26).power_factor
energy, tau, tau_boundary = te.PolycrystalModel(crystal, 100e-9, undoped).lifetimes(500, 3e26)     # the boundaries as a lifetime, for other codes
```

- **No fit for silicon films.** With the barrier that Mandurah, Saraswat & Kamins, IEEE Trans. Electron Devices 28, 1171 (1981), fitted to other phosphorus-doped films, the model gives a mobility of 41 cm²/Vs for
  97 nm grains (measured: 35) and 18 for 12 nm grains (measured: 9). The size of the grains alone gives 52 and 54.
- **Temperature drops at boundaries.** Boundaries also resist heat, so part of the temperature difference falls right at the barrier and raises the Seebeck coefficient. Give this
  share as `boundary_temperature_drop`.
- **Uncovered patches short-circuit the barrier.** `coverage` shows how much. For a barrier of 0.2 eV and 5 nm in the example above, with 20 nm grains, 10 % open area makes the conductivity 3.7 times as high,
  and the Seebeck coefficient is 25 % above that of the crystal instead of 165 %.
- `trap_barrier` gives only the height of a barrier of trapped charge.

### All lifetimes together

![Electron lifetimes in silicon-germanium and the share of each mechanism](docs/images/readme_lifetimes.png)

The right panel shows which mechanism is worth changing. In this alloy, ionized impurities cause about three quarters of the
scattering of slow electrons (0.02 eV), and alloy disorder about half of that of fast ones (0.3 eV). For your own model:

```python
model = te.bulk_silicon_model()
state = model.state(temperature=500, density=1e26)
rates = model.rates(state)                                              # one array in 1/s per mechanism
lifetime = model.lifetime(state)                                        # s, on state.energy
```

### Fitting a sample

A real sample contains scattering that no list of ideal mechanisms covers. Fit one parameter to the conductivity, and use the
Seebeck coefficient as a test:

![Conductivity and Seebeck coefficient of doped silicon, measured and modelled](docs/images/readme_sample.png)

*Phosphorus-doped silicon without SiC, with the conductivity on a logarithmic scale. Measurements from
[arXiv:2110.13375](https://arxiv.org/abs/2110.13375). The fitted parameter multiplies the impurity rate.*

### Ideal filtering

In ideal filtering, no electron below a threshold $U_0$ contributes to transport:

$$
\tau_\text{ideal}(E) = 0 \enspace \text{ for } E<U_0, \qquad \tau_\text{ideal}(E) = \tau(E) \enspace \text{ for } E\ge U_0
$$

No real structure does this perfectly, so the result is an upper bound for a given doping and temperature. Electrons also exchange energy with phonons
after a barrier, which [lowers the gain](#barriers-at-grain-boundaries) unless the next barrier is close. The best threshold
lies halfway between the Fermi level and the mean energy of the current that passes, $U_0=(E_f+\Delta_1)/2$ (arXiv:2110.13375).

![Power factor with ideal filtering against doping and threshold](docs/images/readme_filtering.png)

Without filtering, the power factor of this silicon model at 300 K falls from 2.8 to 0.8 mW m⁻¹ K⁻² between 10²⁰ and 10²¹ cm⁻³.
With the best threshold, the bound rises from 4.6 to 9.5. A material that filters well should therefore be doped more heavily.

```python
threshold, power_factor = te.best_threshold(model, temperature=300, density=1e27)       # eV, W/(m K^2)
```

`PhenomenologicalFilter` replaces the perfect cutoff by a constant extra lifetime below the threshold.

### Lorenz number and electronic thermal conductivity

Higher doping also raises the heat carried by electrons, $\kappa_e=L\sigma T$. The Lorenz number follows from the moments:

$$
L = \frac{\Delta_2-\Delta_1^2}{(eT)^2}
$$

It is $2(k_B/e)^2=1.49\times10^{-8}$ V² K⁻² for light doping and acoustic phonons, and $(\pi^2/3)(k_B/e)^2=2.44\times10^{-8}$
V² K⁻² in a metal. Other mechanisms can move it outside this range.

![Lorenz number of silicon against carrier density](docs/images/readme_lorenz.png)

At 300 K, the model gives 1.82 × 10⁻⁸ V² K⁻² at 10¹⁹ cm⁻³ and 2.28 × 10⁻⁸ at 10²¹. The electronic thermal conductivity is 0.9 W m⁻¹ K⁻¹
at 10²⁰ cm⁻³, small against the lattice part of bulk silicon. In a nanostructure with a low lattice thermal conductivity, or at
higher doping, it counts. The next section calculates the lattice part.

### Hall effect

Most carrier densities are measured with the Hall effect, as $n_H=1/(e|R_H|)$. This is not exactly the true density $n$. The two differ by the Hall factor $r_H$, which
depends on the shape of the valleys and on how the lifetime changes with energy. The same factor separates the Hall mobility from the drift mobility $\mu$:

$$
n = r_H\thinspace n_H, \qquad \mu_H = r_H\thinspace\mu, \qquad
r_H = \frac{\langle\tau^2\rangle}{\langle\tau\rangle^2}\enspace\frac{3K(K+2)}{(2K+1)^2}, \qquad K = \frac{m_l}{m_t}
$$

This textbook form holds for parabolic valleys with one lifetime, with averages weighted by $E\thinspace D(E)\thinspace(-\partial f/\partial E)$. The first factor is $3\pi/8=1.18$ for acoustic phonons and light doping, and 1 in a metal.
The second is 0.87 for the long valleys of silicon.

The package does not rely on this form. In a weak field, electrons that drift along one axis of a valley are turned towards another, and then collide as before. So the field acts as a second
force, and the code solves the same Boltzmann equation once more with it. That covers nonparabolic bands, lifetimes that differ along and across the valley, and polar optical phonons, which have no lifetime.

```python
model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()])
density = model.density_from_hall(temperature=300, hall_density=1e26)          # 0.87e26 per cubic metre
result = model.solve(temperature=300, density=density)
result.hall_factor, result.hall_mobility, result.hall_density                  # compare the mobility with a Hall measurement
```

![Hall factor of silicon against doping, and of GaAs against temperature](docs/images/readme_hall_factor.png)

*Nothing is fitted. Left: circles from Kirnas et al. and right: circles from Rode (1975), both read from [arXiv:2101.06457](https://arxiv.org/abs/2101.06457). Orange: del Alamo & Swanson,
[J. Appl. Phys. 57, 2314 (1985)](https://pubs.aip.org/aip/jap/article/57/6/2314/14837), drawn from the values in their abstract.*

In GaAs, the full solution follows the measurement within 1 to 2 %, while a relaxation time gives 1.39 instead of 1.17 at 300 K. In silicon, the factor falls from 1.15 in pure crystals to 0.87 above 10²⁰ cm⁻³, the range
of thermoelectric materials. Near 10¹⁸ to 10¹⁹ cm⁻³ the model stays well below the measured ratio of 1.3. That experiment compares the concentration of phosphorus with the Hall density, and up to a quarter of the
phosphorus atoms keep their electron [near 2 × 10¹⁸ cm⁻³](https://doi.org/10.1063/1.2386934). This would explain most of the gap at that doping, but not at 10¹⁹. The model assumes that all dopants are ionized.

`TwoBandResult` has the Hall coefficient of electrons and holes together. For your own table of a band, `TabulatedBand` takes a `hall_mass`, and `FullBand` calculates it from the energy surfaces.

### Heat carried by the lattice

Phonons carry most of the heat in a semiconductor. Pores are useful because many phonons fly much farther between collisions than electrons do: in
silicon at 300 K, half of the heat is carried by phonons with a mean free path $\Lambda$ above 0.6 µm. If $K(\Lambda)$ is the part of the
conductivity that each mean free path carries, pores leave

$$
\kappa_l = \sum_\Lambda K(\Lambda)\thinspace\frac{f}{1+\Lambda/L_b}, \qquad
\frac{1}{L_b} = \frac{1}{V}\sum_\text{walls} A\left(\frac{3}{16}+\frac{25}{48}\thinspace n^2\right)
$$

Here $f$ is the factor for the lost volume from above, $V$ the volume of the solid, $A$ the area of a wall, and $n$ the component of its normal along the heat flow. The
formula has no free parameter and holds for any shape. It assumes rough walls that send phonons back in random directions with the
same frequency. For rough walls that face all directions, $L_b=\tfrac{36}{13}V/A$.

`PorousLattice` takes the shapes and dimensions that `OrientedInclusions` takes for electrons, and films with holes:

```python
electrons = te.bulk_silicon_model().with_(te.SphericalInclusions(4e-9, 0.05, barrier=4.05))
phonons = te.silicon_phonons(temperature=800)                           # or te.silicon_germanium_phonons(800).with_grains(100e-9)
doped = phonons.with_dopants(electrons.state(800, 1.2e26), "P")         # see the next section

pores = te.PorousLattice("sphere", dimensions=(4e-9,), porosity=0.05)
kappa = pores.conductivity(doped)                                       # W/(m K)
electrons.solve(800, 1.2e26).zt(kappa / pores.diffusive_factor[0])      # the lost volume lowers sigma by the same factor
```

The formula treats every pore on its own. `pores.walk(phonons)` tests this for your geometry: it follows phonons from collision to collision through a
periodic array of pores, which solves the Boltzmann equation for that array without a mesh. For a film, add `thickness`; its faces are walls too.

![Lattice thermal conductivity of porous silicon against temperature, and the change of ZT against the pore radius](docs/images/readme_lattice.png)

*Phonons from first principles, nothing fitted. Circles: handbook values for pure silicon. Squares: random walk. Right: spherical pores with a barrier of
4.05 eV for the electrons in silicon doped with phosphorus, at the best doping for each radius.*

- **Small pores pay off most.** At 800 K and 5 % porosity, pores of 1.5 nm radius lower the lattice conductivity of doped silicon to 34 % and the power factor to 79 %. The best
  $ZT$ is then 2.1 times that of silicon without pores, which is only 0.13. With pores of 60 nm radius, it is 1.1 times.
- **Include the dopants and the grains.** Both already stop part of the heat, so pores have less to gain. With the phonons of undoped silicon, the same pores of
  1.5 nm seem to raise $ZT$ 2.8 times. Add grains with `with_grains`.
- **The formula is accurate for few pores.** At 5 % porosity it agrees with the random walk within about 5 % for spheres, cubes and round pores, and 12 % for long pores with
  flat sides. For closer pores, see [Closely packed pores](#closely-packed-pores).

`te.PhononSpectrum.from_phono3py` reads the phonons of any other material from [phono3py](https://doi.org/10.1103/PhysRevB.91.094306). The
[comparison with measurements](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/validation.md#heat-carried-by-the-lattice) covers bulk silicon, films with holes and silicon-germanium.

### Closely packed pores

The formulas above add up pores one by one. In a dense array, pores shade each other, and the walls and the lost volume act together. `PorousLattice` can
follow phonons and electrons through the whole array instead:

```python
holes = te.PorousLattice("cylinder", (11e-9, np.inf), porosity=0.35, array="hexagonal")       # or "square"; "fcc" for closed pores
holes.pitch                                                                                   # distance between the centres, 35 nm
phonons = te.silicon_phonons(800).with_dopants(te.bulk_silicon_model().state(800, 1e26), "P")
electrons = holes.transport(te.bulk_silicon_model(), temperature=800, density=1e26)           # the lost volume is included
electrons.zt(holes.conductivity(phonons, method="walk"))                                      # 0.27, against 0.13 without pores
holes.with_dead_layer(2e-9).conductivity(phonons, method="walk")                              # 2 nm of oxide or damage under every wall
```

- **One walk serves every spectrum.** With rough or smooth walls that keep the frequency, the share $S(\Lambda)$ of the conductivity that is left depends only on the
  mean free path and the geometry. The code follows 12 000 particles at seven mean free paths, which takes about 5 to 20 seconds for each geometry, and
  then calculates all temperatures and dopings at once.
- **Electrons use the same array.** At each energy, $S$ at the mean free path $v\tau$ multiplies the contribution to the current. Electrons fly with the velocities of an
  ellipsoidal valley and may change the valley when something scatters them in the crystal. For few smooth pores, the result agrees with the rates
  of `OrientedInclusions` within 3 %.
- **A dead layer** makes the pores wider and a film thinner. Electron microscopes show 1 to 3 nm of oxide on the walls of holes in silicon.

![Thermal conductivity of silicon films with holes, calculated and measured, and electrical conductivity, lattice conductivity and ZT against porosity](docs/images/readme_dense_pores.png)

*Left: ten films from six studies, nothing fitted. Values are for the cross-section of the whole film, holes included. Right: current and heat across the pores.
The curve of ZT is at the best doping.*

- **Close packing changes less than expected.** Up to 35 % porosity, the simple formula is within 10 % for the films shown, and a hexagonal array conducts like a
  square one of the same porosity and pitch. At 50 %, the formula is 5 to 14 % too low.
- **Pores stop heat more than charge.** With 35 % of pores 34 nm apart, silicon at 800 K keeps about 42 % of its electrical conductivity, mostly because of the lost volume,
  and 17 % of its lattice conductivity. The best $ZT$ is about twice that of silicon without pores.
- **Most measured films conduct less than calculated.** For two films measured with light, without contacts, the calculation agrees (120 nm between the holes) or is 27 % too
  high (70 nm). The other eight conduct 2 to 12 times less, and the difference is largest for the finest ones. A dead layer of 2 nm explains part of it. Films with 16 to 40 nm
  between the holes would need 5 to 8 nm, more than the oxide that is seen. Films with similar holes also differ by a factor of three between studies. Read results for small
  distances as upper estimates.

[`examples/holey_silicon.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/holey_silicon.py) calculates the ten films, and the
[comparison](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/validation.md#films-with-closely-packed-holes) lists them with their sources.

### Phonons in doped material

Dopants hinder phonons in two ways, and `with_dopants` adds both. Nothing is fitted.

**The free carriers** absorb phonons. This is the scattering by acoustic phonons from above, seen from the side of the phonon. For each valley, with the potential $D$,
the density $\rho$ and the wave number $q$, the golden rule gives

$$
\frac{1}{\tau_c} = \frac{D^2 q}{2\pi\rho\thinspace\omega}\int_{E_q}^\infty \left(k\frac{dk}{dE}\right)_{E}\left(k\frac{dk}{dE}\right)_{E+\hbar\omega}
\left[f(E)-f(E+\hbar\omega)\right]dE
$$

Carriers with an energy below $E_q$ cannot take up the momentum of the phonon, so only phonons with a long wavelength are stopped: up to about 3 THz at 10²⁰ cm⁻³. In the
ellipsoidal valleys of silicon, $D$ and the integral depend on the direction of the phonon, and the code averages over all directions.

**The dopant atoms** differ from the host in mass $M$ and radius $R$. If they make up the share $c$ of the atoms and $g(\omega)$ is the number of phonon states per atom,

$$
\frac{1}{\tau_d} = \frac{\pi}{6}\thinspace\Gamma\thinspace\omega^2 g(\omega), \qquad
\Gamma = c\left[\left(\frac{\Delta M}{M}\right)^2+31\left(\frac{\Delta R}{R}\right)^2\right]
$$

This rate grows as $\omega^4$ at first, so it stops the phonons that the carriers let pass.

```python
pure, model = te.silicon_phonons(300), te.bulk_silicon_model()
pure.with_dopants(model.state(300, 1e26), "P").total / pure.total       # 0.59
pure.with_carriers(model.state(300, 1e26)).total / pure.total           # the electrons alone: 0.63
```

![Lattice thermal conductivity of silicon against doping, and scattering rates against the phonon frequency](docs/images/readme_doped_lattice.png)

*Left: diamonds from [Dongre et al. (2020)](https://arxiv.org/abs/1910.00273); measured values for
[7 × 10¹⁸ cm⁻³ phosphorus](https://doi.org/10.1038/s41598-023-40685-6) and
[3 × 10²⁰ cm⁻³ boron](https://nanoheat.stanford.edu/wp-content/uploads/2005/09/A76.pdf) (Slack 1964). Right: solid lines for longitudinal, dashed lines for transverse
acoustic phonons.*

- **Phosphorus acts through its electrons.** At 300 K and 10²⁰ cm⁻³, they take 37 % of the lattice conductivity, and the atoms bring this to 41 %.
- **Boron acts through its atoms.** It is much lighter and smaller than silicon. At 10²⁰ cm⁻³ it takes about half of the conductivity.
- **Doping and nanostructures compete.** Both stop phonons with a long mean free path. Pores of 4 nm radius, 5 % of the volume, leave 36 % of the lattice conductivity of undoped silicon at
  800 K, but 49 % of that of silicon with 1.3 × 10²⁰ cm⁻³ phosphorus.
- **In silicon-germanium, the grains decide.** Electrons and grains stop the same slow phonons, and dopant atoms hardly matter next to the germanium. For the n-type alloy of space
  generators, the model is 3 to 14 % too high with grains of 1 µm and 26 to 42 % with 5 µm, so enter the measured size.

Above 700 K, add `measured=True`. First-principles silicon conducts 20 % too much at 1000 K, and the alloy inherits part of this error. The option lets phonons meet each other as
often as in measured silicon, and brings undoped silicon-germanium at 1000 K within 2 % of measurements:

```python
electrons = te.TransportModel(te.silicon_germanium(0.2), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities(), te.AlloyDisorder()])
phonons = te.silicon_germanium_phonons(1000, germanium=0.2, measured=True)
doped = phonons.with_dopants(electrons.state(1000, 1e26), "P", density=2.6e26).with_grains(1e-6)     # not all phosphorus gives an electron
electrons.solve(1000, 1e26).zt(doped.total)
```

[`examples/hot_doped_alloy.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/hot_doped_alloy.py) compares with the measured sample and tests each cause.

### From the material to a generator

A high $ZT$ at one temperature is not yet a good device. In a generator, each leg spans the whole range from the hot to the cold side, one current has to suit all of it, and
the contacts take their share. `Leg` and `Couple` calculate what is left. Along a leg, the heat flux $q$ and the temperature follow from the current density $j$:

$$
q = -\kappa\frac{dT}{dx} + TSj, \qquad \frac{dq}{dx} = \frac{j^2}{\sigma} + Sj\frac{dT}{dx}
$$

All properties are taken at the local temperature, so the Joule, Peltier and Thomson heat are included. At each end, a contact resistance $\rho_c$ adds the heat $\rho_cj^2$, and solder and plates
lower the temperature that reaches the leg. The efficiency is the electric power over the heat taken from the hot side. For properties that do not depend on temperature, the solution has to
agree with the textbook formula, and does:

$$
\eta = \frac{T_h-T_c}{T_h}\enspace\frac{\sqrt{1+Z\bar T}-1}{\sqrt{1+Z\bar T}+T_c/T_h}, \qquad \bar T = \frac{T_h+T_c}{2}
$$

For nine pairs of measured materials, with properties that change along the legs, it agrees with
[published solutions](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/validation.md#generators) within 0.01 percentage points.

```python
kelvin = np.arange(300, 1101, 100)
rates = [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()]

def leg(material, dopant, density):                                                     # 3 mm of doped silicon with real contacts
    model = te.TransportModel(material, rates)
    lattice = [te.silicon_phonons(t, measured=True).with_dopants(model.state(t, density), dopant).total for t in kelvin]
    return te.Leg.from_result(model.solve(kelvin, density), lattice, length=3e-3, area=1e-6,
                              electrical_contact=1e-9, thermal_contact=2e-5)            # Ohm m^2 and m^2 K/W at each end

couple = te.Couple(leg(te.silicon(), "P", 1.5e26), leg(te.silicon_holes(), "B", 3.2e26))
couple = couple.with_best_areas(hot=1100, cold=300)                                     # shares the area between the legs
best = couple.max_efficiency(hot=1100, cold=300)                                        # or max_power, or solve at a current
best.efficiency, best.power, best.current, best.voltage, best.load_resistance
couple.first.profile(1100, 300, best.current)                                           # position, temperature and heat flux
```

For a measured material, pass the tables directly: `te.Leg(length, conductivity, seebeck, thermal_conductivity, temperature)`. Numbers and functions of the temperature work too.

![Efficiency and power of a silicon generator against the length of its legs, with and without contact resistances](docs/images/readme_device.png)

*An n-p pair of silicon with 5 % pores of 4 nm radius, nothing fitted, with the best of six dopings for each leg. Contacts: 10⁻⁵ Ω cm² and 0.2 K cm²/W at each end, assumed values.*

- **Small pores double the efficiency.** Between 1100 and 300 K, pores of 4 nm radius raise it from 2.1 to 4.1 %, without contact losses. With 1.5 nm it is 5.0 %.
- **Short legs give more power, until the contacts take over.** Without contact losses, the length changes the power but not the efficiency. With both contacts, the power is highest near 1 mm,
  where only 2.2 % efficiency is left.
- **How close is the leg to its material's limit?** `leg.efficiency_limit(hot, cold)` is the best efficiency if the current could be [chosen anew at each temperature](https://doi.org/10.1103/PhysRevLett.91.148301).
  `te.device_zt(efficiency, hot, cold)` turns an efficiency into the [constant $ZT$](https://doi.org/10.1039/C7EE02007D) that would give it.

Heat that bypasses the legs, by radiation or through the gap, is not included. [`examples/silicon_generator.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/silicon_generator.py) calculates the figure.

<!-- theory-end -->

## How well does it work?

![Silicon mobility and Seebeck coefficient against measurements](docs/images/validation_silicon.png)

| Test | Result |
|---|---|
| Silicon mobility at 300 K, nothing fitted | within 5 % up to 10¹⁶ cm⁻³; too high above, by up to 1.8 times near 10¹⁸ and 2.4 times at 10²¹ |
| Mobility of P-doped polycrystalline silicon at 300 K with a published barrier, nothing fitted | 41 cm²/Vs for 97 nm grains (measured: 35); 18 for 12 nm (measured: 9) |
| P-doped nanocrystalline silicon, 320–1200 K, nothing fitted | Seebeck coefficient within 11 %; conductivity 2.2 to 2.6 times too high, as the model describes a crystal without grain boundaries or other defects |
| The same with one parameter fitted to the conductivity | rms error 11 % for the conductivity (fitted) and 15 % for the Seebeck coefficient (predicted) |
| Si₀.₇Ge₀.₃ at three doping levels, one alloy potential fitted | rms error 10 % for 15 conductivities; Seebeck coefficients predicted within 8 % |
| GaAs without impurities, nothing fitted | 8900 cm²/Vs at 300 K, against 8200 to 8900 measured; 24 % above the published lattice mobility at 77 K |
| n-type PbTe at 300 K, nothing fitted | 1820 cm²/Vs when lightly doped, against 1900 measured; 2800 at 10¹⁹ cm⁻³, 1.8 times the measured value |
| Lattice conductivity of pure silicon, 400–1200 K, nothing fitted | within 3 % up to 600 K, 11 % too high at 800 K and 20 % at 1200 K |
| Lattice conductivity of undoped Si₀.₈Ge₀.₂ and Si₀.₇Ge₀.₃, 300–1000 K, nothing fitted | 12 to 17 % above a fit to measurements for a large crystal, 2 to 12 % for one of 1 mm; another set is about half |
| Lattice conductivity of doped, sintered Si₀.₈Ge₀.₂, 315–1000 K, nothing fitted | 26 to 42 % above a measured sample for grains of 5 µm, 3 to 14 % for 1 µm; the size is not known |
| Lattice conductivity of doped silicon at 300 K, nothing fitted | 10²⁰ cm⁻³ phosphorus takes 41 %, against 40 % from first principles; within 8 % of two measurements, but 30 to 65 % above a third one at 373 to 673 K |
| Generators of nine pairs of measured materials, 435 to 1285 K | best efficiency within 0.01 percentage points of published solutions (7.8 to 17.1 %) with the same properties |
| Limiting cases with a known answer | agree; checked by the test suite |

[Validation](docs/validation.md) has more figures and details, and [Limits](docs/limits.md) says when not to trust the model.

## Reproduce the 2021 silicon model

The parameterisation of [arXiv:2110.13375](https://arxiv.org/abs/2110.13375) is kept as an option. It follows the
model curves of that paper at 500 K within about 1 %:

```python
from ThermoElectric import published
published.silicon_model().solve(500, 1e26)
```

[`examples/reproduce_2021_silicon.py`](examples/reproduce_2021_silicon.py) draws the curves with and without SiC. The functions of
version 1 have new names and use SI units; the [changelog](CHANGELOG.md) lists the replacements.

## Data included

Silicon with 0, 1 and 5 % SiC (conductivity, Seebeck coefficient and Hall density from 320 to 1220 K), Si₀.₇Ge₀.₃ at three
doping levels, and a first-principles band structure of silicon. Load them with `te.datasets`; the sources are in
[data/README](ThermoElectric/data/README.md).

## Citing

If this package helps your research, please cite the software and the papers it grew from.

The software is archived on Zenodo. The DOI [10.5281/zenodo.3355782](https://doi.org/10.5281/zenodo.3355782) stands for all
versions and leads to the newest one:

```bibtex
@software{hosseini_thermoelectric,
  author    = {Hosseini, S. Aria},
  title     = {{ThermoElectric}},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.3355782},
  url       = {https://github.com/ariahosseini/ThermoElectric}
}
```

So that others can repeat your calculation exactly, also give the version you used (`te.__version__`). Each version has its own
DOI on the Zenodo page; for 2.2.0 it is [10.5281/zenodo.25679248](https://doi.org/10.5281/zenodo.25679248).

The papers:

1. S. A. Hosseini, G. Romano, P. A. Greaney, *Mitigating the Effect of Nanoscale Porosity on Thermoelectric Power Factor of
   Si*, ACS Appl. Energy Mater. **4**, 1915–1923 (2021). [doi:10.1021/acsaem.0c02640](https://doi.org/10.1021/acsaem.0c02640)
2. S. A. Hosseini, G. Romano, P. A. Greaney, *Enhanced Thermoelectric Performance of Polycrystalline Si₀.₈Ge₀.₂ Alloys through
   the Addition of Nanoscale Porosity*, Nanomaterials **11**, 2591 (2021). [doi:10.3390/nano11102591](https://doi.org/10.3390/nano11102591)
3. S. A. Hosseini, D. Coleman, S. Bux, P. A. Greaney, L. Mangolini, *Enhanced Thermoelectric ZT in the Tails of the Fermi
   Distribution via Electron Filtering by Nanoinclusions*, [arXiv:2110.13375](https://arxiv.org/abs/2110.13375) (2021).

Please also cite the source of each scattering model and data set you use; the [theory section](#theory) and
[data/README](ThermoElectric/data/README.md) list them.

## Contributing

Questions, bug reports, new materials and new mechanisms are welcome: see [CONTRIBUTING](CONTRIBUTING.md). MIT license.
