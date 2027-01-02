# Validation

The figures are drawn by `examples/validation_figures.py`. The test suite checks the limiting cases and guards the
comparisons.

## Silicon

![Mobility at 300 K and Seebeck coefficient of doped silicon](images/validation_silicon.png)

**Mobility at 300 K.** Nothing is fitted. The measured curve is the fit of Masetti, Severi & Solmi, IEEE Trans. Electron
Devices 30, 764 (1983), for phosphorus.

| Density (cm⁻³) | Model (cm²/Vs) | Measured | Ratio |
|---|---|---|---|
| 10¹⁴ | 1371 | 1404 | 0.98 |
| 10¹⁵ | 1343 | 1362 | 0.99 |
| 10¹⁶ | 1220 | 1184 | 1.03 |
| 10¹⁷ | 942 | 721 | 1.31 |
| 3.0 × 10¹⁷ | 729 | 474 | 1.54 |
| 10¹⁸ | 495 | 277 | 1.79 |
| 3.0 × 10¹⁸ | 314 | 173 | 1.82 |
| 10¹⁹ | 177 | 115 | 1.54 |
| 10²⁰ | 89 | 73 | 1.22 |
| 2.8 × 10²⁰ | 72 | 50 | 1.44 |
| 10²¹ | 48 | 20 | 2.36 |

The model is too high above a few 10¹⁶ cm⁻³, by up to 1.8 times near 10¹⁸ and 2.4 times at 10²¹. Repeated scattering by
neighbouring dopants is not included. At the highest doping, some dopants cluster or precipitate. [Collisions between
electrons](#collisions-between-electrons) explain a small part: with them, the ratio is 1.20 at 10¹⁷, 1.61 at 10¹⁸, 1.43 at 10¹⁹ and
1.21 at 10²⁰ cm⁻³.

**Doped nanocrystalline silicon, 320–1200 K.** The measurements are the parent sample of arXiv:2110.13375, with the measured
Hall density as input.

- With nothing fitted, the Seebeck coefficient agrees within 11 %. The conductivity is 2.2 to 2.6 times too high. The
  ratio is nearly constant, and it measures the scattering that the sample adds to an ideal crystal.
- With one factor on the impurity rate fitted to the conductivity (3.4 ± 0.1), the rms error is 11 % for the
  conductivity and 15 % for the Seebeck coefficient, which was not fitted.
- With a limited mean free path instead (2.5 ± 0.1 nm), the numbers are 9 % and 12 %.

Both fits describe the sample about equally well, so the conductivity alone does not identify the mechanism.

**Undoped silicon, electrons and holes.** Nothing is fitted. The measured conductivity and carrier density are the fits of Morin & Maita, Phys. Rev.
96, 28 (1954), which hold below 700 K.

| Temperature (K) | Conductivity, model over measured |
|---|---|
| 400 | 0.84 |
| 500 | 0.97 |
| 600 | 1.11 |
| 700 | 1.28 |

The phonon-limited hole mobility is within 25 % of their fit from 300 to 700 K. The thermal conductivity of electrons, holes and pairs agrees within 20 %
with the first-principles values of Gu, Li & Bao, [arXiv:2003.02172](https://arxiv.org/abs/2003.02172): 0.20 W/(m K) at 800 K and 5.09 at 1500 K.

**Hall factor.** Nothing is fitted. The measured values for light doping at 300 K are those of Kirnas et al., read from Fig. 1 of [arXiv:2101.06457](https://arxiv.org/abs/2101.06457).
Those for heavy doping are from the abstract of del Alamo & Swanson, [J. Appl. Phys. 57, 2314 (1985)](https://pubs.aip.org/aip/jap/article/57/6/2314/14837), who divided the concentration of phosphorus by the Hall density.

| Density (cm⁻³) | Model | Measured |
|---|---|---|
| 3.5 × 10¹³ | 1.18 | 1.15 |
| 1.6 × 10¹⁵ | 1.13 | 1.10 |
| 10¹⁷ | 0.99 | close to 1 |
| 10¹⁸–10¹⁹ | 0.91–0.93 | about 1.3 |
| above 10²⁰ | 0.87 | about 0.9 |

Near 10¹⁸ cm⁻³, up to 25 % of the phosphorus atoms are not ionized ([Altermatt et al.](https://doi.org/10.1063/1.2386934)), which raises the measured ratio but not the Hall factor itself. This would
explain most of the difference at that doping, but not at 10¹⁹ cm⁻³, where few dopants keep their electron. With phonons alone, the factor grows from 1.12 at 200 K to 1.26 at 500 K. First-principles
calculations show the same trend, with 1.17 ([arXiv:2101.06457](https://arxiv.org/abs/2101.06457)) and 1.31 ([arXiv:2105.04192](https://arxiv.org/abs/2105.04192)) at 300 K. For lightly doped p-type silicon the model gives 0.67 at 300 K;
[measured values](https://arxiv.org/abs/2207.02520) are 0.7 to 0.8.

## Silicon-germanium

![Conductivity and Seebeck coefficient of n-type SiGe](images/validation_sige.png)

n-type Si₀.₇Ge₀.₃, reported by Vining, J. Appl. Phys. 69, 331 (1991). One alloy potential (1.17 eV) was fitted to all 15
conductivities, with an rms error of 10 %. The Seebeck coefficients are predicted within 8 %. The measured
conductivity falls faster with temperature than the model. The density is known at room temperature only.

## Inclusions

![Scattering rate of spheres against the height of the barrier or depth of the well](images/validation_inclusions.png)

The figure is for a spherical valley. For weak barriers and wells, the exact solution joins the Born approximation. For 4 nm spheres the two begin to part at about
30 meV. High barriers approach the hard-wall limit. Wells have resonances, where an electron is nearly trapped inside; the Born
approximation does not contain them.

### Ellipsoidal valleys

The rates along and across the valleys of silicon were checked in five ways:

| Check | Agreement |
|---|---|
| Weak barriers: full solution against the Born approximation | 0.1 % |
| Weak barriers: scaled integral against a direct sum over triangles on the ellipsoid | 2 % (size of the mesh) |
| Barriers and wells of medium height: integral equation solved on a cubic grid, a separate program | 0.2 to 1 % (size of the grid) |
| Hard walls, long waves: $4\pi C^2$, with the electrostatic capacitance $C$ of a spheroid | 0.3 % |
| Hard walls, short waves: reflection from the surface of a spheroid | 1 to 2 % across and 8 to 9 % along the valley at a radius of 60 nm |

### First-principles energy surfaces

| Check | Agreement |
|---|---|
| Ellipsoidal valley put on a mesh: density of states and velocity | 0.7 % and 0.3 % |
| The same valley, weak spheres and boxes: `BornInclusions`, a separate integral | 1.2 % |
| The same valley, rough walls: momentum taken by a wall of normal $\nu$ after the scaling, $Nv\int(3/16+25\nu_i^2/48)\thinspace dA$ | 0.2 % |
| Spherical valley, rough walls | 13/9 of smooth walls within 1 % |
| Modes of the collision matrix against a direct solution of the linear equations | rounding error |
| Silicon, 165 k points from VASP, interpolated with BoltzTraP2 | six valleys; density of states up to 0.05 eV within 8 % of ellipsoids with 0.98 and 0.19 $m_e$ |
| Weak spheres in silicon without overlaps: VASP bands against the pseudopotential | 5 to 12 % at 0.05, 0.1, 0.3 and 0.4 eV; 25 % at 0.2 eV, just above the point where the valleys meet |

The VASP calculation is the silicon example that comes with the source code of BoltzTraP2.

### Barriers of any height on these surfaces

`SurfaceInclusions(method="waves")` for 5 % spheres of 4 nm radius, unless noted:

| Check | Agreement |
|---|---|
| Ellipsoidal valley put on a mesh: partial waves in scaled coordinates, a separate solution. Barriers of 0.05 to 0.5 eV and a well of 0.1 eV, energies of 0.02 to 0.25 eV | 0 to 4 %; the worst case drops to 1.5 % with `cutoff=3` |
| Weak barrier, cylinders at random orientation: golden rule for the ellipsoid | 3 % with 12 orientations |
| Weak barrier in silicon below the point where the valleys meet: golden rule on the same surface | 3 % (3 nm radius) |
| Silicon at 0.1 to 0.4 eV: a wave with two components, from the wave functions of the two bands that cross at X (`examples/two_band_inclusions.py`) | 4 % for a barrier of 0.2 eV; 2 to 11 % for 0.05 eV |
| Silicon at 0.1 to 0.55 eV, barriers of 0.2 to 1 eV: cutoff of 1 eV against 1.5 eV or more | 0.5 % |
| Silicon, VASP bands against the pseudopotential, barriers of 0.1 and 0.25 eV | 0 to 4 % at 0.05, 0.1, 0.2 and 0.3 eV; 12 % at 0.2 eV for the lower barrier |

### Inclusions that stop only the minority carriers

Foster and Neophytou, [arXiv:1904.05603](https://arxiv.org/abs/1904.05603), simulated 3 nm wide cylinders that stop only holes, with quantum transport in
two dimensions. The table compares the drop of the bipolar thermal conductivity at 300 K with independent cylinders in three dimensions, for the same
gap (0.2 eV), masses, mean free path and volume (12 %).

| Hole mass | Simulation | ThermoElectric |
|---|---|---|
| 1 | about 60 % | 49 % |
| 0.5 | about 80 % | 66 % |

In both, the drop shrinks at higher temperature, the gain in power factor grows, and a barrier of 1 eV instead of 0.2 eV adds little. The gain itself is smaller here,
up to 9 % at 600 K against up to 20 %.

### Bands around an inclusion

| Check | Agreement |
|---|---|
| Small offset: solution of the linear Poisson equation (hyperbolic sine inside, screened potential outside) | 0.1 % of the offset |
| Large doped inclusion: its own Fermi level | 0.1 meV |
| Charge inside, at the contact and outside | adds up to zero |
| SiC in silicon: a separate program with parabolic bands | 1 meV |
| Scattering by a weak calculated profile: Born approximation with its Fourier transform | 2 % |
| Scattering by aligned SiC (three cases): integral equation on a cubic grid, a separate program | 0.4 to 1.5 % |

## Polycrystalline silicon

Hall mobility of phosphorus-doped films at 300 K, measured in [Nano Express 2, 010037 (2021)](https://doi.org/10.1088/2632-959X/abed3e). The size of the grains is that of the crystallites from
X-ray diffraction. The boundaries carry the layer that Mandurah, Saraswat & Kamins, IEEE Trans. Electron Devices 28, 1171 (1981), fitted to the resistivity of other phosphorus-doped films: 0.64 nm wide, and 0.66 eV above the
Fermi level, which is 0.71 and 0.78 eV above the band edge in the two films below. Nothing is fitted here.
To test the boundaries alone, each model gives the loss against a crystal, and the mobility of the crystal is the measured one. All values are in cm²/Vs.

| Electrons, grains | Measured | `PolycrystalModel` | `GrainBoundaries` | `BoundaryPotential`, 45 meV | Crystal |
|---|---|---|---|---|---|
| 8.1 × 10¹⁹ cm⁻³, 12 nm, as deposited | 9.2 | 18 | 54 | 64 | 76 |
| 2.4 × 10²⁰ cm⁻³, 97 nm, annealed | 35.4 | 41 | 52 | 54 | 55 |

X-ray diffraction gives 97 nm along one direction of the annealed film and 639 nm along another; with 639 nm the model gives 52. Films with grains as small as 12 nm also contain disordered silicon, which the
model leaves out.

## Silicon with SiC

![Conductivity and Seebeck coefficient of silicon with 5 % SiC, measured and calculated](images/readme_sic_filtering.png)

The samples with 5 % SiC of arXiv:2110.13375 are compared with the two limits explained in the
[theory section](theory.md#sic-in-silicon-from-the-barrier-to-the-current). The silicon around the particles is taken from the sample *without*
SiC, with one of the two fits above. Nothing is fitted to the samples with SiC. The table gives rms differences for the conductivity
and the Seebeck coefficient.

| Silicon around the particles | Step at the contact | Heating: σ, S | Cooling: σ, S |
|---|---|---|---|
| mean free path 2.5 nm | no barrier | 35 %, 26 % | 31 %, 19 % |
| | −0.45 eV (measured offset) | 3 %, 6 % | 6 %, 3 % |
| | −0.2 eV | 8 %, 14 % | 7 %, 9 % |
| | 0 | 23 %, 28 % | 22 %, 24 % |
| impurity rate × 3.4 | no barrier | 39 %, 11 % | 37 %, 5 % |
| | −0.45 eV (measured offset) | 14 %, 16 % | 19 %, 15 % |
| | −0.2 eV | 9 %, 23 % | 13 %, 21 % |
| | 0 | 13 %, 36 % | 11 %, 34 % |

Rows with a step assume that every electron has to cross the barrier. Separate particles give nearly the same numbers as no barrier. A low barrier
across the paths of the electrons explains the lower conductivity in all cases. How much of the higher Seebeck coefficient it explains depends on
the model of the silicon around the particles, so read the close agreement in the second row as support for the mechanism, not as proof.
Microscopy that shows where the particles sit would be a direct test.

These rows also assume that electrons keep their energy after a barrier. `PolycrystalModel` adds the exchange with phonons, which evens out the energy within about 7 nm here.
The table gives rms differences for heating, with the calculated barrier (offset −0.45 eV, 8 nm wide) at every boundary, from `examples/grain_barriers.py`:

| Distance between barriers | Mean free path 2.5 nm: σ, S | Impurity rate × 3.4: σ, S |
|---|---|---|
| 30 nm | 24 %, 2 % | 24 %, 13 % |
| 88 nm, the size of the crystallites | 9 %, 17 % | 13 %, 5 % |
| 480 nm, closed layers that use up 5 % of the volume | 29 %, 24 % | 32 %, 10 % |

The barrier still moves both quantities the right way. At the boundaries of the crystallites it explains the measurements with the second model of the silicon, and the conductivity with the
first. Electrons collide inside the barrier as often as in silicon here, which is a guess for SiC; without these collisions, the conductivity at 88 nm would be 16 % and 22 % off. Closed layers
of SiC that dense would take far more than 5 % of the volume, so barriers of another origin, for example charge trapped at the boundaries, would have to help. The models do not decide this.

## Gallium arsenide

Polar, acoustic and piezoelectric phonons in pure GaAs, parameters from the literature. The mobility at 300 K is 8900 cm²/Vs, against 8200 to 8900 measured
(collected in [arXiv:1608.03514](https://arxiv.org/abs/1608.03514)). At 77 K the model gives 298 000 cm²/Vs, 24 % above the lattice mobility of 240 000 that Wolfe,
Stillman & Lindley, J. Appl. Phys. 41, 3088 (1970), calculated for their purest samples. Without piezoelectric scattering it would be 500 000.

**Hall factor.** Measured by Rode (1975), read from Fig. 2 of [arXiv:2101.06457](https://arxiv.org/abs/2101.06457), which also has first-principles values. Nothing is fitted.

| Temperature (K) | Model | First principles | Measured | Model with a relaxation time |
|---|---|---|---|---|
| 250 | 1.22 | 1.21 | 1.22 | 1.45 |
| 300 | 1.17 | 1.17 | 1.19 | 1.39 |
| 350 | 1.13 | 1.14 | 1.14 | 1.32 |
| 400 | 1.09 | 1.13 | 1.10 | 1.26 |

## Lead telluride

n-type PbTe with polar and acoustic phonons and ionized impurities. All parameters come from the first-principles study of
[Cao et al. (2018)](https://arxiv.org/abs/1809.03799); nothing is fitted.

| Electrons, temperature | ThermoElectric, nothing fitted (cm²/Vs) | Acoustic potential of 22 eV | Published |
|---|---|---|---|
| light doping, 200 K | 3150 | | measured: 5000 |
| light doping, 300 K | 1820 | 1270 | measured: 1900 |
| light doping, 400 K | 1210 | | measured: 950 |
| 10¹⁹ cm⁻³, 100 K | 14400 | 7840 | measured: 8700 |
| 10¹⁹ cm⁻³, 200 K | 5280 | 2940 | measured: 3200 |
| 10¹⁹ cm⁻³, 300 K | 2800 | 1510 | measured: 1480 to 1720; calculated by Cao et al.: 1740 |
| 10²⁰ cm⁻³, 300 K | 2060 | 740 | measured: about 610 |

The measured values for light doping are the fit $1900\thinspace(T/300)^{-2.4}$ in the [thesis of M. Wagner](https://www.iue.tuwien.ac.at/phd/mwagner/node66.html), TU Wien, which cites Allgaier
for 1900. Our mobility falls more slowly, as $T^{-1.4}$, so the agreement at 300 K does not hold at other temperatures. The values for heavy doping are Hall mobilities collected in the study
of Cao et al., here divided by its Hall factor of 0.9. Those at 100 and 200 K and at 10²⁰ cm⁻³ are read from its figures.
The Hall factor of our model is 0.92 to 0.93 at 300 K.

**Why heavily doped PbTe conducts too well in the model.** At 10¹⁹ cm⁻³ and 300 K the mobility is 1.8 times the measured one. We tested these causes:

- *Screening is right.* `examples/polar_screening.py` lets the electrons follow the moving lattice at every frequency, including plasma oscillations. `PolarOpticalPhonons` agrees with it
  within 4 % from 10¹⁸ to 10²⁰ cm⁻³. Leaving out the softening of the phonons would give 3500 instead of 2800, and leaving out screening 1850.
- *The study of Cao et al.* uses the usual screening formula with phonons of a fixed frequency. It averages the momentum transfer over the directions of the elongated valley before using it
  in the formula. With this step, that formula raises our mobility at 10¹⁹ cm⁻³ by a factor of 1.5, as in the study; with the true momentum transfers it is 1.8. The rest of the difference
  between that study and this model is not explained.
- *Elongated valleys*, which the model includes, change the mobility by less than 5 %.
- *Collisions between electrons* lower the mobility by 0.2 %, calculated with `ElectronElectronCollisions`. The large dielectric constant makes them weak.
- *The dopant atoms* would limit the mobility at all temperatures alike. The missing scattering is about seven times stronger at 300 K than at 100 K.
- *Coupling of short range to the optical phonons, the direction dependence of the acoustic coupling, and the overlap of the wave functions* were calculated with the potentials of the study.
  They partly cancel, and together change the mobility by about 5 % at 10¹⁹ cm⁻³ and less than 10 % at 10²⁰ cm⁻³. They are left out.

- *Two soft phonons at once.* [Kumar, Yudson & Maslov (2021)](https://arxiv.org/abs/2007.14947) explain the resistance of SrTiO₃ with this process, and PbTe also has a soft transverse phonon.
  `examples/soft_phonons.py` calculates the coupling from first principles: a shift of lead against tellurium mixes the band edges by 1.8 eV/Å along the valley. The rate that follows, for
  a phonon of 1 THz, is less than 1 % of the missing one for electrons at 0.08 eV and at most 5 % at 0.2 eV. The integral over the phonons agrees with the closed form of that paper
  within 1 %.
- *One soft phonon* scatters more. Symmetry forbids it at the band edge only, and the shift splits the band for the two spins. The study of Cao et al. calculates this coupling without
  spin-orbit coupling. `SoftOpticalPhonons` includes it, and gives about 15 % of the missing scattering at 300 K and 30 % at 100 K:

| Electrons, temperature | Nothing fitted | With soft phonons, nothing fitted | With soft phonons, acoustic potential of 20 eV | Measured |
|---|---|---|---|---|
| light doping, 300 K | 1820 | 1730 | 1300 | 1900 |
| 10¹⁹ cm⁻³, 100 K | 14400 | 12000 | 7730 | 8700 |
| 10¹⁹ cm⁻³, 200 K | 5280 | 4700 | 3010 | 3200 |
| 10¹⁹ cm⁻³, 300 K | 2800 | 2520 | 1570 | 1480 to 1720 |
| 10²⁰ cm⁻³, 300 K | 2060 | 1540 | 750 | about 610 |

The soft phonons rest on a two-band model with a coupling that differs by 2 % between two density functionals along the valley, and by a third across it, where it is weak. We checked no
measurement of this scattering alone.

What is missing grows with temperature and with the density of states, as the scattering by acoustic phonons does. An acoustic potential of 22 eV, with the overlap of the wave functions,
gives the measured mobility at 10¹⁹ cm⁻³ within 15 % from 100 to 300 K, and 20 % too much at 10²⁰ cm⁻³. Potentials fitted by others are 12 to 22 eV. First-principles calculations
give 6.6 eV, so the fitted value probably stands for another process with phonons. It makes the mobility of lightly doped PbTe too low.

## Collisions between electrons

`ElectronElectronCollisions` has no fitted constant. Four tests have an answer that does not come from the code.

**A thin hydrogen plasma.** Here only ions and other electrons scatter, and the exact solution is known ([Spitzer & Härm, Phys. Rev. 89, 977 (1953)](https://doi.org/10.1103/PhysRev.89.977);
numbers from Table IV of [arXiv:1612.05574](https://arxiv.org/abs/1612.05574)). It holds for an infinite Coulomb logarithm $\ln\Lambda$, so the results for 10¹², 10⁹ and 10⁶ cm⁻³ at 300 K are extrapolated in $1/\ln\Lambda$.

| Quantity | Code | Exact |
|---|---|---|
| Conductivity with collisions between electrons over that without them | 0.583 | 0.5816 |
| Lorenz number with them, in $(k_B/e)^2$ | 1.617 | 1.622 |
| Lorenz number without them | 4.000 | 4 |

**A cold metal.** In Fermi-liquid theory, the rate at which electrons collide is proportional to $(\pi k_BT)^2+(E-E_f)^2$, with a prefactor that follows from the screened potential. At 20 K and 10²¹ cm⁻³ in one spherical valley, the
mean rate agrees within 1 %.

**Random pairs.** The sum over all pairs of electrons is also taken with random wave vectors in random valleys, for silicon at 500 K and 3 × 10²⁰ cm⁻³ and for PbTe at 300 K and 10¹⁹ cm⁻³. For trial functions of the energy and of the
drift, both agree within 2 %, which is the statistical error.

**Frequent collisions.** If electrons collide with each other far more often than with anything else, all valleys share one drift. With one lifetime $\tau$ in silicon, the mobility then falls from $e\tau/m_c$, with the conductivity mass
$m_c = 3/(1/m_l+2/m_t)$, to $3e\tau/(m_l+2m_t)$, a factor of 0.57. The code gives this within 0.1 %.

**Numbers for silicon at 300 K.** In brackets: without collisions between electrons.

| Density (cm⁻³) | Mobility (cm²/Vs) | Seebeck coefficient (µV/K) | Lorenz number (10⁻⁸ V² K⁻²) |
|---|---|---|---|
| 10¹⁵ | 1335 (1343) | −1038 (−1037) | 1.00 (1.01) |
| 10¹⁷ | 867 (942) | −672 (−665) | 1.02 (1.09) |
| 10¹⁸ | 446 (495) | −506 (−501) | 1.15 (1.37) |
| 10¹⁹ | 165 (177) | −342 (−346) | 1.51 (1.82) |
| 10²⁰ | 88 (89) | −139 (−139) | 2.02 (2.17) |
| 10²¹ | 47.5 (47.6) | −31.5 (−31.3) | 2.25 (2.28) |

**GaAs.** At 80 K and 10¹⁶ cm⁻³ the mobility falls by 15 % with static screening and by 18 % with the default. [Sanborn (1995)](https://arxiv.org/abs/cond-mat/9501084) quotes an earlier calculation by Chattopadhyay with about 10 %, or 20 % if
the lattice does not help to screen.

Finer grids for momentum, energy and direction change the results for silicon by less than 0.2 %.

## Heat carried by the lattice

**Bulk silicon.** Calculated from first principles, nothing fitted, with natural isotopes. Measured: handbook values for pure silicon.

| Temperature (K) | Calculated (W/(m K)) | Measured |
|---|---|---|
| 300 | 138 | 143–148 |
| 400 | 98 | 98.9 |
| 600 | 63 | 61.9 |
| 800 | 47 | 42.2 |
| 1000 | 37 | 31.2 |
| 1200 | 31 | 25.7 |

Scattering of four phonons, which matters in hot silicon, is not included.

**Doped silicon.** `with_dopants`, nothing fitted. Shares are relative to undoped silicon; measured values include the electronic part.

| Dopant | Density (cm⁻³) | Temperature | ThermoElectric | Published |
|---|---|---|---|---|
| P | 7 × 10¹⁸ | 300 K | 79 % | measured: 77 % (101 against 132 W/(m K)), [Sci. Rep. 2023](https://doi.org/10.1038/s41598-023-40685-6) |
| P | 10²⁰ | 300 K | 59 % | first principles: about 60 %, [Dongre et al. (2020)](https://arxiv.org/abs/1910.00273) |
| P | 10²¹ | 300 K | 29 % | first principles: about 20 %, same work |
| B | 10²⁰ | 300 K | 49 % | first principles: below 40 %, same work |
| B | 3 × 10²⁰ | 300 K | 49 W/(m K) in total | measured: 47, Slack (1964), quoted by [McConnell & Goodson (2005)](https://nanoheat.stanford.edu/wp-content/uploads/2005/09/A76.pdf) |
| B | 10²¹ | 300 K | 22 % | first principles: about 10 %, Dongre et al. |
| P | 5 × 10¹⁹ (nominal) | 373 K | 73 W/(m K) in total | measured: 56, [report AD0660668](https://apps.dtic.mil/sti/html/tr/AD0660668/index.html) |
| P | 5 × 10¹⁹ (nominal) | 673 K | 44 W/(m K) in total | measured: 27, same report |

The report in the last two rows gives values below all others. Doping would have to halve the conductivity at 673 K, where phonons already scatter each
other often.

**Undoped silicon-germanium.** Calculated from first principles, nothing fitted. A sample of about a millimetre is smaller than the longest mean free paths,
so the table also has a crystal of 1 mm (`with_grains(1e-3)`). "Measured" is the model that [Wang & Mingo (2010)](https://arxiv.org/abs/1104.1570) fitted to
the measurements of Steele & Rosi (1958).

| Germanium | Temperature (K) | Large crystal (W/(m K)) | Crystal of 1 mm | Measured (fit) |
|---|---|---|---|---|
| 20 % | 300 | 16.5 | 14.8 | 14.1 |
| 20 % | 500 | 11.6 | 10.9 | 9.9 |
| 20 % | 1000 | 7.4 | 7.2 | 6.4 |
| 30 % | 300 | 14.0 | 12.6 | 12.4 |
| 30 % | 500 | 10.0 | 9.4 | 8.8 |
| 30 % | 1000 | 6.4 | 6.2 | 5.7 |

Measurements differ. A [handbook formula](https://www.ioffe.ru/SVA/NSM/Semicond/SiGe/thermal.html) after Stohr & Klemm gives 6.3 and 7.1 W/(m K) at 300 K for 20 and 30 %
germanium, about half of our values or less.

Two things set the result, and the forces between the atoms are not one of them: replacing silicon's forces by a mean of silicon's and germanium's changes the
conductivity by 1 to 2 %.

- *Random places of the atoms.* The usual calculation gives all atoms the mean mass and adds the scattering by the mass difference. In a cell of 16 atoms with the
  masses in random places, slow phonons also scatter each other more often: 1.6 to 2.5 times in Si₀.₈Ge₀.₂ at 0.7 to 1.7 THz. [Garg et al. (2011)](https://doi.org/10.1103/PhysRevLett.106.045901)
  found a factor of about 2 for their slowest phonons in Si₀.₃Ge₀.₇. The rate of slow phonons is proportional to the square of the frequency, and the table uses
  this law also below 0.7 THz, where no cell was calculated. These phonons carry about 65 % of the heat at 300 K.
- *The slowest phonons.* At 300 K, 77 % of the heat is carried below 1 THz. A mesh of wave vectors misses part of it. The tables add finer points near the
  centre of the Brillouin zone, and agree with the integral for sound waves.

**Hot silicon-germanium inherits an error of silicon.** At 1000 K the calculated phonons of pure silicon meet each other too seldom, and silicon conducts 20 % too much. With
`measured=True`, one factor for all phonons, 1.2 at 1000 K, brings silicon to its measured conductivity. The same factor in the alloy, where nothing is fitted, removes the
error at 1000 K:

| Crystal of 1 mm | Temperature (K) | First principles | `measured=True` | Measured (fit) |
|---|---|---|---|---|
| 20 % germanium | 500 | 10.9 | 10.9 | 9.9 |
| 20 % germanium | 1000 | 7.2 | 6.5 | 6.4 |
| 30 % germanium | 500 | 9.4 | 9.4 | 8.8 |
| 30 % germanium | 1000 | 6.2 | 5.6 | 5.7 |

**Doped silicon-germanium.** The sample is n-type Si₀.₈Ge₀.₂ as used in space generators, with 2.2 × 10²⁰ cm⁻³ electrons at 300 K ([Wang et al. (2008)](https://doi.org/10.1063/1.3027060)). We read
the curves from [Starrydata](https://doi.org/10.5281/zenodo.15518036), which took them from [Kallel et al. (2013)](https://doi.org/10.1016/j.msea.2012.11.073), and subtracted the electronic part.
The table there does not name the sample, but its values at 300 K, 1.2 × 10⁵ S/m and 4.6 W/(m K), are those of the generator alloy in Wang et al.
The size of its grains is not known to us. All values are lattice conductivities in W/(m K), from `examples/hot_doped_alloy.py`:

| | 315 K | 500 K | 700 K | 900 K | 1000 K |
|---|---|---|---|---|---|
| Measured | 3.9 | 3.5 | 3.4 | 3.3 | 3.2 |
| Grains of 5 µm | 4.9 | 4.9 | 4.8 | 4.7 | 4.5 |
| Grains of 5 µm, `measured=True` | 4.9 | 4.9 | 4.7 | 4.5 | 4.3 |
| Grains of 1 µm | 4.0 | 4.0 | 3.9 | 3.7 | 3.7 |
| Grains of 1 µm, `measured=True` | 4.0 | 4.0 | 3.8 | 3.6 | 3.5 |

For grains of 5 µm, the model is 26 % too high at 315 K and about 40 % from 700 to 1000 K. So much of the difference is there at room temperature too. What we tested, at 1000 K:

- *Hot silicon.* Correcting it with `measured=True` lowers the conductivity by 5 %. Undoped, the same correction gives 9 %, but electrons and grains already stop many of these phonons.
- *Grains.* They matter most. With 1 µm instead of 5 µm, the model is 3 to 14 % too high, or 4 to 13 % with `measured=True`. This shows how much depends on the size, but does
  not prove that the grains are that small.
- *Dopant atoms.* If they scattered ten times more, the conductivity would fall by 2 %. The random places of germanium already stop the phonons that dopant atoms could stop.
- *Electrons.* They would have to scatter more than twice as much. Two effects that `with_dopants` leaves out are too weak: screening raises the conductivity by 3 %, and the frequent collisions
  of the electrons change it by −6 to +4 %, depending on whether an electron stays in its valley when it collides.
- *The electronic part.* A larger Lorenz number would lower the measured lattice part and increase the difference.

What remains is probably in the samples: phosphorus that gives no electrons can form clusters, and sintered powder has pores and oxide. The model has none of these.

An earlier version of this page compared with [White & Klemens (1992)](https://core.ac.uk/download/235715549.pdf), who have 4.7 W/(m K) at 300 K and 2.9 at 1000 K for grains of 1.8 µm. These
values are not measured. They come from a model, in which the electrons slow all phonons below a cutoff at a rate taken from the resistivity. We have 4.5 and 4.0. The measured sample above lies between the two models
at 1000 K. The agreement at 300 K depends on their assumptions: with scattering by neutral donors, they have 3.8.

**Porous silicon and films at 300 K.** Rough, elastic walls. "Walk" is the random walk through a periodic array, with its standard error.

| Structure | Formula | Walk | Published |
|---|---|---|---|
| spheres of 4 nm radius, 5 % | 30 | 30.4 ± 0.4 | as low as about 30 W/(m K), [arXiv:2008.05107](https://arxiv.org/abs/2008.05107) |
| film of 250 nm, closed | 70 | 68 ± 1 | measured: lower than the bulk by nearly a factor of two, [arXiv:1912.06211](https://arxiv.org/abs/1912.06211) |
| the same film, holes of 280 nm at 400 nm | 21; 2.9 times below Fourier's law | 21; 2.9 times below | measured: a factor of 3 below Fourier's law |
| long round pores, 25 %, 10 nm apart | 5.5 | 6.2 ± 0.2 | calculated: about 5, [arXiv:1312.7849](https://arxiv.org/abs/1312.7849) |
| film of 22 nm, holes 34 nm apart, 17 % | 12.7 | 12 | calculated: about 8, arXiv:1312.7849; measured: far less, see below |

#### Films with closely packed holes

Lattice conductivity at 300 K in W/(m K), from `examples/holey_silicon.py`. Nothing is fitted. All values are for the cross-section of the whole film, holes included.
"Walk" follows phonons through the array (`method="walk"`, statistical error about 1 %). The next columns add a dead layer under every surface.

| Film | Pitch / hole / thickness (nm) | Array | Formula | Walk | 2 nm dead | 4 nm dead | 6 nm dead | Measured |
|---|---|---|---|---|---|---|---|---|
| [Duncan et al. (2020)](https://arxiv.org/abs/1912.06211) | 400 / 280 / 250 | square | 21.0 | 21.2 | 20.2 | 19.2 | 18.2 | 21.0 |
| [Vega-Flick et al. (2016)](https://arxiv.org/abs/1610.01530) | 206 / 135 / 340 | square | 20.6 | 20.9 | 19.3 | 17.7 | 16.7 | 16.5 |
| [Ma et al. (2021)](https://arxiv.org/abs/2010.01232) | 350 / 243 / 200 | square | 20.3 | 20.6 | 19.3 | 17.9 | 16.9 | 11.0 |
| [Tang et al. (2010)](https://nanowires.berkeley.edu/wp-content/uploads/2013/01/198.pdf) | 350 / 217 / 100 | hexagonal | 19.8 | 19.5 | 18.0 | 16.5 | 15.0 | 6.6 |
| [Tang et al. (2010)](https://nanowires.berkeley.edu/wp-content/uploads/2013/01/198.pdf) | 140 / 87 / 100 | hexagonal | 15.2 | 15.4 | 13.3 | 11.3 | 9.5 | 4.5 |
| [Tang et al. (2010)](https://nanowires.berkeley.edu/wp-content/uploads/2013/01/198.pdf) | 55 / 34 / 100 | hexagonal | 10.2 | 10.5 | 7.3 | 4.7 | 2.6 | 1.3 |
| [Lim et al. (2016)](https://escholarship.org/uc/item/06b3z381) | 60 / 26 / 100 | hexagonal | 20.4 | 19.6 | 15.5 | 12.1 | 9.0 | 6.0 |
| [Lim et al. (2016)](https://escholarship.org/uc/item/06b3z381) | 60 / 44 / 100 | hexagonal | 6.0 | 6.5 | 4.1 | 2.2 | 0.8 | 0.9 |
| [Sojo-Gordillo et al. (2026)](https://arxiv.org/abs/2604.14770) | 71 / 33 / 40 | hexagonal | 17.1 | 16.2 | 12.2 | 8.8 | 6.2 | 7.3 |
| Yu et al. (2010), as used by [Ravichandran & Minnich](https://arxiv.org/abs/1403.7647) | 34 / 11 / 22 | square | 17.9 | 16.1 | 9.5 | 5.1 | 2.3 | 1.3 |

- *Checks of the calculation.* For the film of Vega-Flick et al., they calculate 19.7 with their own Monte Carlo method and first-principles phonons. We get 20.9.
- *Two films agree or nearly agree.* Duncan and Vega-Flick heated the films with light and needed no contacts. Here the calculation agrees (their value is a third of Fourier's law, which gives 21) and is 27 % too high.
- *All others conduct less than calculated*, by a factor of 1.9 to 12. The largest factors belong to the smallest pitches.
- *Close packing is not the reason.* The walk includes it, and changes the result of the formula by at most 10 % in these films.
- *Oxide or damage explains a part.* Tang et al. and Lim et al. see 1 to 2 nm of oxide in the microscope. [Ravichandran & Minnich (2014)](https://arxiv.org/abs/1403.7647) explain
  the film of Yu et al. with 3.5 nm of dead material. We would need about 7 nm for it, 5 to 6 nm for Sojo-Gordillo et al., 6 nm for the finest film of Lim et al. and about 8 nm for the other one.
- *The measurements also disagree with each other.* The first film and the one of Tang et al. with a pitch of 350 nm have similar holes. The film of Tang et al. is thinner, which lowers
  the calculated value by 7 %, but the measured one is three times lower. Sojo-Gordillo et al. suspect the thermal contacts in that study. Lim et al. avoid such contacts and still measure low values.

What is not certain: Tang et al. and Lim et al. write that they normalize by the porosity, without a formula. We multiply their values by 1 − φ. The value of Yu et al. is for the channels
between the holes, so we multiply it by 23/34. For Ma et al. we assume a square array.
arXiv:1312.7849 quotes 2.85 for a film of Yu et al. with 17 % porosity. The model leaves out changes of the phonons themselves in thin walls. We found no measurement that separates these from damage.

**Grains in Si₀.₈Ge₀.₂.** Share of the lattice conductivity of the single crystal that is left, against Hosseini et al.,
[Nanomaterials 11, 2591 (2021)](https://doi.org/10.3390/nano11102591), who used the virtual crystal of AlmaBTE:

| Grain size | Temperature | ThermoElectric | Paper |
|---|---|---|---|
| 200 nm | 300 K | 17 % | about 25 % |
| 200 nm | 1100 K | 37 % | about 40 % |
| 20 nm | 300 K | 8.2 % | below about 10 % |
| 20 nm | 1100 K | 19 % | below about 20 % |

Our shares are smaller at 300 K because the single crystal conducts better here: it includes phonons with mean free paths of up to a millimetre, which even large grains stop.
For the single crystal at 1300 K, the paper has 5.4 W/(m K) and we have 6.3.

**Shape of the pores.** Hosseini et al., [arXiv:2105.10613](https://arxiv.org/abs/2105.10613), describe long pores by a characteristic length $L_c$ over the
spacing and the factor $S(0)$ of Fourier's law, which they fit to solutions of the Boltzmann equation. The formula used here has the same form, and
gives both numbers directly from the shape. Walls are thermal, as in that work.

| Pore, porosity | $L_c$ over spacing: formula | paper | $S(0)$: Fourier's law on a grid | paper |
|---|---|---|---|---|
| round, 5 % | 4.26 | 3.92 | 0.905 | 0.90 |
| round, 25 % | 1.50 | 1.82 | 0.60 | 0.59 |
| square, 5 % | 3.78 | 3.22 | 0.90 | 0.90 |
| square, 25 % | 1.33 | 1.58 | 0.58 | 0.56 |
| triangle, 5 % | 3.31 | 2.74 | 0.88 | 0.90 |
| triangle, 25 % | 1.17 | 1.14 | 0.52 | 0.51 |

## Generators

The heat equation of `Leg` and `Couple` was solved for measured materials and compared with published numerical solutions by another group. Both use the same tables, read from plots and collected in
[teMatDb 1.1.6](https://doi.org/10.5281/zenodo.15518036), with straight lines between the points and no contact resistances. This tests the device model, not the scattering models.

**Nine n-p pairs**, Table 2 of Ryu et al., [arXiv:2210.08837](https://arxiv.org/abs/2210.08837). The cold side is at 300 K, and the areas are the best ones.

| p-type leg | n-type leg | Hot side (K) | Best efficiency (%) | Published |
|---|---|---|---|---|
| silicon-germanium | silicon-germanium | 1285 | 13.02 | 13.02 |
| (Nb,Ta,Ti)FeSb | silicon-germanium | 1185 | 16.14 | 16.15 |
| (Pb,Na,Mg)Te | (Hf,Zr)NiSn | 940 | 16.70 | 16.70 |
| (Sn,Na)(Se,S) | (Yb)Co₄Sb₁₂ | 885 | 17.04 | 17.05 |
| (Pb,Na,Eu,Mn)Te | (Ba,In)Co₄Sb₁₂ | 860 | 17.00 | 17.01 |
| (Ge,Sb,In)Te | Mg₂(Si,Sn) | 785 | 16.45 | 16.45 |
| AgSbTe₂ | Mg₃(Sb,Bi)₂ | 655 | 13.68 | 13.68 |
| (Bi,Sb)₂Te₃ with Ag | (Bi,Sb)₂(Te,Se)₃ | 585 | 11.67 | 11.67 |
| (Bi,Sb)₂Te₃ | (Bi,Y)₂(Te,Se)₃ | 435 | 7.75 | 7.75 |

The best ratio of the areas agrees within 4 %. The efficiency hardly depends on it near the optimum.

**Eighteen p-type legs**, Table S3 of Ryu, Chung & Park, [arXiv:1810.11148](https://arxiv.org/abs/1810.11148), with best efficiencies of 7.1 to 17.6 %. Fifteen agree within 0.06 percentage points, and
the published values are rounded to 0.1. Samples 1, 28 and 292 differ by −1.05, +0.15 and +0.25 points. For samples 1 and 292, the tables in the database no longer cover the same temperatures as in the paper, so the
data probably changed since.

## Limiting cases in the test suite

| Quantity | Compared with |
|---|---|
| Density, Fermi level | Boltzmann and degenerate limits, density–Fermi level round trip |
| Seebeck coefficient, Lorenz number | nondegenerate limit $(5/2+r)k_B/e$; metallic limits (Mott, Wiedemann–Franz) |
| Hall factor | $3\pi/8$ for acoustic phonons, $315\pi/512$ for bare charges, $45\pi/128$ for soft polar phonons, each times $3K(K+2)/(2K+1)^2$ for long valleys; two lifetimes, along and across; polar phonons in a finite magnetic field |
| Screening length | Debye and Thomas–Fermi limits |
| Impurity rate | Brooks–Herring for Thomas–Fermi screening in the Born approximation |
| Phase shifts | independent integration of the radial equation |
| Impurity mobility | Sanborn, Allen & Mahan (1992), Fig. 2, within 16 % |
| Spheres and cylinders | Born, low-energy and hard-wall limits |
| Oriented and long pores | matrix elements of arXiv:2008.05107 (Eqs. 8–14) and direct integration of its Eq. 7, with the angle between group velocities; lifetimes of single states against the Boltzmann equation on the ellipsoid, within 10 %; average over directions equal to random orientation; long round pores against the full solution |
| Polar optical phonons | closed formula for the rate in a parabolic band; direct integration over angles; Fröhlich mobility at low temperature; elastic limit for soft phonons; thermal motion of the ions for screened phonons; separate elastic solution for ellipsoidal valleys; Onsager relation between the Seebeck and Peltier effects |
| Soft optical phonons | closed form for a round valley, within 0.1 %; 4 × 4 matrices of the two-band model in elongated valleys, within 0.5 % |
| Piezoelectric phonons | formula and constants of Wolfe et al. (1970), within 0.1 %; direct integration over angles with screening |
| Collisions between electrons | conserved number, energy and momentum; conductivity and Lorenz number of a hydrogen plasma, within 1 to 1.5 %; lifetime in a cold metal, within 3 %; random pairs in ellipsoidal valleys, within 4 %; one common drift if they dominate; Onsager relation; between grain boundaries, a solution in finite differences |
| Phonons scattered by carriers and dopants | closed form for a spherical parabolic valley (Ziman); sum over electron states in the six ellipsoidal valleys; Rayleigh limit for point defects |
| Barriers at grain boundaries | textbook formula for a flat barrier; classical limit of a wide one; Landauer prefactor 4/3 of [arXiv:0908.2252](https://arxiv.org/abs/0908.2252); ideal filtering without exchange of energy; the energy that phonons carry away at each energy; a grid of energies on which no phonon falls between two points, within 0.1 %; one resistance per boundary in wide grains; the golden rule as the limit of weak barriers, within 0.2 %; the Boltzmann equation at one energy for all positions and directions, within 0.3 %; the same with exchange of energy, within 2.5 % (conductivity) and 1.5 % (Seebeck) if all directions pass equally, and 3 % and 4 % for a barrier of 5 nm; the wave equation for electrons that collide inside the barrier, within 10 % |
| `BoundaryPotential` | long-wavelength limit; for wide discs the closed form of a layer with the same potential, within 1.5 % once the edges are extrapolated away |
| `BornBoundaries` | closed form for a rectangular barrier; wide plates in `OrientedInclusions`, with edges extrapolated away, within 1.5 %; wave equation for weak and for thin barriers, within 1 %; Boltzmann equation for all directions, within 3 % for weak barriers, and the limits 3/2 (Mayadas & Shatzkes) and 4/3 (Landauer) of that solution |
| `PolycrystalModel.lifetimes` | the closed formula without exchange; conductivity and Seebeck coefficient of the full equation; the direct solution of the Boltzmann equation with exchange, within 12 % while the lifetime changes by more than a factor of 100 |
| `GrainLayer`, `align_layer` | first integral of Poisson's equation, within 0.2 %; full depletion for light doping; a rectangular barrier where few electrons bend the bands; no barrier in a layer like the grains; the wave equation with collisions in the calculated barrier, within 6 % |
| Closely packed pores | Fourier's law on a grid; porosity at which pores touch; two independent random walks; Fuchs–Sondheimer solution for films up to 100 thicknesses of mean free path; electrons in ellipsoidal valleys against the rates of `OrientedInclusions`; electrons between large pores against measured films ([arXiv:2010.01232](https://arxiv.org/abs/2010.01232)) |
| Lattice conductivity with pores | Fourier's law for large pores (exact strength of a square and a triangle); first correction by far walls, integrated over directions; random walk against the Fuchs–Sondheimer solution for films; the comparisons above |
| Electrons and holes | charge neutrality; closed form for symmetric nondegenerate bands; one band at low temperature; the comparisons above |
| Minority carriers at an aligned inclusion | parallel band edges; flat barrier without bending |
| Bands around an inclusion, and scattering by them | the checks above |
| First-principles energy surfaces | the checks above, except the VASP calculation and the wave with two components |
| Ellipsoidal valleys | the checks above; equal masses give back the spherical result |
| Form factors | numerical integration over the shape |
| Undoped mobility at 300 K | about 1400 cm²/Vs, measured |
| `Leg`, `Couple` | constant properties: closed formulas for voltage and heat with contact resistances, and for the best efficiency and the best areas of a couple, within 10⁻⁶ (areas 10⁻³); constant Thomson coefficient: closed form for the temperature, heat and voltage; the integrals of $\kappa$ and $S$ over temperature without a current; marching along the leg with another solver; the efficiency limit of Snyder & Ursell (2003) for a small temperature difference, and never above it otherwise |

## The 2021 silicon model

`ThermoElectric.published` keeps the parameterisation of arXiv:2110.13375 as a set. It follows the 500 K curves of that
paper for conductivity, Seebeck coefficient, Fermi level and Lorenz number within about 1 %, with and without 5 % SiC. Its
default counterpart uses other ingredients, listed in the module's documentation, so the two give different conductivities.
Use the first to reproduce the paper and the second for new work.
