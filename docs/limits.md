# Limits

**Read the conductivity as an upper estimate** unless you fit it to a sample. The model describes a crystal that contains
only the mechanisms you list. Real samples add grain boundaries, precipitates and dopant clusters.

| Situation | What happens | What to do |
|---|---|---|
| Doping of 10¹⁷–10¹⁹ cm⁻³ in silicon | mobility up to 1.8 times too high | compare with a measured mobility |
| Doping near or above 10²⁰ cm⁻³ | mobility 1.2 to 1.5 times too high at 1–3 × 10²⁰ and 2.4 times at 10²¹ (300 K); dopants may precipitate | use the measured Hall density at each temperature |
| Doping near 10¹⁶ cm⁻³ in silicon | mobility steps by about 2 % where the impurity model changes from Born to phase shifts | none needed; use `method="born"` for a smooth curve at low doping |
| Ellipsoidal valleys: impurities, cylinders | they scatter as in a spherical valley with the same number of states | compare with a measured mobility |
| Ellipsoidal valleys: spheres, pores, weak inclusions | the rates along and across a valley are averaged into one; if inclusions were the only scatterers in silicon, this would make the conductivity up to 18 % too low, and far less with phonons and impurities present | read the two rates with `axis_rates` |
| Spheres with a wave vector times radius above 14 | the ratio to a spherical valley is held constant | none needed for high barriers; for weak ones use `BornInclusions` |
| `AlignedInclusions`: dip or rim much thinner than an electron wavelength (a few nm) | the density of electrons there is approximate, and with it the barrier | repeat the calculation with other offsets and radii |
| `AlignedInclusions`: band edge more than about one gap above the Fermi level | holes would collect, which are not included | keep trapped charge and acceptors below that point |
| `AlignedInclusions`: light doping | the bending reaches far beyond the particle and overlaps with that of its neighbours | use it for heavily doped material |
| Hall density | it differs from the true density by the Hall factor, about 0.87 in n-type silicon above 10²⁰ cm⁻³ | convert it with `TransportModel.density_from_hall` |
| Hall factor: n-type silicon with 10¹⁸–10¹⁹ cm⁻³ | 0.91 to 0.93, where 1.3 dopant atoms per Hall electron are measured. Dopants that are not ionized, which the model leaves out, explain only a part | trust the factor below 10¹⁷ and above 10²⁰ cm⁻³ |
| Hall factor: impurities in ellipsoidal valleys | they scatter as in a spherical valley. Scattering on the ellipsoid, in the Born approximation, raises the factor in silicon by up to 0.05 | read the factor of doped silicon with this error |
| Hall factor: holes in silicon | all bands share one lifetime at each energy. At 300 K the factor is 0.67 for light doping and 0.52 to 0.58 for 10¹⁹–10²⁰ cm⁻³, against 0.7 to 0.8 measured | use a measured factor for p-type silicon |
| Hall factor: `TabulatedBand` without `hall_mass` | valleys are taken as spheres with the same number of states: 3 % off for the ellipsoids of silicon, useless for several bands at one energy | give `hall_mass`, or use a `FullBand` |
| Hall factor: strong magnetic fields, grain barriers, `PorousLattice.transport` | not calculated. With `scaled`, pores keep the factor of the crystal between them | measure in a weak field (mobility times field far below 1) |
| High temperature, light doping | the other band conducts too | use `TwoBandModel` |
| `TwoBandModel` | electrons and holes do not scatter each other, and heavy doping does not narrow the gap, which gives too few minority carriers above about 10¹⁸ cm⁻³ | give a measured `gap` |
| `silicon_holes` below room temperature | the 44 meV spin–orbit splitting is left out | use it from 300 K up |
| `for_minority`: minority carriers above 10 % of the majority | they screen too, which Poisson's equation leaves out; a warning tells you | stay at lower temperature or higher doping |
| Mean free path near the wavelength (a few nm) | the Boltzmann equation stops being reliable | treat the result as an effective description |
| Large volume fraction of inclusions | they no longer scatter independently | keep it to a few percent, or use `PorousLattice.transport` for pores |
| `OrientedInclusions` with `barrier=None` and pores of a few nm | the wavelength is no longer small; for long round pores of 3 nm radius the rate is 10 to 30 % too low between 0.03 and 0.3 eV | compare with `CylindricalInclusions` or `SphericalInclusions` of the same size |
| Pores closer than the mean free path | the effective-medium factor and the scattering overlap | use `PorousLattice.transport` for electrons and `method="walk"` for phonons |
| High barriers in `BornInclusions` or `OrientedInclusions` | the rate is far too large | use the exact classes, or `barrier=None` for pores; the warning tells you |
| `FullBand`: coarse mesh | the band edge and the lowest energies suffer first: in silicon the density of states 4 meV above the edge is 20 % too low with 24 points per direction and 4 to 6 % with 40 to 48 | repeat with a finer mesh, or a larger `multiple` and `derivatives=True` |
| `FullBand`: valleys that meet | phonons and impurities still use the average over the surface and a fixed number of valleys | compare with an ellipsoidal band |
| `SurfaceInclusions` with the golden rule, without `overlap` | near a band crossing the rate is too high, by about 40 % at 0.2 eV in silicon for 4 nm spheres | give the overlaps, or rely on energies below the crossing |
| `SurfaceInclusions`: barriers of medium height | neither the Born approximation nor the rough wall applies; a warning tells you | use `method="waves"` |
| `SurfaceInclusions(method="waves")` | each band scatters on its own. Where the bands of silicon cross, the rate is up to 11 % too high for a weak barrier and within 4 % for 0.2 eV. Scattering from valley to valley is left out: below 0.1 % of the golden-rule rate for a radius of 1 nm or more in silicon | rely on it for radii from about 1 nm |
| `SurfaceInclusions(method="waves")`: large inclusions | time and memory grow quickly with the volume; an error tells you when the limit is reached | use `barrier=None` or `SphericalInclusions` |
| `SurfaceInclusions(method="waves")`: `energy_max` so high that the valleys form one open surface | the bands cannot be divided into valleys, which gives an error | lower `energy_max` |
| Seebeck coefficient of clean, lightly doped crystals, and below room temperature | [phonon drag](#phonon-drag) is missing, so the Seebeck coefficient is too small: 665 instead of about 1110 µV/K in n-type silicon with 10¹⁷ cm⁻³ at 300 K | use elphbolt or Phoebe |
| Strain, quantum confinement | not included | use another method |
| `PolycrystalModel`: grains smaller than the mean free path, and barriers that let fast electrons pass freely | each boundary is treated on its own. Against a solution for all positions, directions and energies, with 0.15 eV and 5 nm, the conductivity is within 6 % for distances above 1.5 mean free paths and 27 % too low at two thirds of one. For thin barriers it is within 1 % in both cases | read results for such small grains as estimates |
| `BornBoundaries` | golden rule for flat layers: $U$ must be well below $\hbar^2/mw^2$. At a quarter of that the rate is 5 to 13 % too low, at half of it about 20 %, and for thick barriers by orders of magnitude | use `PolycrystalModel`, which holds for weak and for strong barriers; the warning tells you, and `strength` gives the ratio |
| `ElectronElectronCollisions` | golden rule without the exchange term, which makes two electrons of the same spin and valley collide less: one pair in 12 in silicon and one in two in a single valley such as that of GaAs | read the change that they make as an upper estimate there |
| `ElectronElectronCollisions` in polar crystals | the lattice screens with its static dielectric constant at all frequencies, and plasma oscillations do not mix with polar phonons | compare `screening="static"`; the two differ by 3 % in GaAs at 80 K and 10¹⁶ cm⁻³ |
| `ElectronElectronCollisions`: bands | spherical valleys, and ellipsoidal ones along ⟨100⟩ or ⟨111⟩, all with the same drift time at each energy along and across. No tables, and no collisions between electrons and holes | leave it out for other bands |
| `PolycrystalModel`: exchange of energy | only intervalley and polar optical phonons count, and collisions between electrons if you add `ElectronElectronCollisions`. Acoustic phonons are left out, which matters below about 100 K | compare with `energy_exchange=False`, the other limit |
| `PolycrystalModel` with polar optical phonons | the grain next to a boundary conducts with the lifetime of the crystal | read the electronic thermal conductivity as an estimate |
| `PolycrystalModel.lifetimes` | with exchange of energy, the lifetime belongs to one spacing, temperature and density, and does not describe the heat that electrons conduct | calculate it again for each case, and take the heat from `solve` |
| `GrainBarrier`: high barriers | the tail of the wave in the barrier follows the band of the grain, down to mid-gap | for an insulator such as an oxide, pass your own object with `transmission(band, energy)` |
| `GrainBarrier`: collisions inside the barrier | electrons collide as often as those with the same kinetic energy do in the grain, and do not exchange energy inside the barrier. Against the wave equation, the interface conducts within 20 % for ten barriers of 0.04 to 0.66 eV | for a layer of another material read the result as an estimate, and compare with `barrier_collisions=False` |
| `GrainBarrier.from_traps` | full depletion, and a height that does not stop at the gap; light doping gives impossible barriers, and heavy doping barriers that are too low | keep the height below about half the gap; for heavy doping use `GrainLayer(0, interface_carriers=...)` |
| `GrainLayer` | sharp faces, and as many electrons at each place as in a uniform crystal with that band edge. The wave equation in the layer uses the band of the grains. The opposite band is missing, so the barrier must stay below about the gap | read barriers of layers thinner than about 2 nm as estimates |
| `GrainBarrier`: `coverage` | open patches further apart than the mean free path add a resistance that is not included | read the conductivity as an upper estimate |
| `PolarOpticalPhonons`, `PiezoelectricPhonons` in tabulated bands | valleys are taken as spheres with the same number of states | read results for such materials as estimates |
| `PolarOpticalPhonons`: heavy doping | screening is static. It agrees within 4 % with electrons that follow the moving lattice for the parameters of PbTe, but was not tested for others | run `examples/polar_screening.py` with your parameters |
| `lead_telluride` with more than about 10¹⁸ cm⁻³ electrons | scattering is missing that grows with temperature and doping. At 10¹⁹ cm⁻³ and 300 K the mobility is 1.8 times the measured one | use an acoustic potential of 22 eV, fitted to measurements (see its docstring) |
| `SoftOpticalPhonons` | elastic, for phonons far below $k_BT$; a two-band model of the valley | use above about 80 K in PbTe |
| `lead_telluride` away from 300 K | the mobility of lightly doped crystals falls as $T^{-1.4}$, measured ones as about $T^{-2.4}$ | fit a parameter to your sample |
| `gallium_arsenide` above about 500 K | electrons also occupy the L valleys | combine the valleys with `combine_bands` |
| Ideal filtering with polar optical phonons | carriers below the threshold still pass momentum to those above | read the bound as approximate |
| `with_dopants`: holes | they scatter longitudinal phonons only, as no potential for transverse ones is known here. At 300 K, 10²⁰ and 10²¹ cm⁻³ boron leave 49 % and 22 % of the lattice conductivity, against below 40 % and about 10 % from first principles | read the result as an upper estimate |
| `with_dopants` above about 3 × 10²⁰ cm⁻³ | phonons that move an electron to another valley are left out, and atoms count as weak scatterers. At 300 K, 10²¹ cm⁻³ phosphorus leaves 29 %, against about 20 % from first principles | read the result as an upper estimate |
| `silicon_germanium_phonons`, undoped | phonons below 0.7 THz, which carry 65 % of the heat at 300 K, follow a law found for faster ones. The result is up to 20 % above a fit to measurements, which differ among each other by a factor of two | compare with a measured value |
| `silicon_germanium_phonons` with dopants | 26 to 42 % above a measured sample between 315 and 1000 K for grains of 5 µm, 3 to 14 % for 1 µm. The size of its grains is not known, and real samples also hold clusters of dopants, pores and oxide | use the measured size of the grains, `measured=True` above 700 K, and read the result as an upper estimate |
| `silicon_phonons` above 800 K | scattering of four phonons is missing: the conductivity is 20 % too high at 1000 to 1200 K, and silicon-germanium inherits part of this | use `measured=True` |
| `PorousLattice` with less than about 50 nm between pores | phonons are treated as particles with bulk properties. Measured films with 16 to 40 nm between the holes conduct 2 to 12 times less than calculated, and close packing does not explain it | treat the result as an upper estimate; test a dead layer with `with_dead_layer` |
| `PorousLattice.conductivity` for more than about 10 % porosity | the closed formula treats every pore on its own. For a spectrum of silicon and round pores it is 5 to 14 % too low at 50 %, and at 25 % up to 20 % off for triangles; for a single, very long mean free path, up to 40 % at 35 % | use `method="walk"` |
| `PorousLattice.walk` for pores more than about 300 nm apart | it takes minutes, as phonons need many collisions to pass a pore | use `method="walk"`, which takes seconds for any distance |
| `PorousLattice.transport`: pores or walls less than about 10 nm apart | electrons are treated as particles, although their wavelength is a few nm | treat the result as an estimate |
| `PorousLattice.transport`: valleys | every collision in the crystal may move an electron to any valley. If electrons stayed in their valley, long pores would cost more: at first order 2.5 φ instead of 2 φ in silicon | measured films with 120 nm between the holes follow 2 φ; read results for a few nm as upper estimates |
| `PorousLattice.transport`: traps on the walls | they can remove carriers and deplete the silicon next to a hole | give the measured density; use `with_dead_layer` for the depleted depth |
| `Leg`, `Couple` | heat flows along the legs only, in a steady state. Radiation, gas or filler between the legs, and the resistance of the metal strips are left out, and each leg has its own thermal contact | read the efficiency as an upper estimate; add the strips to `electrical_contact` |
| `Leg`: contact resistances | they are the same at every temperature and doping | measure them on your own contacts |

**Fitted factors.** `IonizedImpurities(empirical_factor=...)` is a number for one sample over the range of its data. Report it
as a fit.

## Phonon drag

In a temperature gradient, phonons flow from hot to cold and push electrons along. ThermoElectric keeps the phonons in equilibrium, so its Seebeck coefficient is the diffusion part only. In n-type silicon at 300 K:

| Density (cm⁻³) | Model, diffusion only (µV/K) | Measured (µV/K) | Difference (µV/K) | Drag in first-principles calculations (µV/K) |
|---|---|---|---|---|
| 10¹⁷ | 665 | 1110 | 445 | about 475 (Zhou) |
| 2.2 × 10¹⁸ | 448 | 720 | 270 | about 350 (Zhou, between two points) |
| 2.7 × 10¹⁹ | 262 | 290 | 30 | about 115 (elphbolt) |

The measurements are those of Geballe & Hull (1955), as plotted in Fig. 1 of Zhou et al., PNAS 112, 14777 (2015), [arXiv:1508.07858](https://arxiv.org/abs/1508.07858). The elphbolt value is from Fig. 4 of
[arXiv:2109.08547](https://arxiv.org/abs/2109.08547). All of them were read from the plots, which adds an error of a few percent.

A difference between model and measurement does not prove drag by itself. An error in the density or in the scattering changes the Seebeck coefficient too, so both were tested:

- **Up to a few 10¹⁸ cm⁻³, drag is the likely main cause.** The density would have to be wrong by a factor of 230 at 10¹⁷ and 45 at 2.2 × 10¹⁸ cm⁻³. Even if only ionized impurities scattered electrons, which favors fast electrons most,
  the model would reach 810 and 530 µV/K. The measured values also rise on cooling to 200 K, to about 1480 and 810 µV/K, while the model falls to 635 and 417. Drag grows on cooling; the diffusion part does not.
- **At 2.7 × 10¹⁹ cm⁻³, the comparison says nothing about drag.** A density 26 % lower, or more impurity scattering, would close the difference as well, and on cooling the measured value falls like the model. Calculations still find
  drag there, more than the difference in the table. Their diffusion part is smaller, about 190 µV/K, so errors in the model may hide a part of the drag. In p-type silicon near 3 × 10¹⁹ cm⁻³, a comparison of nanowires with bulk crystals
  gave about 34 % drag at 300 K (Sadhu et al., Nano Lett. 15, 3159 (2015)).

Nanostructures can weaken drag. At 300 K it comes almost entirely from phonons with mean free paths above 1 µm, according to Zhou et al., and grain boundaries and pores stop many of these.

Two codes calculate drag from first principles, by solving the Boltzmann equations of electrons and phonons together. Both need the bands, the force constants and the electron–phonon coupling from other programs first.

| Code | Language, license | Input |
|---|---|---|
| [elphbolt](https://github.com/nakib/elphbolt), [npj Comput. Mater. 8, 28 (2022)](https://arxiv.org/abs/2109.08547) | Fortran, GPL-3.0 | Quantum Espresso with EPW, and third-order force constants |
| [Phoebe](https://github.com/phoebe-team/phoebe) from version 1.1, `appName = "coupledTransport"`, which its authors call a beta feature | C++, MIT | Quantum Espresso, and force constants from phono3py or ShengBTE |
