# Changelog

## 2.3.0

### Added

- `PolycrystalModel` and `GrainBarrier`: grains in series with barriers at their boundaries, including tunnelling, trapped charge, partly covered boundaries,
  electrons that collide inside the barrier, and electrons that exchange energy with phonons between two barriers. `examples/grain_barriers.py` compares them with measurements. A mechanism of your own can
  define `exchange` to take part.
- `PolycrystalModel(directions="all")`, the default: the conductance of a boundary from the Boltzmann equation for all directions of flight, which holds for weak and for strong barriers.
  `directions="random"` takes the textbook formula. `GrainBarrier.transmission_by_direction` gives the probability to pass for each direction. `examples/grain_boundary_directions.py` compares both with a direct solution.
- `PolycrystalModel.equation` and `GrainEquation`: the matrices behind the result, the two limits that bound the conductivity, and the current at each energy and
  position in a grain. A new page, [barriers at grain boundaries in detail](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/grain_boundaries.md), derives the equation and maps its results.
- `BornBoundaries` and `born_reflection`: the golden rule for thin layers at grain boundaries, as for weak inclusions, on ellipsoidal valleys. `examples/grain_boundary_golden_rule.py`
  compares it with the wave equation and the Boltzmann equation, and shows where it ends. `examples/grain_boundary_discs.py` compares it with `BoundaryPotential`, the discs of Minnich et al. (2009).
- `GrainLayer`: a thin layer between the grains, such as silicon without dopants, whose barrier follows from Poisson's equation at each temperature and doping. `align_layer` and
  `AlignedLayer` give its bands. They also describe trapped charge in heavily doped grains, where full depletion fails. `examples/grain_layers.py` compares six layers.
- `PolycrystalModel.lifetimes`: the boundaries as a lifetime at each energy, for use in other Boltzmann codes.
- Notebook: a section on barriers at grain boundaries. Enter your grain size and barrier, compare with your measurements, and map both.
- `PhononSpectrum.with_dopants`: phonons scattered by dopant atoms and by free carriers, for the lattice thermal conductivity and $ZT$ of doped
  silicon and silicon-germanium. Also `with_carriers`, `with_point_defects`, `with_scattering` for a rate of your own, and `dopant_variance`.
- `PolarOpticalPhonons`: Fröhlich scattering with screening and nonparabolic bands. These phonons have no relaxation time, so
  `TransportModel` solves the Boltzmann equation over all energies when a mechanism defines `transfers`. Screening also makes the phonons
  softer, and elongated valleys are treated as such. `gallium_arsenide` and `lead_telluride` are ready to use.
- `examples/polar_screening.py`: the screening of polar phonons against electrons that follow the moving lattice.
- `SoftOpticalPhonons` and `SoftPhonon`: one soft transverse phonon that scatters electrons through their spin in nearly ferroelectric crystals such as
  PbTe. `examples/soft_phonons.py` calculates its strength from first principles, and shows that two soft phonons at once hardly matter there.
- `ElectronElectronCollisions`: collisions between electrons in spherical and ellipsoidal valleys, with screening at the frequency of each collision. `TransportModel` solves them
  together with all other scattering, and `PolycrystalModel` lets electrons exchange energy and momentum between two barriers through them. Mechanisms of your own can define `collisions`. Models without
  them give the same results as before.
- `PiezoelectricPhonons`: scattering by the field of acoustic phonons in crystals such as GaAs.
- Hall effect in a weak field: `hall_coefficient`, `hall_factor`, `hall_mobility` and `hall_density` of every result of `TransportModel`, for elongated and nonparabolic valleys, and for polar
  optical phonons, which have no relaxation time. `TransportModel.density_from_hall` turns a measured Hall density into the true density. `TwoBandResult` and `combine_bands` add
  electrons and holes. `TabulatedBand` takes a `hall_mass`, and `FullBand` calculates it from the energy surfaces.
- `Leg` and `Couple`: efficiency, power, voltage and temperatures of a generator, one leg or an n-p pair, with properties that change along the leg, and electrical and thermal contact
  resistances. `Leg.from_result` takes a calculated material. `Leg.efficiency_limit`, `constant_property_efficiency` and `device_zt` compare a device with its material.
  `examples/silicon_generator.py` follows silicon with pores from scattering rates to watts.
- `PorousLattice`: lattice thermal conductivity of a crystal with pores of the shapes that also scatter electrons, and of films with holes,
  from a closed formula or from a random walk of phonons that solves the Boltzmann equation for a periodic array.
- Closely packed pores: `PorousLattice(array="hexagonal")` and `"fcc"`, and `method="walk"` for `suppression` and `conductivity`, which follows phonons through the
  array once and then serves every spectrum. `PorousLattice.transport` does the same for electrons in ellipsoidal valleys.
- `PorousLattice.with_dead_layer`: oxide or damage under the walls. `examples/holey_silicon.py` compares ten films with measurements.
- `effective_medium.cylinders_across` and `spheres` take the kind of `array`, for pores that nearly touch.
- `PhononSpectrum`, `silicon_phonons` and `silicon_germanium_phonons`: how much heat each phonon mean free path carries, from first
  principles. In silicon-germanium, the random places of light and heavy atoms also speed up the scattering of slow phonons by each other.
  `PhononSpectrum.from_phono3py` reads other materials (`pip install "ThermoElectric[phonons]"`).
- `silicon_phonons` and `silicon_germanium_phonons` take `measured=True`: phonons then meet each other as often as in silicon with the measured
  conductivity, which brings undoped silicon-germanium at 1000 K within 2 % of measurements. `examples/hot_doped_alloy.py` tests what else
  could lower the conductivity of hot, doped silicon-germanium.
- `TwoBandModel`: electrons and holes at a given net doping, with the Fermi level from charge neutrality, the bipolar thermal
  conductivity, and dopants that are screened by both kinds of carriers. `two_band_silicon` and `silicon_holes` are ready to use.
- Inclusions with a separate barrier for each carrier: `TwoBandModel.with_spheres`, and `AlignedInclusions.for_minority` with the bands
  lined up.
- `FullBand`: bands on a mesh of k points, from any table or function, or from a first-principles calculation through BoltzTraP2
  (`FullBand.from_boltztrap`, optional: `pip install "ThermoElectric[boltztrap]"`).
- `SurfaceInclusions` and `transport_tensors`: weak inclusions and rough pores that scatter on the energy surfaces of a `FullBand`, solved
  state by state, with tensors for crystals that are not cubic.
- `SurfaceInclusions(method="waves")`: barriers and wells of any height on the bands of a `FullBand`, from the wave equation around one
  inclusion. `examples/two_band_inclusions.py` tests it where two bands of silicon cross.
- `silicon_pseudopotential` and `silicon_overlap`: a silicon band structure for tests and examples.
- README: how the package compares with others.
- `OrientedInclusions`: pores and inclusions that are all turned the same way, and long parallel pores with a round, rectangular or
  triangular cross-section. It uses the matrix elements of the 2021 paper on porous silicon on ellipsoidal valleys, or impenetrable
  faces, and takes the direction of the current. `lifetime_at` gives the lifetime of single wave vectors,
  with the angle between the group velocities.
- `form_factor` and `BornInclusions`: prisms with a right-angled base (`"right prism"`). `form_factor` also takes long pores.
- README: a figure that compares spherical, cylindrical, cubic and prismatic pores of the same volume.
- [Phonon drag](https://github.com/ariahosseini/ThermoElectric/blob/master/docs/limits.md#phonon-drag), which the package leaves out: when it matters, and which codes calculate it.

### Changed

- The form factor of prisms is calculated in closed form, which is faster and stays accurate for large prisms.

## 2.2.0

### Added

- `align_sphere`: the bands in and around an inclusion after the Fermi levels line up, from Poisson's equation. It includes doping of
  the inclusion and carriers trapped at the interface.
- `AlignedInclusions`: scattering by that calculated profile, on ellipsoidal valleys and for any height.
- `silicon_carbide()`: cubic SiC as an inclusion.
- README: band alignment of SiC in silicon, and what it does to the conductivity and the Seebeck coefficient. The figures of
  the filtering valley, the ellipsoidal valleys and the map of inclusions now show SiC with aligned bands.
- Each GitHub release is published on PyPI.

### Removed

- The folder `archive/2021`. The package, its data and its figures no longer refer to it. The files stay in the history of the repository, at
  commit `2d89932`.

## 2.1.0

### Added

- Scattering by spheres, convex pores and weak inclusions on the ellipsoidal energy surfaces of the band, for any barrier.
  `axis_rates` gives the rates along and across a valley. The README explains the method.
- README: the valley in the lifetime that low barriers cause, and when it filters electrons.

### Changed

- This is the default for an `EllipsoidalBand` with two different masses. In silicon the rates are about a third higher than
  in 2.0.0, which used a spherical valley; `valley="sphere"` gives the earlier result.

## 2.0.0

A new core that keeps the scope of version 1 and is meant for reuse with other materials and samples.

### Added

- `Material`, `TransportModel` and `TransportResult`: describe a material, list the mechanisms, solve for any temperature
  and density.
- Ionized-impurity scattering with screening by all valleys, wave-vector-dependent (RPA) screening and exact phase shifts.
- Intervalley phonons, alloy disorder, grain boundaries, and exact scattering by spheres and cylinders of any barrier.
- Effective-medium factors for porosity, ideal filtering with its best threshold, fitting with error bars.
- Data sets with units and sources, a template notebook, a test suite, automatic checks and new documentation.
- `ThermoElectric.published`: the silicon model of arXiv:2110.13375, for reproducing its curves.

### Changed

- SI units throughout, energies in eV from the band edge. Version 1 used mixed units.
- The velocity is averaged over all valleys and directions, and the impurity rate and screening length are in SI form with
  the density of states of all valleys. Default results therefore differ from version 1.

### Moved

- The 2021 scripts, data, MATLAB files and figures moved to a folder that 2.2.0 removed. The original package is at commit `49790e5`.

### From version 1 to version 2

| Version 1 | Version 2 |
|---|---|
| `analytical_dos`, `analytical_group_velocity` | `EllipsoidalBand(...).dos`, `.velocity` |
| `band_structure`, `group_velocity` | `io.read_eigenval`, then `TabulatedBand` |
| `electron_density` | `io.read_doscar` |
| `carrier_concentration` | `io.read_measurements`, `io.smooth` |
| `band_gap` | `Material.band_gap` |
| `fermi_level`, `fermi_self_consistent` | `fermi_level(band, density, temperature)` |
| `fermi_distribution` | `fermi_dirac`, `fermi_window` |
| `matthiessen`, `electrical_properties` | `TransportModel(...).solve(...)` |
| `filtering_effect`, `phenomenological` | `ideal_filtering`, `PhenomenologicalFilter` |
| `calculate_phonon_lifetime` | `AcousticPhonons`, `IntervalleyPhonons` |
| `calculate_*coulomb_lifetime*` | `IonizedImpurities` |
| `calculate_inf_cylinder_scattering`, `tau_spherical` | `CylindricalInclusions`, `SphericalInclusions` |
