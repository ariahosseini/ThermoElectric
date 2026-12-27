# Changelog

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

- The 2021 scripts, data, MATLAB files and figures are in `archive/2021`. The original package is at commit `49790e5`.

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
