# ThermoElectric

[![CI](https://github.com/ariahosseini/ThermoElectric/actions/workflows/ci.yml/badge.svg)](https://github.com/ariahosseini/ThermoElectric/actions/workflows/ci.yml)
[![Documentation](https://readthedocs.org/projects/thermoelectric/badge/?version=latest)](https://thermoelectric.readthedocs.io)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ariahosseini/ThermoElectric/blob/master/ElectronTransport.ipynb)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Electron transport in bulk and nanostructured thermoelectric materials.

Give it a material, a carrier density and a list of scattering mechanisms. It solves the Boltzmann transport equation in
the relaxation-time approximation and returns the conductivity, Seebeck coefficient, power factor, electronic thermal
conductivity, Lorenz number and mobility. You can use it to

- interpret your own measurements, with a [notebook made to be adapted](ElectronTransport.ipynb),
- find the best doping and the most that energy filtering could add,
- study how pores, inclusions, grain boundaries and alloying change transport,
- add a scattering mechanism of your own in a few lines.

Silicon and silicon-germanium are ready to use, and any material with a nonparabolic or tabulated band can be added.

## Install

```bash
pip install "ThermoElectric[notebook] @ git+https://github.com/ariahosseini/ThermoElectric.git"
```

It needs Python 3.10 or later, NumPy 2 and SciPy. Leave out `[notebook]` if you do not want Jupyter and Matplotlib.

## Quick start

```python
import numpy as np
import ThermoElectric as te

model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()])
result = model.solve(temperature=np.arange(300, 1201, 100), density=1e26)      # 1e20 per cubic centimetre

result.conductivity, result.seebeck, result.power_factor                       # S/m, V/K, W/(m K^2)
result.save("silicon.csv")

# add 5 % spherical inclusions of 4 nm radius with a 0.3 eV barrier
composite = model.with_(te.SphericalInclusions(radius=4e-9, volume_fraction=0.05, barrier=0.3))
composite.solve(600, 1e26).seebeck
```

Everything is in SI units, except energies, which are in eV from the band edge. So 10²⁰ cm⁻³ is `1e26`.

**For your own project, start from [`ElectronTransport.ipynb`](ElectronTransport.ipynb).** Change three marked cells (the
material, the measurements and the mechanisms) and run it.

## Models

| Ingredient | Class | Method |
|---|---|---|
| Band | `EllipsoidalBand`, `TabulatedBand` | nonparabolic (Kane) valleys, or a first-principles table |
| Acoustic phonons | `AcousticPhonons` | deformation potential, optional Ravich correction |
| Intervalley phonons | `IntervalleyPhonons` | absorption and emission, six branches for silicon |
| Ionized impurities | `IonizedImpurities` | screening by all valleys (RPA) and exact phase shifts; Born and Thomas–Fermi as options |
| Alloy disorder | `AlloyDisorder` | Harrison–Hauser |
| Spheres and cylinders | `SphericalInclusions`, `CylindricalInclusions` | exact partial waves, any barrier or well |
| Pores of other shapes | `ConvexPores` | geometric limit from the volume-to-surface ratio |
| Weak inclusions | `BornInclusions` | form factors of spheres, boxes, cylinders and prisms, with a validity warning |
| Grain boundaries | `GrainBoundaries`, `BoundaryPotential` | mean free path, or a boundary potential |
| Volume taken by pores | `effective_medium` | factors for spheres, and for cylinders along and across |
| Energy filtering | `ideal_filtering`, `best_threshold`, `PhenomenologicalFilter` | upper bound, or a constant extra rate |
| Fitting | `fit_conductivity` | fits the conductivity only, so the Seebeck coefficient stays a prediction |
| Your own | `CustomRate` | any function that returns a rate |

[Theory](docs/theory.md) gives the equations and sources.

## How well does it work?

![Silicon mobility and Seebeck coefficient against measurements](docs/images/validation_silicon.png)

| Test | Result |
|---|---|
| Silicon mobility at 300 K, nothing fitted | within 5 % up to 10¹⁶ cm⁻³; too high above, by up to 1.8 times near 10¹⁸ and 2.4 times at 10²¹ |
| P-doped nanocrystalline silicon, 320–1200 K, nothing fitted | Seebeck coefficient within 11 %; conductivity 2.2 to 2.6 times too high, as the model describes a crystal without grain boundaries or other defects |
| The same with one parameter fitted to the conductivity | rms error 11 % for the conductivity (fitted) and 15 % for the Seebeck coefficient (predicted) |
| Si₀.₇Ge₀.₃ at three doping levels, one alloy potential fitted | rms error 10 % for 15 conductivities; Seebeck coefficients predicted within 8 % |
| Limiting cases with a known answer | agree; checked by the test suite |

[Validation](docs/validation.md) has the figures and details, and [Limits](docs/limits.md) says when not to trust the model.

## Reproduce the 2021 silicon model

The parameterisation of [arXiv:2110.13375](https://arxiv.org/abs/2110.13375) is kept as an option. It follows the
model curves of that paper at 500 K within about 1 %:

```python
from ThermoElectric import published
published.silicon_model().solve(500, 1e26)
```

[`examples/reproduce_2021_silicon.py`](examples/reproduce_2021_silicon.py) draws the curves with and without SiC. The
original scripts, data and figures are in [`archive/2021`](archive/2021). Code written for version 1 of this package needs
small changes, listed in the [changelog](CHANGELOG.md).

## Data included

Silicon with 0, 1 and 5 % SiC (conductivity, Seebeck coefficient and Hall density from 320 to 1220 K), Si₀.₇Ge₀.₃ at three
doping levels, and a first-principles band structure of silicon. Load them with `te.datasets`; the sources are in
[data/README](ThermoElectric/data/README.md).

## Citing

If this package helps your research, please cite the repository (GitHub's "Cite this repository" button) and the papers it
grew from:

1. S. A. Hosseini, G. Romano, P. A. Greaney, *Mitigating the Effect of Nanoscale Porosity on Thermoelectric Power Factor of
   Si*, ACS Appl. Energy Mater. **4**, 1915–1923 (2021). [doi:10.1021/acsaem.0c02640](https://doi.org/10.1021/acsaem.0c02640)
2. S. A. Hosseini, G. Romano, P. A. Greaney, *Enhanced Thermoelectric Performance of Polycrystalline Si₀.₈Ge₀.₂ Alloys through
   the Addition of Nanoscale Porosity*, Nanomaterials **11**, 2591 (2021). [doi:10.3390/nano11102591](https://doi.org/10.3390/nano11102591)
3. S. A. Hosseini, D. Coleman, S. Bux, P. A. Greaney, L. Mangolini, *Enhanced Thermoelectric ZT in the Tails of the Fermi
   Distribution via Electron Filtering by Nanoinclusions*, [arXiv:2110.13375](https://arxiv.org/abs/2110.13375) (2021).

Please also cite the source of each scattering model and data set you use; [Theory](docs/theory.md) and
[data/README](ThermoElectric/data/README.md) list them.

## Contributing

Questions, bug reports, new materials and new mechanisms are welcome: see [CONTRIBUTING](CONTRIBUTING.md). MIT license.
