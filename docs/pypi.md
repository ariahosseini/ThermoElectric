# ThermoElectric

Transport of electrons and heat in bulk and nanostructured thermoelectric materials.

Give it a material, a carrier density and a list of scattering mechanisms. It solves the Boltzmann transport equation in the
relaxation-time approximation and returns the conductivity, Seebeck coefficient, power factor, electronic thermal
conductivity, Lorenz number, mobility and Hall factor.

```bash
pip install "ThermoElectric[notebook]"
```

It needs Python 3.10 or later, NumPy 2 and SciPy. Leave out `[notebook]` if you do not want Jupyter and Matplotlib.

```python
import numpy as np
import ThermoElectric as te

model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()])
result = model.solve(temperature=np.arange(300, 1201, 100), density=1e26)      # 1e20 per cubic centimetre
result.conductivity, result.seebeck, result.power_factor                       # S/m, V/K, W/(m K^2)

# add 5 % SiC particles of 4 nm radius; their barrier follows from the alignment of the bands
particles = te.AlignedInclusions(radius=4e-9, volume_fraction=0.05, inclusion=te.silicon_carbide(), offset=-0.45)
model.with_(particles).solve(600, 1e26).seebeck
```

## What it covers

- Silicon and silicon-germanium, and any material with a nonparabolic or tabulated band
- Acoustic, intervalley, polar optical and piezoelectric phonons, ionized impurities, alloy disorder, grain boundaries, pores and inclusions
- The barrier of an inclusion once the Fermi levels line up, from Poisson's equation
- Long parallel pores and pores with a fixed orientation, for any direction of the current
- Scattering by inclusions on ellipsoidal energy surfaces, as in silicon
- The same on the energy surfaces of a first-principles calculation, read with BoltzTraP2, for barriers of any height
- Heat carried by the lattice in doped and porous silicon and silicon-germanium, from first-principles phonons
- Electrons and holes together, and inclusions that stop only the minority carriers
- Energy filtering: the filtering valley of low barriers, and the upper bound with its best threshold
- Barriers at grain boundaries, with tunnelling and with electrons that exchange energy with phonons between them
- The Hall factor, which turns a measured Hall density into the true carrier density
- Efficiency and power of a generator, one leg or an n-p pair, with contact resistances
- Your own scattering mechanism in a few lines

![Aligned bands of a SiC particle in silicon, and the height of its barrier](https://raw.githubusercontent.com/ariahosseini/ThermoElectric/master/docs/images/readme_aligned_bands.png)

## More

- [README](https://github.com/ariahosseini/ThermoElectric#readme) with the theory, equations and figures
- [Documentation](https://thermoelectric.readthedocs.io), with the comparison to measurements and the limits of the models
- [Notebook](https://github.com/ariahosseini/ThermoElectric/blob/master/ElectronTransport.ipynb) to adapt to your own material and data
- [How to cite](https://github.com/ariahosseini/ThermoElectric#citing) the software ([doi:10.5281/zenodo.3355782](https://doi.org/10.5281/zenodo.3355782)) and the papers

MIT license.
