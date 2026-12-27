# ThermoElectric

Electron transport in bulk and nanostructured thermoelectric materials: conductivity, Seebeck coefficient, power factor,
electronic thermal conductivity and mobility from a band, a carrier density and a list of scattering mechanisms.

```bash
pip install "ThermoElectric[notebook] @ git+https://github.com/ariahosseini/ThermoElectric.git"
```

```python
import ThermoElectric as te

model = te.TransportModel(te.silicon(), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()])
result = model.solve(temperature=600, density=1e26)        # K and 1/m^3; 1e26 is 1e20 per cubic centimetre
print(result.conductivity, result.seebeck, result.power_factor)
```

To start a project of your own, use the
[template notebook](https://github.com/ariahosseini/ThermoElectric/blob/master/ElectronTransport.ipynb). It goes from a
material and a table of measurements to fits, best doping and nanostructure design.

```{toctree}
:maxdepth: 2

theory
validation
limits
api
Source code <https://github.com/ariahosseini/ThermoElectric>
```
