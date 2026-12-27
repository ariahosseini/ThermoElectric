"""Doped silicon from 300 to 1200 K, saved as a table."""
import numpy as np

import ThermoElectric as te

model = te.bulk_silicon_model()
result = model.solve(temperature=np.arange(300, 1201, 100), density=1e26)       # 1e20 per cubic centimetre

for t, s, a, pf in zip(result.temperature, result.conductivity, result.seebeck, result.power_factor):
    print(f"{t:5.0f} K   sigma {s / 1e5:.2f}e5 S/m   S {a * 1e6:5.0f} uV/K   power factor {pf * 1e3:.2f} mW/m/K^2")
result.save("silicon_1e20.csv")
