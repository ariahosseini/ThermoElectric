"""Reproduce the 500 K model curves for silicon with and without 5 % SiC (arXiv:2110.13375) and plot them.

Run:  python examples/reproduce_2021_silicon.py
"""
import matplotlib.pyplot as plt
import numpy as np

from ThermoElectric import published

density = np.logspace(25, 27, 40)                      # 1/m^3
bulk = published.silicon_model().solve(500, density)
composite = published.silicon_model(inclusions=True).solve(500, density).scaled(0.95)      # 5 % of the volume is SiC

fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), constrained_layout=True)
for result, label in ((bulk, "Si"), (composite, "Si with 5 % SiC")):
    axes[0].loglog(density / 1e6, result.conductivity / 1e5, label=label)
    axes[1].semilogx(density / 1e6, -result.seebeck * 1e6)
    axes[2].semilogx(density / 1e6, result.power_factor * 1e3)
for ax, label in zip(axes, ("Conductivity (10$^5$ S/m)", "|Seebeck coefficient| (µV/K)", "Power factor (mW/m/K$^2$)")):
    ax.set(xlabel="Carrier density (cm$^{-3}$)", ylabel=label)
axes[0].legend(frameon=False)
fig.savefig("reproduce_2021_silicon.png", dpi=150)
print("wrote reproduce_2021_silicon.png")
