"""Barriers at grain boundaries against measurements: polycrystalline silicon, and silicon with 5 % SiC.

Prints the tables of docs/validation.md.
"""
import numpy as np

import ThermoElectric as te

# barrier in phosphorus-doped films: Mandurah, Saraswat & Kamins, IEEE Trans. Electron Devices 28, 1171 (1981)
HEIGHT, WIDTH = 0.66, 0.64e-9       # eV above the Fermi level, m


def polycrystalline_silicon():
    """Phosphorus-doped films, Hall mobility at 300 K from Nano Express 2, 010037 (2021)."""
    crystal, layer = te.bulk_silicon_model(), lambda s: te.GrainBarrier(HEIGHT + float(s.fermi_level), WIDTH)
    print("electrons (1/cm3), grain (nm): mobility (cm2/Vs) measured; layer; grain size only; weak potential; no boundaries")
    for density, size, measured in ((8.1e25, 12e-9, 9.2), (2.4e26, 97e-9, 35.4)):
        bulk, known = crystal.solve(300, density).conductivity, te.datasets.silicon_mobility_fit(density) * 1e4
        models = (te.PolycrystalModel(crystal, size, layer), crystal.with_(te.GrainBoundaries(size)),
                  crystal.with_(te.BoundaryPotential(size, 0.045)))
        kept = [float(m.solve(300, density).conductivity / bulk) for m in models]
        print(f"{density / 1e6:.1e}, {size * 1e9:.0f}: {measured}; " + "; ".join(f"{x * known:.0f}" for x in (*kept, 1)))


def silicon_with_sic():
    """Every boundary carries the calculated SiC barrier, 8 nm wide."""
    si, sic, data, volume = te.silicon(), te.silicon_carbide(), te.datasets.si_sic(5), te.effective_medium.spheres(0.05)
    t = np.linspace(330, 1190, 10)
    n, sigma, seebeck = (np.interp(t, data["temperature"], data[k]) for k in ("density", "conductivity", "seebeck"))
    rms = lambda ratio: f"{100 * np.sqrt(np.mean((ratio - 1) ** 2)):.0f} %"
    barrier = lambda s: te.GrainBarrier(te.align_sphere(4e-9, -0.45, si, sic, s.temperature, s.density).center, 8e-9)
    for name, matrix in (("mean free path 2.5 nm", te.bulk_silicon_model().with_(te.GrainBoundaries(2.5e-9))),
                         ("impurity rate x 3.4", te.bulk_silicon_model(empirical_factor=3.44))):
        for size in (30e-9, 88e-9, 480e-9):
            model = te.PolycrystalModel(matrix, size, barrier)
            r = model.solve(t, n)
            print(f"{name}, {size * 1e9:.0f} nm: conductivity {rms(r.conductivity * volume / sigma)}, "
                  f"Seebeck {rms(np.abs(r.seebeck / seebeck))}, "
                  f"relaxation {model.energy_relaxation_length(500, 2.8e26) * 1e9:.0f} nm")


if __name__ == "__main__":
    polycrystalline_silicon()
    silicon_with_sic()
