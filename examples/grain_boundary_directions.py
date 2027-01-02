"""How the direction of flight matters at a grain boundary. Draws docs/images/grain_directions.png.

The reference on the right is the Boltzmann equation for all positions, directions and energies between flat, parallel barriers.
Takes a few seconds.
"""
import matplotlib.pyplot as plt
import numpy as np
from validation_figures import AQUA, BLUE, INK, ORANGE, OUT

import ThermoElectric as te
from ThermoElectric.tests.test_polycrystal import SPHERE, angles_and_energies, one_phonon_model

THICK, THIN = te.GrainBarrier(0.15, 5e-9), te.GrainBarrier(0.15, 0.5e-9)


def conductance(model, barrier, directions, *where):
    """Energies, and the conductance of one boundary at each of them."""
    eq = te.PolycrystalModel(model, 1e-7, barrier, barrier_collisions=False, directions=directions).equation(*where)
    return eq.energy, eq.boundary


def main():
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))
    angle = np.linspace(0, 89.5, 300)
    for barrier, energy, name, color, style in ((THICK, 0.3, "5 nm, electrons of 0.3 eV", ORANGE, "-"),
                                                (THICK, 0.2, "5 nm, 0.2 eV", ORANGE, "--"),
                                                (THIN, 0.1, "0.5 nm, 0.1 eV", BLUE, "-")):
        passed = barrier.transmission_by_direction(SPHERE, energy, np.cos(np.radians(angle)), [1 / SPHERE.longitudinal_mass])
        axes[0].plot(angle, passed[0, 0], color=color, ls=style, label=name)
    axes[0].set(xlabel="Angle to the normal of the boundary (degrees)", ylabel="Probability to pass", ylim=(0, 1.36),
                xlim=(0, 90), title="Barriers of 0.15 eV")
    axes[0].set_xticks([0, 30, 60, 90])
    axes[0].set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1])
    axes[0].legend(fontsize=9, loc="upper left")

    silicon, where = te.bulk_silicon_model(), (500, 3e26)
    layer = te.GrainLayer(5e-9, scattering=[te.AcousticPhonons(), te.IntervalleyPhonons()])
    for barrier, name, color, style in ((THIN, "0.15 eV, 0.5 nm", BLUE, "-"), (THICK, "0.15 eV, 5 nm", ORANGE, "-"),
                                        (layer, "undoped layer, 5 nm", AQUA, "--")):
        energy, every = conductance(silicon, barrier, "all", *where)
        factor = every / conductance(silicon, barrier, "random", *where)[1]
        shown = (energy > 0.01) & (energy < 0.5)
        axes[1].plot(energy[shown], factor[shown], color=color, ls=style, label=name)
        print(f"{name}: factor at 0.1, 0.2, 0.3, 0.4 eV", np.interp([0.1, 0.2, 0.3, 0.4], energy, factor).round(2))
    axes[1].axhline(1, color=INK, lw=1, ls=":")
    axes[1].set(xlabel="Energy (eV)", ylabel="$K$ for all directions / random directions", ylim=(0.9, 2.15),
                title="Conductance of a boundary in silicon")
    axes[1].legend(fontsize=9, loc="upper left")

    model, where, size = one_phonon_model(0.06), (500, 3e25), np.geomspace(10, 300, 12)
    for barrier, name, color in ((THIN, "0.5 nm", BLUE), (THICK, "5 nm", ORANGE)):
        direct = [angles_and_energies(model, x * 1e-9, barrier, *where, 0.06, order=24, cells=160) for x in size]
        for directions, style in (("all", "-"), ("random", "--")):
            ours = [te.PolycrystalModel(model, x * 1e-9, barrier, barrier_collisions=False, directions=directions).solve(*where)
                    for x in size]
            ratio = np.array([[r.conductivity / a, r.seebeck / b] for r, (a, b) in zip(ours, direct)], dtype=float)
            axes[2].semilogx(size, ratio[:, 0], color=color, ls=style, label=f"{name}, {directions} directions")
            print(f"{name}, {directions} directions, over the direct solution at 20, 30, 50, 100, 200, 300 nm: conductivity",
                  np.interp([20, 30, 50, 100, 200, 300], size, ratio[:, 0]).round(3), "Seebeck coefficient",
                  np.interp([20, 30, 50, 100, 200, 300], size, ratio[:, 1]).round(3))
    axes[2].axhline(1, color=INK, lw=1, ls=":")
    axes[2].set(xlabel="Distance between barriers (nm)", ylabel="Conductivity / direct solution", ylim=(0.3, 1.1),
                title="Simple band, mean free path 30 nm")
    axes[2].set_xticks([10, 20, 50, 100, 300], ["10", "20", "50", "100", "300"])
    axes[2].minorticks_off()
    axes[2].legend(fontsize=9, loc="lower right")
    fig.savefig(OUT / "grain_directions.png", dpi=130)


if __name__ == "__main__":
    main()
