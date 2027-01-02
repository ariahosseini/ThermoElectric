"""Compare the golden rule for flat grain boundaries with solutions for any barrier. Draws docs/images/grain_golden_rule.png.

The reference is the wave equation for the reflection, and the Boltzmann equation for all positions and directions of electrons
between parallel boundaries, at one energy. Takes about half a minute.
"""
import warnings
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from validation_figures import BLUE, INK, ORANGE, OUT

import ThermoElectric as te
from ThermoElectric.tests.test_born_boundaries import MASS, SPHERE, UNIT, boundary_rates, reflection

THICK, THIN = te.GrainBarrier(0.15, 5e-9), te.GrainBarrier(0.15, 0.5e-9)
NAMES = ((THICK, "5 nm", ORANGE), (THIN, "0.5 nm", BLUE))
CHANGE = LinearSegmentedColormap.from_list("change", ["#a32020", "#e8736f", "#efefef"])


def ratio(job):
    """Golden-rule rate over the exact one at 0.1 eV."""
    height, width = job
    return np.divide(*boundary_rates(te.GrainBarrier(height, width * 1e-9), 0.1, cells=80)[:2])


def figure():
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))
    e = np.linspace(0.004, 0.5, 500)
    for barrier, name, color in NAMES:
        axes[0].semilogy(e, reflection(barrier, e), color=color, label=f"{name}, wave equation")
        axes[0].semilogy(e, te.born_reflection(barrier, e, MASS), color=color, ls="--", label=f"{name}, golden rule")
    axes[0].axhline(1, color=INK, lw=1, ls=":")
    axes[0].set(xlabel="Energy of the motion across (eV)", ylabel="Probability to be reflected", ylim=(1e-3, 1e3),
                title="Barriers of 0.15 eV, straight flight")
    axes[0].legend(fontsize=8.5, loc="upper right")

    e = np.linspace(0.01, 0.5, 50)
    speed = SPHERE.velocity(e)
    for barrier, name, color in NAMES:
        golden, exact, random = (1e15 / np.array(r) / speed for r in zip(*(boundary_rates(barrier, x) for x in e)))
        for y, style, label in ((exact, "-", "Boltzmann equation"), (golden, "--", "golden rule"),
                                (random, ":", "random directions")):
            axes[1].semilogy(e, y, color=color, ls=style, label=f"{name}, {label}")
        at = [4, 9, 19, 29]
        print(f"0.15 eV, {name}: lifetime over that of the Boltzmann equation at", e[at].round(2), "eV: golden rule",
              (golden / exact)[at].round(2), "random directions", (random / exact)[at].round(2))
    axes[1].set(xlabel="Energy (eV)", ylabel="Lifetime from the boundaries (fs)", ylim=(1e-2, 1e4),
                title="Boundaries every 100 nm")
    axes[1].legend(fontsize=8.5, loc="lower right")

    width, height = np.geomspace(0.2, 10, 25), np.geomspace(0.003, 0.5, 25)
    with ProcessPoolExecutor() as pool:
        share = np.array(list(pool.map(ratio, [(h, w) for h in height for w in width], chunksize=20))).reshape(25, 25)
    image = axes[2].pcolormesh(width, height, share, cmap=CHANGE, vmin=0, vmax=1, shading="gouraud", rasterized=True)
    lines = axes[2].contour(width, height, share, levels=[0.1, 0.5, 0.8, 0.9], colors=INK, linewidths=0.8)
    axes[2].clabel(lines, fontsize=8.5, fmt="%g")
    axes[2].plot(width, UNIT * 1e18 / 4 / width ** 2, color=BLUE, ls="--", lw=1.6, label="$U=\\hbar^2/4mw^2$")
    axes[2].legend(fontsize=9.5, loc="lower left")
    for barrier, _, color in NAMES:
        axes[2].plot(barrier.width * 1e9, barrier.height, "o", color=color, mec="white", ms=8)
    axes[2].set(xscale="log", yscale="log", xlabel="Width (nm)", ylabel="Height (eV)", ylim=(0.003, 0.5),
                title="Golden rule / exact rate at 0.1 eV")
    axes[2].set_xticks([0.2, 0.5, 1, 2, 5, 10], ["0.2", "0.5", "1", "2", "5", "10"])
    axes[2].set_yticks([0.003, 0.01, 0.03, 0.1, 0.3], ["0.003", "0.01", "0.03", "0.1", "0.3"])
    axes[2].minorticks_off()
    axes[2].grid(False)
    fig.colorbar(image, ax=axes[2]).outline.set_visible(False)
    fig.savefig(OUT / "grain_golden_rule.png", dpi=130)


def silicon():
    """Silicon with 1e20 electrons per cm^3 at 500 K, relative to the crystal."""
    crystal, where = te.bulk_silicon_model(), (500, 1e26)
    bulk = crystal.solve(*where)
    for barrier in (te.GrainBarrier(0.1, 0.5e-9), THIN, THICK):
        for size in (20e-9, 100e-9):
            born = te.BornBoundaries(size, barrier)
            models = {"golden rule": crystal.with_(born),
                      "in series, no exchange": te.PolycrystalModel(crystal, size, barrier, False, barrier_collisions=False),
                      "in series": te.PolycrystalModel(crystal, size, barrier)}
            print(f"{barrier.height} eV, {barrier.width * 1e9:g} nm, every {size * 1e9:.0f} nm,",
                  f"strength {born.strength(crystal.state(*where)):.2f}")
            for name, model in models.items():
                r = model.solve(*where)
                print(f"    {name}: conductivity {r.conductivity / bulk.conductivity:.3f},",
                      f"Seebeck coefficient {r.seebeck / bulk.seebeck:.3f}")


if __name__ == "__main__":
    warnings.filterwarnings("ignore", message="this barrier is too high")
    figure()
    silicon()
