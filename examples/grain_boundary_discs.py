"""Compare boundaries made of discs with a closed layer and the same potential. Draws docs/images/grain_discs.png.

Discs: A. J. Minnich et al., Phys. Rev. B 80, 155327 (2009), ``BoundaryPotential``, with the values they found for n-type
Si0.8Ge0.2: 45 meV, a disc radius of 1 nm and a decay length of 2 nm. Takes about half a minute.
"""
import warnings
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import j1
from validation_figures import AQUA, BLUE, INK, ORANGE, OUT

import ThermoElectric as te
from ThermoElectric.tests.test_born_boundaries import SPHERE, Decay, boundary_rates

HEIGHT, RADIUS, DECAY, COVERAGE = 0.045, 1e-9, 2e-9, 0.7
DISTANCE = 100e-9                                       # between layers that lie across the current
SIZE = 4 * np.pi * COVERAGE / 3 * DISTANCE              # grain size that gives the discs the same area across the current
LAYER = Decay(HEIGHT, 16 * DECAY)


def discs(energy, radius=RADIUS):
    """Inverse mean free path (1/m) for discs of this radius."""
    s = te.carrier_state(te.Material("sphere", SPHERE, 12.0), 300, 1e25)
    rate = te.BoundaryPotential(SIZE, HEIGHT, radius, DECAY, COVERAGE).rate(s)
    return np.interp(energy, s.energy, rate) / SPHERE.velocity(energy)


def layer(job):
    """Inverse mean free path for the layer: golden rule, and wave equation with the Boltzmann equation."""
    energy, path = job
    return boundary_rates(LAYER, energy, path=path, size=DISTANCE)[:2]


def figure(pool):
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13.5, 4.3))
    q = np.linspace(1e-3, 1.8, 400)
    for radius, color in ((1, BLUE), (4, AQUA), (20, ORANGE)):
        a.plot(q, (2 * j1(q * radius) / (q * radius)) ** 2, color=color, label=f"radius {radius} nm")
    most = 2 * float(SPHERE.wavevector(0.1)) * 1e-9
    a.axvline(most, color="#777777", lw=1, ls=":")
    a.annotate("largest for\n0.1 eV", (most, 0.97), xytext=(-4, 0), textcoords="offset points", ha="right", va="top",
               fontsize=8.5, color="#555555")
    a.set(xlabel="Momentum gained along the boundary (1/nm)", ylabel="$|M|^2$ relative to its value at 0", ylim=(0, 1.05),
          title="Matrix element of one disc")
    a.legend(fontsize=9, loc="center", bbox_to_anchor=(0.66, 0.3))

    radius, e = np.geomspace(0.5, 50, 61), np.array([0.02, 0.05, 0.1, 0.2])
    golden = np.array(list(pool.map(layer, [(x, 10e-9) for x in e])))[:, 0]
    ratio = np.array([discs(e, r * 1e-9) for r in radius]) / golden
    for y, x, color in zip(ratio.T, e, (INK, BLUE, AQUA, ORANGE)):
        b.semilogx(radius, y, color=color, label=f"{x:g} eV")
    b.axhline(1, color="#777777", lw=1, ls=":")
    b.axvline(1, color="#777777", lw=1, ls=":")
    b.set(xlabel="Radius of the discs (nm)", ylabel="Rate of discs / rate of a layer", ylim=(0, None),
          title="Golden rule, same area and potential")
    b.set_xticks([0.5, 1, 3, 10, 30], ["0.5", "1", "3", "10", "30"])
    b.minorticks_off()
    b.legend(fontsize=9)
    print("discs over layer, golden rule, at", e, "eV for 1 nm:", (discs(e) / golden).round(2))

    e = np.linspace(0.005, 0.4, 60)
    golden, exact = np.array(list(pool.map(layer, [(x, 10e-9) for x in e]))).T
    to_rate = SPHERE.velocity(e) * 1e-12
    for y, style, color, label in ((exact, "-", INK, "layer, wave and Boltzmann equation"),
                                   (golden, "--", ORANGE, "layer, golden rule"),
                                   (discs(e), "-", BLUE, "discs of 1 nm radius, golden rule")):
        c.semilogy(e, y * to_rate, color=color, ls=style, label=label)
    c.set(xlabel="Energy (eV)", ylabel="Scattering rate (1/ps)", title="45 meV, one boundary every 100 nm", ylim=(0.05, 200))
    c.legend(fontsize=9)
    at = np.array([0.02, 0.05, 0.1, 0.2, 0.3])
    print("against the exact rate of the layer at", at, "eV: discs", np.interp(at, e, discs(e) / exact).round(2),
          "golden rule", np.interp(at, e, golden / exact).round(2))
    fig.savefig(OUT / "grain_discs.png", dpi=130)


def coefficients(pool):
    """Conductivity and Seebeck coefficient of Si0.8Ge0.2 relative to the crystal, 300 K, one boundary every 100 nm."""
    crystal = te.TransportModel(te.silicon_germanium(0.2), [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities(),
                                                            te.AlloyDisorder()])
    e = np.linspace(0.01, 0.9, 64)
    for density in (3e25, 2e26):
        s = crystal.state(300, density)
        flux, path = (np.interp(e, s.energy, y) for y in (s.dos * s.velocity * s.window, s.velocity * crystal.lifetime(s)))
        golden, exact = np.array(list(pool.map(layer, zip(e, path)))).T
        bulk = flux * path
        for name, added in (("discs", discs(e)), ("layer, golden rule", golden), ("layer, exact", exact)):
            current = flux / (1 / path + added)
            energy = [x @ (e - s.fermi_level) / x.sum() for x in (current, bulk)]
            print(f"{density / 1e6:.0e} cm-3, {name}: conductivity {current.sum() / bulk.sum():.3f},",
                  f"Seebeck coefficient {energy[0] / energy[1]:.3f}")
    grains = crystal.with_(te.BoundaryPotential(12e-9, HEIGHT, RADIUS, DECAY, COVERAGE))
    r, bulk = grains.solve(300, 2e26), crystal.solve(300, 2e26)
    print(f"discs, grains of 12 nm as in the paper: conductivity {r.conductivity / bulk.conductivity:.2f},",
          f"Seebeck coefficient {r.seebeck / bulk.seebeck:.2f}")


if __name__ == "__main__":
    warnings.filterwarnings("ignore", message="this barrier is too high")
    with ProcessPoolExecutor() as workers:
        figure(workers)
        coefficients(workers)
