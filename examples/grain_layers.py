"""Barriers that follow from Poisson's equation: thin layers without dopants between doped silicon grains.

Draws three figures of docs/grain_boundaries.md and prints its tables. Run with names to do only some of it:
``python grain_layers.py bands spacing``. Everything takes about seven minutes on four cores, nearly all of it for ``survey``.
"""
import dataclasses
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
from grain_boundary_maps import CASES, CRYSTAL, DENSITY, SPACING, coefficients, densities, nanometres, save
from validation_figures import AQUA, BLUE, INK, ORANGE

import ThermoElectric as te

SILICON, PHONONS = te.silicon(), (te.AcousticPhonons(), te.IntervalleyPhonons())
AMORPHOUS = 0.15            # eV, offset of hydrogenated amorphous silicon, Kleider et al., Appl. Phys. Lett. 92, 162101 (2008)
LAYERS = [(3, 0.0), (5, 0.0), (8, 0.0), (2, AMORPHOUS), (3, AMORPHOUS), (5, AMORPHOUS)]           # thickness (nm), offset (eV)


def layer(thickness, offset=0.0):
    """Silicon without dopants, ``thickness`` in nm. Electrons in it collide with phonons only."""
    return te.GrainLayer(thickness * 1e-9, offset, scattering=PHONONS)


def relative(job):
    """Conductivity and Seebeck coefficient over those of the crystal (spacing in nm, case), and the crystal's power factor."""
    spacing, boundary, temperature, density, cases, impurities = job
    crystal = te.bulk_silicon_model(empirical_factor=impurities)
    bulk = crystal.solve(temperature, density)
    eq = te.PolycrystalModel(crystal, 1e-7, boundary).equation(temperature, density)
    out = [[coefficients(dataclasses.replace(eq, size=x * 1e-9).response(c), eq.excess, temperature) for c in cases]
           for x in spacing]
    return np.array(out) / [float(bulk.conductivity), float(bulk.seebeck)], float(bulk.power_factor) * 1e3


def power(values):
    return values[..., 0] * values[..., 1] ** 2


def bands():
    """The band edge across a layer, and the height of the barrier over thickness and doping."""
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    z = np.linspace(-5e-9, 5e-9, 801)
    solve = lambda d, offset, n, t=500, **k: te.align_layer(d * 1e-9, offset, SILICON, SILICON, t, n, **k)
    lines = ((0.0, 1e26, BLUE, ":", "10$^{20}$ cm$^{-3}$"), (0.0, 3e26, BLUE, "-", "3×10$^{20}$ cm$^{-3}$"),
             (AMORPHOUS, 3e26, ORANGE, "--", "3×10$^{20}$ cm$^{-3}$, offset 0.15 eV"))
    thickness = np.linspace(0.5, 8, 31)
    axes[0].axvspan(-2.5, 2.5, color="#efeeea", lw=0)
    for offset, n, color, style, label in lines:
        axes[0].plot(z * 1e9, solve(5, offset, n).at(z), color=color, ls=style, label=label)
        axes[1].plot(thickness, [solve(d, offset, n).height for d in thickness], color=color, ls=style)
    axes[0].set(xlabel="Position (nm)", ylabel="Band edge (eV)", ylim=(0, 0.3), title="Undoped layer of 5 nm")
    axes[0].legend(fontsize=8.5, loc="upper center")
    axes[1].set(xlabel="Thickness of the layer (nm)", ylabel="Height of the barrier (eV)", xlim=(0, 8.2), ylim=(0, 0.3),
                title="Thicker layers, higher barriers")
    density = np.geomspace(1e25, 5e26, 25)
    axes[2].semilogx(density / 1e6, [solve(5, 0.0, n).height for n in density], color=BLUE, label="undoped layer of 5 nm")
    trapped = [solve(0, 0.0, n, interface_carriers=1e17).height for n in density]
    axes[2].semilogx(density / 1e6, trapped, color=AQUA, ls="-.", label="10$^{13}$ cm$^{-2}$ trapped electrons")
    axes[2].semilogx(density / 1e6, [te.trap_barrier(1e17, n, 11.7) for n in density], color=INK, ls=":", lw=1.3,
                     label="the same, full depletion")
    axes[2].set(xlabel=DENSITY, ylabel="Height of the barrier (eV)", ylim=(0, 0.3), title="Layer against trapped charge")
    axes[2].set_xticks([1e19, 1e20, 5e20], ["10$^{19}$", "10$^{20}$", "5×10$^{20}$"])
    axes[2].legend(fontsize=8.5, loc="upper center")
    print("thickness (nm), offset (eV) | height (meV) at 1, 3, 5e20 and 500 K, at 3e20 and 300, 800 K | width (nm), 3e20, 500 K")
    for d, offset in LAYERS:
        found = [solve(d, offset, n, t) for n, t in ((1e26, 500), (3e26, 500), (5e26, 500), (3e26, 300), (3e26, 800))]
        print(d, offset, "|", *(f"{1e3 * b.height:.0f}" for b in found), "|", f"{found[1].width * 1e9:.1f}")
    for n in (1e25, 7e25, 3e26):
        print(f"1e13 trapped electrons, {n / 1e6:.0e} cm-3: {solve(0, 0.0, n, interface_carriers=1e17).height:.3f} eV, "
              f"full depletion {te.trap_barrier(1e17, n, 11.7):.3f} eV")
    save(fig, "layer_bands")


def spacing():
    """Coefficients of silicon with 5 nm layers against their distance, and the best power factor against doping."""
    size = np.sort(np.r_[20, 100, np.geomspace(15, 1000, 40)])
    density = np.array([0.3, 0.4, 0.5, 0.7, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5]) * 1e26
    names = [c[0] for c in CASES]
    jobs = [(size, layer(5), 500, 3e26, names, 1)]
    jobs += [(size, layer(5, offset), 500, n, names[:2], 1) for offset in (0.0, AMORPHOUS) for n in density]
    jobs += [((100,), layer(5), 500, 3e26, names[:2], 2), ((100,), te.GrainLayer(5e-9), 500, 3e26, names[:2], 1)]
    with ProcessPoolExecutor() as pool:
        found = list(pool.map(relative, jobs))
    values = found[0][0]
    fig, axes = plt.subplots(1, 4, figsize=(15.5, 3.9))
    for i, (_, label, color, style) in enumerate(CASES):
        sigma, seebeck = values[:, i].T
        for ax, y, title in zip(axes, (sigma * seebeck ** 2, sigma), ("Power factor", "Conductivity")):
            ax.semilogx(size, y, color=color, ls=style, label=label)
            ax.set(xlabel=SPACING, ylabel="Relative to a crystal", title=title + ", 3×10$^{20}$ cm$^{-3}$")
            nanometres(ax.xaxis)
        at = [20, 100, 1000]
        print(label, f"at {at} nm: sigma", np.interp(at, size, sigma).round(2), "S", np.interp(at, size, seebeck).round(2),
              f"power factor between {power(values[:, i]).min():.2f} and {power(values[:, i]).max():.2f}")
    axes[0].set_ylim(0, None)
    axes[1].set_ylim(0, 1)
    axes[1].legend(fontsize=8.5, loc="lower right")
    for ax, offset, start in ((axes[2], 0.0, 1), (axes[3], AMORPHOUS, 1 + density.size)):
        rows = found[start:start + density.size]
        bulk, best = np.array([r[1] for r in rows]), np.array([power(r[0]).max(axis=0) for r in rows])
        for i, (_, label, color, style) in enumerate(CASES[:2]):
            ax.semilogx(density / 1e6, best[:, i] * bulk, color=color, ls=style, label=label)
        ax.semilogx(density / 1e6, bulk, color=INK, ls=":", label="no barriers")
        ax.set(xlabel=DENSITY, ylabel="Power factor (mW m$^{-1}$ K$^{-2}$)", ylim=(0, 6.5),
               title="Best distance, " + (f"offset {offset} eV" if offset else "no offset"))
        densities(ax.xaxis)
        for n in (3e26, 4e26, 5e26):
            at = int(np.argmin(abs(density - n)))
            print(f"offset {offset}, {n / 1e6:.0e}: best with and without exchange", best[at].round(2), "at",
                  size[power(rows[at][0]).argmax(axis=0)].round(), "nm")
    axes[2].legend(fontsize=8.5, loc="lower left")
    for name, (row, _) in zip(("twice the impurity rate", "dopants in the layer scatter too"), found[-2:]):
        print(name + ", 100 nm: sigma and S with and without exchange", row[0].round(2).tolist(),
              "power factor", power(row[0]).round(2))
    save(fig, "layer_power")


def best_case(job):
    (thickness, offset), (temperature, impurities) = job
    size, density = np.geomspace(15, 1000, 25), np.array([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1, 1.5, 2, 2.5, 3, 4, 5]) * 1e26
    rows = [relative((size, layer(thickness, offset), temperature, n, ("phonons", "none"), impurities)) for n in density]
    bulk = np.array([r[1] for r in rows])
    return np.array([power(r[0]).max(axis=0) * r[1] for r in rows]).max(axis=0) / bulk.max()


def survey():
    """Does any layer beat the best crystal? Six layers at three temperatures, and with twice the impurity rate."""
    jobs = [(x, y) for y in ((500, 1), (300, 1), (800, 1), (500, 2)) for x in LAYERS]
    with ProcessPoolExecutor() as pool:
        best = np.array(list(pool.map(best_case, jobs)))
    print("thickness (nm), offset (eV), temperature (K), impurity rate | best power factor over that of the best crystal")
    for (x, y), row in zip(jobs, best):
        print(*x, *y, "|", f"{row[0]:.3f} (no exchange: {row[1]:.3f})")
    print(f"above 1: {(best[:, 0] > 1).sum()} of {len(jobs)} with exchange, {(best[:, 1] > 1).sum()} without")


def lifetime():
    """The boundaries as a scattering rate at each energy, and the mobility, for undoped layers of 5 nm every 100 nm."""
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.1), constrained_layout=True)
    styles = ({"color": INK, "ls": ":"}, {"color": BLUE}, {"color": ORANGE, "ls": "--"})
    exchange, none = (te.PolycrystalModel(CRYSTAL, 100e-9, layer(5), x) for x in (True, False))
    energy, crystal, with_phonons = exchange.lifetimes(500, 3e26)
    without = none.lifetimes(500, 3e26)[2]
    labels = "collisions in the crystal", "boundaries, exchange with phonons", "boundaries, no exchange"
    for y, label, style in zip((crystal, with_phonons, without), labels, styles):
        a.semilogy(energy * 1e3, y * 1e15, label=label, **style)
        print(f"{label} at 50, 150, 200, 300 meV:", np.interp([0.05, 0.15, 0.2, 0.3], energy, y * 1e15).round(2), "fs")
    top = layer(5).bands(CRYSTAL.state(500, 3e26)).height * 1e3
    a.axvline(top, ymin=0.24, color="#888888", ls=":", lw=1.2)
    a.text(top + 5, 140, "top of the barrier", va="center", fontsize=9)
    a.set(xlabel="Energy (meV)", ylabel="Lifetime (fs)", xlim=(0, 400), ylim=(0.1, 200), title="Lifetime at 500 K")
    a.legend(fontsize=9, loc="lower right")
    kelvin = np.linspace(300, 800, 11)
    for model, label, style in zip((CRYSTAL, exchange, none), ("crystal", "exchange with phonons", "no exchange"), styles):
        mobility = model.solve(kelvin, 3e26).mobility * 1e4
        b.plot(kelvin, mobility, label=label, **style)
        print(f"mobility, {label}, at 300, 500, 800 K:", mobility[[0, 4, -1]].round(1))
    b.set(xlabel="Temperature (K)", ylabel="Mobility (cm$^2$ V$^{-1}$ s$^{-1}$)", ylim=(0, None), title="Mobility")
    b.legend(fontsize=9)
    save(fig, "layer_lifetime")
    # the heat that electrons conduct needs another lifetime
    state, r, bulk = CRYSTAL.state(500, 3e26), exchange.solve(500, 3e26), CRYSTAL.solve(500, 3e26)
    flux = np.interp(energy, state.energy, state.dos * state.velocity ** 2 / 3 * state.window)
    heat = te.coefficients(energy, flux / (1 / crystal + 1 / with_phonons), state.fermi_level, 500)[2]
    print("heat conducted by electrons over that of the crystal: equation, lifetime",
          np.round([r.thermal_conductivity / bulk.thermal_conductivity, heat / bulk.thermal_conductivity], 2))


def hot_electrons():
    """The other extreme for collisions between electrons: so fast that each place has one Fermi level and one temperature.

    Then chi = a(x) + b(x) (E - E_F), a two-temperature model. Collisions between electrons are left out of the package.
    """
    eq = te.PolycrystalModel(CRYSTAL, 1e-7, layer(5)).equation(500, 3e26)
    shapes = np.stack([np.ones(eq.energy.size), eq.excess / eq.excess.std()], axis=1)
    g, k = (shapes.T @ (x[:, None] * shapes) for x in (eq.grain, eq.boundary))
    values, turn = np.linalg.eigh(g)
    root = (turn / np.sqrt(values)) @ turn.T
    decay, modes = np.linalg.eigh(root @ shapes.T @ eq.exchange @ shapes @ root)
    decay = np.sqrt(np.clip(decay, 0, None))
    worst = np.zeros(2)
    for size in np.geomspace(15e-9, 1e-6, 30):
        x = decay * size / 2
        stiff = np.where(x > 1e-6, x / np.tanh(np.maximum(x, 1e-6)), 1.0) * 2 / size
        end = root @ np.linalg.inv((modes * stiff) @ modes.T + 2 * root @ k @ root) @ root
        side = eq.grain[:, None] * shapes
        fast = np.array(coefficients(np.diag(eq.grain) - 2 / size * side @ end @ side.T, eq.excess, 500))
        ours = np.array(coefficients(dataclasses.replace(eq, size=size).response(), eq.excess, 500))
        worst = np.maximum(worst, np.abs(fast / ours - 1))
    print("infinitely fast collisions between electrons, 15 nm to 1 um: conductivity and Seebeck coefficient change by up to",
          (100 * worst).round(1), "%")


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    for task in (bands, spacing, lifetime, hot_electrons, survey):
        if len(sys.argv) == 1 or task.__name__ in sys.argv[1:]:
            task()
