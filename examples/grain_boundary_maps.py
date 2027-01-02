"""Draw the figures of docs/grain_boundaries.md: inside the grains, and maps over spacing, doping, barrier and temperature.

Takes about two minutes on four cores. Run with names to draw only some of them: ``python grain_boundary_maps.py flow power_3d``.
"""
import dataclasses
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from validation_figures import AQUA, BLUE, INK, ORANGE, OUT

import ThermoElectric as te

CRYSTAL, WHERE, BARRIER = te.bulk_silicon_model(), (500, 3e26), te.GrainBarrier(0.15, 5e-9)
CHANGE = LinearSegmentedColormap.from_list("change", ["#a32020", "#e8736f", "#efefef", "#6ba8ec", "#174f96"])
DENSITY = "Electrons (cm$^{-3}$)"
SPACING = "Distance between barriers (nm)"
CASES = (("phonons", "exchange with phonons", BLUE, "-"), ("none", "no exchange", ORANGE, "--"),
         ("full", "full equilibration", AQUA, "-."))


def save(fig, name):
    fig.savefig(OUT / f"grain_{name}.png", dpi=130)
    plt.close(fig)


def coefficients(response, excess, temperature):
    """Conductivity (S/m) and Seebeck coefficient (V/K) of electrons from a matrix Lambda."""
    total = response.sum()
    return te.constants.Q * total, -(response @ excess).sum() / total / temperature


def smooth(values):
    """Mean over neighbouring energies, which evens out phonons that end between two points of the grid."""
    wide = np.concatenate([values[..., :1], values, values[..., -1:]], axis=-1)
    return wide[..., :-2] / 4 + wide[..., 1:-1] / 2 + wide[..., 2:] / 4


def per_energy(eq, flow):
    """Flow per eV."""
    return smooth(flow) / smooth(eq.weight)


def relative(job):
    """Conductivity and Seebeck coefficient over those of the crystal, for each spacing (nm) and each case of exchange."""
    spacing, barrier, temperature, density, cases = job
    bulk = CRYSTAL.solve(temperature, density)
    eq = te.PolycrystalModel(CRYSTAL, 1e-7, barrier).equation(temperature, density)
    out = [[coefficients(dataclasses.replace(eq, size=x * 1e-9).response(c), eq.excess, temperature) for c in cases]
           for x in spacing]
    return np.array(out) / [float(bulk.conductivity), float(bulk.seebeck)], float(bulk.power_factor) * 1e3


def grid(jobs):
    """``relative`` for many jobs: array (job, spacing, case, [sigma, S]) and the power factors of the crystals in mW/(m K^2)."""
    with ProcessPoolExecutor() as pool:
        values, bulk = zip(*pool.map(relative, jobs))
    return np.array(values), np.array(bulk)


def heatmap(fig, ax, x, y, z, label, levels, change=True, limits=None):
    """Colour map with labelled contour lines. Maps of a change are neutral at 1 and equally strong on both sides."""
    low, high = limits or (z.min(), z.max())
    reach = max(1 - low, high - 1)
    norm = plt.Normalize(1 - reach, 1 + reach) if change else plt.Normalize(low, low + 1.25 * (high - low))
    image = ax.pcolormesh(x, y, z, cmap=CHANGE if change else "Blues", norm=norm, shading="gouraud", rasterized=True)
    lines = ax.contour(x, y, z, levels=levels, colors=INK, linewidths=0.8)
    ax.clabel(lines, fontsize=8, fmt="%g")
    ax.grid(False)
    bar = fig.colorbar(image, ax=ax, label=label)
    bar.ax.set_ylim(low, high)
    bar.outline.set_visible(False)


def densities(axis):
    axis.set_ticks([3e19, 1e20, 3e20], ["3×10$^{19}$", "10$^{20}$", "3×10$^{20}$"])
    axis.set_ticks([], minor=True)


def nanometres(axis, ticks=(20, 50, 100, 300, 1000)):
    axis.set_ticks(ticks, [str(t) for t in ticks])
    axis.set_ticks([], minor=True)


def parts():
    """The three ingredients: what a barrier lets through, what grain and boundary conduct, and where phonons move electrons."""
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    e, height = np.linspace(0.002, 0.5, 150), np.linspace(0, 0.4, 61)
    passed = np.array([te.GrainBarrier(h, 5e-9).transmission(CRYSTAL.material.band, e) for h in height])
    heatmap(fig, axes[0], e, height, passed, "Share of electrons that pass", [0.01, 0.1, 0.5, 0.9], change=False, limits=(0, 1))
    axes[0].plot([0, 0.4], [0, 0.4], color=INK, ls=":", lw=1.2)
    axes[0].set(xlabel="Energy of the electron (eV)", ylabel="Height of the barrier (eV)", title="Barriers of 5 nm in silicon")
    eq = te.PolycrystalModel(CRYSTAL, 1e-7, BARRIER).equation(*WHERE)
    unit = te.constants.Q / 100                                                      # to S/cm per eV
    axes[1].plot(eq.energy[1:], per_energy(eq, eq.grain)[1:] * unit, color=INK, label="grain, $G$")
    for size, color in ((1000, AQUA), (100, BLUE), (20, ORANGE)):
        crossing = per_energy(eq, eq.boundary)[1:] * size * 1e-9 * unit
        axes[1].plot(eq.energy[1:], crossing, color=color, label=f"boundaries, $KL$, $L$ = {size} nm")
    axes[1].axvline(eq.energy[0] - eq.excess[0], color="#777777", lw=1, ls=":")
    axes[1].annotate("Fermi level", (eq.energy[0] - eq.excess[0], 14), rotation=90, fontsize=8.5, color="#555555", ha="right")
    axes[1].set(xlabel="Energy (eV)", ylabel="Conductivity per energy (S/cm per eV)", xlim=(0, 0.5), yscale="log",
                ylim=(10, 1e8), title="Grain and boundaries, 0.15 eV")
    axes[1].legend(fontsize=8.5, loc="upper right")
    e = np.linspace(0, 0.4, 161)
    near = np.exp(-((eq.energy[:, None] - e) / 4e-3) ** 2 / 2)                       # the lines are drawn 4 meV wide
    moved = near.T @ (np.diag(np.diag(eq.exchange)) - eq.exchange) @ near
    image = axes[2].pcolormesh(e, e, moved / moved.max(), cmap="Blues", norm=PowerNorm(0.5, 0, 1), shading="gouraud",
                               rasterized=True)
    axes[2].set(xlabel="Energy before (eV)", ylabel="Energy after (eV)", aspect="equal",
                title="Electrons moved by phonons, $-M(E, E')$")
    axes[2].annotate("absorb 62 meV", (0.1, 0.162), xytext=(0.015, 0.25), fontsize=8.5,
                     arrowprops={"arrowstyle": "-", "color": INK, "lw": 0.8})
    axes[2].annotate("emit 62 meV", (0.222, 0.16), xytext=(30, -24), textcoords="offset points", fontsize=8.5,
                     arrowprops={"arrowstyle": "-", "color": INK, "lw": 0.8})
    axes[2].grid(False)
    fig.colorbar(image, ax=axes[2], label="Relative strength").outline.set_visible(False)
    save(fig, "parts")


def two_grains(eq, force=1.0, points=121):
    """Position (nm) through two grains, flow per eV, and chi (nm), which jumps at each boundary."""
    x = np.linspace(-0.5, 0.5, points) * eq.size
    chi, flow = eq.profile(x, force)
    return np.concatenate([x, x + eq.size]) * 1e9, np.tile(per_energy(eq, flow), (2, 1)), np.tile(chi, (2, 1)) * 1e9


def flow():
    """Where the current flows: over energy and position, with and without exchange, and the mean energy along the way."""
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    eqs = [te.PolycrystalModel(CRYSTAL, 1e-7, BARRIER, energy_exchange=x).equation(*WHERE) for x in (True, False)]
    top = per_energy(eqs[0], eqs[0].grain).max()
    for ax, eq, title in zip(axes, eqs, ("Electrons exchange energy", "Electrons keep their energy")):
        x, current, _ = two_grains(eq)
        image = ax.pcolormesh(x, eq.energy, current.T / top, cmap="Blues", vmin=0, vmax=1, shading="gouraud", rasterized=True)
        ax.vlines([-50, 50, 150], 0, 0.15, color=ORANGE, lw=3)
        ax.set(xlabel="Position (nm)", ylabel="Energy (eV)", ylim=(0, 0.45), title=title)
        ax.grid(False)
    fig.colorbar(image, ax=axes[:2], label="Current per energy\n(largest value in the crystal = 1)").outline.set_visible(False)
    for size, color in ((20, ORANGE), (100, BLUE), (300, AQUA)):
        eq = dataclasses.replace(eqs[0], size=size * 1e-9)
        x = np.linspace(-0.5, 0.5, 201)
        current = eq.profile(x * eq.size)[1]
        axes[2].plot(x, 1e3 * current @ eq.excess / current.sum(axis=1), color=color, label=f"{size} nm apart")
        frozen = eq.response("none").sum(axis=0)
        print(f"{size} nm: mean energy of the current without exchange {1e3 * frozen @ eq.excess / frozen.sum():.0f} meV, "
              f"with exchange (at the barrier, mid-grain) {1e3 * (current @ eq.excess / current.sum(axis=1))[[0, 100]].round(4)}")
    bulk = 1e3 * eqs[0].grain @ eqs[0].excess / eqs[0].grain.sum()
    axes[2].axhline(bulk, color=INK, ls=":", lw=1.2, label="crystal without barriers")
    axes[2].set(xlabel="Position / distance between barriers", ylim=(0, None),
                ylabel="Mean energy of the current above $E_F$ (meV)", title="Energy carried along the way")
    axes[2].legend(fontsize=9)
    save(fig, "flow")


def flow_3d():
    """Surfaces of the current and of the departure from equilibrium over energy and position."""
    eq = te.PolycrystalModel(CRYSTAL, 1e-7, BARRIER).equation(*WHERE)
    x = np.linspace(-0.5, 0.5, 61) * eq.size
    e = np.linspace(0.005, 0.4, 80)
    fig = plt.figure(figsize=(12.5, 5.2))
    chi, current = eq.profile(x)
    top = per_energy(eq, eq.grain).max()
    on_grid = lambda z: np.array([np.interp(e, eq.energy, row) for row in z])
    surfaces = ((on_grid(per_energy(eq, current)) / top, "Current per energy (crystal: up to 1)", "Current"),
                (on_grid(smooth(chi)) * 1e9, "Departure from equilibrium, $\\chi(E,x)$", "$\\chi$ (nm)"))
    for i, (z, title, label) in enumerate(surfaces):
        ax = fig.add_subplot(1, 2, i + 1, projection="3d")
        limit = np.abs(z).max()
        look = {"cmap": "Blues", "vmin": 0, "vmax": limit} if i == 0 else {"cmap": CHANGE, "vmin": -limit, "vmax": limit}
        ax.plot_surface(x[:, None] * 1e9, e[None], z, rstride=1, cstride=1, lw=0, antialiased=False, **look)
        ax.set(xlabel="Position in the grain (nm)", ylabel="Energy (eV)")
        ax.set_title(title, y=0.98)
        ax.set_zlabel(label)
        ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
        ax.view_init(28, -58 if i == 0 else -128)
        ax.set_box_aspect(None, zoom=0.88)
    save(fig, "flow_3d")


def spacing():
    """Coefficients against the distance between barriers, with the two exact bounds."""
    size = np.geomspace(10, 3000, 46)
    (values,), _ = grid([(size, BARRIER, *WHERE, [c[0] for c in CASES])])
    path = te.PolycrystalModel(CRYSTAL, 1e-7, BARRIER).energy_relaxation_length(*WHERE) * 1e9
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    for i, (_, label, color, style) in enumerate(CASES):
        sigma, seebeck = values[:, i].T
        for ax, y in zip(axes, (sigma, seebeck, sigma * seebeck ** 2)):
            ax.semilogx(size, y, color=color, ls=style, label=label)
        at = [20, 100, 1000]
        print(label, f"at {at} nm: sigma", np.interp(at, size, sigma).round(2), "S", np.interp(at, size, seebeck).round(2))
    print(f"energy relaxation length {path:.1f} nm")
    for ax, title in zip(axes, ("Conductivity", "Seebeck coefficient", "Power factor")):
        ax.axvline(path, color="#777777", lw=1, ls=":")
        ax.set(xlabel=SPACING, ylabel="Relative to a crystal", title=title, ylim=(0, None))
        nanometres(ax.xaxis, (10, 30, 100, 300, 1000, 3000))
    axes[0].annotate("relaxation\nlength", (path, 0.9), xytext=(4, 0), textcoords="offset points", fontsize=8.5,
                     color="#555555")
    axes[1].legend(fontsize=9, loc="lower right")
    save(fig, "spacing")


def doping_grid(height=0.15, points=29):
    size, density = np.geomspace(15, 1000, points), np.geomspace(3e25, 5e26, points)
    values, bulk = grid([(size, te.GrainBarrier(height, 5e-9), 500, n, ("phonons", "none")) for n in density])
    return size, density / 1e6, values, bulk


def doping():
    """Maps over spacing and doping: power factor without and with exchange, and the conductivity that exchange brings back."""
    size, density, values, bulk = doping_grid()
    power = values[..., 0] * values[..., 1] ** 2
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.4))
    limits = (0, power.max())
    for ax, i, title in ((axes[0, 0], 1, "Power factor, no exchange"), (axes[0, 1], 0, "Power factor, exchange with phonons")):
        heatmap(fig, ax, size, density, power[..., i], "Relative to a crystal of the same doping",
                [0.4, 0.6, 0.8, 1, 1.2, 1.5, 1.7], limits=limits)
        ax.set_title(title)
    gain = 100 * (values[:, :, 0, 0] / values[:, :, 1, 0] - 1)
    heatmap(fig, axes[1, 0], size, density, gain, "Rise in conductivity (%)", [5, 10, 20, 30, 40, 50], change=False,
            limits=(0, gain.max()))
    axes[1, 0].set_title("Conductivity that exchange brings back")
    for ax in (axes[0, 0], axes[0, 1], axes[1, 0]):
        ax.set(xscale="log", yscale="log", xlabel=SPACING, ylabel=DENSITY)
        nanometres(ax.xaxis)
        densities(ax.yaxis)
    ax = axes[1, 1]
    for i, label, color, style in ((0, "exchange with phonons", BLUE, "-"), (1, "no exchange", ORANGE, "--")):
        ax.semilogx(density, power[..., i].max(axis=1) * bulk, color=color, ls=style, label=label)
    ax.semilogx(density, bulk, color=INK, ls=":", label="crystal without barriers")
    ax.set(xlabel=DENSITY, ylabel="Power factor (mW m$^{-1}$ K$^{-2}$)", ylim=(0, None), title="At the best distance")
    ax.legend(fontsize=9, loc="lower left")
    densities(ax.xaxis)
    print(f"largest rise in conductivity {gain.max():.0f} %")
    fine = np.geomspace(15, 300, 100)
    exact, _ = grid([(fine, BARRIER, 500, n, ("phonons", "none")) for n in (3e26, 4e26, 5e26)])
    for n, row in zip((3, 4, 5), exact[..., 0] * exact[..., 1] ** 2):
        print(f"{n}e20, largest power factor below 300 nm with and without exchange", row.max(axis=0).round(3), "at",
              fine[row.argmax(axis=0)].round(), "nm")
    save(fig, "doping")


def power_3d():
    """The power factor as a surface over spacing and doping, in absolute units."""
    size, density, values, bulk = doping_grid()
    power = values[..., 0] * values[..., 1] ** 2 * bulk[:, None, None]
    fig = plt.figure(figsize=(12.5, 5.4))
    x, y = np.meshgrid(np.log10(size), np.log10(density))
    for i, (case, title) in enumerate(((1, "No exchange"), (0, "Exchange with phonons"))):
        ax = fig.add_subplot(1, 2, i + 1, projection="3d")
        image = ax.plot_surface(x, y, power[..., case], cmap="Blues", vmin=0, vmax=power.max(), rstride=1, cstride=1, lw=0,
                                antialiased=False)
        ax.plot(np.full(density.size, x.max()), y[:, 0], bulk, color=ORANGE, lw=2.5, zorder=10, label="crystal without barriers")
        ax.set_xticks(np.log10([20, 100, 1000]), ["20", "100", "1000"])
        ax.set_yticks(np.log10([3e19, 1e20, 3e20]), ["3×10$^{19}$", "10$^{20}$", "3×10$^{20}$"])
        ax.set(xlabel=SPACING, ylabel=DENSITY, zlim=(0, 5.6))
        ax.set_title(title, y=0.98)
        ax.xaxis.labelpad = ax.yaxis.labelpad = 12
        ax.set_zlabel("mW m$^{-1}$ K$^{-2}$")
        ax.view_init(26, -128)
        ax.set_box_aspect(None, zoom=0.88)
    ax.legend(fontsize=9, loc="upper right")
    fig.colorbar(image, ax=fig.axes, shrink=0.6, label="Power factor (mW m$^{-1}$ K$^{-2}$)").outline.set_visible(False)
    print(f"largest power factor: crystal {bulk.max():.2f}, exchange and no exchange", power.max(axis=(0, 1)).round(2))
    save(fig, "power_3d")


def barriers():
    """Maps over spacing and height of the barrier at one doping."""
    size, height = np.geomspace(15, 1000, 29), np.linspace(0.005, 0.3, 31)
    values, _ = grid([(size, te.GrainBarrier(h, 5e-9), *WHERE, ("phonons",)) for h in height])
    sigma, seebeck = np.moveaxis(values[:, :, 0], -1, 0)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1))
    for ax, z, title, levels, change in (
            (axes[0], sigma, "Conductivity", [0.05, 0.2, 0.4, 0.6, 0.8, 0.95], False),
            (axes[1], seebeck, "Seebeck coefficient", [1.05, 1.2, 1.5, 2, 3], False),
            (axes[2], sigma * seebeck ** 2, "Power factor", [0.2, 0.4, 0.6, 0.8, 0.9, 1, 1.04], True)):
        heatmap(fig, ax, size, height, z, "Relative to a crystal", levels, change)
        ax.set(xscale="log", xlabel=SPACING, ylabel="Height of the barrier (eV)", title=title)
        nanometres(ax.xaxis)
    print(f"best power factor at 3e20: {(sigma * seebeck ** 2).max():.2f}")
    save(fig, "barriers")


def relaxation(job):
    temperature, density = job
    return te.PolycrystalModel(CRYSTAL, 1e-7, BARRIER).energy_relaxation_length(temperature, density) * 1e9


def temperature():
    """Relaxation length over temperature and doping, and the power factor over spacing and temperature, or width."""
    t, density, size = np.linspace(200, 1200, 21), np.geomspace(1e24, 1e27, 25), np.geomspace(15, 1000, 29)
    with ProcessPoolExecutor() as pool:
        path = np.array(list(pool.map(relaxation, [(x, n) for n in density for x in t]))).reshape(density.size, t.size)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1))
    heatmap(fig, axes[0], t, density / 1e6, path, "Relaxation length (nm)", np.arange(8, 40, 2), change=False)
    axes[0].set(yscale="log", xlabel="Temperature (K)", ylabel=DENSITY, title="Energy relaxation length")
    print(f"relaxation length between {path.min():.1f} and {path.max():.1f} nm")
    warm, width = np.linspace(300, 1200, 19), np.linspace(1, 10, 19)
    for ax, jobs, y, label, title in (
            (axes[1], [(size, BARRIER, x, WHERE[1], ("phonons",)) for x in warm], warm, "Temperature (K)",
             "Power factor, 0.15 eV, 5 nm"),
            (axes[2], [(size, te.GrainBarrier(0.15, w * 1e-9), *WHERE, ("phonons",)) for w in width], width,
             "Width of the barrier (nm)", "Power factor, 0.15 eV, 500 K")):
        z = grid(jobs)[0][:, :, 0]
        heatmap(fig, ax, size, y, z[..., 0] * z[..., 1] ** 2, "Relative to a crystal", [0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1])
        ax.set(xscale="log", xlabel=SPACING, ylabel=label, title=title)
        nanometres(ax.xaxis)
    save(fig, "temperature")


def assumption(job):
    """One row of the table: 100 nm and 3e20 cm-3 against that crystal, and the best case over spacing and doping."""
    height, width, kelvin, impurities, collide, directions = job
    crystal, barrier = te.bulk_silicon_model(empirical_factor=impurities), te.GrainBarrier(height * 1e-3, width * 1e-9)
    size, density = np.geomspace(15, 1000, 12), np.array([0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4, 5]) * 1e26
    bulk, best, here = crystal.solve(kelvin, density), [], None
    for i, n in enumerate(density):
        eq = te.PolycrystalModel(crystal, 1e-7, barrier, barrier_collisions=collide, directions=directions).equation(kelvin, n)
        values = np.array([[coefficients(dataclasses.replace(eq, size=x * 1e-9).response(c), eq.excess, kelvin)
                            for c in ("phonons", "none")] for x in (100, *size)])
        power = values[..., 0] * values[..., 1] ** 2
        best.append(power[1:].max(axis=0))
        if np.isclose(n, WHERE[1]):
            here = values[0, :, 0] / bulk.conductivity[i], values[0, :, 1] / bulk.seebeck[i], power[0] / bulk.power_factor[i]
    best = np.max(best, axis=0) / bulk.power_factor.max()
    return " | ".join(f"{a:.2f} ({b:.2f})" for a, b in (*here, best))


def assumptions():
    """Print how the results depend on the choices made. Values without exchange are in brackets."""
    names = "height (meV)", "width (nm)", "temperature (K)", "impurity rate", "collisions in the barrier", "directions"
    jobs = [(150, 5, 500, 1, True, "all"), (100, 5, 500, 1, True, "all"), (200, 5, 500, 1, True, "all"),
            (150, 3, 500, 1, True, "all"), (150, 8, 500, 1, True, "all"), (150, 5, 300, 1, True, "all"),
            (150, 5, 800, 1, True, "all"), (150, 5, 500, 2, True, "all"), (150, 5, 500, 1, False, "all"),
            (150, 5, 500, 1, True, "random")]
    print(" | ".join(names), "| sigma | S | power factor | best case against the best crystal")
    with ProcessPoolExecutor() as pool:
        for job, row in zip(jobs, pool.map(assumption, jobs)):
            print(*job, row, sep=" | ")


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    figures = (parts, flow, flow_3d, spacing, doping, power_3d, barriers, temperature, assumptions)
    for draw in figures:
        if len(sys.argv) == 1 or draw.__name__ in sys.argv[1:]:
            draw()
