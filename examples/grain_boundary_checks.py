"""Test the equation for grains and barriers against calculations that do not use it. Draws docs/images/grain_checks.png.

1. The quantum simulation of R. Kim and M. S. Lundstrom, J. Appl. Phys. 111, 024508 (2012): a wire of 300 nm with barriers of 5 nm
   and phonons of 20 meV. Nothing is fitted.
2. The Boltzmann equation resolved in position, direction and energy, in which only the exchange of energy is switched.
"""
from concurrent.futures import ProcessPoolExecutor
from functools import cache

import matplotlib.pyplot as plt
import numpy as np
from validation_figures import AQUA, BLUE, INK, ORANGE, OUT

import ThermoElectric as te
from ThermoElectric.tests.test_polycrystal import Passes, angles_and_energies, one_phonon_model, smooth_step

# ---------------------------------------------------------------- 1. the wire of Kim and Lundstrom
HBAR, KT = 6.582120e-16, 0.0258520                                                    # eV s, eV
MASS = 0.25 * te.constants.M_E / te.constants.Q                                       # eV s^2/m^2
PHONON, COUPLING, SITE, WIDTH, LENGTH = 0.020, 0.005, 0.5e-9, 5e-9, 300e-9            # eV, eV^2, m, m, m
HOP, OCCUPIED, QUANTUM = HBAR ** 2 / (2 * MASS * SITE ** 2), 1 / np.expm1(PHONON / KT), 38.7405e-6          # eV, 1, S (e^2/h)
STEPS = 16                                                                            # energies per phonon energy
E = (np.arange(-4 * STEPS, 28 * STEPS) + 0.5) * PHONON / STEPS                        # eV from the band edge
SPACING = (300, 150, 100, 75, 60, 50, 37.5, 30, 25, 20)                               # nm
# (barrier top, band edge) above the Fermi level in eV: conductance in uS and power factor in 1e-15 W/K^2, at SPACING.
# Read from Figs. 3 and 5 of the paper to 1-2 %.
PAPER = {
    (0.02, -0.06): ((1.437, 1.322, 1.22, 1.139, 1.067, 0.999, 0.902, 0.812, 0.753, 0.681),
                    (10.7, 11.25, 11.69, 12.17, 12.59, 12.95, 13.58, 14.11, 14.48, 14.74)),
    (0.04, -0.06): ((1.30, 1.105, 0.961, 0.855, 0.768, 0.70, 0.598, 0.528, 0.475, 0.413),
                    (10.72, 11.32, 11.92, 12.45, 12.93, 13.42, 14.03, 14.45, 14.6, 14.52)),
    (0.06, -0.06): ((1.07, 0.812, 0.651, 0.549, 0.482, 0.425, 0.35, 0.30, 0.27, 0.235),
                    (10.27, 10.68, 11.2, 11.7, 12.17, 12.55, 13.0, 13.15, 13.08, 12.68)),
    (0.04, -0.03): ((0.925, 0.84, 0.77, 0.71, 0.66, 0.61, 0.545, 0.485, 0.445, 0.40),
                    (12.05, 12.15, 12.35, 12.5, 12.6, 12.8, 13.05, 13.25, 13.4, 13.45)),
    (0.04, -0.09): ((1.615, 1.29, 1.075, 0.925, 0.815, 0.73, 0.61, 0.53, 0.475, 0.41),
                    (9.7, 11.05, 12.25, 13.3, 14.15, 14.85, 15.65, 16.0, 15.95, 15.45)),
    (0.04, -0.12): ((1.855, 1.395, 1.125, 0.945, 0.825, 0.735, 0.61, 0.53, 0.47, 0.405),
                    (9.2, 11.4, 13.3, 14.85, 15.95, 16.7, 17.45, 17.45, 17.05, 16.2))}
# exchange of energy, levels broadened by phonons in the grains, collisions inside the barrier
CASES = {"equation": ("phonons", True, "sharp"), "no exchange": ("none", True, "sharp"),
         "full equilibration": ("full", True, "sharp"),
         "sharp levels in the grains": ("phonons", False, "sharp"), "broad levels in the barrier too": ("phonons", True, "broad"),
         "no exchange, broad levels in the barrier too": ("none", True, "broad"),
         "no collisions inside the barrier": ("phonons", True, None)}


def fermi(x):
    return 1 / (np.exp(x / KT) + 1)


def speed(e):
    return np.sqrt(2 * np.maximum(e, 1e-9) / MASS)


def moved(values, steps):
    """Values at an energy ``steps`` higher."""
    if steps > 0:
        return np.concatenate([values[steps:], np.full(steps, values[-1])])
    return np.concatenate([np.zeros(-steps), values[:steps]])


@cache
def wire(edge, broad):
    """States per site times 2 pi, scattering rate times hbar, and conductivity in e^2/h m, at each energy E above ``edge``."""
    x = E + edge

    def rate(states):
        return COUPLING * (moved(states, STEPS) * (OCCUPIED + fermi(x + PHONON))
                           + moved(states, -STEPS) * (OCCUPIED + 1 - fermi(x - PHONON)))

    states = np.where(E > 0, 2 * SITE / (HBAR * speed(E)), 0)
    if not broad:
        width = rate(states)
        return states, width, np.where(E > 0, 2 * speed(E) * HBAR / np.maximum(width, 1e-9), 0)
    width = np.full(E.size, 1e-3)
    for _ in range(400):                                                              # self-consistent Born approximation
        states = 2 * np.abs((1 / np.sqrt((E + 0.5j * width - 2 * HOP) ** 2 - 4 * HOP ** 2)).imag)
        new = np.maximum(rate(states), 1e-6)
        if np.abs(new - width).max() < 1e-10:
            break
        width = (width + new) / 2
    k = (np.arange(6000) + 0.5) * np.pi / SITE / 6000
    level, slope = 2 * HOP * (1 - np.cos(k * SITE)), 2 * HOP * SITE * np.sin(k * SITE)
    spread = [((w / ((e - level) ** 2 + w ** 2 / 4)) ** 2 * slope ** 2).mean() for e, w in zip(E, width)]
    return states, width, np.array(spread) / 2 / SITE


def boundary_resistance(top, e, barrier, collisions):
    """(1 - T)/T of a barrier from the wave equation, and collisions inside it. ``top`` counts from the band edge."""
    outside = np.sqrt(2 * MASS * np.maximum(e, 1e-6)) / HBAR
    inside = np.sqrt((2 * MASS * (np.maximum(e, 1e-6) - top)).astype(complex)) / HBAR
    out = 0.25 * np.abs((outside ** 2 - inside ** 2) / (outside * inside) * np.sin(inside * WIDTH)) ** 2
    if collisions == "broad":
        spread = np.interp(e - top, E, wire(barrier, True)[2], left=0)
        return np.where(e > top, out + WIDTH / np.maximum(spread, 1e-15), 1 / (1 / out + spread / WIDTH))
    if collisions:
        over = np.maximum(e - top, 1e-3)
        out += np.where(e > top, WIDTH * np.interp(over, E, wire(barrier, False)[1]) / HBAR / (2 * speed(over)), 0)
    return out


def solve_wire(spacing, barrier, edge, exchange="phonons", broad=True, collisions="sharp"):
    """Conductance (uS) and Seebeck coefficient (uV/K) of the wire between two ideal contacts, both at 300 K."""
    states, _, grain = wire(edge, broad)
    keep = np.ones(E.size, bool) if broad else E > 0
    e, states, x = E[keep], states[keep], (E + edge)[keep]
    window = fermi(x) * (1 - fermi(x)) / KT * PHONON / STEPS
    grain, contact, number = grain[keep] * window, 2 * window, round(LENGTH / spacing)
    resistance = boundary_resistance(barrier - edge, e, barrier, collisions)
    boundary = np.where(e > 0, window, 0) / np.maximum(resistance, 1e-9) + 1e-12 * window
    pieces = [(spacing - WIDTH) / 2] + [spacing - WIDTH] * (number - 1) + [(spacing - WIDTH) / 2]
    if exchange == "full":
        current = 1 / (2 / contact.sum() + sum(pieces) / grain.sum() + number / boundary.sum())
        heat = sum(pieces) * (x @ grain) / grain.sum() + number * WIDTH * (x @ boundary) / boundary.sum()
        return 2 * QUANTUM * current * 1e6, abs(heat / LENGTH / 300 * 1e6)
    current = heat = 0.0
    for first in range(STEPS):                              # phonons only connect energies that are a multiple of 20 meV apart
        pick = slice(first, None, STEPS)
        g, k, c, a, y = grain[pick], boundary[pick], contact[pick], states[pick], x[pick]
        m, i = np.zeros((g.size,) * 2), np.arange(g.size - 1)
        if exchange == "phonons":
            rate = a[1:] * a[:-1] / SITE * fermi(y[1:]) * (1 - fermi(y[:-1])) * COUPLING * (OCCUPIED + 1) / KT * PHONON / STEPS
            np.add.at(m, (i, i), rate)
            np.add.at(m, (i + 1, i + 1), rate)
            m[i, i + 1] = m[i + 1, i] = -rate
        root = np.sqrt(g)
        decay, modes = np.linalg.eigh(m / np.outer(root, root))
        decay, modes = np.sqrt(np.clip(decay, 0, None)), root[:, None] * modes

        @cache
        def grain_part(length, decay=decay, modes=modes):
            """Currents at the two ends of a piece of grain per level at the same end, and at the other end."""
            z = np.minimum(decay * length, 300)
            safe = np.where(z < 1e-5, 1, z)
            near = np.where(z < 1e-5, 1 / length, decay / np.tanh(safe))
            far = np.where(z < 1e-5, 1 / length, decay / np.sinh(safe))
            return (modes * near) @ modes.T, (modes * far) @ modes.T

        rest, steps = np.diag(c), []                        # everything to the right of a point: current = rest @ level
        for j, length in reversed(list(enumerate(pieces))):
            near, far = grain_part(length)
            steps.append(np.linalg.solve(near + rest, far))
            rest = near - far @ steps[-1]
            if j:
                steps.append(np.linalg.solve(np.diag(k) + rest, np.diag(k)))
                rest = np.diag(k) - k[:, None] * steps[-1]
        level = np.linalg.solve(np.diag(c) + rest, c)
        current += c @ (1 - level)
        for j, step in enumerate(reversed(steps)):
            after = step @ level
            heat += (y * g) @ (level - after) if j % 2 == 0 else WIDTH * (y * k) @ (level - after)
            level = after
    return 2 * QUANTUM * current * 1e6, abs(heat / LENGTH / 300 / current * 1e6)


def wire_job(job):
    spacing, top, edge, case = job
    return solve_wire(spacing * 1e-9, top, edge, *CASES[case])


def compare_wire(pool):
    """Print the rms differences over all 60 wires and return model and simulation for the plot."""
    jobs = [(d, *key, case) for key in PAPER for d in SPACING for case in CASES]
    model = dict(zip(jobs, pool.map(wire_job, jobs, chunksize=4)))
    paper = {(d, *key): (g, np.sqrt(1e3 * p / g)) for key, rows in PAPER.items() for d, g, p in zip(SPACING, *rows)}
    print("difference from the simulation (rms, %): conductance, Seebeck coefficient, power factor")
    for case in CASES:
        ratio = np.array([np.divide(model[(*key, case)], value) for key, value in paper.items()])
        ratio = np.column_stack([ratio, ratio[:, 0] * ratio[:, 1] ** 2])
        print(f"  {case}:", *np.round(100 * np.sqrt(((ratio - 1) ** 2).mean(axis=0))).astype(int))
    return model, paper


# ------------------------------------------------------------ 2. the Boltzmann equation, with the exchange switched on and off
def gain(job):
    """Rise in conductivity through exchange alone, in %: direct solution and ours."""
    size, height = job
    model, where, passed = one_phonon_model(0.06), (500, 3e25), smooth_step(height)
    direct = [angles_and_energies(model, size * 1e-9, passed, *where, 0.06, cells=320, frozen=x)[0] for x in (False, True)]
    return 100 * (direct[0] / direct[1] - 1), our_gain(job)


def our_gain(job):
    size, height = job
    ours = [te.PolycrystalModel(one_phonon_model(0.06), size * 1e-9, Passes(smooth_step(height)), x).solve(500, 3e25).conductivity
            for x in (True, False)]
    return 100 * (float(ours[0] / ours[1]) - 1)


if __name__ == "__main__":
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    with ProcessPoolExecutor() as pool:
        model, paper = compare_wire(pool)
        key = (0.04, -0.06)
        for ax, i, label in ((axes[0], 1, "Seebeck coefficient (µV/K)"), (axes[1], 0, "Conductance (µS)")):
            for case, color, style in zip(CASES, (BLUE, ORANGE, AQUA), ("-", "--", "-.")):
                ax.semilogx(SPACING, [model[(d, *key, case)][i] for d in SPACING], color=color, ls=style, label=case)
            ax.plot(SPACING, [paper[(d, *key)][i] for d in SPACING], "o", color=INK, ms=5, label="quantum simulation", zorder=3)
            ax.set(xlabel="Distance between barriers (nm)", ylabel=label, ylim=(0, None))
            ax.set_xticks([20, 50, 100, 300], ["20", "50", "100", "300"])
            ax.set_xticks([], minor=True)
        axes[0].set_title("Wire of Kim & Lundstrom (2012)")
        axes[1].set_title("The same wire")
        axes[0].legend(fontsize=9, loc="lower left")
        size, line = (20, 40, 80, 140, 200, 400, 700), np.geomspace(10, 1000, 25)
        for height, color, style, mark in ((0.25, BLUE, "-", "o"), (0.15, ORANGE, "--", "s")):
            points = np.array(list(pool.map(gain, [(x, height) for x in size])))
            print(f"rise in conductivity (%), {height} eV, at {size} nm")
            print("  direct  ", points[:, 0].round(1), "\n  equation", points[:, 1].round(1))
            curve = list(pool.map(our_gain, [(x, height) for x in line]))
            axes[2].semilogx(line, curve, color=color, ls=style, label=f"{height} eV, equation")
            axes[2].plot(size, points[:, 0], mark, mfc="white", mec=color, mew=1.5, label=f"{height} eV, direct solution")
    axes[2].set(xlabel="Distance between barriers (nm)", ylabel="Rise in conductivity (%)", ylim=(0, None),
                title="Only the exchange switched on")
    axes[2].set_xticks([10, 30, 100, 300, 1000], ["10", "30", "100", "300", "1000"])
    axes[2].set_xticks([], minor=True)
    axes[2].legend(fontsize=9)
    fig.savefig(OUT / "grain_checks.png", dpi=130)
