"""Make ThermoElectric/data/si_pseudopotential/valence_band.csv: density of states and velocity of holes in silicon.

The three upper valence bands of the pseudopotential of Cohen & Bergstresser (1966), without spin-orbit coupling. Each band is
followed from the center of the Brillouin zone along many directions, which resolves the point where the bands touch. Above 0.8 eV
the table comes from the energy surfaces of a mesh, scaled by a few percent to join the rays without a step.
Run it from any folder; it takes one or two minutes.
"""
from pathlib import Path

import numpy as np

import ThermoElectric as te
from ThermoElectric.constants import HBAR, HBAR_J, M_E
from ThermoElectric.fullband import _silicon_waves

A, SWITCH, TOP, BANDS = 5.43e-10, 0.8, 2.0, 3
UNIT = 2 * np.pi / A
OUT = Path(__file__).parents[1] / "ThermoElectric" / "data" / "si_pseudopotential" / "valence_band.csv"


def states(k):
    """Hole energies (eV, not yet from the band edge) and velocities (m/s) of the three bands, highest first."""
    g, _, potential, kinetic = _silicon_waves(k, A)
    value, vector = np.linalg.eigh(potential + kinetic[:, :, None] * np.eye(len(g)))
    pick = [3, 2, 1]
    waves = k[:, None] + g * UNIT
    return -value[:, pick], np.einsum("kgb,kgx->kbx", vector[:, :, pick] ** 2, waves) * HBAR_J / M_E


def main(directions=24, steps=60):
    c, wc = np.polynomial.legendre.leggauss(directions)
    phi = (np.arange(directions) + 0.5) * np.pi / directions                           # k and -k are equal
    s = np.sqrt(1 - c ** 2)
    ray = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.outer(c, np.ones_like(phi))], -1).reshape(-1, 3)
    solid = np.repeat(wc, directions) * 2 * np.pi / directions
    reach = 0.6 * UNIT * np.linspace(0, 1, steps + 1)[1:] ** 1.5
    edge = states(np.array([[1e-6, 2e-6, 3e-6]]) * UNIT)[0].min()
    energy = np.concatenate([[1e-4], np.linspace(0, np.sqrt(SWITCH), 101)[1:] ** 2])
    dos, square = np.zeros_like(energy), np.zeros_like(energy)
    for n, w in zip(ray, solid):
        e, v = states(reach[:, None] * n)
        for band in range(BANDS):
            x, along = e[:, band] - edge, np.abs(v[:, band] @ n) * HBAR                # dE/dk along the ray, eV m
            end = len(x) if np.all(np.diff(x) > 0) else np.argmax(np.diff(x) <= 0) + 1
            top = energy <= x[end - 1]
            if not top.all():
                raise RuntimeError(f"a band bends back at {x[end - 1]:.2f} eV")
            root = np.sqrt(np.concatenate([[0], x[:end]]))
            k = np.interp(np.sqrt(energy), root, np.concatenate([[0], reach[:end]]))
            weight = w * k ** 2 / np.interp(np.sqrt(energy), root[1:], along[:end] / reach[:end]) / k / (8 * np.pi ** 3) * 2
            speed = np.interp(np.sqrt(energy), root[1:], np.linalg.norm(v[:end, band], axis=1) / reach[:end]) * k
            dos += weight
            square += weight * speed ** 2
    cell = A / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    mesh = te.FullBand.from_function(te.silicon_pseudopotential, cell, 10.9, mesh=(32, 32, 32), carrier="p",
                                     energy_max=TOP, valleys=1, levels=40, points=2000)
    join = dos[-1] / mesh.dos(SWITCH), square[-1] / (mesh.dos(SWITCH) * mesh.velocity(SWITCH) ** 2)
    print("rays over mesh at", SWITCH, "eV: states and states times velocity squared", *join)
    above = np.array([x.energy for x in mesh.surfaces if x.energy > SWITCH + 0.03])
    energy, dos, square = (np.append(a, b) for a, b in (
        (energy, above), (dos, join[0] * mesh.dos(above)), (square, join[1] * mesh.dos(above) * mesh.velocity(above) ** 2)))
    OUT.parent.mkdir(exist_ok=True)
    table = np.column_stack([np.append(0, energy[1:]), np.append(0, dos[1:]), np.append(0, np.sqrt(square / dos)[1:])])
    np.savetxt(OUT, table, delimiter=",", header="E_eV,D_1/eV/m^3,v_rms_m/s", comments="", fmt="%.6g")
    print("band edge", -edge, "eV;", len(table), "rows in", OUT)


if __name__ == "__main__":
    main()
