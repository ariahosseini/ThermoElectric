"""Mean free paths of the phonons in silicon, from first principles.

This makes the table silicon.csv in ThermoElectric/data/phonons, which ``te.silicon_phonons`` reads. You need it only to change
the table or to add a material of your own. ``alloy_phonons.py`` makes the tables of silicon-germanium.

The forces come from the example ``Si-PBEsol`` in the source package of phono3py (BSD licence): density-functional theory
with the PBEsol functional, in 2 x 2 x 2 conventional cells. phono3py turns them into phonon frequencies and rates of
three-phonon scattering on a mesh of 21 x 21 x 21 wave vectors. That mesh misses many long mean free paths, which converge
slowly. So the rates are averaged for each branch and frequency, divided by the frequency squared, and used on a harmonic
mesh of 101 x 101 x 101. Taken from 11 to 21, this gives the conductivity of the full calculation within 1 %. Near the centre
of the zone even that mesh is too coarse, so a ball of finer wave vectors replaces it there.

    pip install phono3py h5py ThermoElectric
    pip download --no-deps --no-binary :all: phono3py        # then unpack it
    python phonon_spectra.py path/to/example/Si-PBEsol

About 10 minutes on four cores.
"""
import pathlib
import subprocess
import sys

import h5py
import numpy as np
import phono3py
from phonopy import Phonopy

import ThermoElectric as te

TEMPERATURES = np.arange(300, 1301, 100)
COARSE, FINE = 21, 101
CENTRE = 2.5e9                                                                # 1/m
MASS = {"Si": 28.0855, "Ge": 72.63}
ISOTOPES = 2.01e-4                                                          # mass variance of natural silicon
OUT = pathlib.Path(te.__file__).parent / "data" / "phonons"


def masses(germanium):
    mean = (1 - germanium) * MASS["Si"] + germanium * MASS["Ge"]
    spread = (1 - germanium) * (1 - MASS["Si"] / mean) ** 2 + germanium * (1 - MASS["Ge"] / mean) ** 2
    return mean, spread or ISOTOPES


def three_phonon(folder, germanium):
    """Run phono3py on the coarse mesh and return the path of its result."""
    result = pathlib.Path(folder) / f"three-phonon-{germanium:g}.hdf5"
    if not result.exists():
        mean, spread = masses(germanium)
        subprocess.run(["phono3py", "phono3py_disp.yaml", "--mesh", *[str(COARSE)] * 3, "--br", "--isotope", "-o", "0",
                        "--mass", str(mean), str(mean), "--mv", str(spread), str(spread), "--ts", *map(str, TEMPERATURES)],
                       cwd=folder, check=True, stdout=subprocess.DEVNULL)
        result.with_name(f"kappa-m{str(COARSE) * 3}.hdf5").rename(result)
    return result


def fine(phonons, file, spread, mesh=FINE, slow=None):
    """Phonons of the fine harmonic mesh in groups of one branch and a narrow range of frequencies.

    ``slow`` replaces the three-phonon rates of slow acoustic phonons. It gives, for each of the first three branches, the
    highest frequency in THz and the half width of the phonon over its frequency squared at each temperature, in 1/THz.
    """
    phonons.run_mesh([mesh] * 3, with_group_velocities=True, is_gamma_center=True)
    points, weight = phonons.mesh.qpoints, phonons.mesh.weights / phonons.mesh.weights.sum()
    f, velocity = phonons.mesh.frequencies, phonons.mesh.group_velocities                                      # THz, 100 m/s
    volume, reciprocal = phonons.primitive.volume * 1e-30, 2 * np.pi * np.linalg.inv(phonons.primitive.cell) * 1e10
    shifts = np.array(list(np.ndindex(3, 3, 3))) - 1
    wave = np.min([np.linalg.norm((points - np.round(points) + s) @ reciprocal.T, axis=1) for s in shifts], axis=0)  # 1/m

    # Every mesh is too coarse near the centre of the zone, where slow phonons carry heat over long distances. A ball of
    # wave vectors on 100 directions and 60 distances from the centre replaces the mesh there.
    near = wave < CENTRE
    way = np.random.default_rng(0).normal(size=(100, 3))
    way /= np.linalg.norm(way, axis=1)[:, None]
    distance = CENTRE * (np.arange(60) + 0.5) / 60
    ball = (distance[:, None, None] * way).reshape(-1, 3)
    phonons.run_qpoints(ball @ np.linalg.inv(reciprocal.T), with_group_velocities=True)
    share = np.repeat(distance ** 2, len(way))
    f = np.concatenate([f[~near], phonons.qpoints.frequencies])
    velocity = np.concatenate([velocity[~near], phonons.qpoints.group_velocities])
    weight = np.concatenate([weight[~near], weight[near].sum() * share / share.sum()])[:, None] * np.ones(6)
    wave = np.concatenate([wave[~near], np.repeat(distance, len(way))])[:, None] * np.ones(6)
    speed, omega = np.linalg.norm(velocity, axis=-1) * 100, 2 * np.pi * 1e12 * f                               # m/s, 1/s

    edges = np.linspace(0, f.max() * 1.001, 300)
    density = np.histogram(f, edges, weights=weight)[0] / weight.sum() / np.diff(edges)
    middle = (edges[1:] + edges[:-1]) / 2
    low = middle < 1.5                                                                                         # Debye's law
    density[low] = middle[low] ** 2 * np.sum(density[low] * middle[low] ** 2) / np.sum(middle[low] ** 4)
    density = np.interp(f, middle, density)
    disorder = np.pi / 2 * spread * omega ** 2 * density / (2 * np.pi * 1e12)

    rates = []
    with h5py.File(file) as data:
        known, share = data["frequency"][:], data["weight"][:][:, None] * np.ones(6)
        for i in range(len(TEMPERATURES)):
            gamma, rate = data["gamma"][i], np.zeros_like(f)
            for b in range(6):
                use = (known[:, b] > 0.2) & (gamma[:, b] > 0)
                x, scaled = np.log(known[use, b]), known[use, b] ** 2 / gamma[use, b]
                grid = np.linspace(x.min(), x.max(), 60)
                near = np.exp(-((grid[:, None] - x) / 0.08) ** 2 / 2) * share[use, b]
                mean_scaled = near @ scaled / near.sum(axis=1)
                rate[:, b] = 4 * np.pi * 1e12 * f[:, b] ** 2 / np.interp(np.log(np.maximum(f[:, b], 1e-3)), grid, mean_scaled)
                if slow and b < 3:
                    limit, width = slow[b]
                    rate[:, b] = np.where(f[:, b] < limit, 4 * np.pi * 1e12 * width[i] * f[:, b] ** 2, rate[:, b])
            rates.append(rate + disorder)

    groups = []
    borders = np.concatenate([[0, 0.01, 0.02, 0.035], np.geomspace(0.05, 1, 9), np.arange(1.25, f.max() + 0.25, 0.25)])
    for b in range(6):
        for start, stop in zip(borders[:-1], borders[1:]):
            use = (f[:, b] >= start) & (f[:, b] < stop) & (speed[:, b] > 0)
            w = weight[use, b]
            if use.sum() == 0:
                continue
            flow = w * speed[use, b]
            groups.append([b + 1, *(np.average(x[use, b], weights=flow) for x in (f, wave)), flow.sum() / w.sum(),
                           w.sum() / volume, np.average(density[use, b], weights=flow),
                           *(np.sum(flow * speed[use, b] / r[use, b]) / flow.sum() for r in rates)])
    return np.array(groups)


def write(name, groups):
    """One row per group of phonons, with a mean free path for each temperature."""
    with open(OUT / name, "w") as file:
        file.write("branch,frequency_THz,wave_number_1/nm,speed_m/s,states_1/nm^3,density_1/THz,"
                   + ",".join(f"{t:g}" for t in TEMPERATURES) + "\n")
        for b, f, wave, speed, states, density, *paths in groups:
            file.write(f"{b:.0f}," + ",".join(f"{x:.5g}" for x in (f, wave * 1e-9, speed, states * 1e-27, density,
                                                                 *(1e9 * p for p in paths))) + "\n")
    print(name, len(groups), "groups")


def harmonic(folder, germanium):
    """Phonons of the harmonic crystal from the forces between silicon atoms."""
    folder = pathlib.Path(folder)
    source = phono3py.load(folder / "phono3py_disp.yaml", fc2_filename=folder / "fc2.hdf5", fc3_filename=folder / "fc3.hdf5",
                           log_level=0)
    phonons = Phonopy(source.unitcell, supercell_matrix=source.supercell_matrix, primitive_matrix=source.primitive_matrix)
    phonons.masses, phonons.force_constants = [masses(germanium)[0]] * 2, source.fc2
    return phonons


if __name__ == "__main__":
    folder = sys.argv[1]
    OUT.mkdir(exist_ok=True)
    write("silicon.csv", fine(harmonic(folder, 0), three_phonon(folder, 0), masses(0)[1]))
