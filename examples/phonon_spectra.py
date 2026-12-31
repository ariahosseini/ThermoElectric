"""Mean free paths of the phonons in silicon and silicon-germanium, from first principles.

This makes the tables in ThermoElectric/data/phonons, which ``te.silicon_phonons`` and ``te.silicon_germanium_phonons``
read. You need it only to change them or to add a material of your own.

The forces come from the example ``Si-PBEsol`` in the source package of phono3py (BSD licence): density-functional theory
with the PBEsol functional, in 2 x 2 x 2 conventional cells. phono3py turns them into phonon frequencies and rates of
three-phonon scattering on a mesh of 21 x 21 x 21 wave vectors. That mesh misses many long mean free paths, which converge
slowly. So the rates are averaged for each branch and frequency, divided by the frequency squared, and used on a harmonic
mesh of 101 x 101 x 101. Taken from 11 to 21, this gives the conductivity of the full calculation within 1 %.

In silicon-germanium, all atoms get the mean mass, and the mass difference scatters phonons like a mixture of isotopes
(Tamura). The forces stay those of silicon.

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


def fine(folder, file, germanium, mesh=FINE):
    """Phonons of the fine harmonic mesh in groups of one branch and a narrow range of frequencies."""
    mean, spread = masses(germanium)
    source = phono3py.load(pathlib.Path(folder) / "phono3py_disp.yaml", fc2_filename=pathlib.Path(folder) / "fc2.hdf5",
                           fc3_filename=pathlib.Path(folder) / "fc3.hdf5", log_level=0)
    phonons = Phonopy(source.unitcell, supercell_matrix=source.supercell_matrix, primitive_matrix=source.primitive_matrix)
    phonons.masses = [mean, mean]
    phonons.force_constants = source.fc2
    phonons.run_mesh([mesh] * 3, with_group_velocities=True, is_gamma_center=True)
    f, weight = phonons.mesh.frequencies, phonons.mesh.weights[:, None] * np.ones(6)                           # THz
    weight /= phonons.mesh.weights.sum()
    speed = np.linalg.norm(phonons.mesh.group_velocities, axis=-1) * 100                                       # m/s
    omega, volume = 2 * np.pi * 1e12 * f, phonons.primitive.volume * 1e-30
    points, reciprocal = phonons.mesh.qpoints, 2 * np.pi * np.linalg.inv(phonons.primitive.cell) * 1e10
    shifts = np.array(list(np.ndindex(3, 3, 3))) - 1
    wave = np.min([np.linalg.norm((points - np.round(points) + s) @ reciprocal.T, axis=1) for s in shifts], axis=0)  # 1/m
    wave = wave[:, None] * np.ones(6)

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
            rates.append(rate + disorder)

    groups, borders = [], np.concatenate([np.geomspace(0.05, 1, 9), np.arange(1.25, f.max() + 0.25, 0.25)])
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


if __name__ == "__main__":
    folder = sys.argv[1]
    OUT.mkdir(exist_ok=True)
    for name, x in (("silicon.csv", 0), ("silicon_germanium_20.csv", 0.2), ("silicon_germanium_30.csv", 0.3)):
        write(name, fine(folder, three_phonon(folder, x), x))
