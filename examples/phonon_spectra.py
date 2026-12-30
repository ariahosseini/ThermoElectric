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
from ThermoElectric.constants import HBAR_J, K_B, Q

TEMPERATURES = np.arange(300, 1301, 100)
COARSE, FINE = 21, 101
MASS = {"Si": 28.0855, "Ge": 72.63}
ISOTOPES = 2.01e-4                                                          # mass variance of natural silicon
# shares of the conductivity between which the mean free paths are averaged; fine where the shortest paths are
EDGES = np.concatenate([[0], np.geomspace(1e-4, 0.02, 12), np.linspace(0.03, 1, 98)])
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
    """Spectra at all temperatures on the fine harmonic mesh."""
    mean, spread = masses(germanium)
    source = phono3py.load(pathlib.Path(folder) / "phono3py_disp.yaml", fc2_filename=pathlib.Path(folder) / "fc2.hdf5",
                           fc3_filename=pathlib.Path(folder) / "fc3.hdf5", log_level=0)
    phonons = Phonopy(source.unitcell, supercell_matrix=source.supercell_matrix, primitive_matrix=source.primitive_matrix)
    phonons.masses = [mean, mean]
    phonons.force_constants = source.fc2
    phonons.run_mesh([mesh] * 3, with_group_velocities=True, is_gamma_center=True)
    f, weight = phonons.mesh.frequencies, phonons.mesh.weights[:, None] * np.ones(6)                           # THz
    speed = np.linalg.norm(phonons.mesh.group_velocities, axis=-1) * 100                                       # m/s
    omega = 2 * np.pi * 1e12 * f

    edges = np.linspace(0, f.max() * 1.001, 300)
    density = np.histogram(f, edges, weights=weight)[0] / weight.sum() / np.diff(edges)
    middle = (edges[1:] + edges[:-1]) / 2
    low = middle < 1.5                                                                                         # Debye's law
    density[low] = middle[low] ** 2 * np.sum(density[low] * middle[low] ** 2) / np.sum(middle[low] ** 4)
    disorder = np.pi / 2 * spread * omega ** 2 * np.interp(f, middle, density) / (2 * np.pi * 1e12)

    spectra = []
    with h5py.File(file) as data:
        known, share = data["frequency"][:], data["weight"][:][:, None] * np.ones(6)
        for i, t in enumerate(TEMPERATURES):
            gamma, rate = data["gamma"][i], np.zeros_like(f)
            for b in range(6):
                use = (known[:, b] > 0.2) & (gamma[:, b] > 0)
                x, scaled = np.log(known[use, b]), known[use, b] ** 2 / gamma[use, b]
                grid = np.linspace(x.min(), x.max(), 60)
                near = np.exp(-((grid[:, None] - x) / 0.08) ** 2 / 2) * share[use, b]
                mean_scaled = near @ scaled / near.sum(axis=1)
                rate[:, b] = 4 * np.pi * 1e12 * f[:, b] ** 2 / np.interp(np.log(np.maximum(f[:, b], 1e-3)), grid, mean_scaled)
            keep = f > 0.01
            z = HBAR_J * omega[keep] / (K_B * Q * t)
            heat = K_B * Q * z ** 2 * np.exp(z) / np.expm1(z) ** 2
            path = speed[keep] / (rate[keep] + disorder[keep])
            part = heat * speed[keep] * path / 3 * weight[keep] / phonons.mesh.weights.sum() / (phonons.primitive.volume * 1e-30)
            use = path > 0
            spectra.append(te.PhononSpectrum(path[use], part[use], float(t)))
    return spectra


def write(name, spectra):
    """One row per share of the conductivity, one column per temperature. The first row holds the conductivity itself."""
    binned = [s.binned(EDGES) for s in spectra]
    with open(OUT / name, "w") as file:
        file.write("from,to," + ",".join(f"{t:g}" for t in TEMPERATURES) + "\n")
        file.write("0,1," + ",".join(f"{s.total:.5g}" for s in binned) + "\n")
        for i in range(len(EDGES) - 1):
            paths = ",".join(f"{s.mean_free_path[i] * 1e9:.5g}" for s in binned)                              # nm
            file.write(f"{EDGES[i]:.6g},{EDGES[i + 1]:.6g},{paths}\n")
    print(name, *[f"{s.temperature:g} K {s.total:.1f}" for s in spectra], sep="  ")


if __name__ == "__main__":
    folder = sys.argv[1]
    OUT.mkdir(exist_ok=True)
    for name, x in (("silicon.csv", 0), ("silicon_germanium_20.csv", 0.2), ("silicon_germanium_30.csv", 0.3)):
        write(name, fine(folder, three_phonon(folder, x), x))
