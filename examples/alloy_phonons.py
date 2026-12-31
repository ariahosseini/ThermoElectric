"""Phonons of silicon-germanium: forces between those of silicon and germanium, and atoms in random places.

This makes the tables silicon_germanium_*.csv in ThermoElectric/data/phonons, which ``te.silicon_germanium_phonons`` reads.

1. The forces are the mean of those of silicon and germanium, weighted with the composition, and so are the lattice constant
   and the mass (virtual crystal). phono3py gives the scattering of three phonons.
2. The difference of the masses scatters phonons (Tamura), as in ``phonon_spectra.py``.
3. The masses are not equal, however, so three phonons meet more easily than in the virtual crystal: Garg et al., Phys. Rev.
   Lett. 106, 045901 (2011), found this for slow phonons, which carry most of the heat. ``random`` repeats the calculation of
   the rates for cells of 16 atoms with the masses in random places. The rate of slow phonons is then proportional to the
   square of the frequency, gamma = A f^2, with a mean over all directions given in SLOW. In Si0.8Ge0.2, A varies by about
   10 % from 0.7 to 2.6 THz (21 cells). The virtual crystal has fewer collisions, by a factor of 1.6 to 2.5 at 0.7 to 1.7 THz.

The forces come from the database of AlmaBTE, https://almabte.bitbucket.io/database/ (Carrete et al., Comput. Phys. Commun.
220, 351 (2017)). They are not part of this package. Download Si.tar.xz and Ge.tar.xz and unpack both into one folder:

    pip install phono3py h5py ThermoElectric
    python alloy_phonons.py table path/to/folder 0.2          # the table; about 5 minutes on four cores
    python alloy_phonons.py random path/to/folder 0.2 1       # rates in one random cell (seed 1), to check SLOW; 4 minutes
"""
import os
import pathlib
import sys
import tempfile

import numpy as np
from phono3py import Phono3py
from phonon_spectra import TEMPERATURES, fine, masses, write
from phonopy import Phonopy
from phonopy.structure.atoms import PhonopyAtoms

#: gamma / f^2 in 1e-4/THz of transverse and longitudinal phonons at 300, 600 and 1000 K, from random cells.
SLOW = {0.2: ((1.2, 2.87, 4.95), (1.57, 3.6, 6.1)), 0.3: ((1.46, 3.4, 5.85), (1.7, 3.85, 6.6))}
LIMIT = (2.2, 3.0)                                       # THz; slower transverse and longitudinal phonons get these rates
MESH = 15
MASS = {"Si": 28.0855, "Ge": 72.63}
BASIS = np.array([[0.0, 0, 0], [0.25, 0.25, 0.25]])
#: one direction of each kind (111, 100, 110), in reciprocal lattice vectors, and its share of the sphere
DIRECTIONS, SHARE = ((1, 0, 0), (1, 1, 0), (1, -1, 0)), np.array([0.257, 0.286, 0.457])


def read(folder, element):
    """Lattice constant, and forces as {(atom, neighbour's place, ...): matrix}, with places in quarter lattice vectors."""
    folder = pathlib.Path(folder) / element
    lines = (folder / "POSCAR").read_text().split("\n")
    lattice = float(lines[1]) * np.array([[float(x) for x in line.split()] for line in lines[2:5]])
    inverse, pairs, triplets = np.linalg.inv(lattice), {}, {}

    size, words = 5, (folder / "FORCE_CONSTANTS").read_text().split()
    cells = np.array([(a, b, c) for c in range(size) for b in range(size) for a in range(size)])        # first axis fastest
    place = np.concatenate([cells + b for b in BASIS])
    blocks = np.array(words[1:], dtype=float).reshape(len(place), len(place), 11)[:, :, 2:].reshape(len(place), len(place), 3, 3)
    images = size * (np.array(list(np.ndindex(3, 3, 3))) - 1)
    for atom, start in ((0, 0), (1, size ** 3)):
        for j, end in enumerate(place):
            ways = end - place[start] + images                                          # share the force among equal distances
            length = np.linalg.norm(ways @ lattice, axis=1)
            nearest = ways[length < length.min() + 1e-4]
            for way in nearest:
                pairs[(atom, *np.rint(4 * way).astype(int))] = blocks[start, j] / len(nearest)

    words = (folder / "FORCE_CONSTANTS_3RD").read_text().split()
    for block in np.array(words[1:]).reshape(int(words[0]), 118):
        atoms = block[7:10].astype(int) - 1
        ways = block[1:7].astype(float).reshape(2, 3) @ inverse + BASIS[atoms[1:]] - BASIS[atoms[0]]
        force = block[10:].reshape(27, 4)[:, 3].astype(float).reshape(3, 3, 3)
        triplets[(atoms[0], *np.rint(4 * ways).astype(int).ravel())] = force
    return 2 * lattice[0, 1], pairs, triplets


def crystal(folder, germanium, mass, repeat=1):
    """phono3py for a cell of ``repeat``^3 primitive cells with these masses in g/mol, and forces of the virtual crystal."""
    silicon, other = read(folder, "Si"), read(folder, "Ge")
    share = (1 - germanium, germanium)
    a = share[0] * silicon[0] + share[1] * other[0]
    shift = np.array(list(np.ndindex(repeat, repeat, repeat)))
    place = np.concatenate([shift + b for b in BASIS])
    kind = np.repeat([0, 1], len(shift))
    cell = PhonopyAtoms(symbols=["Si"] * len(place), cell=repeat * a / 2 * (1 - np.eye(3)), scaled_positions=place / repeat,
                        masses=np.ones(len(place)) * mass)
    symmetry = repeat == 1
    near, far = (5 if symmetry else 4), 8                                                # primitive cells along each side
    ph = Phono3py(cell, supercell_matrix=np.eye(3, dtype=int) * (near // repeat), primitive_matrix=np.eye(3),
                  phonon_supercell_matrix=np.eye(3, dtype=int) * (far // repeat), is_symmetry=symmetry, is_mesh_symmetry=symmetry)

    def finder(positions, size):
        index = {tuple(np.rint(4 * size * p).astype(int) % (4 * size)): i for i, p in enumerate(positions)}
        return lambda way: index[tuple(way % (4 * size))]

    find = finder(ph.phonon_supercell.scaled_positions, far)
    fc2 = np.zeros((len(place), len(ph.phonon_supercell), 3, 3))
    find3 = finder(ph.supercell.scaled_positions, near)
    fc3 = np.zeros((len(place), len(ph.supercell), len(ph.supercell), 3, 3, 3))
    present = np.zeros(fc3.shape[:3], dtype="byte")
    for i, (start, b) in enumerate(zip(np.rint(4 * place).astype(int), kind)):
        for weight, (_, pairs, triplets) in zip(share, (silicon, other)):
            for (atom, *way), force in pairs.items():
                if atom == b:
                    fc2[i, find(start + way)] += weight * force
            for (atom, *ways), force in triplets.items():
                if atom == b:
                    j, k = find3(start + ways[:3]), find3(start + ways[3:])
                    fc3[i, j, k] += weight * force
                    present[i, j, k] = 1
    ph.fc2, ph.fc3 = fc2, fc3
    ph.fc3_nonzero_indices = present
    return ph


def random_cell(folder, germanium, seed, mesh=9):
    """gamma / f^2 of slow phonons in a cell of 16 atoms with the masses in random places, averaged over the directions."""
    mass = np.full(16, MASS["Si"])
    mass[np.random.default_rng(seed).permutation(16)[:round(16 * germanium)]] = MASS["Ge"]
    for name, weights, repeat in (("random masses", mass, 2), ("equal masses", mass.mean(), 1)):
        ph, fold = crystal(folder, germanium, weights, repeat), mesh * 2 // repeat
        ph.mesh_numbers = [fold] * 3
        ph.init_phph_interaction()
        points = [ph.grid.get_indices_from_addresses(np.array(p)) for p in DIRECTIONS]
        ph.run_thermal_conductivity(temperatures=[300, 600, 1000], grid_points=points, is_kappa_star=False)
        result = ph.thermal_conductivity
        frequency, gamma = result.frequencies, np.array(result.gamma)[0]
        if len(frequency) > len(points):
            frequency = frequency[points]
        for label, modes in (("transverse", [0, 1]), ("longitudinal", [2])):
            inverse = np.mean(frequency[None, :, modes] ** 2 / gamma[:, :, modes], axis=2) @ SHARE
            print(f"{name:14s} {label:13s} {frequency[:, modes].min():.2f}-{frequency[:, modes].max():.2f} THz  "
                  f"gamma/f^2 at 300, 600, 1000 K: {np.round(1e4 / inverse, 2)} 1e-4/THz")


def table(folder, germanium):
    mean, spread = masses(germanium)
    ph = crystal(folder, germanium, mean)
    ph.mesh_numbers = [MESH] * 3
    ph.init_phph_interaction()
    with tempfile.TemporaryDirectory() as scratch:
        here = os.getcwd()
        os.chdir(scratch)
        ph.run_thermal_conductivity(temperatures=TEMPERATURES, write_kappa=True)
        os.chdir(here)
        phonons = Phonopy(ph.unitcell, supercell_matrix=ph.phonon_supercell_matrix, primitive_matrix=ph.primitive_matrix)
        phonons.masses, phonons.force_constants = [mean, mean], ph.fc2
        widths = [np.exp(np.interp(TEMPERATURES, (300, 600, 1000), np.log(np.array(a) / (300, 600, 1000)))) * TEMPERATURES * 1e-4
                  for a in SLOW[germanium]]                                              # above 1000 K, proportional to T
        slow = [(limit, width) for limit, width in zip(LIMIT, widths)]
        groups = fine(phonons, next(pathlib.Path(scratch).glob("kappa-*.hdf5")), spread, slow=[slow[0], slow[0], slow[1]])
    write(f"silicon_germanium_{100 * germanium:.0f}.csv", groups)


if __name__ == "__main__":
    task, folder, germanium = sys.argv[1], sys.argv[2], float(sys.argv[3])
    if task == "table":
        table(folder, germanium)
    else:
        random_cell(folder, germanium, int(sys.argv[4]))
