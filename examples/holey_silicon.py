"""Silicon films with closely packed holes: calculated against measured thermal conductivity at 300 K.

Prints the table of docs/validation.md. It takes a few minutes, with one process for each film.

All values are per cross-section of the whole film, holes included. Some papers give the conductivity of the silicon between the
holes, so ``share`` turns their value into that of the film: neck over pitch for Yu et al., 1 - porosity for Tang et al. and
Lim et al. The latter two only write that they normalize by the porosity.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import ThermoElectric as te

NM = 1e-9
# name, array, pitch, hole diameter, thickness (nm), measured W/(m K), share
FILMS = (
    ("Duncan 2020", "square", 400, 280, 250, 21, 1),                 # a third of Fourier's law with 143 W/(m K), arXiv:1912.06211
    ("Vega-Flick 2016", "square", 206, 135, 340, 16.5, 1),           # arXiv:1610.01530, which calculates 19.7
    ("Ma 2021", "square", 350, 243, 200, 11, 1),                     # arXiv:2010.01232; the kind of array is assumed
    ("Tang 2010", "hexagonal", 350, 217, 100, 10.23, 0.65),          # doi:10.1021/nl102931z
    ("Tang 2010", "hexagonal", 140, 87, 100, 6.96, 0.65),
    ("Tang 2010", "hexagonal", 55, 34, 100, 2.03, 0.65),
    ("Lim 2016", "hexagonal", 60, 26, 100, 7.2, 0.83),               # escholarship.org/uc/item/06b3z381
    ("Lim 2016", "hexagonal", 60, 44, 100, 1.8, 0.51),
    ("Sojo-Gordillo 2026", "hexagonal", 71, 33, 40, 7.3, 1),         # arXiv:2604.14770; pitch from the density of the holes
    ("Yu 2010", "square", 34, 11, 22, 1.9, 23 / 34),                 # doi:10.1038/nnano.2010.149
)
DEPTHS = (0, 2, 4, 6)                                                # nm of silicon under every surface that conducts nothing


def pores(array, pitch, hole, thickness):
    cell = pitch ** 2 * (np.sqrt(3) / 2 if array == "hexagonal" else 1)
    return te.PorousLattice("cylinder", (hole / 2 * NM, np.inf), np.pi / 4 * hole ** 2 / cell, thickness * NM, array=array)


def calculate(film):
    silicon, lattice = te.silicon_phonons(300), pores(*film[1:5])
    walks = [lattice.with_dead_layer(d * NM).conductivity(silicon, method="walk") for d in DEPTHS]
    return lattice.porosity, lattice.conductivity(silicon), walks


if __name__ == "__main__":
    with ProcessPoolExecutor() as pool:
        results = list(pool.map(calculate, FILMS))
    print("film, pitch / hole / thickness (nm), porosity: formula; walk with a dead layer of", DEPTHS, "nm; measured")
    for (name, _, pitch, hole, thickness, measured, share), (porosity, formula, walks) in zip(FILMS, results):
        print(f"{name}, {pitch} / {hole} / {thickness}, {porosity:.2f}: {formula:.1f}; "
              + ", ".join(f"{k:.1f}" for k in walks) + f"; {measured * share:.1f}")
