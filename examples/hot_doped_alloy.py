"""Why does hot, doped silicon-germanium conduct more heat in the model than in measurements?

The sample is n-type Si0.8Ge0.2 as used in space generators, with 2.2e20 electrons per cm3 at 300 K.
Its curves are in Wang et al., Appl. Phys. Lett. 93, 193121 (2008), and Kallel et al., Mater. Sci. Eng. A 564, 65 (2013). The
points below were read from the second paper by the Starrydata project (CC BY 4.0, https://doi.org/10.5281/zenodo.15518036).

The electronic share of the heat is subtracted with the resistivity and the Lorenz number of the model. The script then changes
one thing at a time in the lattice conductivity:

- grains: the size is not known for this sample, so 1, 5 and 10 micrometres are shown;
- dopant atoms that scatter ten times more;
- electrons that scatter twice as much;
- screening: when a phonon deforms all valleys alike, the electrons cancel it, so only the differences between the valleys count;
- collisions: electrons that are stopped after a path l stay longer in the field of a slow phonon. With x = q l and
  a = arctan(x) / x, the rate is multiplied by (2 x / pi) a / (1 - a) if they stay in their valley, and by (2 x / pi) a if
  each collision changes it;
- phonons that meet each other as often as in silicon with the measured conductivity.

Run ``python examples/hot_doped_alloy.py``. It takes a few seconds.
"""
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

import ThermoElectric as te

KELVIN = np.array([315, 500, 700, 900, 1000])
#: temperature (K) and value: total conductivity in W/(m K), Seebeck coefficient in uV/K, resistivity in 1e-5 Ohm m
TOTAL = ((315, 475, 570, 672, 772, 872, 925, 971, 1022), (4.61, 4.35, 4.22, 4.13, 4.01, 3.94, 3.94, 3.93, 3.92))
SEEBECK = ((313, 474, 571, 673, 773, 873, 926, 972, 1023), (105, 158, 183, 207, 227, 244, 251, 252, 253))
RESISTIVITY = ((316, 472, 578, 684, 786, 886, 928, 979, 1026), (0.853, 1.122, 1.307, 1.540, 1.798, 2.022, 2.069, 2.068, 2.083))
ATOMS = 2.6e26                                                                               # 1/m^3, active or not

ALLOY = te.silicon_germanium(0.2)
ELECTRONS = te.TransportModel(ALLOY, [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities(), te.AlloyDisorder()])


def electrons_for(temperature, seebeck):
    """Electrons per volume, 1/m^3, that give this Seebeck coefficient (V/K)."""
    return 1e26 * np.exp(brentq(lambda u: abs(ELECTRONS.solve(temperature, 1e26 * np.exp(u)).seebeck) - seebeck, -3, 3))


def mean_free_path(state):
    """Of the electrons near the Fermi level, m."""
    weight = state.dos * state.window
    return state.integrate(weight * state.velocity * ELECTRONS.lifetime(state)) / state.integrate(weight)


def variants(temperature, state):
    """Lattice conductivity in W/(m K) with one change at a time."""
    phonons = te.silicon_germanium_phonons(temperature, 0.2)
    atoms = phonons.point_defect_rate(te.dopant_variance("P", ATOMS, ALLOY))
    free = phonons.carrier_rate(state)
    # the mean of cos^2 over the valleys is 1/3, so the differences are those of a dilatation potential of -shear / 3
    screened = phonons.carrier_rate(replace(state, material=replace(ALLOY, dilatation_potential=-ALLOY.shear_potential / 3)))
    x = phonons.wave_number * mean_free_path(state)
    a = np.arctan(x) / x

    def total(rate, size=5e-6, crystal=phonons):
        return crystal.with_scattering(rate).with_grains(size).total
    return {
        "grains of 10 um": total(atoms + free, 10e-6),
        "grains of 5 um": total(atoms + free),
        "grains of 1 um": total(atoms + free, 1e-6),
        "5 um, dopant atoms x 10": total(10 * atoms + free),
        "5 um, electrons x 2": total(atoms + 2 * free),
        "5 um, screening": total(atoms + screened),
        "5 um, collisions in the valley": total(atoms + free * 2 * x / np.pi * a / (1 - a)),
        "5 um, collisions between valleys": total(atoms + free * 2 * x / np.pi * a),
        "5 um, silicon as measured": total(atoms + free, crystal=te.silicon_germanium_phonons(temperature, 0.2, measured=True)),
        "1 um, silicon as measured": total(atoms + free, 1e-6, te.silicon_germanium_phonons(temperature, 0.2, measured=True))}


def main():
    columns, measured, density = [], [], []
    for t in KELVIN:
        n = electrons_for(t, np.interp(t, *SEEBECK) * 1e-6)
        lorenz = float(ELECTRONS.solve(t, n).lorenz)
        measured.append(np.interp(t, *TOTAL) - lorenz * t / (np.interp(t, *RESISTIVITY) * 1e-5))
        density.append(n / 1e26)
        columns.append(variants(t, ELECTRONS.state(t, n)))
    print(f"{'temperature (K)':34}", *[f"{t:6.0f}" for t in KELVIN])
    print(f"{'electrons (1e20 per cm3)':34}", *[f"{n:6.2f}" for n in density])
    print(f"{'measured lattice part, W/(m K)':34}", *[f"{k:6.2f}" for k in measured])
    for name in columns[0]:
        print(f"{name:34}", *[f"{c[name]:6.2f}" for c in columns])


if __name__ == "__main__":
    main()
