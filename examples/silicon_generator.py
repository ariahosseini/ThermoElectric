"""A generator of doped silicon, from scattering rates to watts: what small pores and real contacts do to it.

Both legs are silicon, one with phosphorus and one with boron. Electrons, holes and phonons are calculated with and without
spherical pores, nothing fitted. For each leg the script picks the best of several dopings, then divides the area between the
legs. The second table adds contact resistances and changes the length of the legs.

Run ``python examples/silicon_generator.py``. It takes about a minute.
"""
from functools import lru_cache

import numpy as np

import ThermoElectric as te

HOT, COLD = 1100.0, 300.0                                                 # K
KELVIN = np.arange(COLD, HOT + 1, 100)
DOPING = np.array([0.7, 1.0, 1.5, 2.2, 3.2, 4.7]) * 1e26                       # 1/m^3
POROSITY = 0.05
CONTACTS = {"ideal contacts": {}, "electrical contacts": {"electrical_contact": 1e-9},                 # 1e-5 Ohm cm^2 per end
            "electrical and thermal contacts": {"electrical_contact": 1e-9, "thermal_contact": 2e-5}}  # 0.2 K cm^2/W per end
RATES = [te.AcousticPhonons(), te.IntervalleyPhonons(), te.IonizedImpurities()]
CARRIERS = {"P": te.TransportModel(te.silicon(), RATES), "B": te.TransportModel(te.silicon_holes(), RATES)}


@lru_cache
def phonons(dopant, density):
    """Phonons of doped silicon at each temperature, scattered by dopant atoms and carriers."""
    return [te.silicon_phonons(t, measured=True).with_dopants(CARRIERS[dopant].state(t, density), dopant) for t in KELVIN]


def leg(dopant, density, radius=None, length=5e-3):
    """Leg of silicon with one dopant and, if a radius is given, with pores."""
    model = CARRIERS[dopant]
    if radius is None:
        return te.Leg.from_result(model.solve(KELVIN, density), [p.total for p in phonons(dopant, density)], length)
    pores = te.PorousLattice("sphere", (radius,), POROSITY)
    result = model.with_(te.SphericalInclusions(radius, POROSITY, barrier=4.05)).solve(KELVIN, density)
    result = result.scaled(pores.diffusive_factor[0])                     # the volume that the pores take
    return te.Leg.from_result(result, [pores.conductivity(p) for p in phonons(dopant, density)], length)


def best_couple(radius=None):
    """The best doping of each leg, and a couple of both with a total area of 1 cm^2."""
    legs = [[leg(dopant, density, radius) for density in DOPING] for dopant in CARRIERS]
    chosen = [max(range(DOPING.size), key=lambda i: row[i].max_efficiency(HOT, COLD).efficiency) for row in legs]
    couple = te.Couple(*(row[i].with_(area=0.5e-4) for row, i in zip(legs, chosen)))
    return couple.with_best_areas(HOT, COLD), DOPING[chosen]


def with_contacts(couple, length, **contacts):
    """The same couple with another length of the legs and with contact resistances."""
    return te.Couple(*(part.with_(length=length, **contacts) for part in (couple.first, couple.second)))


def main():
    print("radius nm | doping n, p 1e20/cm3 | area n/p | efficiency % | W/cm2 | limit n, p % | device ZT")
    for radius in (None, 20e-9, 4e-9, 1.5e-9):
        couple, doping = best_couple(radius)
        best = couple.max_efficiency(HOT, COLD)
        limits = [100 * part.efficiency_limit(HOT, COLD) for part in (couple.first, couple.second)]
        print("  no pores" if radius is None else f"{radius * 1e9:10.1f}", "|", np.round(doping / 1e26, 1), "|",
              f"{couple.first.area / couple.second.area:.2f} | {100 * best.efficiency:.2f} | {best.power:.2f} |",
              np.round(limits, 1), f"| {te.device_zt(best.efficiency, HOT, COLD):.3f}")
        if radius == 4e-9:
            porous = couple
    print("\npores of 4 nm radius, length mm: efficiency % and W/cm2 at the best efficiency, most W/cm2")
    for name, contacts in CONTACTS.items():
        for length in (0.1e-3, 0.3e-3, 1e-3, 3e-3, 10e-3):
            device = with_contacts(porous, length, **contacts)
            best, strongest = device.max_efficiency(HOT, COLD), device.max_power(HOT, COLD)
            print(f"{name:32s} {length * 1e3:5.1f}: {100 * best.efficiency:5.2f} {best.power:7.2f} {strongest.power:7.2f}")


if __name__ == "__main__":
    main()
