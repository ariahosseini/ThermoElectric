"""Legs and couples of a thermoelectric generator against formulas with a known answer."""
import csv
import pickle
from importlib import resources

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import ThermoElectric as te

HOT, COLD = 800.0, 300.0
N = te.Leg(length=5e-3, conductivity=1e5, seebeck=-2e-4, thermal_conductivity=2.0, area=4e-6)
P = te.Leg(length=5e-3, conductivity=0.5e5, seebeck=2.5e-4, thermal_conductivity=3.0, area=6e-6)
T = np.linspace(280, 820, 28)
REAL = te.Leg(2e-3, 2e5 * (300 / T) ** 1.2, -1e-4 * (T / 300) ** 0.8, 1.5 + 900 / T, T)          # all three depend on temperature


def closed_form(leg, current, contact=0.0):
    """Voltage, heat in and heat out of a leg with constant properties, with the contact resistance (Ohm) at each end."""
    s, r = abs(leg.seebeck), leg.length / leg.conductivity / leg.area
    k = leg.thermal_conductivity * leg.area / leg.length
    joule = current ** 2 * (r / 2 + contact)
    return s * (HOT - COLD) - current * (r + 2 * contact), *(s * t * current + k * (HOT - COLD) + sign * joule
                                                            for t, sign in ((HOT, -1), (COLD, 1)))


@pytest.mark.parametrize("leg", [N, P])
@pytest.mark.parametrize("contact", [0.0, 3e-9])
def test_constant_properties(leg, contact):
    current = np.array([0.0, 1.0, 3.0, 8.0])
    r = leg.with_(electrical_contact=contact).solve(HOT, COLD, current)
    voltage, heat_in, heat_out = closed_form(leg, current, contact / leg.area)
    assert r.voltage == pytest.approx(voltage, rel=1e-6, abs=1e-8)
    assert r.heat_in == pytest.approx(heat_in, rel=1e-6)
    assert r.heat_out == pytest.approx(heat_out, rel=1e-6)


@pytest.mark.parametrize("seebeck", [5e-5, 2e-4, 6e-4])
@pytest.mark.parametrize("cold", [300.0, 790.0])
def test_best_efficiency_and_power_with_constant_properties(seebeck, cold):
    leg = N.with_(seebeck=seebeck)
    zt = leg.zt((HOT + cold) / 2)
    best = leg.max_efficiency(HOT, cold)
    assert best.efficiency == pytest.approx(te.constant_property_efficiency(zt, HOT, cold), rel=1e-6)
    assert te.device_zt(best.efficiency, HOT, cold) == pytest.approx(zt, rel=1e-5)
    resistance = leg.length / leg.conductivity / leg.area
    strongest = leg.max_power(HOT, cold)
    assert strongest.power == pytest.approx((seebeck * (HOT - cold)) ** 2 / (4 * resistance), rel=1e-6)
    assert strongest.load_resistance == pytest.approx(resistance, rel=1e-3)


def test_thomson_heat_against_the_closed_form():
    """S = S0 + a ln(T / T0) has the Thomson coefficient a, and k T'' - a j T' + j^2 / sigma = 0 has exponential solutions."""
    s0, a, sigma, kappa, length, j = 1e-4, 1.5e-4, 1e5, 2.0, 5e-3, 3e6
    leg = te.Leg(length, sigma, lambda t: s0 + a * np.log(t / 300), kappa, area=1e-6)
    beta, c = a * j / kappa, j / sigma / a
    b = (COLD - HOT - c * length) / np.expm1(beta * length)
    heat_in = -kappa * (b * beta + c) + HOT * (s0 + a * np.log(HOT / 300)) * j
    primitive = lambda t: s0 * t + a * (t * np.log(t / 300) - t)
    voltage = primitive(HOT) - primitive(COLD) - j * length / sigma
    r = leg.solve(HOT, COLD, j * 1e-6)
    assert r.heat_in == pytest.approx(heat_in * 1e-6, rel=1e-6)
    assert r.voltage == pytest.approx(voltage, rel=1e-6)
    x, t, _ = leg.profile(HOT, COLD, j * 1e-6)
    assert t == pytest.approx(HOT - b + b * np.exp(beta * x) + c * x, rel=1e-6)


def test_open_circuit_with_all_properties_changing():
    """Without a current, the heat flux is the integral of kappa dT over the length and the voltage that of S dT."""
    r = REAL.solve(HOT, COLD)
    assert r.heat_in == pytest.approx((1.5 * 500 + 900 * np.log(HOT / COLD)) / 2e-3 * 1e-6, rel=1e-4)
    assert r.heat_out == pytest.approx(r.heat_in, rel=1e-6)
    assert r.voltage == pytest.approx(1e-4 / 1.8 * (HOT ** 1.8 - COLD ** 1.8) / 300 ** 0.8, rel=1e-4)


def test_energy_is_kept_and_marching_from_the_hot_end_arrives():
    leg = REAL.with_(electrical_contact=(1e-9, 3e-9), thermal_contact=(2e-5, 5e-5))
    r = leg.solve(HOT, COLD, np.array([0.5, 2.0, 5.0]))
    assert r.heat_in - r.heat_out == pytest.approx(r.power, rel=1e-5)
    j = -2.0 / leg.area
    x, t, q = leg.profile(HOT, COLD, 2.0)
    assert t[0] == pytest.approx(HOT - 2e-5 * r.heat_in[1] / leg.area, rel=1e-6)
    assert t[-1] == pytest.approx(COLD + 5e-5 * r.heat_out[1] / leg.area, rel=1e-6)
    sigma, s, kappa = leg._properties

    def march(_, y):
        slope = (y[0] * s(y[0]) * j - y[1]) / kappa(y[0])
        return slope, j ** 2 / sigma(y[0]) + s(y[0]) * j * slope
    end = solve_ivp(march, (0, leg.length), (t[0], q[0]), rtol=1e-9, atol=1e-6).y[:, -1]
    assert end == pytest.approx([t[-1], q[-1]], rel=1e-4)


def test_thermal_contacts_with_constant_properties_at_open_circuit():
    """Three thermal resistances in series share the temperature difference."""
    leg = N.with_(thermal_contact=(1e-3, 0.5e-3))                         # the leg itself has 2.5e-3 m^2 K/W
    _, t, q = leg.profile(HOT, COLD)
    assert q == pytest.approx(500 / 4e-3, rel=1e-6)
    assert (HOT - t[0], t[-1] - COLD) == pytest.approx((125, 62.5), rel=1e-6)


def test_efficiency_limit():
    limit = REAL.efficiency_limit(HOT, COLD)
    best = REAL.max_efficiency(HOT, COLD).efficiency
    assert 0.9 * limit < best < limit
    # over a small difference there is nothing to gain
    assert REAL.max_efficiency(505, 495).efficiency == pytest.approx(REAL.efficiency_limit(505, 495), rel=1e-4)


def test_length_changes_the_power_but_not_the_efficiency_without_contacts():
    short = REAL.with_(length=REAL.length / 10)
    a, b = REAL.max_efficiency(HOT, COLD), short.max_efficiency(HOT, COLD)
    assert b.efficiency == pytest.approx(a.efficiency, rel=1e-6)
    assert b.power == pytest.approx(10 * a.power, rel=1e-3)
    lossy = {"electrical_contact": 1e-9, "thermal_contact": 1e-5}
    assert short.with_(**lossy).max_efficiency(HOT, COLD).efficiency < REAL.with_(**lossy).max_efficiency(HOT, COLD).efficiency


def test_couple_with_constant_properties():
    couple = te.Couple(N, P).with_best_areas(HOT, COLD)
    rho, kappa = np.array([1e-5, 2e-5]), np.array([2.0, 3.0])
    assert couple.first.area / couple.second.area == pytest.approx(np.sqrt(rho[0] * kappa[1] / (rho[1] * kappa[0])), rel=1e-3)
    assert couple.first.area + couple.second.area == pytest.approx(1e-5)
    zt = (4.5e-4 / np.sqrt(rho * kappa).sum()) ** 2 * 550
    assert couple.max_efficiency(HOT, COLD).efficiency == pytest.approx(te.constant_property_efficiency(zt, HOT, COLD), rel=1e-6)
    assert te.Couple(N, P).max_efficiency(HOT, COLD).efficiency < couple.max_efficiency(HOT, COLD).efficiency


def measured_leg(sample):
    """Leg of a measured material, with straight lines between the points as in the published solution."""
    tables = {}
    with open(resources.files("ThermoElectric").joinpath("tests", "data", "measured_couples.csv")) as f:
        for row in csv.DictReader(line for line in f if line[0] != "#"):
            if int(row["starrydata_id"]) == sample:
                tables.setdefault(row["property"], []).append((float(row["temperature_K"]), float(row["value"])))
    line = lambda name: lambda t: np.interp(t, *zip(*tables[name]))
    return te.Leg(3e-3, lambda t: 1 / line("resistivity")(t), line("seebeck"), line("thermal_conductivity"))


@pytest.mark.parametrize("p, n, hot, efficiency, ratio", [
    (21962, 21190, 1285, 0.1302, 0.939), (42662, 16900, 435, 0.0775, 1.034)])
def test_measured_couples_against_published_solutions(p, n, hot, efficiency, ratio):
    """Silicon-germanium and bismuth telluride, Table 2 of Ryu et al., arXiv:2210.08837, with the cold side at 300 K."""
    couple = te.Couple(measured_leg(p), measured_leg(n)).with_best_areas(hot, 300)
    assert couple.max_efficiency(hot, 300).efficiency == pytest.approx(efficiency, abs=1e-4)
    assert couple.first.area / couple.second.area == pytest.approx(ratio, rel=0.01)


def test_couple_adds_its_legs_in_any_order():
    r, swapped = te.Couple(N, P).solve(HOT, COLD, 2.0), te.Couple(P, N).solve(HOT, COLD, 2.0)
    n, p = N.solve(HOT, COLD, 2.0), P.solve(HOT, COLD, 2.0)
    assert r.voltage == pytest.approx(n.voltage + p.voltage)
    assert r.heat_in == pytest.approx(n.heat_in + p.heat_in)
    assert swapped.efficiency == pytest.approx(r.efficiency)


def test_leg_from_a_model():
    t = np.linspace(300, 900, 13)
    result = te.bulk_silicon_model().solve(t, 1e26)
    lattice = 150 * 300 / t
    leg = te.Leg.from_result(result, lattice, length=5e-3, thermal_contact=1e-5)
    assert leg.zt(t) == pytest.approx(result.zt(lattice))
    best = leg.max_efficiency(900, 300)
    low, high = te.constant_property_efficiency(result.zt(lattice)[[0, -1]], 900, 300)                 # ZT rises with temperature
    assert low < best.efficiency < high


def test_legs_can_be_sent_to_other_processes():
    copy = pickle.loads(pickle.dumps(te.Couple(REAL, P)))
    assert copy.solve(HOT, COLD, 1.0).power == te.Couple(REAL, P).solve(HOT, COLD, 1.0).power


def test_wrong_input():
    with pytest.raises(ValueError, match="warmer"):
        N.solve(300, 800)
    with pytest.raises(ValueError, match="properties are"):
        REAL.solve(900, 300)
    with pytest.raises(ValueError, match="one value for each"):
        te.Leg(1e-3, [1e5, 2e5], 1e-4, 1.0)
    with pytest.raises(ValueError, match="increasing"):
        te.Leg(1e-3, [1e5, 2e5], 1e-4, 1.0, [500, 300])
    with pytest.raises(ValueError, match="negative"):
        N.with_(electrical_contact=-1e-9)
    with pytest.raises(ValueError, match="one n-type"):
        te.Couple(N, N).solve(HOT, COLD)
    with pytest.raises(ValueError, match="properties are"):      # a strong current heats the middle above the hot side
        REAL.solve(HOT, COLD, 60.0)
