"""Measurements that ship with the package."""
from importlib import resources

import numpy as np

from .io import read_measurements

_SI_SIC = {(0, "heating"): "0pct_direction-up", (1, "heating"): "1pct_direction-up",
           (5, "heating"): "5pct_direction-up", (5, "cooling"): "5pct_direction-down"}


def path(*parts):
    """Path of a data file inside the package."""
    return resources.files("ThermoElectric").joinpath("data", *parts)


def si_sic(sic_percent=0, sweep="heating"):
    """Phosphorus-doped silicon with SiC nanoinclusions, 320 to 1220 K (smoothed measurements).

    Hosseini et al., arXiv:2110.13375. ``sic_percent`` is 0, 1 or 5; cooling data are available for 5.
    The carrier density comes from the Hall effect.

    Returns a dictionary of arrays in SI units: temperature, conductivity, seebeck, density.
    """
    try:
        name = _SI_SIC[sic_percent, sweep]
    except KeyError:
        raise ValueError(f"available samples: {sorted(_SI_SIC)}") from None
    out = read_measurements(path("si_sic", f"ExpData_SiCfrac-{name}.txt"),
                            {"temperature": 0, "conductivity": 2, "seebeck": 3, "density": 5},
                            {"conductivity": 1e3, "seebeck": 1e-6, "density": 1e26})
    out["density"] = np.abs(out["density"])
    return out


def silicon_mobility_fit(density):
    """Measured drift mobility of phosphorus-doped silicon at 300 K in m^2/(V s), density in 1/m^3.

    Fit of Masetti, Severi & Solmi, IEEE Trans. Electron Devices 30, 764 (1983), valid up to about 5e27 1/m^3.
    """
    c = np.asarray(density, dtype=float) * 1e-6
    return (68.5 + 1345.5 / (1 + (c / 9.2e16) ** 0.711) - 56.1 / (1 + (3.41e20 / c) ** 1.98)) * 1e-4


def silicon_dft():
    """Files of the density-functional calculation of silicon: paths of DOSCAR and EIGENVAL, and the cell volume (m^3)."""
    return {"doscar": path("si_dft", "DOSCAR"), "eigenval": path("si_dft", "EIGENVAL"), "volume": 2 * 19.70272e-30}


def sige_vining():
    """n-type Si0.7Ge0.3 at three doping levels, 300 to 850 K, reported by Vining, J. Appl. Phys. 69, 331 (1991).

    Returns ``{density: {"conductivity": (T, S/m), "seebeck": (T, V/K)}}``. One room-temperature density is known per
    sample. The points were read from a published plot, with an error of about 2 percent.
    """
    out = {}
    with open(path("sige", "vining_si70ge30.csv")) as f:
        rows = [line.strip().split(",") for line in f if line[0].isdigit()]
    for density, quantity, t, value in rows:
        out.setdefault(float(density), {}).setdefault(quantity, []).append((float(t), float(value)))
    return {n: {q: tuple(np.array(v).T) for q, v in d.items()} for n, d in out.items()}
