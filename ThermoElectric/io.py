"""Read VASP output and tables of measurements."""
from pathlib import Path

import numpy as np
from scipy.interpolate import make_smoothing_spline


def read_doscar(path, volume, band_edge=None, gap_above=None, header=5):
    """Density of states from a VASP DOSCAR file.

    Parameters
    ----------
    path : str or Path
    volume : float
        Cell volume in m^3.
    band_edge : float, optional
        Energy (eV, on the file's scale) of the band edge to measure from.
    gap_above : float, optional
        Instead of ``band_edge``: find the first energy above this one at which the density of states is not zero.

    Returns
    -------
    energy : array
        eV from the band edge, starting at 0.
    dos : array
        1/(eV m^3).
    """
    with open(Path(path).expanduser()) as f:
        lines = f.readlines()
    points = int(float(lines[header].split()[2]))
    table = np.array([[float(v) for v in line.split()[:2]] for line in lines[header + 1:header + 1 + points]])
    e, d = table.T
    if band_edge is None:
        if gap_above is None:
            raise ValueError("give band_edge or gap_above")
        above = np.flatnonzero((e > gap_above) & (d > 0))
        band_edge = e[max(above[0] - 1, 0)]
    keep = e > band_edge + 1e-9
    return np.concatenate([[0.0], e[keep] - band_edge]), np.concatenate([[0.0], d[keep] / volume])


def read_eigenval(path):
    """Bands from a VASP EIGENVAL file without spin polarisation.

    Returns
    -------
    kpoints : array, shape (k, 3)
        Fractional coordinates.
    bands : array, shape (k, bands)
        Energies in eV.
    """
    with open(Path(path).expanduser()) as f:
        lines = f.readlines()
    _, nk, nb = (int(v) for v in lines[5].split())
    rows = [line.split() for line in lines[6:] if line.strip()]
    k = np.array([[float(v) for v in rows[i * (nb + 1)][:3]] for i in range(nk)])
    bands = np.array([[float(rows[i * (nb + 1) + 1 + j][1]) for j in range(nb)] for i in range(nk)])
    return k, bands


def read_measurements(path, columns, units=None, **kwargs):
    """Read a table of measurements and convert it to SI units.

    Parameters
    ----------
    path : str or Path
        Text file with one header line.
    columns : dict
        Name to column index, for example ``{"temperature": 0, "conductivity": 2}``.
    units : dict, optional
        Name to the factor that converts the column to SI.
    kwargs
        Passed to ``numpy.loadtxt`` (``delimiter=","`` for CSV files).

    Returns
    -------
    dict of arrays, sorted by temperature if there is such a column.
    """
    kwargs.setdefault("skiprows", 1)
    table = np.loadtxt(Path(path).expanduser(), ndmin=2, **kwargs)
    out = {name: table[:, i] * (units or {}).get(name, 1.0) for name, i in columns.items()}
    if "temperature" in out:
        order = np.argsort(out["temperature"])
        out = {name: v[order] for name, v in out.items()}
    return out


def smooth(x, y, at=None, stiffness=None):
    """Smoothing spline through noisy data (generalised cross-validation unless ``stiffness`` is given)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    order = np.argsort(x)
    spline = make_smoothing_spline(x[order], y[order], lam=stiffness)
    return spline(x if at is None else np.asarray(at, dtype=float))
