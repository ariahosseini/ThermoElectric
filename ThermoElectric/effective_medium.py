"""How insulating pores reduce a conductivity when transport between them is diffusive.

Multiply the matrix conductivity by the factor. The same factor applies to the electrical conductivity and to the
electronic and lattice thermal conductivities; it cancels in the Seebeck coefficient and nearly cancels in ZT.
"""
import numpy as np


def spheres(porosity, array=None):
    """Spherical pores (Maxwell): 2(1 - phi)/(2 + phi).

    ``array="cubic"`` adds the next term for a simple cubic lattice, whose pores touch at 52 %: A. S. Sangani and A. Acrivos,
    Proc. R. Soc. Lond. A 386, 263 (1983). It lowers the factor by 5 % at 48 % porosity.
    """
    p = np.asarray(porosity, dtype=float)
    if array is None:
        return 2 * (1 - p) / (2 + p)
    if array != "cubic":
        raise ValueError('array must be None or "cubic"')
    return 1 - 3 * p / (2 + p - 0.9784 * p ** (10 / 3))


def cylinders_across(porosity, array=None):
    """Parallel cylindrical pores, current perpendicular to them (Maxwell-Garnett): (1 - phi)/(1 + phi).

    ``array="square"`` or ``"hexagonal"`` gives the value for this lattice, also for pores that nearly touch: W. T. Perrins,
    D. R. McKenzie and R. C. McPhedran, Proc. R. Soc. Lond. A 369, 207 (1979).
    """
    p = np.asarray(porosity, dtype=float)
    if array is None:
        return (1 - p) / (1 + p)
    if array == "square":
        far = 0.305827 * p ** 4 / (1 - 1.402958 * p ** 8) + 0.013362 * p ** 8
    elif array == "hexagonal":
        far = 0.075422 * p ** 6 / (1 - 1.060283 * p ** 12) + 0.000076 * p ** 12
    else:
        raise ValueError('array must be None, "square" or "hexagonal"')
    return 1 - 2 * p / (1 + p - far)


def along_pores(porosity):
    """Parallel pores of any cross-section, current along them: 1 - phi. This is the upper (Wiener) bound."""
    return 1 - np.asarray(porosity, dtype=float)


def maxwell(volume_fraction, contrast):
    """Spheres whose conductivity is ``contrast`` times that of the matrix."""
    p, r = np.asarray(volume_fraction, dtype=float), np.asarray(contrast, dtype=float)
    return (r + 2 + 2 * p * (r - 1)) / (r + 2 - p * (r - 1))
