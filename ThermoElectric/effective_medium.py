"""How insulating pores reduce a conductivity when transport between them is diffusive.

Multiply the matrix conductivity by the factor. The same factor applies to the electrical conductivity and to the
electronic and lattice thermal conductivities; it cancels in the Seebeck coefficient and nearly cancels in ZT.
"""
import numpy as np


def spheres(porosity):
    """Isotropic dispersion of spherical pores (Maxwell): 2(1 - phi)/(2 + phi)."""
    p = np.asarray(porosity, dtype=float)
    return 2 * (1 - p) / (2 + p)


def cylinders_across(porosity):
    """Parallel cylindrical pores, current perpendicular to them (Maxwell-Garnett): (1 - phi)/(1 + phi)."""
    p = np.asarray(porosity, dtype=float)
    return (1 - p) / (1 + p)


def along_pores(porosity):
    """Parallel pores of any cross-section, current along them: 1 - phi. This is the upper (Wiener) bound."""
    return 1 - np.asarray(porosity, dtype=float)


def maxwell(volume_fraction, contrast):
    """Spheres whose conductivity is ``contrast`` times that of the matrix."""
    p, r = np.asarray(volume_fraction, dtype=float), np.asarray(contrast, dtype=float)
    return (r + 2 + 2 * p * (r - 1)) / (r + 2 - p * (r - 1))
