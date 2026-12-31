"""Do the two bands of silicon that cross at the X point scatter separately at an inclusion?

``SurfaceInclusions(method="waves")`` treats each band on its own, because a table of energies says nothing about the wave
functions. This script solves the same problem with them. Near X, the states of both bands are combinations of the two degenerate
states at X, so the wave has two components, and the energies become a 2 x 2 matrix that changes smoothly with k. The inclusion
shifts both components by the same energy. Takes about two minutes.
"""
import numpy as np
from scipy.ndimage import map_coordinates, spline_filter

import ThermoElectric as te
from ThermoElectric.constants import HBAR, HBAR_J, M_E, Q
from ThermoElectric.fullband import SILICON_FORM_FACTORS
from ThermoElectric.waves import _inside, _mesh, _smooth_pole

A = 5.43e-10
UNIT = 2 * np.pi / A
X = np.array([1.0, 0, 0])
RADIUS, FRACTION, CUTOFF, WIDTH = 4e-9, 0.05, 1.5, 0.02
VOLUME = 4 / 3 * np.pi * RADIUS ** 3


# ------------------------------------------------------------------ the 2 x 2 matrix, from the pseudopotential
def waves_near_x():
    """Function that returns energies (eV) and plane-wave coefficients of the two lowest conduction bands at X + k."""
    steps = np.array(np.meshgrid(*[np.arange(-4, 5)] * 3, indexing="ij")).reshape(3, -1).T
    g = steps @ np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]])
    g = g[np.sum((g + X) ** 2, axis=1) <= 22]                                         # centred at X, so the basis never changes
    d = g[:, None] - g[None]
    size = np.sum(d ** 2, axis=2)
    potential = 13.605693 * sum(v * (size == s) for s, v in SILICON_FORM_FACTORS.items()) * np.cos(np.pi / 4 * d.sum(2))

    def solve(k):
        kinetic = HBAR_J ** 2 * UNIT ** 2 / (2 * M_E * Q) * np.sum((X + k[:, None] + g) ** 2, axis=2)
        energy, wave = np.linalg.eigh(potential + kinetic[:, :, None] * np.eye(len(g)))
        return energy[:, 4:6], wave[:, :, 4:6]

    return solve


def two_band_matrix(edge, mesh=(33, 23, 23), box=(1.0, 0.6, 0.6)):
    """Coefficients (lower, upper band) of the two states at X, as a function of k in 1/m."""
    solve, mesh, box = waves_near_x(), np.array(mesh), np.array(box)
    at_x = solve(np.zeros((1, 3)))[1][0]
    k = np.stack(np.meshgrid(*[np.linspace(-b, b, n) for b, n in zip(box, mesh)], indexing="ij"), -1).reshape(-1, 3)
    parts = [solve(p) for p in np.array_split(k, 100)]
    energy, wave = np.concatenate([p[0] for p in parts]) - edge, np.concatenate([p[1] for p in parts])
    left, _, right = np.linalg.svd(np.einsum("gx,kgn->kxn", at_x, wave))
    states = left @ right                                                             # orthogonal states closest to those bands
    share = np.sum(np.einsum("gx,kgn->kxn", at_x, wave) ** 2, axis=1)
    share = share[(energy < 0.4) & near_x(k * UNIT)[:, None]].mean()
    print(f"weight of the states below 0.4 eV in the two states at X: {share:.2f}")
    matrix = np.einsum("kxn,kn,kyn->kxy", states, energy, states)
    splines = [spline_filter(matrix[:, i, j].reshape(mesh), mode="nearest") for i, j in ((0, 0), (1, 1), (0, 1))]

    def vectors(k):
        place = ((k / UNIT / box + 1) / 2 * (mesh - 1)).T
        a, d, c = (map_coordinates(s, place, mode="nearest", prefilter=False) for s in splines)
        angle = np.arctan2(2 * c, a - d) / 2
        return np.stack([-np.sin(angle), np.cos(angle)], -1), np.stack([np.cos(angle), np.sin(angle)], -1)

    return vectors


# ------------------------------------------------------------------ the wave equation with two components
def near_x(k):
    """True for wave vectors (from X) closer to X than to the other X points."""
    k = np.abs(k / UNIT)
    side = np.maximum(k[..., 1], k[..., 2])
    return (side < 0.5) & (k[..., 0] + side < 1)


def states_near_x(band, energy, points):
    s = band.surface(energy, points)
    k = band.difference(s.k, X[None] * UNIT)[:, 0]
    use = near_x(k)
    return k[use], s.weight[use], s.velocity[use], s.band[use]


def rate(band, vectors, barrier, energy, coupled):
    """Rate at which spheres stop the current, 1/s, in the full solution and in the Born approximation."""
    spacing = np.pi / np.array([8.2e9, 5e9, 5e9])
    count = 2 * np.ceil(70e-9 / spacing / 2).astype(int)
    k = _mesh(count, spacing).reshape(-1, 3)
    use = np.flatnonzero(near_x(k))
    inverse = np.linalg.inv(band.reciprocal)
    pole = []
    for n in (0, 1):
        e = band._value(n, (k[use] + X * UNIT) @ inverse)
        pole.append(_smooth_pole(energy - e, WIDTH) * 0.5 * (1 - np.tanh((e - CUTOFF) / (0.06 * CUTOFF))))
    points, share = _inside("sphere", (RADIUS,), 2 * RADIUS, spacing, np.eye(3))
    keep = np.abs(share) > 0.03
    points, share = points[keep], share[keep]
    reach = np.ptp(points, axis=0)
    steps = [np.arange(-n, n + 1) for n in reach]
    flat = points @ [(2 * reach[1] + 1) * (2 * reach[2] + 1), 2 * reach[2] + 1, 1]
    fine_k, fine_w, _, fine_n = states_near_x(band, energy, 5000)
    k_out, w, v, n_out = states_near_x(band, energy, 1000)

    def green(real, weight):
        full = np.zeros(len(k))
        full[use] = real
        g = np.fft.ifftn(full.reshape(count))[np.ix_(*[s % n for s, n in zip(steps, count)])] / np.prod(spacing)
        a, b, c = (np.exp(1j * np.outer(fine_k[:, i], steps[i] * spacing[i])) for i in range(3))
        plane = (weight[:, None, None] * a[:, :, None] * b[:, None]).reshape(len(weight), -1)
        return (g - 1j * np.pi * (plane.T @ c).reshape(g.shape)).ravel()[flat[:, None] - flat[None] + g.size // 2]

    u = np.prod(spacing) * barrier * share
    if coupled:
        mesh_c, fine_c, out_c = vectors(k[use]), vectors(fine_k), vectors(k_out)
        fine_c, out_c = np.where(fine_n[:, None] == 0, *fine_c), np.where(n_out[:, None] == 0, *out_c)
    else:                                                                             # each band keeps a component to itself
        one = np.eye(2)
        mesh_c, fine_c, out_c = (one[[0]], one[[1]]), one[fine_n], one[n_out]
    size = len(points)
    matrix = np.zeros((2, size, 2, size), complex)
    for i in (0, 1):
        for j in (0, 1):
            real = sum(p * c[:, i] * c[:, j] for p, c in zip(pole, mesh_c))
            matrix[i, :, j] = (i == j) * np.eye(size) - green(real, fine_w * fine_c[:, i] * fine_c[:, j]) * u
    wave = np.exp(1j * (points * spacing) @ k_out.T)
    wave = (out_c.T[:, None] * wave).reshape(2 * size, -1)
    t = (wave.conj() * np.tile(u, 2)[:, None]).T @ np.linalg.solve(matrix.reshape(2 * size, -1), wave)
    q = np.linalg.norm(k_out[:, None] - k_out[None], axis=2)
    born = (barrier * VOLUME * te.form_factor("sphere", (RADIUS,), np.stack([q, 0 * q, 0 * q], -1))[0] * (out_c @ out_c.T)) ** 2
    lost = np.sum((v[:, None] - v[None]) ** 2, axis=2)
    unit = np.pi / HBAR * FRACTION / VOLUME / np.sum(w * np.sum(v ** 2, axis=1))
    return unit * w @ (np.abs(t) ** 2 * lost) @ w, unit * w @ (born * lost) @ w


if __name__ == "__main__":
    cell = A / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    silicon = te.FullBand.from_function(te.silicon_pseudopotential, cell, 10.9, mesh=(32, 32, 32), energy_max=0.5, levels=4)
    vectors = two_band_matrix(silicon.edge)
    print("5 % spheres of 4 nm radius, rates in 1/ps\nbarrier  energy | two components  band by band | golden rule: same two")
    for barrier in (0.05, 0.2):
        for energy in (0.1, 0.2, 0.4):
            (full, born), (apart, born_apart) = (rate(silicon, vectors, barrier, energy, c) for c in (True, False))
            print(f"{barrier:6.2f}  {energy:6.2f}  | {full / 1e12:10.3f}  {apart / 1e12:14.3f}  | {born / 1e12:12.3f}"
                  f"  {born_apart / 1e12:8.3f}", flush=True)
