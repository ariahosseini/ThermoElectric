"""Make ThermoElectric/data/si_luttinger/hall_mass.csv: the mass of holes in silicon that enters the Hall effect.

The three upper valence bands from the k.p model of Luttinger & Kohn with spin-orbit coupling, which decides the curvature of the
bands below about 0.1 eV. Measured parameters 4.285, 0.339 and 1.446, as listed in arXiv:2201.06181, and a splitting of 44 meV.
The mass is the average over the three bands at each energy, see ``ThermoElectric.Band.hall_mass``.
Run it from any folder; it takes a few seconds.
"""
from pathlib import Path

import numpy as np

from ThermoElectric.constants import HBAR_J, M_E, Q

GAMMA, SPLITTING, TOP = (4.285, 0.339, 1.446), 0.044, 0.5
OUT = Path(__file__).parents[1] / "ThermoElectric" / "data" / "si_luttinger" / "hall_mass.csv"


def hamiltonian():
    """C and S in H(k) = sum_ab C[a, b] k_a k_b + S, for the states (spin up, down) x (X, Y, Z), eV and m."""
    unit = HBAR_J ** 2 / (2 * M_E) / Q
    g1, g2, g3 = GAMMA
    same, other, mixed = -(g1 + 4 * g2) * unit, -(g1 - 2 * g2) * unit, -6 * g3 * unit
    c = np.zeros((3, 3, 3, 3))
    for i in range(3):
        for a in range(3):
            c[a, a, i, i] = same if a == i else other
            if a != i:
                c[i, a, i, a] = c[a, i, i, a] = mixed / 2
    spin = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    levi = np.array([[[(i - j) * (j - k) * (k - i) / 2 for k in range(3)] for j in range(3)] for i in range(3)])
    orbit = SPLITTING / 3 * sum(np.kron(spin[a], -1j * levi[a]) for a in range(3))
    return np.array([[np.kron(np.eye(2), c[a, b]) for b in range(3)] for a in range(3)]), orbit


def holes(k):
    """For each of the three bands at k (1/m): energy from the band edge (eV), velocity (m/s) and inverse mass tensor (1/kg)."""
    c, orbit = hamiltonian()
    value, state = np.linalg.eigh(np.einsum("abij,na,nb->nij", c, k, k) + orbit)
    slope = 2 * np.einsum("nim,abij,nb,njl->naml", state.conj(), c, k, state, optimize=True)
    bend = 2 * np.einsum("nim,abij,njm->nabm", state.conj(), c, state, optimize=True).real
    out = []
    for pair in ((5, 4), (3, 2), (1, 0)):                                           # two spins each
        velocity = np.mean([slope[:, :, p, p].real for p in pair], axis=0)
        gap = value[:, pair[:1]] - value
        gap[:, pair] = np.inf
        mixing = [2 * np.einsum("nam,nbm,nm->nab", slope[:, :, p], slope[:, :, p].conj(), 1 / gap).real for p in pair]
        inverse = np.mean([bend[..., p] + m for p, m in zip(pair, mixing)], axis=0)
        energy = SPLITTING / 3 - value[:, pair].mean(axis=1)
        out.append((energy, -velocity * Q / HBAR_J, -inverse * Q / HBAR_J ** 2))
    return out


def main(directions=24, steps=60):
    c, wc = np.polynomial.legendre.leggauss(directions)
    phi = (np.arange(directions) + 0.5) * np.pi / directions                           # k and -k are equal
    s = np.sqrt(1 - c ** 2)
    ray = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.outer(c, np.ones_like(phi))], -1).reshape(-1, 3)
    solid = np.repeat(wc, directions)
    reach = 7e9 * np.linspace(0, 1, steps + 1)[1:] ** 1.5
    energy = np.append(1e-4, np.linspace(0, np.sqrt(TOP), 51)[1:] ** 2)
    top, below = np.zeros_like(energy), np.zeros_like(energy)
    for n, w in zip(ray, solid):
        for e, v, inverse in holes(reach[:, None] * n):
            square = np.sum(v ** 2, axis=1)
            turning = (square * np.trace(inverse, axis1=1, axis2=2) - np.einsum("na,nab,nb->n", v, inverse, v)) / 2
            weight = reach ** 2 / np.abs(v @ n)                                       # states per energy and solid angle
            inside = (energy >= e[0]) & (energy <= e[-1])
            for total, y in ((top, weight * turning), (below, weight * square)):
                total += w * np.where(inside, np.interp(np.sqrt(energy), np.sqrt(np.maximum(e, 0)), y), 0)
                total += w * np.where(energy < e[0], y[0] * (energy / max(e[0], 1e-9)) ** 1.5, 0) * (e[0] < 1e-3)
    mass = below / top / M_E
    OUT.parent.mkdir(exist_ok=True)
    np.savetxt(OUT, np.column_stack([energy, mass]), delimiter=",", header="E_eV,m_H_m_e", comments="", fmt="%.5g")
    print(len(energy), "rows in", OUT)


if __name__ == "__main__":
    main()
