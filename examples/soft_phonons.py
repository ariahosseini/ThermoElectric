"""Do soft phonons limit the mobility of heavily doped PbTe? First-principles coupling, and scattering by two phonons at once.

    python examples/soft_phonons.py coupling        # needs GPAW with its data sets (conda-forge: gpaw), about 3 minutes
    python examples/soft_phonons.py two             # needs only ThermoElectric, about 20 seconds

``coupling`` shifts lead against tellurium, as the soft transverse optical phonon does, and looks at the band edges at L
with spin-orbit coupling. Along the valley, the gap follows sqrt(gap^2 + 4 g^2 u^2) for a shift u. This gives the energy g per
length by which the shift mixes the band edges. The shift also splits the conduction band for the two spins, like the Rashba
effect. Away from the valley axis, that splitting is about four times weaker than the mixing of the band edges suggests, because
other bands take part. So the second number of ``SoftPhonon.mixing`` comes from the splitting of the conduction band.

``two`` compares the rate for one phonon, which ``te.SoftOpticalPhonons`` uses, with that for two phonons at once, in which a
virtual state lies between the two. Kumar, Yudson & Maslov, Phys. Rev. Lett. 126, 076601 (2021), propose the second process for
SrTiO3. Here it is far weaker.
"""
import sys

import numpy as np

import ThermoElectric as te
from ThermoElectric.constants import HBAR, M_E, Q

Z, X, Y = np.ones(3) / 3 ** 0.5, np.array([1, 1, -2]) / 6 ** 0.5, np.array([1, -1, 0]) / 2 ** 0.5       # valley axis and across


# ------------------------------------------------------------------ first principles
def band_edges(shift, points, functional="PBE", lattice=6.55):
    """Two upper valence and two lower conduction states (eV) at L + points (1/Angstrom), for a shift in Angstrom."""
    from ase import Atoms
    from gpaw import GPAW, PW
    from gpaw.spinorbit import soc_eigenstates
    cell = lattice / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    atoms = Atoms("PbTe", positions=[-0.38 * shift, lattice / 2 * np.ones(3) + 0.62 * shift], cell=cell, pbc=True)
    atoms.calc = GPAW(mode=PW(350), xc=functional, kpts={"size": (6, 6, 6), "gamma": True}, txt=None,
                      occupations={"name": "fermi-dirac", "width": 0.01}, convergence={"density": 1e-5})
    atoms.get_potential_energy()
    k = [cell @ (np.pi / lattice * np.ones(3) + p) / (2 * np.pi) for p in points]
    fixed = atoms.calc.fixed_density(kpts=np.array(k), symmetry="off", nbands=24, txt=None, convergence={"bands": 18})
    n = int(round(atoms.calc.get_number_of_electrons()))
    return soc_eigenstates(fixed, n2=24, zora=True).eigenvalues()[:, n - 2:n + 2]


def coupling(functional, lattice, u=0.1, k=0.02):
    gap = np.ptp(band_edges(0 * Z, [0 * Z], functional, lattice)[0][1:3])
    for name, axis in (("along", Z), ("across", X)):
        mixed = np.ptp(band_edges(u * axis, [0 * Z], functional, lattice)[0][1:3])
        print(f"{functional}, a = {lattice} A, shift {name} the valley: gap {gap:.3f} -> {mixed:.3f} eV, "
              f"g = {np.sqrt(mixed ** 2 - gap ** 2) / (2 * u):.2f} eV/A")
    tilted = band_edges(u * (X + Z) / 2 ** 0.5, [k * (X / 2 + s * Z * 0.75 ** 0.5) for s in (1, -1)], functional, lattice)
    one, two = np.diff(tilted[:, 2:])[:, 0]
    # the splitting is a +- b, a from g_z u_z k_x and b from g_x u_x k_z, with the velocities across and along the valley
    ratio = (one - two) / (one + two) * 0.5 / 0.75 ** 0.5 * np.sqrt(0.216 / 0.037)
    print(f"  shift tilted by 45 degrees splits the conduction band by {one:.4f} and {two:.4f} eV: across / along = -{ratio:.2f}")


# ------------------------------------------------------------------ one and two phonons
S = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]], [[1, 0], [0, 1]]])                 # Pauli matrices, unit
EDGE = np.kron(S[3], S[2])                                                    # spin x (conduction, valence)
MOVE = np.array([np.kron(S[1], S[0]), -np.kron(S[0], S[0]), np.kron(S[3], S[1])])
MIX = np.array([np.kron(S[1], S[1]), -np.kron(S[0], S[1]), np.kron(S[3], S[0])])


def rates(energy, temperature=300.0, across=0.8e10, width=0.007, samples=1500, pairs=40, seed=3):
    """Mean momentum-relaxation rates (1/s) at one energy (eV) for one phonon and for two at once, by Monte Carlo integration.

    ``width`` (eV) removes virtual states in the conduction band that have the energy of the electron: those are two separate
    collisions. The default ``across`` is the full mixing of the band edges, so both rates are upper estimates.
    """
    material, rng, one = te.lead_telluride(temperature), np.random.default_rng(seed), np.eye(4)
    band, phonon = material.band, material.soft_phonon
    half = 1 / band.alpha / 2
    speed = np.sqrt(half / np.array([band.transverse_mass] * 2 + [band.longitudinal_mass]) * Q / M_E) * HBAR                # eV m
    couple = np.array([across, across, phonon.mixing[0]])[:, None, None] * MIX
    total = half + energy
    p = np.sqrt(total ** 2 - half ** 2)
    zone = 0.98e10                                                            # radius of a sphere with the volume of the zone

    def direction(n):
        d = rng.standard_normal((n, 3))
        return d / np.linalg.norm(d, axis=1)[:, None]

    def transverse(q):
        return np.eye(3) - q[:, :, None] * q[:, None, :] / np.sum(q ** 2, axis=1)[:, None, None]

    def hamiltonian(k):
        return half * EDGE + np.einsum("ni,ijk->njk", k * speed, MOVE)

    def virtual(k):
        e = np.sqrt(half ** 2 + np.sum((k * speed) ** 2, axis=1))[:, None, None]
        h = hamiltonian(k) / e
        return (one - h) / 2 / (total + e) + (one + h) / 2 * (total - e) / ((total - e) ** 2 + width ** 2)

    single = double = 0.0
    for a, b in zip(direction(pairs), direction(pairs)):
        before, after = p * a / speed, p * b / speed
        start, end = ((one + hamiltonian(k[None])[0] / total) / 2 for k in (before, after))
        q = after - before
        lost = (1 - a @ b) / pairs
        m = np.einsum("ab,ibc,cd,jda->ij", end, couple, start, couple).real / 2
        single += lost * phonon.motion(np.linalg.norm(q), temperature) * np.sum(m * transverse(q[None])[0])
        size = zone * rng.random(samples)
        q1 = direction(samples) * size[:, None]
        q2 = q - q1
        weight = zone * 4 * np.pi * size ** 2 / samples / (2 * np.pi) ** 3
        path = np.einsum("jbc,ncd,ide->njibe", couple, virtual(before + q1), couple)
        path = path + np.einsum("ibc,ncd,jde->njibe", couple, virtual(before + q2), couple)
        path = np.einsum("ab,njibc,cd->njiad", end, path, start)
        square = np.einsum("njiad,nJIad,niI,njJ->n", path, path.conj(), transverse(q1), transverse(q2), optimize=True).real / 2
        motion = phonon.motion(size, temperature) * phonon.motion(np.linalg.norm(q2, axis=1), temperature)
        double += lost / 2 * np.sum(weight * motion * square)
    front = 2 * np.pi / HBAR * band.dos_per_valley(np.array([energy]))[0]
    return front * single, front * double


def closed_integral(samples=1_000_000, seed=2):
    """Check of the integral over q1 against Kumar et al.: with constant coupling and w = s q it is 3 / (16 Q)."""
    rng = np.random.default_rng(seed)
    angle = rng.random(samples) * np.pi / 2
    r = np.tan(angle)
    d = rng.standard_normal((samples, 3))
    q1 = d / np.linalg.norm(d, axis=1)[:, None] * r[:, None]
    q2 = np.array([0, 0, 1.0]) - q1
    square = np.sum(q2 ** 2, axis=1)
    inner = (1 + np.sum(q1 * q2, axis=1) ** 2 / (r ** 2 * square)) / (r ** 2 * square)
    return np.mean(inner * 4 * np.pi * r ** 2 * np.pi / 2 * (1 + r ** 2)) / (2 * np.pi) ** 3


if __name__ == "__main__":
    task = sys.argv[1] if len(sys.argv) > 1 else "two"
    if task == "coupling":
        coupling("PBE", 6.55)
        coupling("LDA", 6.46)
    else:
        print(f"integral over the zone, relative to the closed form: {closed_integral() * 16 / 3:.3f}")
        pbte = te.lead_telluride(300)
        state = te.carrier_state(pbte, 300, 1e25)
        fitted = te.carrier_state(pbte.with_(acoustic_deformation_potential=22, valence_deformation_potential=22), 300, 1e25)
        for energy in (0.03, 0.08, 0.2):
            both = [r / 1e12 for r in rates(energy)]
            needed = [np.interp(energy, s.energy, te.AcousticPhonons().rate(s)) / 1e12 for s in (state, fitted)]
            print(f"{energy} eV: one soft phonon {both[0]:.2f}, two at once {both[1]:.3f}, "
                  f"missing in the model about {needed[1] - needed[0]:.1f} per ps")
