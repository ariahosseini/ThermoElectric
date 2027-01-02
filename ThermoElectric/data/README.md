# Data

Load these with `ThermoElectric.datasets`, which converts them to SI units.

| Folder | Content | Source |
|---|---|---|
| `si_sic` | Resistivity, conductivity, Seebeck coefficient and Hall carrier density of P-doped Si with 0, 1 and 5 % SiC, 320–1220 K, smoothed | Hosseini et al., arXiv:2110.13375 |
| `si_dft` | VASP `DOSCAR` and `EIGENVAL` of silicon | made for the 2021 papers |
| `si_pseudopotential` | Density of states and velocity of the three valence bands of silicon | calculated by `examples/silicon_valence_band.py` with the pseudopotential of Cohen & Bergstresser, Phys. Rev. 141, 789 (1966) |
| `si_luttinger` | Mass of holes in silicon that enters the Hall effect, averaged over the three valence bands with spin-orbit coupling | calculated by `examples/silicon_hole_hall_mass.py` from measured band parameters |
| `phonons` | Phonons in silicon and in silicon-germanium with 20 and 30 % germanium, in groups of one branch and a narrow range of frequencies: frequency, wave number, group velocity, number of states, density of states (integral 1), and mean free path in nm at 300–1300 K | calculated by `examples/phonon_spectra.py` with phono3py (Togo, Chaput & Tanaka, Phys. Rev. B 91, 094306 (2015)), from the forces in its example for silicon; silicon-germanium by `examples/alloy_phonons.py` from the forces of silicon and germanium in the database of [AlmaBTE](https://almabte.bitbucket.io/database/) (Carrete et al., Comput. Phys. Commun. 220, 351 (2017)) |
| `sige` | Conductivity and Seebeck coefficient of n-type Si₀.₇Ge₀.₃ at three doping levels | Vining, J. Appl. Phys. 69, 331 (1991), read from Fig. 5 of Hosseini et al., Nanomaterials 11, 2591 (2021), with an error of about 2 % |
| `published_2021` | Grain-boundary and SiC-inclusion lifetimes of the 2021 silicon model, averaged at equal energy | calculated for Hosseini et al., arXiv:2110.13375 |
