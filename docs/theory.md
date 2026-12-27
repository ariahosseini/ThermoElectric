# Theory

Energies $E$ are measured from the band edge. $N_1(E)$ is the density of states of **one valley and one spin**, because
most scattering keeps both.

## Transport coefficients

In the relaxation-time approximation every coefficient follows from one function, the contribution of each energy to the
current:

$$
\Sigma(E) = \tfrac13\, D(E)\, v^2(E)\, \tau(E), \qquad
\mathcal L_n = \int \Sigma(E)\,(E-\mu)^n \left(-\frac{\partial f}{\partial E}\right) dE
$$

$$
\sigma = e^2 \mathcal L_0, \qquad
S = \mp\frac{1}{eT}\frac{\mathcal L_1}{\mathcal L_0}, \qquad
\kappa_e = \frac1T\left(\mathcal L_2 - \frac{\mathcal L_1^2}{\mathcal L_0}\right)
$$

$D$ is the density of states of all valleys and both spins. The Seebeck coefficient is negative for electrons. The Fermi
level $\mu$ follows from the carrier density. Rates of different mechanisms are added at each energy
(`TransportModel`).

## Bands

`EllipsoidalBand` describes equivalent valleys with $E(1+\alpha E) = \hbar^2k_l^2/2m_l + \hbar^2k_t^2/2m_t$. Two averages
of the masses matter:

- density of states: $m_d = (m_l m_t^2)^{1/3}$ per valley,
- conductivity: $3/m_c = 1/m_l + 2/m_t$, the average of $v^2$ over all directions and valleys.

For silicon these are 0.33 and 0.26 $m_e$. `TabulatedBand` takes $D(E)$ and the root-mean-square velocity from a
first-principles calculation. The velocity must be averaged over the whole energy surface; a slope along one line of the
Brillouin zone gives the velocity in that direction only.

## Phonons

**Acoustic** (`AcousticPhonons`): $\dfrac1\tau = \dfrac{2\pi}{\hbar}\dfrac{D_A^2 k_BT}{\rho u^2}N_1(E)$.

**Intervalley** (`IntervalleyPhonons`): absorption and emission of phonons $\hbar\omega$ into $Z$ valleys,

$$
\frac1\tau = \frac{\pi (D_tK)^2 Z}{\rho\,\omega}\left[n\,N_1(E+\hbar\omega)\frac{1-f(E+\hbar\omega)}{1-f(E)}
 + (n+1)\,N_1(E-\hbar\omega)\frac{1-f(E-\hbar\omega)}{1-f(E)}\right].
$$

The silicon constants are those of Jacoboni & Reggiani, Rev. Mod. Phys. 55, 645 (1983).

## Ionized impurities

An impurity of charge $Ze$ has the screened potential

$$
V(q) = \frac{Ze^2}{\varepsilon_r\varepsilon_0}\,\frac{1}{q^2+G(q)/L^2},\qquad
\frac{1}{L^2} = \frac{e^2}{\varepsilon_r\varepsilon_0}\int D(E)\left(-\frac{\partial f}{\partial E}\right)dE .
$$

$L$ contains the density of states of **all** valleys, since all of them screen. $G(q)$ comes from the Lindhard function at
finite temperature (random-phase approximation, RPA); $G=1$ is Thomas–Fermi screening.

`IonizedImpurities` finds the cross-section from the phase shifts $\delta_l$ of the radial Schrödinger equation,

$$
\sigma_{tr} = \frac{4\pi}{k^2}\sum_l (l+1)\sin^2(\delta_l-\delta_{l+1}),\qquad \frac1\tau = N_I\,v\,\sigma_{tr},
$$

following Sanborn, Allen & Mahan, Phys. Rev. B 46, 15123 (1992). With `method="born"` it uses the Born approximation.
`friedel_sum` returns the charge that the carriers screen according to the phase shifts; for a consistent potential it is
near 1.

Closed forms are available for quick estimates and as limits. All are in SI units:

| Function | Limit | Rate |
|---|---|---|
| `strongly_screened_rate` | $kL\ll1$ | $\frac{2\pi}{\hbar}N_I\left(\frac{e^2L^2}{\varepsilon_r\varepsilon_0}\right)^2N_1(E)$ |
| `brooks_herring_rate` | Born, Thomas–Fermi | the above times $2\left[\ln(1+\gamma)-\frac{\gamma}{1+\gamma}\right]/\gamma^2$, $\gamma=4k^2L^2$ |
| `conwell_weisskopf_rate` | no screening | Lundstrom, *Fundamentals of Carrier Transport* |

## Alloy disorder

$\dfrac1\tau = \dfrac{3\pi^3}{8\hbar}\,x(1-x)\,U_A^2\,\dfrac{a^3}{4}\,N_1(E)$, after Harrison & Hauser, Phys. Rev. B 13, 5347
(1976). Papers use different prefactors, so an alloy potential $U_A$ belongs to the expression it was fitted with.

## Inclusions and pores

`SphericalInclusions` and `CylindricalInclusions` match the wave function at the surface and sum all partial waves. That is
exact for one inclusion with a sharp barrier or well of any height. Each inclusion scatters independently, so keep the
volume fraction small.

For a barrier much higher than the electron energy and a pore much larger than the wavelength, the result tends to a
geometric limit that holds for any convex shape:

$$
\tau = \frac{4\,l_c}{\phi\,v},\qquad l_c = \frac{\text{volume}}{\text{surface}}\qquad(\texttt{ConvexPores}).
$$

`BornInclusions` uses form factors and holds for weak barriers only, $U \ll \hbar v/a$ for fast carriers. It warns you
beyond that range; `born_validity` gives the number.

## Grain boundaries

`GrainBoundaries` limits the mean free path to the grain size. With a reflection probability it uses the weak-scattering
limit of Mayadas & Shatzkes, Phys. Rev. B 1, 1382 (1970). `BoundaryPotential` uses the disc model of Minnich et al.,
Phys. Rev. B 80, 155327 (2009). `trap_barrier` estimates the height of the barrier.

## Volume taken by pores

Between pores that are farther apart than the mean free path, transport is diffusive. Pores then multiply $\sigma$,
$\kappa_e$ and the lattice thermal conductivity by the same factor (`effective_medium`):

| Geometry | Factor |
|---|---|
| spherical pores | $2(1-\phi)/(2+\phi)$ |
| parallel cylinders, current across | $(1-\phi)/(1+\phi)$ |
| parallel pores, current along | $1-\phi$ |

## Energy filtering

`ideal_filtering` removes every carrier below a threshold from the integrals $\mathcal L_n$. No structure does this
perfectly, so the result is an upper bound for a given doping and temperature.
