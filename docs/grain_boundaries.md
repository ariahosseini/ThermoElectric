# Barriers at grain boundaries in detail

This page looks inside `PolycrystalModel`: what the equation means, how it is solved, what happens between two barriers, and how the result depends on spacing, doping, barrier and
temperature. The [theory section](theory.md#barriers-at-grain-boundaries) has the short version.

Unless stated otherwise, the plots are for n-type silicon with 3 × 10²⁰ electrons per cm³ at 500 K and flat barriers of 0.15 eV, 5 nm wide. [Further down](#a-barrier-from-poissons-equation), the barrier is calculated:
a layer of 5 nm without dopants gives a barrier of this size. "Relative to a crystal" means the same silicon without barriers. [`examples/grain_boundary_maps.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/grain_boundary_maps.py) draws them, and
[`examples/grain_boundary_checks.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/grain_boundary_checks.py) runs the tests at the end. [`examples/grain_layers.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/grain_layers.py) draws the plots for the calculated barriers and the lifetimes.

**The main results**

- A barrier that stops slow electrons raises the Seebeck coefficient. Phonons undo this within about 11 nm in heavily doped silicon.
- The same exchange of energy brings back part of the conductivity that the barriers took away. It can only raise the conductivity, never lower it.
- A model without exchange therefore errs twice: its Seebeck coefficient is too high and its conductivity too low. The power factor comes out too high in most of the cases below.
- With exchange, no combination of spacing and doping on this page beats the best crystal without barriers.
- The boundary can be written as a lifetime at each energy for use in other codes. It gives the right conductivity and Seebeck coefficient, but not the heat that electrons conduct.
- Barriers stop mainly electrons that fly almost along them, and these carry little current. The model therefore [follows all directions of flight](#electrons-from-all-directions).
- For layers of a few atoms, [the golden rule](#weak-barriers-the-golden-rule) gives a simple rate. It fails for barriers that are thick or high enough to filter electrons.
- Height and width need not be guessed. For a thin layer between the grains, Poisson's equation gives both at every doping and temperature.

## The three ingredients

![Share of electrons that pass a barrier, conductivity of grain and boundaries against energy, and map of the energies that phonons connect](images/grain_parts.png)

Left: barriers of 5 nm; on the dotted line, the energy equals the height. Middle: $G$ and $KL$ for three distances $L$. Right: how strongly phonons connect two energies.

**The grain.** At each energy $E$ above the band edge, electrons diffuse through the grain with

$$
G(E)=\tfrac13 Dv^2\tau\left(-\frac{\partial f}{\partial E}\right)
$$

where $D$ is the density of states, $v$ the speed, $\tau$ the lifetime and $f$ the Fermi function. Its integral times $e^2$ is the conductivity of the crystal.

**The boundary.** Two sides of a boundary whose electrons differ by $\Delta$ in their electrochemical potential exchange $C\bar{\mathcal T}\Delta$ electrons, where

$$
C=\tfrac12 D\thinspace\langle|v_n|\rangle\left(-\frac{\partial f}{\partial E}\right)
$$

counts the electrons that arrive: half of them move toward the boundary, with the mean speed $\langle|v_n|\rangle$ across it. $\bar{\mathcal T}$ is the share that passes. Even an open boundary,
$\bar{\mathcal T}=1$, would then have the resistance $1/C$. That is the resistance of a contact, not of a barrier, and $G$ already describes the material on both sides. Without it, the barrier has the
resistance $1/C\bar{\mathcal T}-1/C$, or

$$
K(E)=C\thinspace\frac{\bar{\mathcal T}}{1-\bar{\mathcal T}}
$$

This textbook formula takes all directions of arrival as equally likely. The [next section](#electrons-from-all-directions) corrects $K$ for what really arrives.
Collisions inside the barrier add $w/G_b-w/G$ to $1/K$ (see the [theory section](theory.md#barriers-at-grain-boundaries)). The middle panel compares the grain with all boundaries in series, $KL$. Slow electrons are
limited by the boundaries and fast ones by the grain. The energy where the two curves cross moves down as the barriers move apart.

**The phonons.** An electron at $E$ that absorbs a phonon moves to $E+\hbar\omega$, and emission is the reverse. In equilibrium the two flows cancel. Otherwise the net flow is proportional to the
difference of the departures $\chi$ from equilibrium at the two energies:

$$
\chi^{\mathsf T}M\chi=\sum_\nu\int dE\enspace D\left(-\frac{\partial f}{\partial E}\right)W_\nu\left[\chi(E+\hbar\omega_\nu)-\chi(E)\right]^2
$$

$W_\nu$ is the rate of absorption, including the empty final states. It is the rate that also enters $\tau$, so nothing new has to be chosen. In the right panel, the two strong lines belong to the
62 meV phonon of silicon. The weaker ones belong to phonons of 12 to 59 meV. If all energies have the same $\chi$, nothing flows between them: $M\mathbf 1=0$.

Collisions with impurities keep the energy. Acoustic phonons exchange only about 11 meV at a time and are left out.

## Electrons from all directions

![Probability to pass against the angle of flight, correction of the conductance against energy, and conductivity against a direct solution](images/grain_directions.png)

*Left: barriers in a spherical valley with 0.3 electron masses. Middle: silicon with 3 × 10²⁰ cm⁻³ at 500 K. Right: a simple band with exchange of energy; the direct solution resolves positions, directions and energies.
[`examples/grain_boundary_directions.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/grain_boundary_directions.py) draws the figure.*

An electron that flies almost along a boundary has little energy in the motion across it and is reflected, even far above the barrier. Most of the current is carried by electrons that fly straight at the boundary and pass.
The textbook formula averages over the directions first, as if every electron had the same chance to pass, and therefore counts too much resistance.

**The Boltzmann equation around one boundary** gives the right $K$. Take one energy, and let $l=v_n\tau$ be the distance that an electron flies toward the boundary between two collisions. Collisions send electrons in all directions, so the
departure $\psi(z,l)$ from equilibrium at the distance $z$ from the boundary relaxes to its mean over all directions:

$$
l\thinspace\frac{\partial\psi}{\partial z}=\langle\psi\rangle-\psi
$$

Where the current pushes electrons toward the boundary at $z=0$, the solution is

$$
\psi=a-z+l+\sum_jA_j\thinspace\frac{e^{k_jz}}{1+k_jl},\qquad \left\langle\frac{l^2}{1-k_j^2l^2}\right\rangle=0
$$

The first terms are diffusion in the grain. The sum describes the layer of about one mean free path next to the boundary in which the directions adjust. Behind the boundary, $\psi$ is the same with the opposite sign. Electrons that fly away
from the boundary were reflected or have passed from the other side, which fixes $a$ and all $A_j$:

$$
\psi(0,-l)=(1-\mathcal T)\thinspace\psi(0,l)-\mathcal T\thinspace\psi(0,l)=\left[1-2\thinspace\mathcal T(l)\right]\psi(0,l),\qquad K=\frac{G}{2a}
$$

Far from the boundary only $a-z$ counts, so the boundary adds the resistance of a length $2a$ of the grain. Both $a$ and $G$ are proportional to $\tau$, which drops out. What is left is a small system of linear equations at each energy, for 32 directions and, in
ellipsoidal valleys, four orientations.

- **Opaque boundaries** need no correction, since electrons are reflected many times and arrive from everywhere. For barriers 5 nm wide, this holds at nearly all energies below the top.
- **Weak boundaries** with the reflection $R=1-\mathcal T$ become one more scattering rate, $1/\tau_b=2\langle|v_n|^3R\rangle/\langle v_n^2\rangle L$. This is also the limit of the [golden rule](#weak-barriers-the-golden-rule). If $R$ is the same for all
  directions, it is the $\tfrac32vR/L$ of Mayadas & Shatzkes, where the textbook formula gives $\tfrac43vR/L$.
- **Thin barriers, and thick ones above their top,** reflect mainly flat flight. $K$ is then up to twice as large (middle panel).

For the undoped layers of [further down](#a-barrier-from-poissons-equation), this raises the conductivity by 5 % at 100 nm and by 10 % at 20 nm. `PolycrystalModel(..., directions="random")` brings back the textbook formula.

**How far it holds.** Each boundary is treated on its own, and at one energy. In the right panel, the conductivity is within 1 % of the direct solution for the thin barrier. For the thick one it is within 6 % if the barriers are more than 1.5 mean
free paths apart, and 27 % too low at two thirds of a mean free path, where electrons fly straight from one barrier to the next.

## The equation and its solution

Count electrons at each energy. Inside the grain, what flows away along $x$ must come from other energies. At a boundary, what arrives through the grain must pass the barrier. With $x=0$ in the middle of the grain, $\chi$ is odd,
so the two sides of the boundary differ by $2\chi(L/2)$:

$$
\frac{d}{dx}\left[G\frac{d\chi}{dx}\right]=M\chi, \qquad G\left(F-\frac{d\chi}{dx}\right)=2K\chi \enspace\text{ at } x=L/2
$$

$F(E)$ is the force: 1 for an electric field, which pushes all electrons equally, and $E-E_f$ for a temperature gradient. $\chi$ is positive where electrons pile up in front of a barrier.

On a grid of energies, $G$ and $K$ are diagonal matrices and $M$ is a symmetric matrix. Three steps solve the equation:

1. With $y=G^{1/2}\chi$ and $Q^2=G^{-1/2}MG^{-1/2}$, the first line becomes $y''=Q^2y$.
2. Its odd solution is $y(x)=\sinh(Qx)\thinspace\sinh(QL/2)^{-1}\thinspace y(L/2)$.
3. The second line gives $y(L/2)=\left[Q\coth(QL/2)+2K/G\right]^{-1}G^{1/2}F$.

The flow at each energy, averaged over the grain, is $GF-(2/L)\thinspace G\chi(L/2)=\Lambda F$ with

$$
\Lambda=G-\frac2L\thinspace G^{1/2}\left[Q\coth\frac{QL}{2}+\frac{2K}{G}\right]^{-1}G^{1/2}
$$

The conductivity and the Seebeck coefficient of electrons follow as

$$
\sigma=e^2\thinspace\mathbf 1^{\mathsf T}\Lambda\mathbf 1, \qquad S=-\frac{1}{eT}\thinspace\frac{\mathbf 1^{\mathsf T}\Lambda(E-E_f)}{\mathbf 1^{\mathsf T}\Lambda\mathbf 1}
$$

The vector of ones on the right is the field, and the one on the left adds up all energies.

`PolycrystalModel.equation` returns these matrices, so you can look at every part or change one:

```python
import dataclasses
import numpy as np
import ThermoElectric as te

model = te.PolycrystalModel(te.bulk_silicon_model(), 100e-9, te.GrainBarrier(height=0.15, width=5e-9))
eq = model.equation(temperature=500, density=3e26)

conductivity = te.constants.Q * eq.response().sum()                    # S/m, the same as model.solve(500, 3e26).conductivity
lower, upper = (te.constants.Q * eq.response(x).sum() for x in ("none", "full"))
chi, flow = eq.profile(np.linspace(-50e-9, 50e-9, 101))                # departure and flow over position and energy
wider = dataclasses.replace(eq, size=300e-9).response()                # other spacings reuse the same ingredients
```

## Inside a grain

![Map of the current over energy and position with and without exchange of energy, and mean energy of the current between two barriers](images/grain_flow.png)

*Left and middle: current at each energy through two grains of 100 nm. Orange: the barriers. Right: mean energy of the electrons that carry the current.*

If electrons keep their energy, the current flows at the same energies everywhere, and slow electrons stay blocked also in the middle of the grain. With exchange, the current rises above the barrier in
front of it and sinks back behind it. In the middle of a 100 nm grain it carries 57 meV, close to the 55 meV of the crystal, and at the barrier 118 meV. Barriers 20 nm apart
leave no room for this: the energy stays above 100 meV all the way. The Seebeck coefficient is this mean energy, averaged along the way and divided by $eT$.

![Surfaces of the current and of the departure from equilibrium over energy and position](images/grain_flow_3d.png)

*The same grain as surfaces. Left: the current climbs at both ends of the grain. Right: electrons pile up in front of the barrier at the right end (blue) and are missing behind the one at the left end
(red), most of all slow ones.*

## Two limits, two bounds

**No exchange.** With $M=0$, resistances add at each energy: $\Lambda_\text{none}=\left[G^{-1}+(KL)^{-1}\right]^{-1}$.

**Full equilibration.** With very strong exchange, all energies share one level, $\chi(E,x)=u(x)$. Summed over all energies, $M$ drops out and $u=ax$ is a straight line. The boundary condition gives
$a=\mathbf 1^{\mathsf T}GF/(\mathbf 1^{\mathsf T}G\mathbf 1+L\thinspace\mathbf 1^{\mathsf T}K\mathbf 1)$, and therefore

$$
\Lambda_\text{full}=G-\frac{G\mathbf 1\mathbf 1^{\mathsf T}G}{\mathbf 1^{\mathsf T}G\mathbf 1+L\thinspace\mathbf 1^{\mathsf T}K\mathbf 1}
$$

Only the total resistances add, and the Seebeck coefficient is that of the crystal.

**Why these are bounds.** The solution is the minimum of

$$
P[\chi]=\frac1L\left\lbrace\int_{-L/2}^{L/2}\left[(F-\chi')^{\mathsf T}G(F-\chi')+\chi^{\mathsf T}M\chi\right]dx+4\chi^{\mathsf T}K\chi\Big|_{L/2}\right\rbrace
$$

over all odd $\chi(x)$, and the minimum is $F^{\mathsf T}\Lambda F$. The three terms are the losses in the grain, through phonons and at the barrier.

- The term with $M$ is never negative. Leaving it out lowers $P$ for every $\chi$, so it also lowers the minimum. That gives the lower bound, and it shows that more exchange never lowers $F^{\mathsf T}\Lambda F$.
- Any trial function lies at or above the minimum. The best one that is the same at all energies costs nothing in $M$ and gives $\Lambda_\text{full}$, the upper bound.

With $F=1$ this means $\sigma_\text{none}\le\sigma\le\sigma_\text{full}$ for the same $G$ and $K$, whatever the band, the barrier and the phonons are. The Seebeck coefficient and the power factor have no such bound.

![Conductivity, Seebeck coefficient and power factor against the distance between barriers, with the two limits](images/grain_spacing.png)

| Distance | σ: exchange (none, full) | S: exchange (none, full) |
|---|---|---|
| 20 nm | 0.25 (0.24, 0.34) | 1.99 (2.20, 1) |
| 100 nm | 0.60 (0.46, 0.72) | 1.26 (1.83, 1) |
| 1000 nm | 0.94 (0.77, 0.96) | 1.03 (1.35, 1) |

Close barriers follow the limit without exchange, distant ones that of full equilibration. The conductivity at 1 µm is still 21 % above the value without exchange, although the grain is 90 times longer than the relaxation
length. Adding resistances at each energy is therefore wrong even for large grains.

## Spacing and doping

![Maps of the power factor over spacing and doping without and with exchange, map of the rise in conductivity, and power factor at the best distance](images/grain_doping.png)

*Top: power factor relative to a crystal of the same doping. Blue is a gain, red a loss. Bottom left: how much exchange raises the conductivity. Bottom right: absolute values at the best distance between 15 nm and 1 µm.*

- **The gain shrinks and moves.** Without exchange, barriers 60 to 100 nm apart raise the power factor by 77 % at 4 × 10²⁰ cm⁻³ and by 87 % at 5 × 10²⁰ cm⁻³. With exchange, 25 % and 42 % are left, and the barriers have to be about 20 nm apart,
  two relaxation lengths.
- **At 3 × 10²⁰ cm⁻³ only 1 % is left,** and nothing below that for this barrier.
- **The conductivity gains most at light doping,** up to 78 %, where nearly all electrons are slower than the barrier and depend on phonons to cross it.
- **The crystal wins overall.** Its power factor is highest near 7 × 10¹⁹ cm⁻³, at 4.9 mW/(m K²). Barriers reach 5.4 without exchange, but only 4.3 with it.

![Surfaces of the power factor over spacing and doping without and with exchange](images/grain_power_3d.png)

*The same power factor as surfaces in absolute units. The orange line is the crystal without barriers. Exchange removes the ridge at heavy doping.*

## Height, width and temperature

![Maps of conductivity, Seebeck coefficient and power factor over spacing and height of the barrier](images/grain_barriers.png)

Higher barriers cost more conductivity than they bring in the Seebeck coefficient. At this doping the best case is a gain of 17 %, with about 0.09 eV and 18 nm.

![Map of the energy relaxation length over temperature and doping, and of the power factor over spacing and temperature, and over spacing and width](images/grain_temperature.png)

**The relaxation length** is $\lambda^2=u^{\mathsf T}Gu/u^{\mathsf T}Mu$ with $u=E-\langle E\rangle$, the energy counted from its mean in the current of the crystal. `energy_relaxation_length` returns it. In silicon between 200 and 1200 K and
from 10¹⁸ to 10²¹ cm⁻³ it lies between 10 and 27 nm, and it falls with doping. At a fixed barrier, heating makes the loss at small distances larger. This barrier brings a gain only if it repeats every 20 to 60 nm and below about 550 K: 1 % at 500 K and 15 % at 300 K.

## A barrier from Poisson's equation

`GrainBarrier` takes the height and the width as input. `GrainLayer` calculates them for a thin layer between two grains, such as undoped or amorphous silicon.

**Why a layer without dopants is a barrier.** Electrons from the doped grains spill into the layer. Their charge raises the band edge there until no more come. With one Fermi level $E_f$ everywhere, the band edge $E_c$ follows
from

$$
\frac{d}{dz}\left(\varepsilon\frac{dE_c}{dz}\right)=e^2\left[N_D(z)-n(z)\right],\qquad n(z)=\int_0^\infty\frac{D(E')\thinspace dE'}{1+\exp\left[(E'+E_c(z)-E_f)/k_BT\right]}
$$

where $z$ is the distance from the middle of the layer, $n$ the electron density and $\varepsilon$ the permittivity. The dopants $N_D$ are missing in the layer. Far away in the grains they balance the electrons, and $E_c=0$.
If the layer is another material, $E_c$ also jumps by the band offset at both faces.

![Band edge across an undoped layer, height of the barrier against the thickness of the layer, and against doping for a layer and for trapped charge](images/grain_layer_bands.png)

| Layer without dopants | Height at 1, 3 and 5 × 10²⁰ cm⁻³, 500 K | Height at 300 and 800 K, 3 × 10²⁰ cm⁻³ | Width at half height |
|---|---|---|---|
| silicon, 3 nm | 0.085, 0.145, 0.189 eV | 0.127, 0.173 eV | 2.9 nm |
| **silicon, 5 nm** | 0.115, **0.183**, 0.232 eV | 0.155, 0.226 eV | 4.7 nm |
| silicon, 8 nm | 0.146, 0.220, 0.271 eV | 0.180, 0.280 eV | 7.3 nm |
| offset 0.15 eV, 2 nm | 0.158, 0.178, 0.204 eV | 0.164, 0.200 eV | 2.0 nm |
| offset 0.15 eV, 3 nm | 0.162, 0.192, 0.224 eV | 0.171, 0.223 eV | 3.0 nm |
| offset 0.15 eV, 5 nm | 0.173, 0.215, 0.254 eV | 0.184, 0.261 eV | 5.0 nm |

- **More doping makes these barriers higher,** because more electrons spill into the layer. An offset of 0.15 eV was measured between crystalline and hydrogenated amorphous silicon.
- **The layer of 5 nm has a mean height of 0.15 eV,** which is the flat barrier of the maps above.
- **Trapped charge does the opposite.** At 3 × 10²⁰ cm⁻³, 10¹³ trapped electrons per cm² leave only 0.04 eV. The textbook formula $e^2N_t^2/8\varepsilon N_D$ assumes that they empty their surroundings completely and gives 0.006 eV.
  `GrainLayer(0, interface_carriers=1e17)` solves this case, too.
- **A layer with the doping and the bands of the grains is no barrier.** Dopants that diffuse into the layer lower it.

```python
crystal = te.bulk_silicon_model()
layer = te.GrainLayer(5e-9, scattering=[te.AcousticPhonons(), te.IntervalleyPhonons()])       # no dopants to collide with in the layer
bands = layer.bands(crystal.state(500, 3e26))                                                  # bands.height, bands.width, bands.at(z)
te.PolycrystalModel(crystal, 100e-9, layer).solve([300, 500, 800], 3e26).power_factor          # a new barrier at each temperature
```

![Power factor and conductivity against the distance between undoped layers, and best power factor against doping without and with a band offset](images/grain_layer_power.png)

Undoped layers of 5 nm, relative to a crystal with 3 × 10²⁰ cm⁻³ at 500 K:

| Distance | σ: exchange (none, full) | S: exchange (none, full) |
|---|---|---|
| 20 nm | 0.22 (0.20, 0.33) | 2.17 (2.40, 1) |
| 100 nm | 0.55 (0.41, 0.71) | 1.31 (1.97, 1) |
| 1000 nm | 0.93 (0.72, 0.96) | 1.03 (1.43, 1) |

- **At 3 × 10²⁰ cm⁻³ the power factor hardly changes.** Between 15 nm and 1 µm it is at most 3 % higher than that of the crystal, at 26 nm, and up to 6 % lower. Without exchange it would be up to 61 % higher.
- **At heavier doping a gain is left:** 17 % at 4 × 10²⁰ and 31 % at 5 × 10²⁰ cm⁻³, about 23 nm apart. Without exchange it would be 93 % and 127 %. Layers with an offset of 0.15 eV gain 3 % at 5 × 10²⁰ cm⁻³ and lose at lower doping.
- **The best crystal still wins.** The six layers of the table were compared at 300, 500 and 800 K, and at 500 K with twice as many collisions with impurities, each for 13 dopings from 3 × 10¹⁹ to 5 × 10²⁰ cm⁻³ and distances from 15 nm to 1 µm.
  With exchange, none of these 24 cases beats the best crystal. Without it, 13 seem to, by up to 73 %.
- **The details of the layer matter less.** If electrons met as many dopants in the layer as in the grains, σ at 100 nm would be 0.53 instead of 0.55, with the same Seebeck coefficient.

## The boundary as a lifetime

Many transport codes take one lifetime per energy. `PolycrystalModel.lifetimes` returns that of the crystal, $\tau$, and that of the boundaries, $\tau_b$.

![Lifetime of electrons from collisions in the crystal and from the boundaries against energy, with and without exchange, and mobility against temperature](images/grain_layer_lifetime.png)

*Undoped layers of 5 nm every 100 nm, 3 × 10²⁰ cm⁻³. Left: 500 K.*

**Without exchange,** $G$ and $KL$ are two resistances in series at each energy. Since $G$ is proportional to $\tau$, the boundaries are one more scattering rate:

$$
\frac1{\tau_b}=\frac{D\langle v_n^2\rangle}{KL}\left(-\frac{\partial f}{\partial E}\right)
$$

For random directions, a spherical band and no collisions inside the barrier, this is $\frac{4v}{3L}\frac{1-\bar{\mathcal T}}{\bar{\mathcal T}}$.

**With exchange,** the current at one energy depends on all others, so a boundary has no lifetime of its own. The current $J=\Lambda\mathbf 1$ in an electric field still defines an effective one:

$$
\frac1{\tau_b}=\frac1{\tau_\text{eff}}-\frac1\tau,\qquad \tau_\text{eff}(E)=\tau\thinspace\frac{J(E)}{G(E)}
$$

- **Below the top of the barrier, exchange makes $\tau_b$ much longer:** 8.5 fs instead of 0.1 fs at 50 meV. Phonons lift these electrons over the barrier.
- **Above the top, it makes $\tau_b$ shorter:** 45 fs instead of 98 fs at 300 meV. Slow electrons pile up in front of the barrier, and phonons pass a part of this on to the fast ones.
- **It gives exactly the conductivity and the Seebeck coefficient** of the full equation, because $\Lambda$ is symmetric: $\mathbf 1^{\mathsf T}\Lambda(E-E_f)=(E-E_f)^{\mathsf T}\Lambda\mathbf 1$.
- **It does not give the heat that electrons conduct.** That would be 64 % of the value in the crystal here, but the equation gives 83 %. A temperature gradient needs another lifetime.
- **It belongs to one structure.** Without exchange, $\tau_b$ grows in proportion to $L$. With exchange, it also depends on the phonons, the temperature and the doping, so calculate it again for each case.

```python
model = te.PolycrystalModel(te.bulk_silicon_model(), 100e-9, layer)
energy, crystal, boundary = model.lifetimes(temperature=500, density=3e26)   # eV, s, s
together = 1 / (1 / crystal + 1 / boundary)                                   # for another Boltzmann code
```

Against the direct solution of the Boltzmann equation ([tests](#tests)), $\tau_b$ with exchange is within 12 % for a model band with barriers of 0.25 eV every 80 nm. This holds from 50 to 400 meV, where $\tau_b$ changes by more than a factor of 100.

## Weak barriers: the golden rule

`BornBoundaries` treats a boundary the way the golden rule treats an [inclusion](theory.md#pores-and-inclusions). [`examples/grain_boundary_golden_rule.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/grain_boundary_golden_rule.py) draws the figure.

**Derivation.** A flat boundary with the potential $U(z)$ and the area $A$, one in every length $L$, has the matrix element $\tilde U(q)\thinspace A/V$ with $\tilde U(q)=\int U(z)\thinspace e^{iqz}dz$ and $V=AL$.
It is zero unless the momentum along the boundary stays the same. Only one final state with the same energy is left, the one with the velocity $v_n$ across the boundary reversed. The sum over final states gives the rate

$$
\frac{2\pi}{\hbar}\sum_{k'}\frac{|\tilde U(q)|^2}{L^2}\thinspace\delta(E-E') = \frac{|v_n|}{L}\thinspace R,\qquad R=\left(\frac{|\tilde U(q)|}{\hbar v_n}\right)^2
$$

An electron meets $|v_n|/L$ boundaries per second, so $R$ is the probability to be reflected. For a height $U$ and a width $w$, $\tilde U=Uw\thinspace\sin(qw/2)/(qw/2)$. Each reflection takes away $2v_n$. Weighted with the share of each
direction in the current, and with $\mathrm{Cin}(x)=\int_0^x(1-\cos t)\thinspace dt/t$, the rate in a spherical valley is

$$
\frac1{\tau_b}=\frac{\left\langle v_n^2\enspace 2|v_n|R/L\right\rangle}{\left\langle v_n^2\right\rangle}=\frac{3}{L}\thinspace\frac{U^2}{\hbar^2k^2v}\enspace\mathrm{Cin}(2kw)\enspace\longrightarrow\enspace\frac3L\thinspace\frac{(Uw)^2}{\hbar^2v}\enspace\text{ for } kw\ll1
$$

In an ellipsoidal valley, $q$ and $v_n$ follow from the mass $m_n$ across the boundary, $1/m_n=\cos^2\theta/m_l+\sin^2\theta/m_t$ for an angle $\theta$ between the valley and the normal of the boundary. Each orientation counts with its share $1/m_n$ in the
conductivity.

![Probability of reflection, lifetime from the boundaries, and map of the golden rule against the exact rate over width and height](images/grain_golden_rule.png)

*Spherical valley with 0.26 electron masses. Left: electrons that fly straight at barriers of 0.15 eV. Middle: the lifetime $\tau_b$ for the same barriers every 100 nm, in a crystal with a mean free path of 10 nm. Right: golden rule over
the exact rate for electrons of 0.1 eV. The circles mark the two barriers.*

The exact rate comes from the wave equation for $R$ and the Boltzmann equation for all positions and directions between flat, parallel boundaries. Every electron keeps its energy.

- **The limit is $U\ll\hbar^2/mw^2$.** At a quarter of that height (blue line), the golden rule gives a rate that is 5 to 13 % too low, at half of it about 20 %, for widths of 0.3 to 3 nm and energies of 0.02 to 0.3 eV. `BornBoundaries.strength`
  returns the ratio, and above one half a warning appears.
- **A thin layer may be high.** $R$ then comes out above 1 for slow electrons, but this is no contradiction: in the limit of a very thin layer, the golden rule gives exactly $R/(1-R)$, the ratio of what is reflected to what passes. For
  0.15 eV and 0.5 nm, the lifetime is within 6 %.
- **A thick barrier needs the wave equation.** For 0.15 eV and 5 nm, slow electrons are almost all reflected. The golden rule puts a zero at 0.058 eV, where $kw=\pi$, and a lifetime that is 150 times too long at 0.1 eV. It counts a single collision with
  the barrier, while the real wave decays inside.
- **`PolycrystalModel` covers both barriers.** Without exchange of energy it is within 0.3 % of the exact rate for these two, and for very weak barriers it becomes the golden rule, because it [follows all directions](#electrons-from-all-directions).
- **Random directions** (dotted lines) are right only for barriers that stop most electrons: within 1 % at 0.1 eV for the thick one. A weak barrier stops mainly electrons that fly almost along it and carry little current, so the lifetime for 0.5 nm is only
  0.5 to 0.85 times the exact one.

In silicon with 10²⁰ electrons per cm³ at 500 K, relative to the crystal:

| Barrier, distance | σ: golden rule | σ: `PolycrystalModel` | S: golden rule | S: `PolycrystalModel` |
|---|---|---|---|---|
| 0.15 eV, 0.5 nm, every 20 nm | 0.94 | 0.95 | 1.01 | 1.01 |
| 0.15 eV, 0.5 nm, every 100 nm | 0.99 | 0.99 | 1.00 | 1.00 |
| 0.15 eV, 5 nm, every 100 nm (golden rule does not apply) | 0.84 | 0.37 | 1.07 | 1.25 |

So the golden rule is enough for layers of a few atoms, and barriers that filter electrons need `PolycrystalModel`. Weak barriers hardly change the Seebeck coefficient.

```python
crystal = te.bulk_silicon_model()
thin = te.BornBoundaries(grain_size=20e-9, barrier=te.GrainBarrier(height=0.15, width=0.5e-9))
rate = thin.rate(crystal.state(500, 1e26))                                    # 1/s on state.energy
result = crystal.with_(thin).solve(temperature=500, density=1e26)             # adds to the other rates
te.born_reflection(te.GrainBarrier(0.15, 0.5e-9), energy=0.1, mass=0.26)      # R for straight flight
```

## Discs or a closed layer: the model of Minnich et al.

[Minnich et al. (2009)](https://doi.org/10.1103/PhysRevB.80.155327) also use the golden rule, for nanostructured silicon-germanium. They cover the boundary with discs of radius $r_0$ that scatter independently, because charge further away than the screening
length is not felt. `BoundaryPotential` is this model. With the potential $U_0\thinspace e^{-|z|/z_0}$ across the boundary, the two matrix elements differ only in the part along it:

$$
M_\text{disc}=\underbrace{\frac{2U_0z_0}{1+(q_zz_0)^2}}_{\tilde U(q_z)}\enspace\pi r_0^2\thinspace\frac{2J_1(q_rr_0)}{q_rr_0},\qquad
M_\text{layer}=\tilde U(q_z)\enspace(2\pi)^2\delta(\mathbf q_r)
$$

The layer allows no momentum $\mathbf q_r$ along the boundary, the disc allows up to about $2/r_0$. A wide disc becomes the layer. Both rates can be compared for the same area of boundaries: $4f/Lr_0^2$ discs per volume, turned in all directions, count like one layer across the
current in every $3L/4\pi f$. In a spherical valley the golden rule for the layer is

$$
\frac1{\tau_b}=\frac{12}{L}\thinspace\frac{(U_0z_0)^2}{\hbar^2v}\enspace\frac1{1+(2kz_0)^2}
$$

![Matrix element of a disc against the momentum along the boundary, rate of discs over that of a layer against their radius, and rates of discs and layer against energy](images/grain_discs.png)

*Values of the paper for n-type Si₀.₈Ge₀.₂: 45 meV, $r_0$ = 1 nm, $z_0$ = 2 nm, $f$ = 0.7. Spherical valley with 0.26 electron masses. [`examples/grain_boundary_discs.py`](https://github.com/ariahosseini/ThermoElectric/blob/master/examples/grain_boundary_discs.py) draws the figure.*

- **The models meet for wide discs** (middle). At 20 nm radius the discs scatter 9 to 24 % more than the layer, from their edges, and this excess falls as $1/r_0$.
- **Discs of 1 nm scatter to all sides** (left), since the wavelength is 6 to 11 nm. Their rate grows with energy at first, as $\sqrt E$, while that of the layer falls. So they scatter slow electrons less than the layer and fast ones more: 0.24 times as much at 0.02 eV
  and 3.2 times at 0.2 eV, both with the golden rule.
- **Against the exact rate of the layer** (right), the discs give 0.05 times as much at 0.02 eV, 0.9 at 0.1 eV and 1.9 at 0.2 eV. The golden rule for the layer gives 0.19, 0.53 and 0.61. A closed layer with this potential is too thick for the golden rule: its `strength` is 5.5.
- **Filtering tells them apart.** One boundary every 100 nm in Si₀.₈Ge₀.₂ with 3 × 10¹⁹ cm⁻³ at 300 K costs 1 % of the conductivity for the discs and 4.5 % for the exact layer. The Seebeck coefficient rises by 0.1 % and 2.6 %.
- **Which one fits depends on the boundary.** Discs describe separate charged spots or a potential that varies along the boundary. A layer describes a continuous barrier. For grains of 12 nm, as in the paper, the potentials of neighbouring layers would overlap, so the comparison uses 100 nm.

The paper counts states differently from `BoundaryPotential`: both spins, and all angles to the axis of the disc with the same weight. With $D(E)$ for one valley, its Eqs. 20 to 22 give 1.7 to 1.8 times the rate of the class, so a potential fitted
with one is not the same number in the other.

## How much the choices matter

The first three columns hold for 100 nm and 3 × 10²⁰ cm⁻³ and are relative to the crystal in the same row. The last one compares the best power factor over nine dopings (3 × 10¹⁹ to 5 × 10²⁰ cm⁻³) and twelve distances (15 nm to 1 µm) with that of the
best crystal. Values without exchange are in brackets.

| Case | σ | S | Power factor | Best case |
|---|---|---|---|---|
| 0.15 eV, 5 nm, 500 K | 0.60 (0.46) | 1.26 (1.83) | 0.95 (1.55) | 0.87 (1.12) |
| 0.10 eV | 0.85 (0.78) | 1.11 (1.29) | 1.05 (1.31) | 0.97 (1.04) |
| 0.20 eV | 0.31 (0.20) | 1.46 (2.55) | 0.66 (1.33) | 0.68 (1.22) |
| 3 nm wide | 0.73 (0.69) | 1.14 (1.31) | 0.96 (1.17) | 0.94 (0.96) |
| 8 nm wide | 0.55 (0.40) | 1.28 (2.02) | 0.90 (1.63) | 0.84 (1.28) |
| 300 K | 0.41 (0.32) | 1.52 (2.62) | 0.95 (2.20) | 0.66 (1.07) |
| 800 K | 0.76 (0.61) | 1.12 (1.40) | 0.96 (1.21) | 0.98 (1.12) |
| twice as many collisions with impurities | 0.70 (0.55) | 1.17 (1.64) | 0.96 (1.49) | 0.90 (1.03) |
| no collisions inside the barrier | 0.63 (0.48) | 1.26 (1.83) | 0.99 (1.59) | 0.88 (1.14) |
| random directions at the barrier | 0.58 (0.45) | 1.25 (1.82) | 0.91 (1.50) | 0.86 (1.10) |

Twice as many collisions with impurities matter because the model conducts 1.2 to 1.5 times too well at 1 to 3 × 10²⁰ cm⁻³ and 300 K (see the [validation](validation.md)). The numbers move, but exchange changes the result the same way in every row.

## Tests

![Seebeck coefficient and conductance against a quantum simulation, and rise in conductivity against a direct solution of the Boltzmann equation](images/grain_checks.png)

**A quantum simulation.** [Kim & Lundstrom (2012)](https://docs.lib.purdue.edu/nanopub/1264) simulated a wire of 300 nm with barriers of 5 nm and phonons of 20 meV. The equation in one dimension, with their mass, phonons and barriers and nothing fitted, gives these rms differences over
60 wires with barriers 20 to 300 nm apart. The points were read from their figures to 1 to 2 %.

| Version of the model | Conductance | Seebeck coefficient | Power factor |
|---|---|---|---|
| **equation** | 8 % | 3 % | 3 % |
| no exchange | 17 % | 32 % | 46 % |
| full equilibration | 15 % | 33 % | 47 % |
| sharp levels in the grains | 7 % | 8 % | 10 % |
| broad levels in the barrier too | 12 % | 6 % | 2 % |
| no exchange, broad levels in the barrier too | 9 % | 26 % | 51 % |
| no collisions inside the barrier | 23 % | 11 % | 51 % |

The Seebeck coefficient shows clearly that electrons exchange energy. The conductance alone does not: without exchange, a different treatment of the barrier fits it about as well.

**The Boltzmann equation.** The right panel isolates the effect on the conductivity. The Boltzmann equation is solved over position, direction and energy for a simple band (0.3 electron masses, 60 meV phonons, 3 × 10¹⁹ cm⁻³, 500 K). Electrons collide equally
often in both cases, and only whether optical phonons change their energy is switched. The conductivity rises by 1 to 126 %, and the equation gives the same
within three percentage points. The conductivity itself is within about 1 % for barriers 20 to 400 nm apart, with and without exchange, and 2 % too low at 5 nm.

**The grid of energies.** Phonons usually end between two points of the grid, and their electrons are shared between both. On a grid that the phonons of the simple band connect exactly, the rise is the same within 0.1 %. The net energy
that electrons lose at each energy agrees with the rates of emission and absorption.

**Poisson's equation.** Multiplied by its slope, it can be integrated once, which ties the height of a barrier to the thickness of the layer or to the trapped charge. The calculated barriers fulfil this within 0.2 %. For
electrons that collide inside them, the interface conducts within 6 % of the wave equation.

**All directions of flight.** At one energy, the boundaries add the same resistance as a solution of the Boltzmann equation for all positions and directions, within 0.3 % for barriers of 0.05 to 0.3 eV. Very weak barriers give the golden rule within
0.2 %, also in the valleys of silicon. With electrons that collide inside the barrier, too, four barriers conduct within 10 % of a solution that combines the wave equation inside with the Boltzmann equation outside.

**Measured films.** For polycrystalline silicon see the [validation](validation.md#polycrystalline-silicon).

## Collisions between electrons

Add `te.ElectronElectronCollisions()` to the crystal. They enter in two places:

- **Exchange of energy.** Each collision moves energy from one electron to another, which adds a second symmetric matrix to $M$. It leaves the total number and the total energy of the electrons alone. So these collisions
  even out differences between energies, but only phonons can bring hot electrons back to the temperature of the lattice.
- **Exchange of momentum.** An electron that is slowed down at one energy slows down others. The current at one energy then depends on the force at all others, and $G$ becomes a symmetric matrix $\mathbf G=\sqrt G\thinspace N\sqrt G$ with
  $N=(1+C)^{-1}$, where $C$ compares these collisions with all others. In a valley with two masses, $C$ also couples the currents along and across its axis.

The equation keeps its form, and so do its closed solution and the two bounds. With $\mathbf G=HH^{\mathsf T}$,

$$
\Lambda = \mathbf G-\frac2L\thinspace H\left[Q\coth\frac{QL}{2}+2H^{-1}KH^{-\mathsf T}\right]^{-1}H^{\mathsf T},\qquad Q^2=H^{-1}MH^{-\mathsf T}
$$

Without exchange of energy, the boundaries still add to the resistance of the grain, as $\Lambda=[\mathbf G^{-1}+(KL)^{-1}]^{-1}$, but the energies no longer conduct on their own. `GrainEquation.drag` holds $N$ and
`GrainEquation.conductance` holds $\mathbf G$. Collisions between electrons inside a barrier are left out. A test compares the closed form with a solution in finite differences.

```python
import ThermoElectric as te
crystal = te.bulk_silicon_model().with_(te.ElectronElectronCollisions())
te.PolycrystalModel(crystal, 50e-9, te.GrainBarrier(height=0.15, width=5e-9)).solve(500, 3e26)
```

## What is left out

- Grains are equal and in series. Each boundary acts on its own, which needs grains longer than the mean free path ([how far it holds](#electrons-from-all-directions)).
- Electrons do not exchange energy inside the barrier itself.
- Phonon drag and quantum states that span several barriers are missing.
- Collisions between electrons are not part of the results on this page. If they were infinitely fast and changed neither $G$ nor $K$, the conductivity and the Seebeck coefficient
  with undoped layers of 5 nm would change by less than 5 %. To include them, see [below](#collisions-between-electrons).
- Charge trapped at a boundary makes only small barriers at such doping ([Bachmann et al., 2012](https://doi.org/10.1103/PhysRevB.86.115320)). The flat barriers on this page stand for thin layers without dopants or of another phase.
- Calculated barriers have sharp faces. Electrons count by the local band edge, as in a uniform crystal, and the layer has the density of states and the scattering by phonons of the grains, unless you pass your own.

More in [limits](limits.md).

## Sources

- Conductivity at each energy: G. D. Mahan & J. O. Sofo, [PNAS 93, 7436 (1996)](https://doi.org/10.1073/pnas.93.15.7436); C. Jeong et al., [J. Appl. Phys. 107, 023707 (2010)](https://arxiv.org/abs/0909.5222).
- Conductance of a boundary: R. Landauer, [Philos. Mag. 21, 863 (1970)](https://doi.org/10.1080/14786437008238472); U. Sivan & Y. Imry, [Phys. Rev. B 33, 551 (1986)](https://doi.org/10.1103/PhysRevB.33.551);
  A. Popescu & P. M. Haney, [J. Appl. Phys. 115, 123701 (2014)](https://doi.org/10.1063/1.4869259).
- Electrons from all directions at a weak boundary: A. F. Mayadas & M. Shatzkes, [Phys. Rev. B 1, 1382 (1970)](https://doi.org/10.1103/PhysRevB.1.1382).
- Resistive surfaces without exchange: Yu. G. Gurevich et al., [Semiconductors 27, 566 (1993)](https://arxiv.org/abs/cond-mat/9706178).
- Trapped charge at grain boundaries: J. Y. W. Seto, [J. Appl. Phys. 46, 5247 (1975)](https://doi.org/10.1063/1.321593). Band offset of amorphous silicon, 0.15 ± 0.04 eV: J. P. Kleider et al.,
  [Appl. Phys. Lett. 92, 162101 (2008)](https://doi.org/10.1063/1.2907695).
- Minimum principles for the Boltzmann equation: J. M. Ziman, [Can. J. Phys. 34, 1256 (1956)](https://doi.org/10.1139/p56-139); D. Benin, [Phys. Rev. B 1, 2777 (1970)](https://doi.org/10.1103/PhysRevB.1.2777).
- The same kind of equation for spin-up and spin-down electrons in magnetic layers: T. Valet & A. Fert, [Phys. Rev. B 48, 7099 (1993)](https://doi.org/10.1103/PhysRevB.48.7099).
