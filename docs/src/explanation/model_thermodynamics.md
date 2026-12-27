# Thermodynamics and EOS

## Gas densities

The density of the gas mixture is calculated using Amagat's additive volume law to combine the densities of the individual components. You can read more about the validity and usage of this formulation here: [magyar_eos_2014, bradley_experimental_2018, magyar_mixing_2013, magyar_ethane_2015](@citet).

The mass mixing ratio $q_j$ of each species $j$ is converted from its volume mixing ratio $x_j$ via $q_j = x_j \mu_j / \mu$.

The mixture density is then found from
```math
\frac{1}{\rho_\text{mix}} = \sum_j \frac{q_j}{\rho_j(T,p)}
```
That is, the *specific volumes* of the individual components are added and weighted by their mass fraction, with every component's density $\rho_j$ evaluated at the full mixture temperature and total pressure (**not its own partial pressure**).

Densities of individual gas components are calculated using one of several equations of state:

* The **Van der Waals** equation of state is the default for most gases, accounting for intermolecular attractions and excluded volume [Kontogeorgis_TakingAnot_2019](@citep).
* **AQUA** is implemented as the EOS for water across a wide range of pressures and temperatures, including supercritical states [haldemann_aqua_2020](@citep).
* The [chabrier_eos_2019](@citet) EOS is used for hydrogen.
* For any gas not covered by the above, AGNI falls back to the ideal gas EOS: $\rho = p \mu / (R T)$.

The ideal gas approximation is accurate at low pressures and high temperatures; deviations become important at conditions found deep in the atmospheres of sub-Neptune exoplanets or near phase boundaries.

Real-gas equations of state are tabulated in $(T, \log_{10}p)$ space and interpolated at runtime. Evaluating a tabulated EOS exactly at a phase boundary is numerically discontinuous, since the table will transition abruptly from vapour- and condensate-values for density. AGNI handles this with a configurable scheme (`phs_method`) that either evaluates the table directly, falls back to the ideal-gas law on the condensed side, or uses a 'metastable EOS' approach which evaluates the EOS at a small distance (in $\log_{10}p$ space) from the saturation curve and extrapolates smoothly into the vapour region, so that the resulting density remains numerically well-behaved and differentiable.

The mean molecular weight of the mixture is the mole-fraction-weighted average of the individual gas molecular weights $\mu_j$:
```math
\mu = \sum_j x_j \, \mu_j
```

## Heat capacity

The molar heat capacity at constant pressure $c_p$ determines how much energy is required to raise the temperature of the gas. Its value increases with temperature as rotational and vibrational degrees of freedom in polyatomic molecules become accessible[pierrehumbert_book_2010](@citep). AGNI therefore implements temperature-dependent $c_p(T)$ using tabulated experimental data from the JANAF thermochemical tables [JANAF](@citep), accessed by interpolation.

The heat capacity of the gas mixture is the mass-mixing-ratio-weighted sum of the per-species values:
```math
c_{pm} = \sum_j q_j \, c_{p,j}(T)
```

## Thermal conductivity

Molecular thermal conduction follows Fourier's law. It is negligible in the lower atmosphere but becomes the main way to move heat where the gas is optically thin.

The conductivity of the mixture is combined from mole fractions $x_j$ with the Wassiljewa rule and the Mason-Saxena coefficients [poling_properties_2001](@citep),
```math
\kappa_\text{mix} = \sum_i \frac{x_i \kappa_i}{\sum_j x_j \Phi_{ij}}, \qquad
\Phi_{ij} = \frac{\left[1 + (\eta_i/\eta_j)^{1/2} (M_j/M_i)^{1/4}\right]^2}{\left[8 (1 + M_i/M_j)\right]^{1/2}} .
```

The conductivity of each gas uses the Eucken relation [poling_properties_2001](@citep),
```math
\kappa_j = \eta_j \left( c_{v,j} + \frac{9}{4} \frac{R}{M_j} \right),
```
with $c_{v,j} = c_{p,j} - R/M_j$ per unit mass. For monatomic gases this reduces to $\kappa_j = \tfrac{15}{4} (R/M_j) \, \eta_j$, which AGNI uses directly.

The viscosity of each gas $j$ is taken from first-order Chapman-Enskog theory for the Lennard-Jones (12-6) potential,
```math
\eta_j = \frac{5}{16} \frac{\sqrt{\pi m_j k_B T}}{\pi \sigma_j^2 \, \Omega^{(2,2)*}(T/\varepsilon_j)},
```
where $m_j$ is the molecular mass, $\sigma_j$ the collision diameter, $\varepsilon_j$ the well depth (in K), and $\Omega^{(2,2)*}$ the reduced collision integral, evaluated with the empirical fit of [neufeld_collision_1972](@citet). The Lennard-Jones parameters are taken from the [GRI-Mech 3.0 transport file](http://combustion.berkeley.edu/gri-mech/version30/files30/transport.dat).

Gases missing from GRI-Mech are treated as a hard sphere of diameter 2 Å with $\Omega^{(2,2)*} = 1$.  No laboratory reference exists for atomic hydrogen, so its conductivity scales close to $T^{0.7}$, the exponent commonly used for thermospheres [watson_dynamics_1981](@citep). Dipole moments are ignored, so polar gases are less accurately treated.

## Saturation pressure and condensation

The saturation partial pressure $p^\text{sat}(T)$ defines the coexistence curve between vapour and condensate phases. The **Clausius–Clapeyron relation** describes how the saturation pressure varies with temperature along the phase coexistence curve:
```math
\frac{d p^\text{sat}}{d T} = \frac{p^\text{sat} L(T)}{R T^2}
```
where $L(T)$ is the molar latent heat of the relevant phase change. Integrating this from a known reference point gives the saturation curve.

The reference point is anchored using the Antoine equation,
```math
\log_{10}\!\left(\frac{p^\text{sat}}{\text{bar}}\right) = A - \frac{B}{T + C}
```
with coefficients from NIST, evaluated within the Antoine equation's valid temperature range.

Antoine coefficients are less readily available for refractory condensate species (e.g. Fe, FeO, MgO, Ti, TiO, TiO$_2$, VO). Their saturation curves are instead compiled from the fits tabulated by [woitke_chemistry_2018](@citet), which collates saturation-vapour-pressure relations for condensates relevant to rock-vapour and dust-forming atmospheres from a range of sources (their Table D2).

### Saturation of CO$_2$, NH$_3$, SO$_2$, CH$_4$, O$_2$ and H$_2$S

For these gases AGNI replaces the curve in the data files when it loads them, because the curves in the files are wrong by up to a factor of 4 near the critical point, and because the curve over ice needs the heat of sublimation. Over liquid it uses the ancillary equations of CoolProp [bell_coolprop_2014](@citep),
```math
\ln\!\left(\frac{p^\text{sat}}{p_\text{crit}}\right) = \frac{T_\text{crit}}{T} \sum_i n_i \left(1 - \frac{T}{T_\text{crit}}\right)^{k_i}
```
Over ice it uses the fits $\ln(p^\text{sat}/\text{bar}) = \sum_i A_i \, T^{-i}$ of [fray_sublimation_2009](@citet), multiplied by a constant factor so that the 2 curves meet at the triple point. The slope changes there, because ice also needs the heat of melting.

### Saturation of S$_2$

The S$_2$ data end at 717.15 K, where they follow Eq. 5 of [zahnle_hazes_2016](@citet). The critical point of sulfur is much hotter, at 1313 K and 182 bar [rau_sulphur_1973](@citep). When AGNI loads S$_2$, it continues the curve over liquid sulfur up to this temperature, with $T$ in K:
```math
\ln\!\left(\frac{p^\text{sat}}{\text{bar}}\right) = 38.848 - \frac{15581.7}{T} - 3.1234 \, \ln T \qquad (800 \leq T \leq 1313)
```
This is a fit within 0.07% to the reaction 2 S(l) = S$_2$(g) in the JANAF tables [JANAF](@citep). A cubic polynomial in $1/T$ connects it to the data between 717.15 K and 800 K, without a step in pressure or slope.

Condensation must not end abruptly at the critical point. At 1313 K the curve is at 95 bar. A layer with more S$_2$ than this would keep all of it just above 1313 K and lose the excess just below. A column that cools past this point can have no steady state in between, and the solver then does not converge. AGNI therefore fades out the condensation of S$_2$: between 1263 K and 1313 K, the saturation pressure rises from 67 bar to 10000 bar, with $\ln p^\text{sat}$ linear in $T$. S$_2$ rain can evaporate only in layers colder than 1263 K. A hotter layer that does not condense S$_2$ itself removes the rain, as layers above the critical point do for other gases. This is a numerical rule, not a measured property of sulfur.

The curve treats S$_2$ as the only sulfur gas and as an ideal gas. Real sulfur vapour also holds S$_3$ to S$_8$. S$_2$ is only 3% of the saturated vapour at 718 K and 60% at 1273 K [rau_vapour_1973](@citep), so the curve of S$_2$ alone places the base of a sulfur cloud at too high a temperature. The option `sulfur_vapour` replaces this curve by one for the whole vapour (see [Sulfur vapour S2 to S8](@ref)). The S$_2$ data hold no latent heat, so the condensation of S$_2$ releases no heat in AGNI.

## Sulfur vapour S2 to S8

Sulfur gas is a mixture of the molecules S$_2$ to S$_8$, which react with each other. Hot, thin gas is S$_2$. Cold or dense gas is mostly S$_6$ to S$_8$. With `physics.sulfur_vapour = true`, AGNI calculates this equilibrium in every layer. Without the option, all sulfur gas is S$_2$.

The gas named `S2` then stands for the whole vapour. Its mole fraction $x$ counts all sulfur atoms of the vapour as S$_2$, so $x$ does not change when S$_2$ becomes S$_8$, and it stays constant with height below a sulfur cloud. The equilibrium of $k/2$ S$_2$ = S$_k$ sets the partial pressures
```math
p_k = K_k(T) \, p_2^{k/2}, \qquad \sum_{k=2}^{8} \left( 1 + \frac{k}{2} \, \frac{1-x}{x} \right) p_k = p
```
The constants $K_k(T)$ come from the heat capacities, enthalpies and entropies of [rau_vapour_1973](@citet). The second equation says that the sulfur molecules and the other gases add up to the total pressure $p$. AGNI solves it for $p_2$ in each layer. With $A = \sum_k (k/2) \, p_k$, the pressure that the same atoms would have as S$_2$, the number of true molecules per molecule of the stored gas is
```math
n = \frac{x \, p}{A} \leq 1
```

The reactions change these quantities:

- **Density and height.** A gas with fewer molecules is denser. Its mean molar mass is $\mu / n$, and the scale height is smaller by the factor $n$. A real-gas mixture keeps its equations of state, and only the volume of the sulfur changes.
- **Heat capacity.** Warm gas breaks S$_8$ into S$_2$, which takes up heat. The heat capacity holds this heat of reaction.
- **Adiabat.** With $\delta = 1 + (\partial \ln n / \partial \ln T)_p$, which counts the molecules that form on heating, the dry adiabatic gradient is
```math
\nabla_\text{ad} = \delta \, \frac{p}{T \, \rho \, c_p} = \frac{R \, n \, \delta}{C_p}
```
  The second form holds for an ideal gas, with the heat capacity $C_p$ per mole of the stored gas. For example, a gas with $x = 0.58$ in N$_2$ at 900 K and 2 bar has $n = 0.74$ and a gradient of 0.07. The same gas with S$_2$ alone has a gradient of 0.24.
- **Speed of convection.** At constant pressure the density of a warm parcel falls by $\delta$ times its relative excess of temperature. The buoyancy in the mixing-length theory therefore takes the factor $\delta$.
- **Condensation of sulfur.** The vapour over liquid sulfur has the measured total pressure of [peng_sulfur_2001](@citet), times the fugacity coefficient of the vapour from the Peng-Robinson equation, since the gas here is an ideal mixture. Below 389.5 K the pressure falls with the slope of the solid, Eq. 4 of [zahnle_hazes_2016](@citet). Between 1263 K and 1313 K the condensation fades out by the rule above. At the ground, sulfur condenses until its vapour is saturated, or liquid sulfur evaporates until the vapour is saturated or no liquid is left. The gas and the liquid together keep the mass of sulfur, also where rain of water changes the mean molar mass of the gas.
- **Condensation of other gases.** A gas with mole fraction $x_j$ has the partial pressure $x_j \, p / n$, so water condenses at a higher temperature than it would beside S$_2$ alone.
- **Radiation.** Only the S$_2$ molecules absorb light. AGNI has no opacity data for S$_3$ to S$_8$, so the calculated fluxes leave out the light that these molecules would absorb.

The output file holds $n$ as `sulfur_n` and the share of the sulfur atoms that is in S$_2$ as `sulfur_S2`. The variable `mmw` is the true mean molar mass $\mu / n$, and `x_gas` holds the mole fractions $x$ of the stored gas.

**Limits.** The constants are fits to vapour densities at 1273 K and below; hotter gas is an extrapolation. The mixture is ideal: the vapour densities of pure sulfur measured by [rau_vapour_1973](@citet) are up to 15% higher between 5 and 30 atm, and 66% higher at 144 atm. The option needs the Schwarzschild criterion, because the gradient of $\mu / n$ in a rising parcel is that of its surroundings. It cannot run with equilibrium chemistry, which forms its own S$_3$ to S$_8$, with the latent heat of sulfur, or with partial pressures (`p_dict`) as the input. The prescribed profiles leave out all latent heat when sulfur can condense. Rain that evaporates in a layer uses the $n$ of the layer before the evaporation, so water can end slightly below saturation there. The heat capacities of sulfur always depend on temperature, also with `thermo_funct = false`. All sulfur molecules have the collision diameter of S$_2$ at the exobase.

## Latent heat

The latent heat $L(T)$ is the enthalpy difference between the vapour and condensate phases at constant pressure. $L$ decreases with increasing temperature and vanishes at the critical point $T_\text{crit}$, where the liquid and vapour phases become indistinguishable.

AGNI implements temperature-dependent $L(T)$ via tabulated empirical reference data. Sources are:
- Water: [IAPWS95](@citep) and [feistel_ice_2006](@citep) (below the triple point)
- CO$_2$, NH$_3$, SO$_2$, CH$_4$, O$_2$ and H$_2$S: fits to the equations of state that give the saturation curve over liquid. Over ice, $L$ follows from the slope of the ice curve (Clapeyron equation), with a correction for the volume of the real vapour that is proportional to its pressure.
- Other species: [coker_thermo_2007](@citep)

For gases not covered by these data, $L = 0$ is assumed (i.e. their phase changes release no heat). Data are interpolated at runtime.

See [Composition and chemistry](@ref) for how these thermodynamic properties are applied to the condensation and phase-change scheme.

## Bibliography for this page

```@bibliography
Pages = [@__FILE__]
Canonical = false
```
