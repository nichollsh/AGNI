# Thermodynamics and EOS

AGNI calculates the density of each gas at the temperature and total pressure of the layer. The composition determines how much each gas contributes to the mixture density and heat capacity.

## Gas densities

The density of the gas mixture is calculated using Amagat's additive volume law to combine the densities of the individual components. You can read more about the validity and usage of this formulation here: [magyar_eos_2014, bradley_experimental_2018, magyar_mixing_2013, magyar_ethane_2015](@citet).

The mass mixing ratio $q_j$ of each species $j$ is converted from its volume mixing ratio $x_j$ via $q_j = x_j \mu_j / \mu$.

The mixture density is then found from
```math
\frac{1}{\rho_\text{mix}} = \sum_j \frac{q_j}{\rho_j(T,p)}
```
That is, the *specific volumes* of the individual components are added and weighted by their mass fraction, with every component's density $\rho_j$ evaluated at the full mixture temperature and total pressure (**not its own partial pressure**).

The mean molecular weight of the mixture is the mole-fraction-weighted average of the individual gas molecular weights $\mu_j$:
```math
\mu = \sum_j x_j \, \mu_j
```

### Equation of state of each gas

Densities of individual gas components are calculated using one of several equations of state:

* The **Van der Waals** equation of state is the default for most gases, accounting for intermolecular attractions and excluded volume [Kontogeorgis_TakingAnot_2019](@citep).
* **AQUA** is implemented as the EOS for water across a wide range of pressures and temperatures, including supercritical states [haldemann_aqua_2020](@citep).
* The [chabrier_eos_2019](@citet) EOS is used for hydrogen. It is used for helium when `real_gas` and `helium_table` are both true (see below).
* For any gas not covered by the above, AGNI falls back to the ideal gas EOS: $\rho = p \mu / (R T)$.

### Density of helium

The Van der Waals density of helium cannot exceed 168 kg/m³. At 2000 K the table of [chabrier_eos_2019](@citet) gives 1.6 times the Van der Waals density at 10,000 bar and 4.0 times at 100,000 bar. The setting `helium_table` exchanges the density and keeps the heat capacity. The dry initial profile depends on the density, so it changes too. The shipped `He.nc` has no table. With both settings true, AGNI stops at setup when it loads helium and the file or its table is missing. Chemistry loads every volatile gas, so it needs the table too.

A file with the table holds `cms19_T` [K], `cms19_P` [$\log_{10}$ Pa] and `cms19_rho` [$\log_{10}$ kg/m³]. In Julia the density has the shape (T, P), which `ncdump` and Python show as (P, T). At 100 Pa and above, temperatures and pressures outside the axes take the density at the edge. The attribute `source` of the density names the origin of the values.

### Density below 100 Pa

Below 100 Pa total pressure, AGNI uses the ideal gas law for every gas. At fixed temperature the tables give a constant density below their lower limit of 1 Pa. The hydrogen table also gives unreliable densities near that limit. At 1 Pa and 1000 K it gives 4.1 times the ideal gas density.

The ideal gas law uses the molar mass of the intact molecule, so it omits thermal dissociation. At 100 Pa the calculation returns to the selected equation of state. As pressure rises across this boundary at 2000 K, density drops by 2.7% for hydrogen and 3.6% for water. At 3000 K the drops reach 69.8% and 65.7%, respectively. The pressure scale height $p/(\rho g)$ rises by the inverse factor.

Dissociation does not account for the whole hydrogen drop at 3000 K. Splitting every H$_2$ molecule into two atoms lowers the density by 50% at most. At 100 Pa the hydrogen table falls below that limit from about 2640 K to 5000 K, so its density is too low there. The water drop stays within its limit of 66.7% for complete dissociation into atoms.

### Density near saturation

At 100 Pa and above, AGNI interpolates real-gas tables in $(T, \log_{10}p)$. Near saturation a table can give the density of the condensate when the model needs the density of the vapour.

The default method reads the table at the layer pressure up to about half the saturation pressure (0.3 dex below saturation). Above this reference pressure it scales the reference density in proportion to pressure, up to the tabulated density at the actual pressure. If the reference pressure lies below the table, the method uses the ideal gas law instead.

The Julia argument `phs_method` of `density.calc_rho_gas` selects this method (4) or one of three alternatives. Beyond the reference pressure, method 1 reads the table directly, method 2 uses the ideal gas law and method 3 holds the density at the reference pressure, limited to the table range. For water at 200 K, methods 1 and 3 jump from about 0.00108 kg/m³ just below 100 Pa to 926 kg/m³ at 100 Pa. The default method gives the ideal gas density on both sides in this case.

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

The curve treats S$_2$ as the only sulfur gas and as an ideal gas. Real sulfur vapour also holds S$_3$ to S$_8$, which AGNI does not form from S$_2$ when it calculates condensation. S$_2$ is only 3% of the saturated vapour at 718 K and 60% at 1273 K [rau_vapour_1973](@citep), so the model places the base of a sulfur cloud at too high a temperature. The S$_2$ data hold no latent heat, so the condensation of S$_2$ releases no heat in AGNI.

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
