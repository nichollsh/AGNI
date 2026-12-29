# Atmospheric convection

## Physical background

Convection is a turbulent process that transfers heat by bulk fluid motion. In a planetary atmosphere, a parcel of gas that is warmer (less dense) than its surroundings will rise, expand, and cool adiabatically. If it remains warmer than the environment throughout its ascent, buoyancy drives continued upward motion (the atmosphere is **convectively unstable**) and heat is transported upward. The atmosphere is **convectively stable** in regions where energy transported primarily by radiation.

Convection can be driven by internal heat production or the absorption of shortwave stellar radiation in the deep atmosphere. Atmospheres are not always unstable to convection, leaving a stable radiative layers [selsis_cool_2023, nicholls_convective_2025](@citep). The general pattern of a convective troposphere below a radiative stratosphere is found across Solar System bodies with thick atmospheres and may hold broadly for planetary atmospheres [robinson_common_2014](@citep). AGNI does not enforce this structure *a priori*; the solver determines which layers are convective and which are radiative self-consistently.

## Dry adiabat and Schwarzschild criterion

For an ideal gas parcel undergoing dry (non-condensing) adiabatic ascent, the **dry adiabatic lapse rate** is
```math
\nabla_\text{ad} := \left.\frac{d \ln T}{d \ln p}\right|_\text{ad} = \frac{R}{\mu \, c_{pm}}
```
where $R = 8.314\ \mathrm{J\ mol^{-1}\ K^{-1}}$ is the universal gas constant, $\mu$ is the local mean molecular weight of the gas, and $c_{pm}$ is the molar heat capacity at constant pressure.

The **Schwarzschild criterion** for convective instability is then
```math
\left|\frac{d \ln T}{d \ln p}\right|_\text{atm} > \left|\frac{d \ln T}{d \ln p}\right|_\text{ad}
```

In this case, the atmosphere becomes unstable when its lapse rate exceeds that of an adiabatically rising parcel [gabriel_schwarz_2014, anders_schwarz_2022](@citep). This criterion applies in the absence of composition gradients.

The more general **Ledoux criterion** reduces the tendency to convect due to MMW gradients [gabriel_schwarz_2014](@citep). In the ideal-gas limit it can be written
```math
\nabla_\text{ld} = \nabla_\text{ad} + \frac{d \ln \mu}{d \ln p}
```
AGNI supports checking against either criterion, selected via the `physics.convection_crit` configuration option ('s' for Schwarzschild, 'l' for Ledoux). The Ledoux criterion is not self-consistently supported when a real-gas equation of state is in use (see below) since the $d\ln\mu/d\ln p$ correction term neglects the non-ideal contributions to the mixture's thermodynamics. The dry adiabatic lapse rate above assumes an ideal gas compressibility. For a general equation of state, the thermodynamic identity $dT/dp|_\text{ad} = 1/(\rho \, c_{pm})$ still adopts
```math
\nabla_\text{ad} = \frac{p}{T \, \rho \, c_{pm}}
```
where $\rho$ is the mixture density (see [Gas densities](@ref)). AGNI uses this form only for the dry-adiabatic starting profile. The convection scheme uses $R/(\mu \, c_{pm})$ at all pressures, because the constant `CONVECT_REAL_GAS` in `convect.jl` is `false`. The mixture density still enters the convective heat flux.

Below a minimum pressure (`CONVECT_MIN_PRESSURE`, $10^{-9}$ bar by default), the convective stability check is skipped entirely and the column is assumed radiative; this avoids evaluating the criterion in the numerically ill-conditioned uppermost layers of the model, where pressures and densities become vanishingly small.

## Mixing-length theory

Atmospheric convection is fundamentally multidimensional, so it must be parameterised in a 1D column model. AGNI applies **mixing-length theory (MLT)** to directly calculate the convective heat flux [robinson_temperature_2014, lee_dynamically_2024, joyce_mlt_2023](@citep). MLT represents convection by a single characteristic eddy: a rising parcel of gas that diffuses its excess enthalpy over a **mixing length** $\lambda$ before dissolving back into the environment. This is analogous to treating only the dominant wavenumber of turbulence [canuto_convection_1991](@citep). MLT remains a common and well-validated approach in the literature [marley_review_2015](@citep).

The convective heat flux is [nicholls_convective_2025](@citep):
```math
F^\text{cvt} = \frac{1}{2} \rho \, c_{pm} \, w \, T \, \frac{\lambda}{H} \, (\nabla_T - \nabla_\text{ad})
```
where $T$ is the local temperature, $c_{pm}$ is the heat capacity per unit mass, $H = RT/(\mu g)$ is the pressure scale height, $\nabla_T = d\ln T / d\ln p$ is the local atmospheric lapse rate, and
```math
w = \lambda \sqrt{\frac{g}{H} \, (\nabla_T - \nabla_\text{ad})}
```
is the characteristic convective velocity. The convective flux is positive (upward) wherever $\nabla_T > \nabla_\text{ad}$.

Two mixing-length parametrisations are available, selected via the `mlt_asymptotic` option:

* **Asymptotic** (default): a near-surface formulation
```math
\lambda = \frac{k_v z}{1 + k_v z / (\alpha_\text{MLT} H)}
```
where $k_v \approx 1/\sqrt{2\pi}$ is the von Kármán constant and $z$ is the height above the surface [blackadar_mlt_1962, hogstrom_karman_1988](@citep). This ensures $\lambda \to 0$ as $z \to 0$, respecting the Law of the Wall for the near-surface turbulent boundary layer, and $\lambda \to \alpha_\text{MLT} H$ aloft.
* **Fixed**: $\lambda = \alpha_\text{MLT} H$ everywhere, independent of height above the surface.

$\alpha_\text{MLT}$ is a dimensionless mixing-length efficiency parameter, analogous to that used in stellar structure models [joyce_mlt_2023](@citep); it is currently fixed at $\alpha_\text{MLT}=1$. In practice the resulting temperature structure and convective flux are not sensitive to the specific choice of $\lambda$ parametrisation.

## Moist convection

A parcel which contains a condensable gas condenses part of it on the way up, and the released heat warms the parcel. Its temperature then falls more slowly than on the dry adiabat. AGNI includes this effect when `physics.convection_moist = true`. The scheme treats all gases in `condensates`, and it assumes that the condensate leaves the parcel at once (a pseudoadiabat).

At each cell edge, a parcel starts from the cell below. It first follows the dry gradient $\nabla_\text{ad}$. From its condensation level onwards, it follows [graham_multispecies_2021](@citep)
```math
\nabla_\text{moist} = \frac{x_d + \sum_i x_i \beta_i}{x_d / \nabla_\text{ad} + Q}
\quad \text{with} \quad
Q = \sum_i x_i \beta_i \gamma_i + \sum_{i,j} x_i x_j \beta_i (\gamma_j - \gamma_i), \quad
\beta_i = \frac{L_i}{R T}, \quad
\gamma_i = \frac{d \ln p_{\text{sat},i}}{d \ln T}
```
where $x_i = p_{\text{sat},i}/p$ and $x_d = 1 - \sum_i x_i$ are the mole fractions of the vapours and of the other gases, and $L_i$ is the molar latent heat. For one vapour the second sum in $Q$ is zero. A gas joins the sums at its own condensation level. It leaves them where the rising gas could stay saturated only if rain evaporated, because this rain has already left the parcel. That is the case where
```math
\left(x_d + \sum_j x_j \beta_j\right) \gamma_i + \sum_j x_j \gamma_j - \sum_j x_j \beta_j \gamma_j < \frac{1}{\nabla_\text{ad}}
```
for example for NH$_3$ and SO$_2$ near their critical points, where the saturation curves in the data files are flat, or for a gas next to a second one that releases more heat. The gas then keeps its amount until it is saturated again.

The data files of S$_2$ and H$_2$S have no latent heat. AGNI then sets $\beta_i = \gamma_i$, which holds for an ideal vapour, and which overestimates $L_i$ near the critical point. In an ideal gas $1/\nabla_\text{ad} = C_p/R$, where $C_p$ is the molar heat capacity of the mixture. Equation 1 of the paper has $\beta_i$ in place of $\gamma_i$. The two agree for an ideal vapour, because of the Clausius-Clapeyron relation. The tabulated saturation curve of real steam is steeper than that at high pressures (at 600 K, $\gamma = 7.8$ and $\beta = 4.2$), so AGNI uses the slope of its table. The mean gradient of the parcel between the two cells replaces $\nabla_\text{ad}$ in the stability criterion and in the equations of mixing-length theory.

A rising parcel also carries more vapour than its surroundings. This multiplies the convective heat flux by
```math
f = 1 + \frac{Q}{x_d} \nabla_\text{ad}
```
averaged over the path of the parcel, where the unsaturated part counts as $f = 1$. The factor diverges for pure steam, so it is limited to 1000. In mixtures this has a small effect on the temperatures, because the flux is very sensitive to $\nabla_T - \nabla_\text{moist}$. In a column of pure steam the limit changes the result (by 21 W m$^{-2}$ in a test at 400 K and 3 bar), and the solver does not always converge. The convective velocity depends on the temperatures alone. The effect of the vapour on the density of the parcel is a separate option (see [Convection under heavy vapour](@ref)).

The parcel contains the vapour that reaches its cell from below, before rainout and before rain evaporates into the cell, limited by saturation at the temperature of each cell on the way (if `coldtrap = true`). Without condensation, for example of water above its critical point at 647 K, the scheme is identical to the dry one.

This option needs `rainout = true`, `demixing = false`, and the Schwarzschild criterion. It must not be used with `latent_heat = true`, which describes the same heat in a different way (see [Phase change in the atmosphere](@ref)).

The heat flux of a condensing column follows from a gradient that exceeds $\nabla_\text{moist}$ by very little: about $3\times10^{-5}$ to $3\times10^{-4}$ in a hydrogen-rich atmosphere between 0.01 and 1 bar, for a flux near 100 W m$^{-2}$. The solver therefore takes the derivative of the convective flux on its own, with differences of $10^{-7}$ of the temperature. All other fluxes keep the width that `fd_rel` and `fd_abs` set (see [Configuration reference](@ref)). A narrow width for all of them does not work: the radiative fluxes of very thin layers carry a relative noise near $10^{-9}$.

## Convection under heavy vapour

Warm gas rises because it is lighter than the cold gas around it. Saturated gas is different: when it warms, it also takes up vapour. If the vapour is heavier than the other gases, as steam is in hydrogen, the warm gas can become *denser* than the cold gas. Then it does not rise, and convection stops, however steep the temperature gradient is [leconte_condensation_2017](@citep).

AGNI measures this with the thermal expansion of saturated gas at constant pressure
```math
\delta = - \left( \frac{\partial \ln \rho}{\partial \ln T} \right)_p
\quad \text{which for ideal gases is} \quad
\delta = 1 - \sum_i x_i \gamma_i \frac{M_i - M_d}{M}
```
where $M_i$, $M_d$ and $M$ are the molar masses of the vapours, of the gases that do not condense, and of the mixture. Convection stops where $\delta < 0$. AGNI takes $\delta$ from its own density function, so the rule holds for any mixture and for each equation of state. The effects of several vapours add up. A vapour counts only if it condenses in the rising gas. In some mixtures it does not: the heat of a second vapour keeps the gas so warm that the first one would evaporate, for example ammonia next to sulfur dioxide in nitrogen. For water in hydrogen at 300 K, convection stops at 0.8 % of the molecules (6.4 % of the mass). Water in N$_2$ or CO$_2$ is the lighter gas, and never stops convection.

![](fig_critical_vapour.png)

*Critical amount of vapour in hydrogen, from the data files of AGNI and with the ideal gas law. Convection stops in saturated gas that contains more vapour than this. The lines end near the critical point of each gas. The steps come from the saturation curves, whose slope changes at the triple point of H$_2$O, and where two curves join: at 213 K for H$_2$S and at 717 K for S$_2$.*

This rule is off by default. The parameter `physics.convection_kstop` switches it on, and it sets the coefficient $K$ of the weak mixing that is left in a layer without convection. Such a layer carries the heat flux
```math
F = \rho K c_p \frac{T}{H} f \left( \nabla_T - \nabla_\text{moist} \right)
```
where $H$ is the pressure scale height and $f$ is the factor of the section above. This is the flux of mixing-length theory with $K$ in place of the mixing by convection, for vapour that rains out of the rising gas. It is zero at $\nabla_\text{moist}$. All gases that rain out in the layer count in $f$ and $\nabla_\text{moist}$ here, also those that would evaporate in a rising parcel. A weak $K$ needs a steep gradient, so that such a layer can be much thinner than a cell. AGNI therefore finds the layer inside of the cell. It follows the gas upwards from the lower cell on the gradient which carries $F$, until $\delta = 0$. Above that point the gas convects, with a speed that is multiplied by $\sqrt{\delta}$. The flux $F$ is the one for which this path ends at the temperature of the upper cell.

- With `convection_kstop = 0` a cell edge with $\delta < 0$ carries no heat by convection, and radiation has to carry all of it. This is the limit case for tests, not a setting for planets: some columns then have no solution. The heat flux at an edge jumps between zero and free convection when the base of the cloud passes the centre of the upper cell, and the heat balance can need a flux inside this jump.
- With a small positive value, the layer becomes as thin as the heat flux needs. This is not the same limit: the flux then depends on what the gas above the layer can radiate. The flux at the edge has no jump, but it changes steeply for a very small $K$. In one column with 5 % of water in hydrogen, the change spans about 10$^{-6}$ K for 0.3 m$^2$ s$^{-1}$ and 10$^{-8}$ K for 0.003 m$^2$ s$^{-1}$.

The published values of $K$ come from three-dimensional simulations and differ by more than a factor of 100. For water in the hydrogen atmosphere of K2-18 b, they are 0.1 to 10 m$^2$ s$^{-1}$ [leconte_3d_2024](@citep). Two studies show $K$ in figures only. The median that we read in the layers is 0.02 and 0.05 m$^2$ s$^{-1}$ for methane in Uranus and Neptune (Figure 8 of [clement_storms_2024](@citet)). For water in a sub-Neptune, it is 0.02, 0.1 and 0.0001 m$^2$ s$^{-1}$ with three different initial profiles, in runs that are not yet in a steady state (Figures 6, 8 and 10 of [habib_moist_2025](@citet)). All these layers lie between 0.15 and 1.6 bar. Mixing has to lift the heavy gas, and the power for this grows in proportion to $\rho K$. With the same heat flux, the convection below the layer can therefore sustain only a smaller $K$ in a dense steam atmosphere.

AGNI treats five cases in a special way:
- The saturation curve of S$_2$ is numerical from 1263 K to its critical point at 1313 K. Its effect on $\delta$ fades out between 1252 K and 1262 K, so that sulfur vapour does not stop convection above that.
- The density tables of H$_2$ and H$_2$O begin at 101 K, and AGNI reads them with a constant density below. In colder gas, $\delta$ takes the density change of an ideal gas instead.
- The gas can stay at $\delta = 0$ over a range of heights, if it gets heavy again where it rises, and light again where it is mixed. This happens next to melting ice, where the slope of the saturation curve changes, and also in warmer gas. AGNI then follows the line $\delta = 0$ in steps of at most 0.25 K. Each step is shared between the two motions, so that together they cool the gas as much as the line does. This is the sliding motion of [dieci_sliding_2009](@citet), their Equations 2.8 to 2.10. A step is halved until its middle lies on the line and both motions still lead back to the line at its end, where they change $\delta$ by more than $10^{-6}$ per kelvin. Rounding would decide the sign of a smaller change. The gas leaves the line where no step longer than $4\times10^{-9}$ K fulfils this, or where another gas begins or stops to condense. AGNI also follows the two motions one after the other if another gas is saturated and evaporates in the parcel. The line is at $\delta = 10^{-5}$ in the code, and the convective part of a step takes the mean value $4.9\times10^{-6}$. This value is numerical, and the convective flux on the line depends on it. In the tests, the temperature at the end of the path is within 2 mK of a calculation with steps of 1 mK.
- Saturated gas with $\delta < 0$ that is *less* steep than $\nabla_\text{moist}$ is treated as stable. The solver prints a warning with the number of such edges.
- Layers without convection do not count as convective regions in the output, but `flux_cdry` includes the heat that is mixed through them. The array `mask_stop` marks their edges, and $K_{zz}$ equals $K$ there, or `Kzz_floor` if that is larger.

The rule has these limits:
- Two vapours can reach saturation together. In tests with SO$_2$ and H$_2$S, a parcel ends 11 K colder than in a calculation with short steps. In another test with these gases, the mean factor $f$ is 99 % smaller. Near melting ice, with H$_2$O and H$_2$S, it is 13 % larger. These differences concern one parcel. They do not measure the heat loss of a planet.
- `solve_energy!` checks this at its end. It looks at the gas that rises from the cell below each edge in `mask_stop`, and prints one warning if two or more vapours are saturated there and each has a mole fraction of at least 0.01 after the rain. The message gives the number of such edges, and the gases and the pressure of the highest such cell. The check misses a gas that reaches saturation only on the way up, and a trace gas next to a strongly condensing one, as in the case near melting ice. `solve_prescribed!` and a run without a solver do not make this check.
- The gas in a layer without convection is saturated. In the three-dimensional simulations of K2-18 b, the lower half of the layer is not. With the heat flux of that study, the gas below the layer is therefore too cold in AGNI: 461 K at 1 bar with the $K(p)$ of the study (published: 475 K), and 456 K with a constant 0.3 m$^2$ s$^{-1}$ (published: 495 K). Without the rule, it is 316 K.
- The critical amount of vapour follows from the saturation curve in the data file of the gas. The files of NH$_3$, CH$_4$ and SO$_2$ continue the curve of the liquid below the triple point. It is less steep than that of the ice, so the critical mass of vapour is 26 %, 12 % and 11 % too high at 0.9 of the triple point temperature, in hydrogen with 15 % of helium.

## Eddy diffusion coefficient $K_{zz}$

AGNI calculates the vertical eddy diffusion coefficient $K_{zz}$ (units of m² s⁻¹) to parameterise vertical mixing processes in the atmosphere. This coefficient is used by chemical kinetics codes (e.g. VULCAN). Three parametrisations are available, selectable via the `Kzz_type` configuration parameter:

**Type 1: Constant value**
```math
K_{zz} = K_{\text{break}}
```
where $K_{\text{break}}$ is a user-specified constant diffusion coefficient.

**Type 2: Simple MLT scaling** (default)
```math
K_{zz} = \lambda_{\text{conv}} \, w_{\text{conv}}
```
where $\lambda_{\text{conv}}$ is the mixing length and $w_{\text{conv}}$ is the convective velocity from MLT, calculated only in convective regions.

**Type 3: MLT convective flux scaling**

Following Charnay et al. ([2015](https://iopscience.iop.org/article/10.1088/0004-637X/813/1/15)), Equation 16:
```math
K_{zz} = \frac{H_p}{3} \left(\frac{\lambda_{\text{conv}}}{H_p}\right)^{4/3} \left(\frac{R_{\text{gas}} F_c}{\mu \rho c_p}\right)^{1/3}
```
where $H_p$ is the pressure scale height, $R_{\text{gas}}$ is the gas constant, $F_c$ is the convective energy flux, $\mu$ is the mean molecular weight, $\rho$ is the density, and $c_p$ is the specific heat capacity at constant pressure.

In non-convective (radiative) regions, $K_{zz}$ is extended using a power-law scaling with pressure:
```math
K_{zz}(p) = K_{\text{ref}} \left(\frac{p}{p_{\text{ref}}}\right)^{\alpha}
```
where $K_{\text{ref}}$ and $p_{\text{ref}}$ are the reference diffusion coefficient and pressure at the convective region boundary, and $\alpha$ is the power-law index (default: $\alpha = -0.4$), following [lee_dynamically_2024](@citep). Below convective regions, $K_{zz}$ is held constant at its deepest convective value.

If the atmosphere contains multiple detached convective layers (e.g. separated by an intervening radiative zone), the power-law extension is anchored by the shallowest region with constant extension to the deepest one. Any radiative gaps between separate convective regions are filled with the minimum $K_{zz}$ value found within the convective regions, floored at a configurable minimum `Kzz_floor`. If the column is entirely radiative, $K_{zz}$ is instead set to a single user-specified reference value `Kzz_kbreak` at the reference pressure `Kzz_pbreak`.

## Bibliography for this page

```@bibliography
Pages = [@__FILE__]
Canonical = false
```
