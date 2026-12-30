# Advective heating

## Deep heating

In addition to the energy transport terms, some heat production/loss may occur within a given layer of the atmosphere; e.g. from advective heat transport [cronin_advective_2016](@citep) or ohmic dissipation [matt_angular_2015](@citep). AGNI includes a parameterisation of this 'deep' heating through a Gaussian energy deposition profile in log-pressure space, centred at a user-specified centre and width:
```math
\frac{dF}{dP} \propto \frac{1}{P} \exp\left(-\frac{(\log_{10} P - \log_{10} P_0)^2}{2\sigma^2}\right),
\qquad \sum_i \left(\frac{dF}{dP}\right)_i \Delta P_i = F_{\text{total}}
```
where $F_{\text{total}}$ is the total integrated heating rate, $P_0$ is the centre pressure of the Gaussian profile, $\sigma$ is the width in dex, $P$ is pressure, and $\Delta P_i$ is the pressure thickness of layer $i$. This is a representation of energy sources/sinks from otherwise unmodelled physics. The 'deep heating' functionality was first introduced to AGNI by [Cheng An Hsieh](https://didymos65803.github.io/).

The deposited flux $F_{\text{total}}$ is set by the `physics.deep_heating.power_mode` configuration option, and can be specified in one of two ways:
* `abs`: a fixed absolute flux, $F_{\text{total}} = F_\text{abs}$ [$\mathrm{W\ m^{-2}}$].
* `rel`: a fraction of the instellation, $F_{\text{total}} = \epsilon \, F^\text{ins}$, where $\epsilon$ is the `flux_rel` parameter and $F^\text{ins}$ is defined as in [Stellar irradiation](@ref).

Setting `power_mode = "off"` disables deep heating entirely.

Two normalisation conventions are available for distributing $F_{\text{total}}$ across levels, selected via `norm_method`:
* `pressure`: the deposition rate $dF/dP$ follows the profile given above.
* `mass`: the profile is instead normalised so that the flux deposited in each layer is weighted by that layer's column mass $dm = dp/g$, ensuring that $\sum_l \varepsilon_l \, dm_l = F_{\text{total}}$ exactly regardless of the local gravity profile. This is the more physically appropriate choice for a heating rate expressed per unit mass (e.g. tidal or radiogenic heating), since it is insensitive to the level spacing chosen in pressure.

If the requested deposition pressure $P_0$ lies outside the model domain (i.e. below the surface or above the TOA), the `domain` option controls how this is handled: `clamp` restricts $P_0$ to lie within $[p_\text{toa}, p_\text{boa}]$, while `boundary_flux` instead applies $F_{\text{total}}$ as a uniform flux entering through the base of the domain, bypassing the Gaussian profile altogether. In [multicolumn mode](@ref "Multicolumn and global mode"), redistribution follows the Gaussian profile when the deposition pressure lies strictly inside the atmosphere and is applied as a boundary flux otherwise.

For either normalisation, AGNI accumulates `flux_deep` upwards from zero at the lower boundary for heat deposited within the atmosphere. Since layer indices increase downwards, the heat input to layer `i` is `flux_deep[i+1] - flux_deep[i]`.

![Deep heating rates and fluxes before and after correcting the accumulation direction](fig_deep_heating.png)

Both runs prescribe +10 W/m² centred at 1 bar. Accumulating from the top down made the layer differences negative, so the source cooled the atmosphere. Accumulating from the bottom up gives positive heating throughout the column. The left panel shows only the contribution of `flux_deep` to `heating_rate`.

## Bibliography for this page

```@bibliography
Pages = [@__FILE__]
Canonical = false
```
