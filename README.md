# BoreholeResistance.jl

[![CI](https://github.com/GHE-jl/BoreholeResistance.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/GHE-jl/BoreholeResistance.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-blue.svg)](https://GHE-jl.github.io/BoreholeResistance.jl/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPLv3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

A Julia package for the **thermal resistances of grouted borehole heat exchangers**: fluid
convection, pipe conduction and the grout resistance by the multipole method, for single and
double U-tubes and coaxial exchangers, up to the effective borehole resistance Rb* that
accounts for the thermal short-circuit along the depth. Fluid properties of water and antifreeze
mixtures come from CoolProp.

The package is the resistance layer of the GHE.jl ecosystem:
[GroundHeatExchanger.jl](https://github.com/GHE-jl/GroundHeatExchanger.jl) and
[GroundHeatExchangerTRCM.jl](https://github.com/GHE-jl/GroundHeatExchangerTRCM.jl) use it to turn
the borehole geometry into the resistances of their fluid temperature models.

## Installation

```julia
using Pkg
Pkg.add("BoreholeResistance")
```

## Example

```julia
using BoreholeResistance

kf, cf, ρf, μf = fluid_property(10.0, :water)           # water at 10 °C
H, s, rb, ro, ri = 150.0, 0.05, 0.08, 0.022, 0.017      # geometry [m]
ks, kg, kp = 3.0, 1.6, 0.4                               # conductivities [W/m·K]
V = 30 / 6e4                                             # 30 L/min [m³/s]
Rb = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)   # [m·K/W]
```

## Documentation

The [documentation](https://GHE-jl.github.io/BoreholeResistance.jl/) has a tutorial, the modeling
theory, the fluid properties and the API reference. The `script/` folder (own environment,
`julia --project=script script/<name>.jl`) reproduces its validation against published values.
