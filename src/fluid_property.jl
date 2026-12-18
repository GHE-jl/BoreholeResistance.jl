using CoolProp

const P = 100000 # [pa]

const _MIXTURE_PREFIX = Dict{Symbol,String}(
    :MPG => "MPG", # Propylene glycol / water
    :MEG => "MEG", # Ethylene glycol / water
    :MMA => "MMA", # Methanol / water
    :MEA => "MEA", # Ethanol / water
    :MKA => "MKA", # Potassium acetate / water
    :MKF => "MKF", # Potassium formate / water
)

"""
    fluid_property(T, fluid; percentage)

Function that returns the four properties of the heat transfer fluid (thermal conductivity, specific
heat capacity, density and viscosity), given the temperature, the type of the fluid (pure or mix),
and the percentage (if the fluid is a mixture). The fluid can be pure water (:water), or a mix
of propylene glycol (:MPG), ethylene glycol (:MEG), methanol (:MMA), ethanol (:MEA), potassium
acetate (:MKA), or potassium formate (:MKF).
# Arguments
    - `T`: Fluid's temperature [°C]
    - `fluid`: Fluid's symbol (pure: :water) or (mix: :MPG, :MEG, :MMA, :MEA, :MKA, :MKF) [-]
    - `percentage`: Fluid's concentration, mass fraction of the additive [%m], default of 100%
      (ignored for :water)
# Output
    - `k`: Fluid thermal conductivity [W/mK]
    - `cp`: Fluid specific heat capacity [J/kgK]
    - `ρ`: Fluid's density [kg/m³]
    - `μ`: Fluid's viscosity [kg/ms]
# Reference
    - CoolProp, Incompressible fluids, 2026.
        https://coolprop.org/fluid_properties/Incompressibles.html
# Example
    ```julia
    julia> fluid_property(20, :water)
    (0.598, 4181.3, 998.2, 0.001002)

    julia> fluid_property(20, :MPG; percentage=50)
    (0.406, 3600.0, 1050.0, 0.0045)
    ```
"""
function fluid_property(T::Real, fluid::Symbol=:water; percentage::Real = 100)
    # Check that the temperature is within the valid range for CoolProp
    T_K = T + 273.15 # CoolProp expects kelvin, but this package works in °C throughout.

    # Check that the percentage is within the valid range for CoolProp
    fluid_string = if fluid == :water
        T_boil = PropsSI("T", "P", P, "Q", 0, "Water") - 273.15 # [°C] boiling point (99.61°C 1 bar)
        if T < 0 || T >= T_boil
            @warn "Temperature out of the liquid range (0°C ≤ T < $(round(T_boil, digits=1))°C "
        end
        "Water"
    elseif haskey(_MIXTURE_PREFIX, fluid)
        "INCOMP::" * _MIXTURE_PREFIX[fluid] * "-" * string(percentage) * "%"
    else
        error("Unsupported fluid :$fluid. Supported fluids are :water, " *
            join(sort(":" .* string.(keys(_MIXTURE_PREFIX))), ", ") * ".")
    end

    k = PropsSI("L", "P", P, "T", T_K, fluid_string)
    cp = PropsSI("C", "P", P, "T", T_K, fluid_string)
    ρ = PropsSI("D", "P", P, "T", T_K, fluid_string)
    μ = PropsSI("V", "P", P, "T", T_K, fluid_string)

    return k, cp, ρ, μ
end
