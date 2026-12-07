"""
Peng-Robinson equation of state parameters.

# Fields:
- T_c  : Critical temperature / K
- P_c: Critical pressure / Pa
- `ω`: Acentric factor / -

NIST Chemistry WebBook
(T_c = 33.18 K, P_c = 1.3 MPa, ω = -0.218).
"""
struct PengRobinsonParameters
    T_c::Float64
    P_c::Float64
    ω::Float64
end

const PR_H2 = PengRobinsonParameters(33.18, 1.3e6, -0.218)

"""
Terms of Peng-Robinson at temperature `T`.

# Outputs:
- `a_α`: a·α(T) / Pa·m⁶/mol²  
- `b`: co-volume / m³/mol
- `dα_a_dT`: d(a·α)/dT / Pa·m⁶/mol²/K
"""
function pr_terms(T, R::Float64, pr::PengRobinsonParameters)
    a = 0.45724 * R^2 * pr.T_c^2 / pr.P_c
    b = 0.07780 * R * pr.T_c / pr.P_c
    κ = 0.37464 + 1.54226 * pr.ω - 0.26992 * pr.ω^2
    sqrtα = 1 + κ * (1 - sqrt(T / pr.T_c))
    α = sqrtα^2
    dα_dT = -κ * sqrtα / sqrt(T * pr.T_c)
    return a * α, b, a * dα_dT
end

"""
Peng-Robinson: P(V)

# Inputs:
- T: Temperature / K
- v: Molar volume / m³/mol
- R: Gas constant / J/(mol·K)
- pr: `PengRobinsonParameters`

# Outputs:
- `P`: Pressure / Pa
"""
function pr_pressure_v(T, v, R::Float64, pr::PengRobinsonParameters)
    a_α, b, _ = pr_terms(T, R, pr)
    return R * T / (v - b) - a_α / (v^2 + 2 * b * v - b^2)
end

"""
Compressibility factor Z(T,ρ) 

# Inputs:
- `T`: Temperature / K
- `ρ`: Gas density / kg/m³
- `R`: Gas constant / J/(mol·K)
- `M`: Molar mass / kg/mol

# Outputs:
- `Z`: Compressibility factor / -
"""
function peng_robinson_Z(T, ρ, R::Float64, M::Float64; pr::PengRobinsonParameters=PR_H2)
    P = pr_pressure_v(T, M / ρ, R, pr)
    return P * M / (ρ * R * T)
end

"""
Z(P,T) 
Cardano
"""
function pr_Z_from_P(T, P, R::Float64, pr::PengRobinsonParameters)
    a_α, b, _ = pr_terms(T, R, pr)
    A = a_α * P / (R * T)^2
    B = b * P / (R * T)

    # Z³ + c2 Z² + c1 Z + c0 = 0
    c2 = -(1 - B)
    c1 = A - 3 * B^2 - 2 * B
    c0 = -(A * B - B^2 - B^3)

    # t³ + p t + q = 0 with Z = t - c2/3
    p = c1 - c2^2 / 3
    q = 2 * c2^3 / 27 - c2 * c1 / 3 + c0
    Δ = (q / 2)^2 + (p / 3)^3

    if Δ > 0
        # One real root
        t = cbrt(-q / 2 + sqrt(Δ)) + cbrt(-q / 2 - sqrt(Δ))
    else
        # Three real roots (take the largest gas phase)
        arg = clamp((3 * q / (2 * p)) * sqrt(-3 / p), -1.0, 1.0)
        t = 2 * sqrt(-p / 3) * cos(acos(arg) / 3)
    end
    return t - c2 / 3
end

"""
Non differentiated Peng-Robinson equation of state for hydrogen.

# Inputs:
- `T`: Temperature in the tank / K
- `R`: Gas constant / J/(mol·K)
- `M`: Molar mass of the gas / kg/mol
- `ρ`: Density of the gas / kg/m³
- `P`: Pressure of the gas / Pa 
- `pr`: `PengRobinsonParameters` (default: `PR_H2`)

# Outputs:
- `P`: Pressure / Pa if `ρ` is provided
- `ρ`: Density / kg/m³ if `P` is provided
"""
function peng_robinson_equation(T, R::Float64, M::Float64; ρ=nothing, P=nothing, pr::PengRobinsonParameters=PR_H2)
    if isnothing(ρ) && isnothing(P)
        error("Either density (ρ) or pressure (P) must be provided.")
    end

    if !isnothing(ρ) && !isnothing(P)
        error("Only one of density (ρ) or pressure (P) should be provided.")
    end

    if !isnothing(ρ)
        return pr_pressure_v.(T, M ./ ρ, R, Ref(pr))
    else
        Z = pr_Z_from_P.(T, P, R, Ref(pr))
        return P .* M ./ (Z .* R .* T)
    end
end

"""
Partial derivatives of the Peng-Robinson pressure at fixed `T` and `ρ`.

# Outputs:
- `dPdρ`: (∂P/∂ρ)_T / Pa·m³/kg
- `dPdT`: (∂P/∂T)_ρ / Pa/K
"""
function peng_robinson_derivatives(T, ρ, R::Float64, M::Float64, pr::PengRobinsonParameters)
    a_α, b, da_α_dT = pr_terms(T, R, pr)
    v = M / ρ
    D = v^2 + 2 * b * v - b^2

    dPdv = -R * T / (v - b)^2 + a_α * (2 * v + 2 * b) / D^2
    dPdρ = dPdv * (-v / ρ)
    dPdT = R / (v - b) - da_α_dT / D
    return dPdρ, dPdT
end

"""
Differentiated Peng-Robinson equation of state.
Same interface as the vector method of `ideal_gas_equation`:
dP/dt = (∂P/∂ρ)_T · dρ/dt + (∂P/∂T)_ρ · dT/dt, evaluated at the
radially averaged temperature (`cyl_avg`) and the average density.

# Inputs:
- `T`: Vector of temperatures at each radial node / K
- `dTdt`: Vector of temperature rates at each radial node / K/s
- `R`: Gas constant / J/(mol·K)
- `M`: Molar mass / kg/mol
- `R_T`: Radius of the tank / m
- `r_span`: Radial positions of the nodes / m
- `ρ`: Average density of the gas / kg/m³
- `dρdt`: Rate of change of the average density / kg/m³/s
- `pr`: `PengRobinsonParameters` (default: `PR_H2`)

# Outputs:
- `dPdt`: Rate of change of pressure / Pa/s
"""
function peng_robinson_equation(T::Vector{Float64}, dTdt::Vector{Float64}, R::Float64, M::Float64, R_T::Float64, r_span, ρ::Float64, dρdt::Float64; pr::PengRobinsonParameters=PR_H2)
    T_avg = cyl_avg(T, r_span, R_T)
    dTdt_avg = cyl_avg(dTdt, r_span, R_T)

    dPdρ, dPdT = peng_robinson_derivatives(T_avg, ρ, R, M, pr)
    return dPdρ * dρdt + dPdT * dTdt_avg
end

function Tbeta_PR(T, ρ, R, M; pr::PengRobinsonParameters=PR_H2) #regla de la cadena para dejarlo en función de la densidads
    dPdρ, dPdT = peng_robinson_derivatives(T, ρ, R, M, pr)
    return T / ρ * dPdT / dPdρ
end