using CSV, DataFrames, Plots, Statistics
using HydrogenAdsorption      # peng_robinson_equation (para Z nodal)
using CoolProp                # Z de referencia (base NIST)

# Configuración

const DIR_IDEAL = joinpath(@__DIR__, "outputs_grid_K2_ideal")
const DIR_PR    = joinpath(@__DIR__, "outputs_grid_K2_PR")
const DIR_EXP   = joinpath(@__DIR__, "inputs")
const DIR_FIG   = joinpath(@__DIR__, "figs_informe")
mkpath(DIR_FIG)

const M_H2  = 2.0159e-3   # kg/mol
const R_GAS = 8.314       # J/(mol K)
const M_IN  = 2.023e-5    # kg/s, flujo masico de carga 
const ε_b   = 0.49        # porosidad del lecho
const V_T   = 2.4946e-3   # volumen del estanque / m³

default(size=(1000, 600), dpi=200, linewidth=2.5, framestyle=:box,
        guidefontsize=14, tickfontsize=12, legendfontsize=11,
        titlefontsize=15, margin=5Plots.mm)

function cargar_corrida(dir)
    ts    = CSV.read(joinpath(dir, "charge_timeseries_data.csv"), DataFrame)
    mass  = CSV.read(joinpath(dir, "charge_mass_profiles.csv"), DataFrame)
    tprof = CSV.read(joinpath(dir, "charge_temperature_profiles.csv"), DataFrame)

    r    = Vector{Float64}(tprof.Radius_m)
    Tmat = Matrix{Float64}(tprof[:, 2:end])   # n_r x n_T
    # El tiempo de cada columna viene en el encabezado.
    tT = [parse(Float64, n[3:end-1]) for n in names(tprof)[2:end]]

    return (t     = Vector{Float64}(ts.Time_s),
            P     = Vector{Float64}(ts.Pressure_Pa) ./ 1e6,        # MPa
            ρ     = Vector{Float64}(ts.Avg_Density_kg_m3),         # kg/m3
            Tw    = Vector{Float64}(ts.Wall_Temperature_K),        # K (pared del estanque)
            m_gas = Vector{Float64}(mass.Gas_Mass_kg) .* 1000,     # g
            m_ads = Vector{Float64}(mass.Adsorbed_Mass_kg) .* 1000,
            m_tot = Vector{Float64}(mass.Total_Mass_kg) .* 1000,
            r     = r,
            T     = Tmat,
            tT    = tT)
end

function interp(x, y, xq) # Interpolación
    out = zeros(length(xq))
    for (k, v) in enumerate(xq)
        i = searchsortedlast(x, v)
        if i < 1
            out[k] = y[1]
        elseif i >= length(x)
            out[k] = y[end]
        else
            w = (v - x[i]) / (x[i+1] - x[i])
            out[k] = y[i] + w * (y[i+1] - y[i])
        end
    end
    return out
end

# Temperatura media armonica 
function T_armonica(r, T)
    R  = r[end]
    dr = diff(r)
    out = zeros(size(T, 2))
    for j in 1:size(T, 2)
        f = r ./ T[:, j]                               # integrando r/T
        I = sum((f[1:end-1] .+ f[2:end]) ./ 2 .* dr)   # trapecio
        out[j] = 1 / (2 / R^2 * I)
    end
    return out
end

# Z efectivo con temperatura armonica
function Z_efectivo(c)
    TH = interp(c.tT, T_armonica(c.r, c.T), c.t)   # T armonica llevada a los instantes de c.t
    return (c.P .* 1e6) .* M_H2 ./ (c.ρ .* R_GAS .* TH)
end

T_centro(c) = c.T[1, :]

# Datos
ideal = cargar_corrida(DIR_IDEAL)
pr    = cargar_corrida(DIR_PR)

exp_P  = CSV.read(joinpath(DIR_EXP, "xiao_pressure_finite_element.csv"), DataFrame)
exp_Tc = CSV.read(joinpath(DIR_EXP, "xiao_center_temp_finite_element.csv"), DataFrame)
exp_Tm = CSV.read(joinpath(DIR_EXP, "xiao_middle_temp_finite_element.csv"), DataFrame)
exp_Tw = CSV.read(joinpath(DIR_EXP, "xiao_wall_temp_finite_element.csv"), DataFrame)

#colores
c_ideal = :steelblue
c_pr    = :crimson


# Figura 1: presion vs tiempo
p1 = plot(ideal.t, ideal.P, label="Gas ideal", color=c_ideal)
plot!(p1, pr.t, pr.P, label="Peng-Robinson", color=c_pr, ls=:dash)
scatter!(p1, exp_P.Time, exp_P.Pressure, label="Xiao (elementos finitos)",
         color=:black, ms=4, alpha=0.7)
plot!(p1, xlabel="Tiempo (s)", ylabel="Presión (MPa)",
      title="Presión durante la carga", legend=:topleft)
savefig(p1, joinpath(DIR_FIG, "1_presion.png"))

# Figura 2: diferencia de presion PR/ideal

tf = min(ideal.t[end], pr.t[end])
tq = collect(range(0.0, tf, length=400))
ΔP = interp(pr.t, pr.P, tq) .- interp(ideal.t, ideal.P, tq)   # MPa
p2 = plot(tq, ΔP .* 1000, color=:black, legend=false,
          xlabel="Tiempo (s)", ylabel="P(PR) − P(ideal) (kPa)",
          title="Diferencia de presión")
savefig(p2, joinpath(DIR_FIG, "2_dif_presion.png"))

# Figura 3: Z efectivo del gas durante la cargada

p3 = plot(ideal.t, Z_efectivo(ideal), label="Gas ideal", color=c_ideal)
plot!(p3, pr.t, Z_efectivo(pr), label="Peng-Robinson", color=c_pr, ls=:dash)
plot!(p3, xlabel="Tiempo (s)", ylabel="Z efectivo del gas",
      title="Factor de compresibilidad en la carga", legend=:topleft)
savefig(p3, joinpath(DIR_FIG, "3_Z_en_carga.png"))

# Figura 4: temperatura en el T_centro

p4 = plot(ideal.tT, T_centro(ideal), label="Gas ideal", color=c_ideal)
plot!(p4, pr.tT, T_centro(pr), label="Peng-Robinson", color=c_pr, ls=:dash)
scatter!(p4, exp_Tc.Time, exp_Tc.Temperature, label="Xiao (elementos finitos)",
         color=:black, ms=4, alpha=0.7)
plot!(p4, xlabel="Tiempo (s)", ylabel="Temperatura en el centro (K)",
      title="Temperatura en el eje", legend=:topleft)
savefig(p4, joinpath(DIR_FIG, "4_temperatura_centro.png"))


# Figura 5: masa en gas y adsorbida

p5 = plot(ideal.t, ideal.m_gas, label="Gas, ideal", color=:steelblue)
plot!(p5, pr.t, pr.m_gas, label="Gas, PR", color=:steelblue, ls=:dash)
plot!(p5, ideal.t, ideal.m_ads, label="Adsorbido, ideal", color=:darkorange)
plot!(p5, pr.t, pr.m_ads, label="Adsorbido, PR", color=:darkorange, ls=:dash)
plot!(p5, xlabel="Tiempo (s)", ylabel="Masa de H₂ (g)",
      title="Reparto de masa entre fases", legend=:topleft)
savefig(p5, joinpath(DIR_FIG, "5_masas.png"))


panel = plot(p1, p3, p4, p5, layout=(2, 2), size=(1600, 1000))
savefig(panel, joinpath(DIR_FIG, "0_panel_comparacion.png"))

# Resumen

function resumen(nombre, c)
    t_f    = c.t[end]
    m_acum = c.m_tot[end] - c.m_tot[1]
    m_in_g = M_IN * t_f * 1000
    return (corrida = nombre,
            P_final_MPa = c.P[end],
            T_max_centro_K = maximum(T_centro(c)),
            m_gas_g = c.m_gas[end],
            m_ads_g = c.m_ads[end],
            m_total_g = c.m_tot[end],
            error_conservacion_pct = 100 * abs(m_acum - m_in_g) / m_in_g,
            Z_final = Z_efectivo(c)[end])
end

tabla = DataFrame([resumen("ideal", ideal), resumen("PR", pr)])
CSV.write(joinpath(DIR_FIG, "resumen.csv"), tabla)

println("\n=== Resumen de la carga ===")
println(tabla)

d(col) = tabla[2, col] - tabla[1, col]
println("\n=== Diferencias PR - ideal ===")
println("ΔP final        = ", round(d(:P_final_MPa) * 1000, digits=1), " kPa (",
        round(100 * d(:P_final_MPa) / tabla[1, :P_final_MPa], digits=2), " %)")
println("ΔT máx. centro  = ", round(d(:T_max_centro_K), digits=3), " K")
println("Δm gas          = ", round(d(:m_gas_g), digits=4), " g")
println("Δm adsorbida    = ", round(d(:m_ads_g), digits=4), " g")
println("Z final (PR)    = ", round(tabla[2, :Z_final], digits=4),
        "   | Z final (ideal) = ", round(tabla[1, :Z_final], digits=4), "  (debe ser ≈ 1)")

# Z(r, t) nodal, PR vs referencia (CoolProp)

Z_PR(T, P)  = P * M_H2 / (peng_robinson_equation(T, R_GAS, M_H2, P=P) * R_GAS * T)
Z_ref(T, P) = PropsSI("Z", "T", T, "P", P, "Hydrogen")

P_T = interp(pr.t, pr.P, pr.tT) .* 1e6              # presion (Pa) en los instantes de los perfiles
nT  = length(pr.tT)
Zpr_mat = [Z_PR(pr.T[j, k], P_T[k]) for j in 1:length(pr.r), k in 1:nT]
Zref_c  = [Z_ref(pr.T[1, k],   P_T[k]) for k in 1:nT]
Zref_w  = [Z_ref(pr.T[end, k], P_T[k]) for k in 1:nT]

p6 = plot(pr.tT, Zref_c, color=:black, label="Referencia (CoolProp), centro")
plot!(p6, pr.tT, Zref_w, color=:black, ls=:dot, label="Referencia (CoolProp), pared")
plot!(p6, pr.tT, Zpr_mat[1, :],   color=c_pr, ls=:dash,    label="Peng-Robinson, centro")
plot!(p6, pr.tT, Zpr_mat[end, :], color=c_pr, ls=:dashdot, label="Peng-Robinson, pared")
hline!(p6, [1.0], color=:gray, lw=1.5, label="Gas ideal (Z = 1)")
plot!(p6, xlabel="Tiempo (s)", ylabel="Factor de compresibilidad Z",
      title="Z local durante la carga", legend=:topleft)
savefig(p6, joinpath(DIR_FIG, "6_Z_centro_pared.png"))

p7 = heatmap(pr.tT, pr.r .* 1000, Zpr_mat, xlabel="Tiempo (s)", ylabel="Radio (mm)",
             colorbar_title="Z (PR)", title="Z(r, t) con Peng-Robinson")
savefig(p7, joinpath(DIR_FIG, "7_Z_mapa_r_t.png"))

dev_pr_c    = 100 * (Zpr_mat[1, end] - Zref_c[end]) / Zref_c[end]
dev_ideal_c = 100 * (1 - Zref_c[end]) / Zref_c[end]
ΔZ_rad      = maximum(abs.(Zpr_mat[1, :] .- Zpr_mat[end, :]))


# Error en masa a presion fija
P_obj = ideal.P[end]                                  # MPa
k = findfirst(>=(P_obj), pr.P)
t_star = k === nothing ? NaN :
         pr.t[k-1] + (P_obj - pr.P[k-1]) * (pr.t[k] - pr.t[k-1]) / (pr.P[k] - pr.P[k-1])

m_seg_ideal = M_IN * ideal.t[end] * 1000              # g
m_seg_PR    = M_IN * t_star * 1000                    # g
err_masa_g   = m_seg_ideal - m_seg_PR
err_masa_pct = 100 * err_masa_g / m_seg_PR

p8 = plot(ideal.t, ideal.P, color=c_ideal, label="Gas ideal")
plot!(p8, pr.t, pr.P, color=c_pr, ls=:dash, label="Peng-Robinson")
hline!(p8, [P_obj], color=:gray, ls=:dot, label="P objetivo = $(round(P_obj, digits=3)) MPa")
isnan(t_star) || vline!(p8, [t_star], color=c_pr, ls=:dot, label="t* (PR) = $(round(t_star, digits=1)) s")
plot!(p8, xlabel="Tiempo (s)", ylabel="Presión (MPa)",
      title="Masa cargada hasta una misma presión", legend=:topleft)
savefig(p8, joinpath(DIR_FIG, "8_error_masa_presion_fija.png"))



t_f = ideal.t[end]
filtro(df) = df[(df.Time .>= 0) .& (df.Time .<= t_f), :]
xP, xTc, xTm, xTw = filtro(exp_P), filtro(exp_Tc), filtro(exp_Tm), filtro(exp_Tw)

# Presion: AAD solo con P > 0.1 MPa 
mask  = xP.Pressure .> 0.1
AAD_P = 100 * mean(abs.(interp(ideal.t, ideal.P, xP.Time[mask]) .- xP.Pressure[mask]) ./ xP.Pressure[mask])

i_mid = div(length(ideal.r), 2)
MAE(xdf, tt, y) = mean(abs.(interp(tt, y, xdf.Time) .- xdf.Temperature))
MAE_Tc = MAE(xTc, ideal.tT, ideal.T[1, :])
MAE_Tm = MAE(xTm, ideal.tT, ideal.T[i_mid, :])
MAE_Tw = MAE(xTw, ideal.t,  ideal.Tw)
Δpico_Tc = maximum(ideal.T[1, :]) - maximum(xTc.Temperature)

# Energía de compresión
W_comp_kJ = ε_b * V_T * (ideal.P[end] - ideal.P[1]) * 1e6 / 1000


# Resumen de objetivos y validacion

res2 = DataFrame(
    Magnitud = [
        "Z centro final, referencia", "Z centro final, PR", "Desv. PR vs ref (%)", "Desv. ideal vs ref (%)",
        "Max |Z_centro - Z_pared| (PR)",
        "P objetivo (MPa)", "t* PR (s)", "Masa segun ideal (g)", "Masa segun PR (g)",
        "Sobreestimacion ideal (g)", "Sobreestimacion ideal (%)",
        "AAD presion vs Xiao (%)", "MAE T centro (K)", "MAE T mitad (K)", "MAE T pared (K)",
        "Error pico T centro (K)", "Trabajo de compresion ε_b·V·ΔP (kJ)"],
    Valor = [
        Zref_c[end], Zpr_mat[1, end], dev_pr_c, dev_ideal_c, ΔZ_rad,
        P_obj, t_star, m_seg_ideal, m_seg_PR, err_masa_g, err_masa_pct,
        AAD_P, MAE_Tc, MAE_Tm, MAE_Tw, Δpico_Tc, W_comp_kJ])
CSV.write(joinpath(DIR_FIG, "resumen_objetivos_validacion.csv"), res2)

println("\n=== Objetivos 2 y 3 + validación ===")
for row in eachrow(res2)
    println(rpad(row.Magnitud, 42), round(row.Valor, sigdigits=5))
end
println("\nFiguras guardadas en: ", DIR_FIG)

# Sensibilidad

casos = [(0.5, "outputs_sens_x05_ideal", "outputs_sens_x05_PR"),
         (1.0, "outputs_grid_K2_ideal",  "outputs_grid_K2_PR"),
         (1.5, "outputs_sens_x15_ideal", "outputs_sens_x15_PR")]

filas = []
for (f, di, dp) in casos
    ci = cargar_corrida(joinpath(@__DIR__, di))
    cp = cargar_corrida(joinpath(@__DIR__, dp))
    Pobj = ci.P[end]
    k  = findfirst(>=(Pobj), cp.P)
    ts = cp.t[k-1] + (Pobj - cp.P[k-1]) * (cp.t[k] - cp.t[k-1]) / (cp.P[k] - cp.P[k-1])
    m_id = f * M_IN * ci.t[end] * 1000
    m_pr = f * M_IN * ts * 1000
    push!(filas, (factor = f, P_ideal_MPa = Pobj, P_PR_MPa = cp.P[end],
                  dP_pct = 100 * (cp.P[end] - Pobj) / Pobj,
                  dTmax_K = maximum(T_centro(cp)) - maximum(T_centro(ci)),
                  err_masa_g = m_id - m_pr, err_masa_pct = 100 * (m_id - m_pr) / m_pr))
end
sens = DataFrame(filas)
CSV.write(joinpath(DIR_FIG, "sensibilidad.csv"), sens)
println("\n=== Sensibilidad a la presión final ===")
println(sens)

p9 = plot(sens.P_ideal_MPa, sens.err_masa_pct, marker=:circle, ms=7, color=:black,
          label="Sobreestimación de masa (gas ideal)")
plot!(p9, sens.P_ideal_MPa, sens.dP_pct, marker=:square, ms=7, color=c_pr, ls=:dash,
      label="ΔP final (PR − ideal)")
plot!(p9, xlabel="Presión final de carga (MPa)", ylabel="Error del gas ideal (%)",
      title="Sensibilidad a la presión de carga", legend=:topleft)
savefig(p9, joinpath(DIR_FIG, "9_sensibilidad_presion.png"))