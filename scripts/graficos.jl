# ======================================================================
#  Etapas D2 y D3: gráficos. Necesita el paquete Plots.
#
#  Plots NO es dependencia del proyecto (para que los tests no lo instalen).
#  Instálalo una vez en tu entorno global:
#      julia                (sin --project)
#      ] add Plots
#  y luego, desde la carpeta del proyecto:
#      julia --project scripts/graficos.jl
#  (Julia busca los paquetes en el proyecto y, si no están, en el entorno global.)
# ======================================================================
using FEMCouette
using DelimitedFiles

ENV["GKSwstype"] = "100"
using Plots

mkpath("resultados")

# --- D2: las curvas μ_max(m, α) (corre antes scripts/barridos.jl) ---
tabla = readdlm("resultados/barrido.csv", ',')
p1 = plot(xlabel = "α", ylabel = "10³ μ_max", title = "Rin = 1, Rout = 2, A = 1")
for k in 2:size(tabla, 2)
    plot!(p1, tabla[:, 1], 1000 .* tabla[:, k], label = "m = $(k - 2)")
end
savefig(p1, "resultados/barrido.png")

# --- D3: la función propia más peligrosa ---
Rin, Rout, N = 1.0, 2.0, 48
μ, u, _ = resolver_sistema(Rin, Rout, N, 0, 3.0, 1.0)
r = range(Rin, Rout, length = N + 1)

# Gráficos
p2 = plot(xlabel = "r", title = "función propia, m = 0, α = 3")
k = argmax(abs.(u[:, 1]))            # nodo donde |u_r| es máximo
u = u ./ u[k, 1]                     # quita la fase arbitraria: u_r queda real
u = u ./ maximum(abs.(u))            # escala para que el máximo sea 1
plot!(p2, r, real.(u[:, 1]), label = "u_r")
plot!(p2, r, real.(u[:, 2]), label = "u_θ")
plot!(p2, r, imag.(u[:, 3]), label = "Im u_z")
savefig(p2, "resultados/modo.png")
println("Gráficos guardados en resultados/")
