# ======================================================================
#  Tabla del Re umbral de cada modo (k, α), con Re = Ω_in R_in d_r / ν.
#
#  Para η = R_in/R_out fijo, calcula Re(k, α) = 1/μ_max(k, α) en una grilla de
#  k (número de onda azimutal; en el código, m) y α (número de onda axial), la
#  imprime, la guarda en resultados/tabla_alpha_k.csv e informa el mínimo.
#
#  Ejecutar desde la carpeta del proyecto:
#      julia --project scripts/tabla_alpha_k.jl        # N = 256 (unos 3 minutos)
#      julia --project scripts/tabla_alpha_k.jl 64     # N = 64  (segundos)
# ======================================================================
using FEMCouette
using Printf
using DelimitedFiles

# --- Parámetros ---
η  = 0.5                                        # razón de radios R_in/R_out
ks = 0:5                                        # números de onda azimutales
αs = [j*π/2 for j in 1:6]                       # π/2, π, 3π/2, 2π, 5π/2, 3π
nombres_α = ["π/2", "π", "3π/2", "2π", "5π/2", "3π"]
N  = isempty(ARGS) ? 256 : parse(Int, ARGS[1])  # elementos finitos en r

# --- Cálculo ---
Rin, Rout, A = parametros(η)
println("η = $η:  Rin = $Rin, Rout = $Rout, A_c = $(round(A, digits = 6)), N = $N")
T = [Re_modo(η, N, k, α) for k in ks, α in αs]     # filas: k; columnas: α

# --- Mostrar ---
println("\nRe umbral = 1/μ_max   (Re = Ω_in R_in d_r / ν)")
@printf("%6s", "k \\ α")
for a in nombres_α
    @printf("%10s", a)
end
println()
for (i, k) in enumerate(ks)
    @printf("%6d", k)
    for j in eachindex(αs)
        @printf("%10.2f", T[i, j])
    end
    println()
end
i, j = Tuple(argmin(T))
@printf("\nMínimo de la grilla: Re = %.4f en k = %d, α = %s\n", T[i, j], ks[i], nombres_α[j])

# --- Guardar ---
mkpath("resultados")
encabezado = permutedims(vcat("k", nombres_α))
writedlm("resultados/tabla_alpha_k.csv", vcat(encabezado, hcat(Any[k for k in ks], T)), ',')
println("Guardado en resultados/tabla_alpha_k.csv")
