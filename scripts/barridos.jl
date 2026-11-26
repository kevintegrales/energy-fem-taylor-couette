# ======================================================================
#  Etapa D2 (Apunte 4, §7.4): barridos de μ_max(m, α) y el máximo global.
#  Guarda una tabla en resultados/barrido.csv para graficarla después.
#
#  Ejecutar desde la carpeta del proyecto:   julia --project scripts/barridos.jl
# ======================================================================
using FEMCouette
using DelimitedFiles

"""
    barrido(Rin, Rout, A; αs, ms, N) -> tabla

Matriz con una fila por cada α: la primera columna es α y las siguientes son
μ_max(m, α) para cada m de `ms`.
"""
function barrido(Rin, Rout, A; αs = 0.5:0.25:8.0, ms = 0:3, N = 48)
    tabla = zeros(length(αs), 1 + length(ms))
    for (i, α) in enumerate(αs)
        tabla[i, 1] = α
        for (k, m) in enumerate(ms)
            tabla[i, k + 1] = mu_max(Rin, Rout, N, m, α, A)
        end
    end
    return tabla
end

"""
    maximo(Rin, Rout, A; αs, ms, N) -> (μ, m, α)

El mayor μ_max sobre la grilla de (m, α) y dónde se alcanza.
"""
function maximo(Rin, Rout, A; αs = 2.0:0.05:4.5, ms = 0:3, N = 48)
    mejor = (-Inf, 0, 0.0)
    # Recorre alpha y m para guardar el mejor
    for m in ms, α in αs
        μ = mu_max(Rin, Rout, N, m, α, A)
        if μ > mejor[1]
            mejor = (μ, m, α)
        end
    end
    return mejor
end

Rin, Rout, A = 1.0, 2.0, 1.0
tabla = barrido(Rin, Rout, A)
mkpath("resultados")
writedlm("resultados/barrido.csv", tabla, ',')
println("Tabla guardada en resultados/barrido.csv")

μ, m, α = maximo(Rin, Rout, A)
println("Máximo: μ = $μ  en  m = $m, α = $α")
println("Referencia (N = 48): μ ≈ 0.011134 en m = 0, α ≈ 3.15")
