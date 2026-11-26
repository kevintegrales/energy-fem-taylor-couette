# ======================================================================
#  Parámetros en la escala de Re = Ω_in R_in d_r / ν (recap y Kumar):
#    longitudes en d_r = R_out - R_in, velocidades en Ω_in R_in,
#    cilindro interior girando, exterior quieto.
#  Con estos parámetros, 1/mu_max es directamente el Re umbral del modo.
# ======================================================================

"""
    parametros(η) -> (Rin, Rout, A)

Radios adimensionales y constante `A_c` del término `D u` para la razón de radios
`η = R_in/R_out ∈ (0, 1)`:

- `Rin  = η/(1 - η)`
- `Rout = 1/(1 - η)`
- `A    = -η/((1 - η)(1 - η²))`   (el signo no cambia μ_max)

Con estos valores, `1/mu_max(Rin, Rout, N, m, α, A)` es el número de Reynolds
`Re = Ω_in R_in d_r / ν` del modo `(m, α)`: su energía decae si `Re` es menor.
"""
parametros(η) = (η/(1 - η), 1/(1 - η), -η/((1 - η)*(1 - η^2)))

"""
    malla_graduada(Rin, Rout, N)

`N + 1` nodos entre `Rin` y `Rout`, más densos cerca de las dos paredes
(nodos de Chebyshev–Gauss–Lobatto). Para η pequeño la perturbación cambia muy rápido
cerca del cilindro interior, y esta malla converge mucho más rápido que la uniforme.
"""
malla_graduada(Rin, Rout, N) = [Rin + (Rout - Rin)*(1 - cos(π*j/N))/2 for j in 0:N]

"""
    Re_modo(η, N, m, α; graduada = false)

Número de Reynolds umbral `1/μ_max` del modo `(m, α)` para la razón de radios `η`,
con `N` elementos finitos en r (malla uniforme, o graduada si `graduada = true`).
`m` es el número de onda azimutal; en la pizarra se llama `k`.
"""
function Re_modo(η, N, m, α; graduada = false)
    Rin, Rout, A = parametros(η)
    malla = graduada ? malla_graduada(Rin, Rout, N) : range(Rin, Rout, length = N + 1)
    return 1/mu_max(Rin, Rout, N, m, α, A; malla)
end
