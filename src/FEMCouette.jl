"""
    FEMCouette

Elementos finitos en `r` para el problema de estabilidad por energía de Taylor–Couette
(Apunte 4, Caps. 4, 6 y 7). Para cada par `(m, α)` resuelve el problema de valores
propios generalizado `P x = μ S x` y entrega el mayor `μ`.

Archivos (en el orden en que se rellenan):
- `cuadratura.jl`      : cuadratura de Gauss y funciones sombrero (ya está hecho)
- `poisson.jl`         : etapa A, `-u'' = f`
- `valores_propios.jl` : etapa B, `K c = λ M c`, con peso
- `sistema.jl`         : etapa C, el sistema (Mat) para un par `(m, α)`
- `parametros.jl`      : radios y `A_c` en la escala de Re = Ω_in R_in d_r / ν
"""
module FEMCouette

using LinearAlgebra

"""
    TODO(msg)

Marca un hueco por rellenar. Si el programa llega a esta línea, se detiene con un
mensaje que dice cuál hueco falta. Cuando completes uno, borra la llamada a `TODO`.
"""
TODO(msg) = error("Falta completar: " * msg)

include("cuadratura.jl")
include("poisson.jl")
include("valores_propios.jl")
include("sistema.jl")
include("parametros.jl")

export sombreros, GP, GW
export ensamblar_poisson, resolver_poisson
export ensamblar_KM, valores_propios
export ensamblar_sistema, resolver_sistema, mu_max
export parametros, malla_graduada, Re_modo

end # module
