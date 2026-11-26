# ======================================================================
#  Etapa C (Apunte 4, §7.3): el sistema (Mat) para un par (m, α)
#    velocidades: sombreros, nulas en Rin y Rout
#    presión reescalada π̃ = -ζ̃/μ : constante en cada elemento
#  Orden de las incógnitas:  [u_r (N+1) ; u_θ (N+1) ; u_z (N+1) ; π̃ (N)]
#  Todas las entradas están en la caja «El problema matricial» del §6.5.
# ======================================================================

"""
    ensamblar_sistema(Rin, Rout, N, m, α, A; malla) -> (K, D, B)

Matrices de las formas `a` (K), `d` (D) y `b` (B) del Cap. 6, en una malla de `N`
elementos. Fila = función test, columna = incógnita. Incluye los nodos del borde.
Por defecto la malla es uniforme; con `malla` se puede dar cualquier vector creciente
de `N + 1` radios, de `Rin` a `Rout` (por ejemplo, `malla_graduada(Rin, Rout, N)`).
"""
function ensamblar_sistema(Rin, Rout, N, m, α, A; malla = range(Rin, Rout, length = N + 1))
    r_nodos = malla
    nv = N + 1                                   # nodos de velocidad
    K = zeros(ComplexF64, 3nv, 3nv)              # forma a
    D = zeros(ComplexF64, 3nv, 3nv)              # forma d
    B = zeros(ComplexF64, N, 3nv)                # forma b
    for e in 1:N
        h = r_nodos[e+1] - r_nodos[e]            # largo del elemento e
        nodos = (e, e + 1)
        dφ = (-1/h, 1/h)
        for (ξ, w) in zip(GP, GW)
            r = r_nodos[e] + h*(ξ + 1)/2
            dx = w*h/2*r                         # ¡incluye el peso r!
            φ = sombreros(ξ)
            for i in 1:2, j in 1:2
                I, J = nodos[i], nodos[j]
                Ir, Iθ, Iz = I, nv + I, 2nv + I  # filas: test φ_i en cada componente
                Jr, Jθ, Jz = J, nv + J, 2nv + J  # columnas: incógnita φ_j
                grad = dφ[j]*dφ[i]
                masa = φ[j]*φ[i]
                K[Ir, Jr] += (grad + ((m^2 + 1)/(r^2) + α^2) * masa) * dx   # C1: bloque K^{rr}
                K[Iθ, Jθ] += (grad + ((m^2 + 1)/(r^2) + α^2) * masa) * dx   # C1: bloque K^{θθ}
                K[Iz, Jz] += (grad + (m^2 / r^2 + α^2) * masa) * dx         # C1: bloque K^{zz}
                K[Ir, Jθ] += ((2im * m) / r^2) * masa * dx                  # C2: acoplamiento K^{rθ}
                K[Iθ, Jr] += - ((2im * m) / r^2) * masa * dx                # C2: acoplamiento K^{θr} (signo opuesto)
                D[Ir, Jθ] += (A / r^2) * masa * dx                          # C3: D^0
                D[Iθ, Jr] += (A / r^2) * masa * dx                          # C3: D^0
            end
            for j in 1:2                         # fila e de B: test χ_e
                J = nodos[j]
                B[e, J]       += (dφ[j] + φ[j] / r) * dx    # C4: B^r
                B[e, nv + J]  += (1im * m / r) * φ[j] * dx  # C4: B^θ
                B[e, 2nv + J] += 1im * α * φ[j] * dx        # C4: B^z
            end
        end
    end
    return K, D, B
end

"""
    resolver_sistema(Rin, Rout, N, m, α, A; malla) -> (μ, u, max_imag)

- `μ`: valores propios reales, de mayor a menor.
- `u`: matriz `(N+1) × 3` con `u_r, u_θ, u_z` en los nodos para el mayor `μ`
  (incluye los ceros del borde).
- `max_imag`: la mayor parte imaginaria de los valores propios (debería ser ≈ 0).
"""
function resolver_sistema(Rin, Rout, N, m, α, A; malla = range(Rin, Rout, length = N + 1))
    K, D, B = ensamblar_sistema(Rin, Rout, N, m, α, A; malla)
    nv = N + 1
    int = 2:nv-1                                 # nodos interiores
    libres = [int; nv .+ int; 2nv .+ int]        # incógnitas de velocidad que sobreviven
    K = K[libres, libres]; D = D[libres, libres]; B = B[:, libres]
    n = length(libres)
    S = [K B'; B zeros(N, N)]                            # C5: la matriz por bloques [K B*; B 0] (el bloque de ceros es de N×N)
    P = [-D zeros(n, N); zeros(N, n) zeros(N, N)]   # C6: la matriz por bloques [-D 0; 0 0] (cuida los tamaños de los ceros)
    F = eigen(P, S)                              # P x = μ S x
    μ = real.(F.values)
    orden = sortperm(μ, rev = true)              # de mayor a menor
    x = F.vectors[:, orden[1]]
    ni = N - 1                                   # nodos interiores por componente
    u = zeros(ComplexF64, nv, 3)
    for c in 1:3
        u[int, c] = x[(c-1)*ni+1 : c*ni]
    end
    return μ[orden], u, maximum(abs.(imag.(F.values)))
end

"""
    mu_max(Rin, Rout, N, m, α, A; malla)

El mayor valor propio `μ_max(m, α)`. Es lo que se maximiza sobre `(m, α)`.
"""
mu_max(Rin, Rout, N, m, α, A; malla = range(Rin, Rout, length = N + 1)) =
    resolver_sistema(Rin, Rout, N, m, α, A; malla)[1][1]
