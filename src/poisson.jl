# ======================================================================
#  Etapa A (Apunte 4, §7.1):  -u'' = f en (a, b),  u(a) = u(b) = 0
#  Elementos lineales (sombreros). Fórmulas: §4.6.
# ======================================================================

"""
    ensamblar_poisson(x, f) -> (K, b)

Matriz de rigidez `K[i, j] = ∫ φ_j' φ_i' dx` y vector `b[i] = ∫ f φ_i dx`, ensambladas
elemento por elemento sobre los nodos `x` (incluye los nodos del borde).
"""
function ensamblar_poisson(x, f)
    N = length(x) - 1                   # número de elementos
    K = zeros(N + 1, N + 1)
    b = zeros(N + 1)
    for e in 1:N
        h = x[e+1] - x[e]               # Ancho del elemento e
        nodos = (e, e + 1)              # números globales de los 2 nodos del elemento
        dφ = (-1 / h, 1 / h)            # A1: tupla con las derivadas de los dos sombreros (son constantes)
        for (ξ, w) in zip(GP, GW)
            xq = (h / 2) * ξ + (h / 2) + x[e]   # A2: el punto de cuadratura, llevado al elemento e
            dx = (h / 2) * w                    # A3: peso de cuadratura por el jacobiano
            φ = sombreros(ξ)
            for i in 1:2
                b[nodos[i]] += f(xq) * φ[i] * dx    # A4: aporte a la integral de f·φ_i
                for j in 1:2
                    K[nodos[i], nodos[j]] += dφ[i] * dφ[j] * dx     # A5: aporte a la integral de φ_j'·φ_i'
                end
            end
        end
    end
    return K, b
end

"""
    resolver_poisson(x, f) -> u

Valores nodales de la solución aproximada de `-u'' = f` con `u = 0` en los extremos.
"""
function resolver_poisson(x, f)
    K, b = ensamblar_poisson(x, f)
    N = length(x) - 1
    int = 2:N            # A6: rango con los índices de los nodos interiores
    u = zeros(length(x))               # en los extremos queda u = 0
    u[int] = K[int, int] \ b[int]      # A7: resolver el sistema reducido
    return u
end
