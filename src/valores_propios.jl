# ======================================================================
#  Etapa B (Apunte 4, §7.2):  K c = λ M c
#    peso(r) = 1 :  -u'' = λ u
#    peso(r) = r :  -(1/r)(r u')' = λ u      (laplaciano radial)
# ======================================================================

"""
    ensamblar_KM(x; peso = r -> 1.0) -> (K, M)

Rigidez `K[i, j] = ∫ φ_j' φ_i' peso dr` y masa `M[i, j] = ∫ φ_j φ_i peso dr`.
"""
function ensamblar_KM(x; peso = r -> 1.0)
    N = length(x) - 1                   # número de elementos
    K = zeros(N + 1, N + 1)             # rigidez (como en Poisson)
    M = zeros(N + 1, N + 1)             # masa (nueva)
    for e in 1:N
        h = x[e+1] - x[e]               # ancho del elemento e
        nodos = (e, e + 1)              # números globales de los 2 nodos del elemento
        dφ = (-1 / h, 1 / h)            # B1: derivadas de los dos sombreros
        for (ξ, w) in zip(GP, GW)
            r = (h / 2) * ξ + (h / 2) + x[e]    # B2: el punto de cuadratura en el elemento e
            dx = (h / 2) * w * peso(r)          # B3: peso de cuadratura por el jacobiano, y además por peso(r)
            φ = sombreros(ξ)
            for i in 1:2
                for j in 1:2
                    K[nodos[i], nodos[j]] += dφ[j] * dφ[i] * dx # B4: aporte a la integral de φ_j'·φ_i' (igual que A5)
                    M[nodos[i], nodos[j]] += φ[j] * φ[i] * dx   # B5: aporte a la integral de φ_j·φ_i
                end
            end
        end
    end
    return K, M
end

"""
    valores_propios(x; peso = r -> 1.0) -> λ

Valores propios de `K c = λ M c` con `u = 0` en los extremos, de menor a mayor.
"""
function valores_propios(x; peso = r -> 1.0)
    K, M = ensamblar_KM(x; peso)            # 1. ensamblar con todos los nodos
    int = 2:length(x)-1                     # 2. nodos interiores (como tu A6)
    Kint = K[int, int]                      # 3. recortar: condiciones de borde
    Mint = M[int, int]
    return eigvals(Symmetric(Kint), Symmetric(Mint))   # 4. resolver K c = λ M c
end