# ======================================================================
#  Ingredientes comunes (Apunte 4, §4.6). Este archivo ya está completo.
# ======================================================================

"Puntos de la regla de Gauss de 2 puntos en el intervalo de referencia [-1, 1]."
const GP = (-1/sqrt(3), 1/sqrt(3))

"Pesos de la regla de Gauss de 2 puntos (exacta para polinomios de grado ≤ 3)."
const GW = (1.0, 1.0)

"""
    sombreros(ξ)

Valores de los dos sombreros locales en el punto `ξ ∈ [-1, 1]` del elemento de
referencia: el que baja (vale 1 en ξ = -1) y el que sube (vale 1 en ξ = 1).
"""
sombreros(ξ) = ((1 - ξ)/2, (1 + ξ)/2)
