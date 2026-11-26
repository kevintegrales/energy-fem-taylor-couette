# ======================================================================
#  Tabla  η | Re_E | α_E | k_E | L_E | Ta_E   (Re = Ω_in R_in d_r / ν)
#
#  Para cada η busca el modo más peligroso: el (k, α) que minimiza el Re umbral
#  1/μ_max(k, α). Usa la malla graduada (nodos más densos cerca de las paredes),
#  que para η pequeño converge mucho más rápido que la uniforme. Pasos para cada η:
#    1. Para cada k, barrido grueso en α ∈ [0.5, 8] (paso 0.25) y sección áurea,
#       con N = 64. Se queda con el k de menor Re (k_E).
#    2. Afina α con sección áurea con N = 128 y extrapola con el de N = 64
#       (el error de elementos lineales es de orden h²)  ->  α_E.
#    3. Calcula Re en α_E con N = 32, 64 y 128 y extrapola dos veces
#       (Richardson / Romberg)  ->  Re_E.
#    4. L_E = 2π/α_E  y  Ta_E = (1+η)⁶/(64η⁴) Re_E².
#
#  Ejecutar desde la carpeta del proyecto:
#      julia --project scripts/tabla_eta.jl                  # todos los η (≈ 10 min)
#      julia --project scripts/tabla_eta.jl 0.5 0.1 0.04     # solo esos η
# ======================================================================
using FEMCouette
using Printf
using DelimitedFiles

# --- Parámetros ---
ηs_defecto = [0.99, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2,
              0.1, 0.08, 0.06, 0.05, 0.04, 0.03, 0.02]
ηs = isempty(ARGS) ? ηs_defecto : parse.(Float64, ARGS)
ks_para(η) = η > 0.15 ? (0:2) : (0:3)     # k mayores dan Re mucho mayores (verificado)
αs_grueso  = 0.5:0.25:8.0

"""
    seccion_aurea(f, a, b; iter) -> (x, f(x))

Mínimo de `f` en `[a, b]`, suponiendo un solo mínimo en el intervalo. Cada paso
descarta la parte donde `f` es mayor y achica el intervalo por un factor ≈ 0.618.
"""
function seccion_aurea(f, a, b; iter = 25)
    φ = (sqrt(5) - 1)/2
    c = b - φ*(b - a);  d = a + φ*(b - a)
    fc = f(c);  fd = f(d)
    for _ in 1:iter
        if fc < fd
            b, d, fd = d, c, fc
            c = b - φ*(b - a);  fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + φ*(b - a);  fd = f(d)
        end
    end
    x = (a + b)/2
    return x, f(x)
end

"""
    mejor_alpha(η, N, k) -> (α, Re)

Mínimo en α del Re umbral para un k fijo: barrido grueso y luego sección áurea
entre los vecinos del mejor punto de la grilla.
"""
function mejor_alpha(η, N, k)
    Rs = [Re_modo(η, N, k, α; graduada = true) for α in αs_grueso]
    i = argmin(Rs)
    a = αs_grueso[max(i - 1, 1)];  b = αs_grueso[min(i + 1, length(αs_grueso))]
    return seccion_aurea(α -> Re_modo(η, N, k, α; graduada = true), a, b)
end

"""
    modo_critico(η) -> (Re_E, α_E, k_E)
"""
function modo_critico(η)
    # 1. k_E con N = 64
    candidatos = [(k, mejor_alpha(η, 64, k)...) for k in ks_para(η)]   # (k, α, Re)
    kE, α64, _ = candidatos[argmin([c[3] for c in candidatos])]
    # 2. α_E: afinar con N = 128 y extrapolar
    α128, _ = seccion_aurea(α -> Re_modo(η, 128, kE, α; graduada = true), α64 - 0.05, α64 + 0.05; iter = 15)
    αE = α128 + (α128 - α64)/3
    # 3. Re_E: tres mallas y extrapolación doble (error ∝ h² + h⁴ + ...)
    R32, R64, R128 = (Re_modo(η, N, kE, αE; graduada = true) for N in (32, 64, 128))
    R1a = R64 + (R64 - R32)/3              # elimina h² usando N = 32 y 64
    R1b = R128 + (R128 - R64)/3            # elimina h² usando N = 64 y 128
    ReE = R1b + (R1b - R1a)/15             # elimina h⁴
    return ReE, αE, kE
end

# --- Cálculo ---
filas = Any[]
println("   η       Re_E     α_E   k_E    L_E       Ta_E")
for η in ηs
    ReE, αE, kE = modo_critico(η)
    LE = 2π/αE
    TaE = (1 + η)^6/(64η^4)*ReE^2
    @printf("%5.2f  %9.2f  %6.3f  %3d  %6.3f  %10.2e\n", η, ReE, αE, kE, LE, TaE)
    flush(stdout)
    push!(filas, [η, ReE, αE, kE, LE, TaE])
end

# --- Guardar ---
mkpath("resultados")
tabla = vcat(permutedims(["eta", "Re_E", "alpha_E", "k_E", "L_E", "Ta_E"]),
             permutedims(reduce(hcat, filas)))
writedlm("resultados/tabla_eta.csv", tabla, ',')
println("Guardado en resultados/tabla_eta.csv")
