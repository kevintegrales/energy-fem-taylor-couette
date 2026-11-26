# ======================================================================
#  Tests: son los recuadros «Control» del Cap. 7 del Apunte 4.
#
#  Todas las etapas:       julia --project test/runtests.jl
#  Solo algunas etapas:    julia --project test/runtests.jl A B
#  Con el gestor de paquetes (modo ] en el REPL):   test
# ======================================================================
using FEMCouette
using LinearAlgebra
using Test

const ETAPAS = isempty(ARGS) ? ["A", "B", "C", "D"] : uppercase.(ARGS)

@testset "FEMCouette" begin

if "A" in ETAPAS
@testset "Etapa A: -u'' = f" begin
    # La matriz de rigidez de 4x4 del §4.6 (N = 3, h = 1/3)
    K, _ = ensamblar_poisson(range(0, 1, length = 4), x -> 1.0)
    @test K ≈ 3*[1 -1 0 0; -1 2 -1 0; 0 -1 2 -1; 0 0 -1 1]

    # Ejercicio 4.1: con f = 1 y N = 3, la solución en los nodos es exacta
    u = resolver_poisson(range(0, 1, length = 4), x -> 1.0)
    @test u ≈ [0, 1/9, 1/9, 0]

    # Control A: error en los nodos con f = π² sin(πx)
    f(x) = pi^2*sin(pi*x)
    errores = map((10, 20, 40)) do N
        x = range(0, 1, length = N + 1)
        maximum(abs.(resolver_poisson(x, f) .- sin.(pi .* x)))
    end
    @test errores[1] ≈ 6.80e-6 rtol = 1e-2
    @test errores[2] ≈ 4.23e-7 rtol = 1e-2
    @test errores[3] ≈ 2.64e-8 rtol = 1e-2
end
end

if "B" in ETAPAS
@testset "Etapa B: valores propios" begin
    # Ejercicio 4.2: matriz de masa elemental (h/6)[2 1; 1 2]
    _, M = ensamblar_KM(range(0, 1, length = 2))
    @test M ≈ [2 1; 1 2]/6

    # Control B, fila 1: -u'' = λu en (0, 1), λ1 → π²
    λ = [valores_propios(range(0, 1, length = N + 1))[1] for N in (10, 20, 40)]
    @test λ ≈ [9.9510, 9.8899, 9.8747] rtol = 1e-4

    # Control B, fila 2: laplaciano radial en (1, 2), λ1 → 9.7533
    λr = [valores_propios(range(1, 2, length = N + 1); peso = r -> r)[1] for N in (10, 20, 40)]
    @test λr ≈ [9.8371, 9.7742, 9.7585] rtol = 1e-4
end
end

if "C" in ETAPAS
@testset "Etapa C: el sistema" begin
    # Estructura: K y D hermíticas
    K, D, _ = ensamblar_sistema(1.0, 2.0, 16, 2, 3.0, 1.0)
    @test norm(K - K') < 1e-12
    @test norm(D - D') < 1e-12

    # Control C (Rin = 1, Rout = 2, A = 1)
    μ, _, maximag = resolver_sistema(1.0, 2.0, 16, 0, 3.0, 1.0)
    @test μ[1] ≈ 0.0110086 rtol = 1e-4
    @test μ[2] ≈ 0.0027811 rtol = 1e-4
    @test maximag < 1e-8
    @test μ[end] ≈ -μ[1] rtol = 1e-6                       # espectro simétrico
    @test mu_max(1.0, 2.0, 32, 0, 3.0, 1.0) ≈ 0.0110944 rtol = 1e-4
    @test mu_max(1.0, 2.0, 16, 1, 3.0, 1.0) ≈ 0.0108261 rtol = 1e-4

    # Simetrías (§3.4): A → -A, A → 2A, (m, α) → (-m, -α)
    μ0 = mu_max(1.0, 2.0, 16, 1, 3.0, 1.0)
    @test mu_max(1.0, 2.0, 16, 1, 3.0, -1.0) ≈ μ0 rtol = 1e-8
    @test mu_max(1.0, 2.0, 16, 1, 3.0, 2.0) ≈ 2μ0 rtol = 1e-8
    @test mu_max(1.0, 2.0, 16, -1, -3.0, 1.0) ≈ μ0 rtol = 1e-8
end
end


if "D" in ETAPAS
@testset "Escala de Re = Ω_in R_in d_r / ν" begin
    # η = 1/2: radios 1 y 2, A_c = -4/3
    Rin, Rout, A = parametros(0.5)
    @test (Rin, Rout) == (1.0, 2.0)
    @test A ≈ -4/3
    # Equivale a reescalar el resultado con A = 1 por (1-η)(1-η²)/η = 3/4
    @test Re_modo(0.5, 64, 0, π) ≈ 0.75/mu_max(1.0, 2.0, 64, 0, π, 1.0) rtol = 1e-10
    # Valores de la tabla (N = 64)
    @test Re_modo(0.5, 64, 0, π) ≈ 67.3289 rtol = 1e-5
    @test Re_modo(0.5, 64, 1, π) ≈ 68.45 rtol = 1e-3
end
end

end
