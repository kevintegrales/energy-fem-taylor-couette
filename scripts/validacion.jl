# ======================================================================
#  Etapa D1 (Apunte 4, §7.4): validación en el límite de hueco angosto.
#  Debe converger a Re_E = 2√1708 ≈ 82.65.
#
#  Ejecutar desde la carpeta del proyecto:   julia --project scripts/validacion.jl
# ======================================================================
using FEMCouette

function validacion(; Rin = 1.0, δ = 0.01, αδ = 3.117, Ns = (16, 32, 64))
    Rout = Rin + δ
    Rm = (Rin + Rout)/2
    println("Hueco angosto: Rin = $Rin, δ = $δ, αδ = $αδ, m = 0")
    for N in Ns
        μ1 = mu_max(Rin, Rout, N, 0, αδ/δ, 1.0)
        ReE = 2*δ^2/(Rm^2*μ1) # Podemos sólo usar |A| = 1
        println("  N = $N   Re_E = ", round(ReE, digits = 2))
    end
    println("  valor de referencia: 2√1708 = ", round(2*sqrt(1708), digits = 2))
end

TODO_validacion(msg) = error("Falta completar: " * msg)

validacion()
