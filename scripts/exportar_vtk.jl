# ======================================================================
#  Exporta a ParaView el flujo base, la perturbación más peligrosa y su suma.
#
#  Ejecutar desde la carpeta del proyecto:   julia --project scripts/exportar_vtk.jl
#  Resultado: resultados/couette.vtk  (formato VTK "legacy", texto plano)
# ======================================================================
using FEMCouette

# ---------------- parámetros ----------------
Rin, Rout = 1.0, 2.0
Ω1, Ω2 = 1.0, 0.0          # velocidades angulares de los cilindros (interior gira, exterior quieto)
m, α = 0, 3.15             # el modo más peligroso (salida de barridos.jl)
N = 48                     # elementos en r
nθ, nz = 48, 40            # puntos en θ y en z
nondas = 2                 # cuántas longitudes de onda 2π/α mostrar en z
ε = 0.3                    # amplitud de la perturbación en la suma, relativa al máximo de |U|

# ---------------- flujo base de Couette: V(r) = a r + B/r ----------------
a = (Ω2*Rout^2 - Ω1*Rin^2)/(Rout^2 - Rin^2)
B = (Ω1 - Ω2)*Rin^2*Rout^2/(Rout^2 - Rin^2)
V(r) = a*r + B/r
A = -B                     # la A de la pizarra (Cap. 1 del Apunte 4)

# ---------------- la perturbación ----------------
μ, u, _ = resolver_sistema(Rin, Rout, N, m, α, A)
k = argmax(abs.(u[:, 1]))
u = u ./ u[k, 1]                       # fase: u_r real
u = u ./ maximum(abs.(u))              # escala: máximo 1
println("μ_max = ", μ[1], "   (A = $A)")

# ---------------- grilla en (r, θ, z) ----------------
rs = range(Rin, Rout, length = N + 1)  # los mismos nodos del método
θs = range(0, 2π, length = nθ + 1)     # incluye 2π para cerrar el anillo
zs = range(0, nondas*2π/α, length = nz)
npts = length(rs)*length(θs)*length(zs)

Umax = maximum(abs.(V.(rs)))
puntos = zeros(npts, 3)
base = zeros(npts, 3); pert = zeros(npts, 3); total = zeros(npts, 3)
ur_pert = zeros(npts)

p = 0
for z in zs, θ in θs, (i, r) in enumerate(rs)     # r varía más rápido (orden de VTK)
    global p += 1
    c, s = cos(θ), sin(θ)
    onda = exp(im*(m*θ + α*z))
    pr, pθ, pz = real(u[i, 1]*onda), real(u[i, 2]*onda), real(u[i, 3]*onda)
    puntos[p, :] = [r*c, r*s, z]
    base[p, :]   = [-V(r)*s, V(r)*c, 0.0]                  # V e_θ en cartesianas
    pert[p, :]   = [pr*c - pθ*s, pr*s + pθ*c, pz]          # u_r e_r + u_θ e_θ + u_z e_z
    total[p, :]  = base[p, :] .+ ε*Umax .* pert[p, :]
    ur_pert[p]   = pr
end

# ---------------- escribir el archivo ----------------
fmt(x) = round(x, sigdigits = 5)        # 5 cifras bastan para ver; el archivo pesa menos

function escribir_vectores(io, nombre, M)
    println(io, "VECTORS $nombre float")
    for p in axes(M, 1)
        println(io, fmt(M[p, 1]), " ", fmt(M[p, 2]), " ", fmt(M[p, 3]))
    end
end

mkpath("resultados")
open("resultados/couette.vtk", "w") do io
    println(io, "# vtk DataFile Version 3.0")
    println(io, "Couette: flujo base y perturbacion de energia (m = $m, alpha = $α)")
    println(io, "ASCII")
    println(io, "DATASET STRUCTURED_GRID")
    println(io, "DIMENSIONS $(length(rs)) $(length(θs)) $(length(zs))")
    println(io, "POINTS $npts float")
    for p in 1:npts
        println(io, fmt(puntos[p, 1]), " ", fmt(puntos[p, 2]), " ", fmt(puntos[p, 3]))
    end
    println(io, "POINT_DATA $npts")
    escribir_vectores(io, "base", base)
    escribir_vectores(io, "perturbacion", pert)
    escribir_vectores(io, "total", total)
    println(io, "SCALARS ur_perturbacion float 1")
    println(io, "LOOKUP_TABLE default")
    foreach(x -> println(io, fmt(x)), ur_pert)
end
println("Guardado resultados/couette.vtk  ($npts puntos)")
