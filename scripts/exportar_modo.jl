# ======================================================================
#  Modo crítico de estabilidad por energía, en 3D, para ParaView.
#  Escribe resultados/modo_<η>.vts con la perturbación más peligrosa
#      u(r, θ, z) = Re[ ũ(r) exp(i(kθ + αz)) ]
#  y el flujo laminar U, en un cilindro hueco de altura n_periodos·L.
#
#  Ejecutar desde la carpeta del proyecto:
#      julia --project scripts/exportar_modo.jl
# ======================================================================
using FEMCouette, WriteVTK

# --- Parámetros: el modo crítico de la tabla para cada η ---
η = 0.5;   k = 0;   α = 3.171      # para η = 0.04: k = 1, α = 2.868
N = 64                             # elementos finitos en r (puntos radiales: N + 1)
n_periodos = 2                     # cuántos períodos L = 2π/α se dibujan en z
Nθ, Nz = 97, 81                    # puntos en θ y en z

# Escala del recap (longitudes en d_r, velocidades en Ω_in R_in)
r_in, r_out = η/(1 - η), 1/(1 - η)
A = -η/((1 - η)*(1 - η^2))         # A_c

# --- 1. Resolver el problema de valores propios ---
μ, ũ, _ = resolver_sistema(r_in, r_out, N, k, α, A)
println("η = $η, k = $k, α = $α:  Re = 1/μ_max = ", 1/μ[1])

# Normalizar: fijar la fase (ũ_r real en su máximo) y la amplitud (máximo = 1)
i0 = argmax(abs.(ũ[:, 1]))
ũ = ũ ./ ũ[i0, 1]
ũ = ũ ./ maximum(abs.(ũ))

# --- 2. Malla: los r son los nodos de elementos finitos (no hay que interpolar) ---
L  = 2π/α
rs = range(r_in, r_out, length = N + 1)
θs = range(0, 2π, length = Nθ)
zs = range(0, n_periodos*L, length = Nz)
I  = CartesianIndices((N + 1, Nθ, Nz))

x = Float32[rs[i[1]]*cos(θs[i[2]]) for i in I]
y = Float32[rs[i[1]]*sin(θs[i[2]]) for i in I]
z = Float32[zs[i[3]]               for i in I]

# --- 3. Campos en cada punto ---
fase(i) = exp(im*(k*θs[i[2]] + α*zs[i[3]]))
ur = Float32[real(ũ[i[1], 1]*fase(i)) for i in I]
ut = Float32[real(ũ[i[1], 2]*fase(i)) for i in I]
uz = Float32[real(ũ[i[1], 3]*fase(i)) for i in I]

# De componentes cilíndricas a cartesianas (ParaView necesita estas)
ux = Float32[ur[i]*cos(θs[i[2]]) - ut[i]*sin(θs[i[2]]) for i in I]
uy = Float32[ur[i]*sin(θs[i[2]]) + ut[i]*cos(θs[i[2]]) for i in I]

# Velocidad en el plano meridional (sin u_θ): con flechas muestra el giro de los vórtices
upx = Float32[ur[i]*cos(θs[i[2]]) for i in I]
upy = Float32[ur[i]*sin(θs[i[2]]) for i in I]

# Producción local de energía: -u·D·u = -2A u_r u_θ / r²
prod = Float32[-2A*ur[i]*ut[i]/rs[i[1]]^2 for i in I]

# Flujo laminar, por si se quiere mostrar junto al modo
Uθ(r) = (r_in/r - r_in*r/r_out^2)/(1 - η^2)
Ux = Float32[-Uθ(rs[i[1]])*sin(θs[i[2]]) for i in I]
Uy = Float32[ Uθ(rs[i[1]])*cos(θs[i[2]]) for i in I]

# --- 4. Escribir el archivo ---
mkpath("resultados")
nombre = "resultados/modo_eta$(replace(string(η), "." => "p"))_k$(k)"   # p en vez del punto
vtk_grid(nombre, x, y, z) do vtk
    vtk["u"]          = (ux, uy, uz)            # perturbación (vector)
    vtk["u_plano"]    = (upx, upy, uz)          # (u_r e_r + u_z e_z): para flechas en cortes verticales
    vtk["u_r"]        = ur
    vtk["u_theta"]    = ut
    vtk["u_z"]        = uz
    vtk["produccion"] = prod                    # -u·D·u
    vtk["U"]          = (Ux, Uy, zeros(Float32, size(Ux)))   # flujo laminar
end
println("Escrito $nombre.vts  (altura = $(n_periodos) períodos de L = $(round(L, digits = 3)))")
