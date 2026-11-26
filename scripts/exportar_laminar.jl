# ======================================================================
#  Flujo laminar de Taylor–Couette en 3D, para ParaView.
#  Escribe resultados/laminar.vts (malla estructurada en un cilindro hueco).
#
#  Ejecutar desde la carpeta del proyecto:
#      julia --project scripts/exportar_laminar.jl
# ======================================================================
using WriteVTK

# --- Parámetros (escala del recap: longitudes en d_r, velocidades en Ω_in R_in) ---
η  = 0.5                    # razón de radios R_in/R_out
H  = 4.0                    # altura del cilindro que se dibuja (en unidades de d_r)
Nr, Nθ, Nz = 21, 97, 41     # número de puntos en r, θ y z

r_in  = η/(1 - η)
r_out = 1/(1 - η)

# Velocidad azimutal del flujo laminar (foto 3 del recap): vale 1 en r_in y 0 en r_out
Uθ(r) = (r_in/r - r_in*r/r_out^2)/(1 - η^2)

# --- Malla en coordenadas cilíndricas ---
rs = range(r_in, r_out, length = Nr)
θs = range(0, 2π, length = Nθ)          # incluye 0 y 2π, para que la superficie quede cerrada
zs = range(0, H, length = Nz)

# Coordenadas cartesianas de cada punto (arreglos 3D de tamaño Nr × Nθ × Nz)
x = [r*cos(θ) for r in rs, θ in θs, z in zs]
y = [r*sin(θ) for r in rs, θ in θs, z in zs]
z = [z        for r in rs, θ in θs, z in zs]

# --- Campos en cada punto ---
# U = Uθ(r) e_θ, con e_θ = (-sin θ, cos θ, 0)
Ux  = [-Uθ(r)*sin(θ) for r in rs, θ in θs, z in zs]
Uy  = [ Uθ(r)*cos(θ) for r in rs, θ in θs, z in zs]
Uz  = zeros(Nr, Nθ, Nz)
Uth = [ Uθ(r)        for r in rs, θ in θs, z in zs]

# --- Escribir el archivo ---
mkpath("resultados")
vtk_grid("resultados/laminar", x, y, z) do vtk
    vtk["U"]       = (Ux, Uy, Uz)       # vector: ParaView lo reconoce como velocidad
    vtk["U_theta"] = Uth                # escalar: para colorear
end
println("Escrito resultados/laminar.vts  (η = $η, r ∈ [$r_in, $r_out], z ∈ [0, $H])")
