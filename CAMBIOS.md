# Cambios respecto de la versión anterior

Agregado para calcular las tablas con la definición `Re = Ω_in R_in d_r / ν`.
Todo lo anterior sigue funcionando igual (los 19 tests originales pasan).

1. **`src/parametros.jl`** (nuevo): `parametros(η)`, `malla_graduada(Rin, Rout, N)`,
   `Re_modo(η, N, m, α; graduada = false)`. Incluido y exportado en `src/FEMCouette.jl`.
2. **`src/sistema.jl`**: `ensamblar_sistema`, `resolver_sistema` y `mu_max` aceptan el
   argumento opcional `malla` (vector de `N + 1` nodos). El largo de cada elemento se
   calcula por elemento (`h = r_nodos[e+1] - r_nodos[e]`). Por defecto, malla uniforme.
3. **`scripts/tabla_alpha_k.jl`** (nuevo): tabla k × α para η = 1/2.
4. **`scripts/tabla_eta.jl`** (nuevo): tabla η | Re_E | α_E | k_E | L_E | Ta_E.
5. **`test/runtests.jl`**: etapa `D` con 5 tests de la escala nueva (24 tests en total).
6. **`Project.toml`**: dependencias `Printf` y `DelimitedFiles` (bibliotecas estándar).
7. **`README.md`**: sección «Tablas con Re = Ω_in R_in d_r / ν».

No incluidos en `Project.toml`: `WriteVTK` (lo usan los scripts `exportar_*.jl`) y
`Plots` (lo usa `graficos.jl`). Se instalan en el entorno global o con `] add`.
