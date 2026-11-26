# FEMCouette

Elementos finitos en `r` para el problema de estabilidad por energía de Taylor–Couette.
Es la tarea del Apunte 4 (Caps. 6 y 7). Para cada par `(m, α)` se calcula el mayor valor
propio `μ_max(m, α)`, y `1/Re_E = max μ_max(m, α)`.

## Estructura

```
FEMCouette/
├── Project.toml            # nombre del paquete y dependencias (solo LinearAlgebra)
├── README.md
├── src/                    # el código "de verdad": un módulo con funciones
│   ├── FEMCouette.jl       #   el módulo: incluye los otros archivos y exporta
│   ├── cuadratura.jl       #   Gauss y sombreros (ya está hecho)
│   ├── poisson.jl          #   etapa A   ← rellenar A1–A7
│   ├── valores_propios.jl  #   etapa B   ← rellenar B1
│   └── sistema.jl          #   etapa C   ← rellenar C1–C6
├── test/
│   └── runtests.jl         # los recuadros «Control» del apunte, como tests
└── scripts/                # experimentos que USAN el módulo (etapa D)
    ├── validacion.jl       #   D1: hueco angosto, Re_E → 82.65   ← rellenar D1
    ├── barridos.jl         #   D2: μ_max(m, α) y el máximo       ← rellenar D2
    └── graficos.jl         #   D2 y D3: gráficos con Plots        ← rellenar D3
```

La separación es la habitual en Julia: `src/` contiene funciones reutilizables y
sin efectos (no imprimen ni guardan archivos), `test/` comprueba que esas funciones
están bien, y `scripts/` las usa para producir resultados.

Cada hueco es una llamada `TODO("...")`. Si el programa llega a una, se detiene con el
mensaje `Falta completar: ...`, que dice cuál es. Al rellenar un hueco, reemplaza toda la
llamada `TODO(...)` por tu código.

## Cómo trabajar

Todos los comandos se ejecutan **desde la carpeta `FEMCouette/`**. La opción `--project`
le dice a Julia que use el `Project.toml` de esta carpeta.

**1. Rellenar una etapa y correr sus tests.** Por ejemplo, después de completar
`src/poisson.jl`:

```
julia --project test/runtests.jl A
```

Se puede pedir más de una etapa (`A B`) o ninguna, para correrlas todas. Si un test
falla, Julia muestra el valor esperado y el obtenido.

**2. Ejecutar los experimentos** (cuando pasen los tests de la etapa C):

```
julia --project scripts/validacion.jl
julia --project scripts/barridos.jl      # guarda resultados/barrido.csv
julia --project scripts/graficos.jl      # necesita Plots, ver abajo
```

**Desde el REPL (más rápido para iterar).** Abre `julia --project` en la carpeta y escribe

```julia
using FEMCouette
mu_max(1.0, 2.0, 32, 0, 3.0, 1.0)    # ≈ 0.0110944 cuando todo esté bien
```

Para correr todos los tests desde el REPL: tecla `]` y luego `test`.

Si cambias un archivo de `src/`, Julia no se entera hasta que reinicias el REPL. Para
evitarlo se usa el paquete **Revise**: instálalo una vez en el entorno global (`julia`
sin `--project`, luego `] add Revise`) y en cada sesión escribe `using Revise` **antes** de
`using FEMCouette`. Desde ese momento, los cambios en `src/` se cargan solos.

## Plots

`Plots` no es dependencia del proyecto, para que los tests no tengan que instalarlo.
Instálalo una vez en el entorno global: `julia` (sin `--project`), luego `] add Plots`.
Con `--project`, Julia busca primero en el proyecto y después en el entorno global, así
que `scripts/graficos.jl` lo encontrará.

## Orden sugerido

| Hueco            | Archivo                  | Apunte 4 | Test       |
|------------------|--------------------------|----------|------------|
| A1–A7            | `src/poisson.jl`         | §7.1     | `A`        |
| B1               | `src/valores_propios.jl` | §7.2     | `B`        |
| C1–C6            | `src/sistema.jl`         | §7.3     | `C`        |
| D1               | `scripts/validacion.jl`  | §7.4     | (imprime)  |
| D2               | `scripts/barridos.jl`    | §7.4     | (imprime)  |
| D3               | `scripts/graficos.jl`    | §7.4     | (gráfico)  |

## Tabla del Re umbral por modo, con Re = Ω_in R_in d_r / ν

`scripts/tabla_alpha_k.jl` calcula, para una razón de radios `η = R_in/R_out` fija,
el número de Reynolds umbral de cada modo `(k, α)`:

```
Re(k, α) = 1/μ_max(k, α),        Re = Ω_in R_in d_r / ν,
```

donde `k` es el número de onda azimutal (en el código se llama `m`), `α` el número de
onda axial y `d_r = R_out - R_in`. La energía de una perturbación de ese modo decae si
`Re < Re(k, α)`; el número de Reynolds de energía es el mínimo sobre todos los modos.

```
julia --project scripts/tabla_alpha_k.jl        # N = 256 elementos (unos 3-4 minutos)
julia --project scripts/tabla_alpha_k.jl 64     # N = 64 (segundos; error ≈ 0.05 %)
```

Imprime la tabla y la guarda en `resultados/tabla_alpha_k.csv` (filas `k = 0…5`,
columnas `α = π/2, π, …, 3π`). Para `η = 1/2` el mínimo de la grilla es
`Re = 67.29` en `k = 0`, `α = π` (con `N = 256`).

**La escala.** Con longitudes en `d_r` y velocidades en `Ω_in R_in` (cilindro exterior
quieto), los radios y la constante del término `D u` son

```
Rin = η/(1 - η),    Rout = 1/(1 - η),    A_c = -η/((1 - η)(1 - η²)),
```

y con ellos `1/μ_max` es directamente el `Re` del modo. Están en `src/parametros.jl`:
`parametros(η)` devuelve `(Rin, Rout, A_c)` y `Re_modo(η, N, m, α)` devuelve `1/μ_max`.
(Con `A = 1`, como en `scripts/barridos.jl`, hay que multiplicar `1/μ_max` por
`(1 - η)(1 - η²)/η`, que vale `3/4` para `η = 1/2`; da el mismo resultado.)

Los tests de esta escala están en el bloque `D` de `test/runtests.jl`:
`julia --project test/runtests.jl D`.

## Dependencias

- `LinearAlgebra`, `Printf`, `DelimitedFiles`: declaradas en `Project.toml`.
- `WriteVTK`: la usan `scripts/exportar_laminar.jl`, `scripts/exportar_modo.jl` y
  `scripts/exportar_vtk.jl`, pero **no** está declarada en `Project.toml`
  (agregarla con `] add WriteVTK` si se quiere que el proyecto sea autocontenido).
- `Plots`: la usa `scripts/graficos.jl`; no está declarada (ver la sección «Plots»).

## Tablas con Re = Ω_in R_in d_r / ν

Escala del recap y de Kumar: longitudes en `d_r = R_out - R_in`, velocidades en
`Ω_in R_in`, cilindro interior girando y exterior quieto. En esta escala,
`1/mu_max` es directamente el Reynolds umbral de cada modo, sin reescalar.

- `src/parametros.jl`: `parametros(η)` da `(Rin, Rout, A_c)`; `Re_modo(η, N, m, α)`
  da el Re umbral del modo; `malla_graduada(Rin, Rout, N)` da nodos más densos cerca
  de las paredes (opción `graduada = true` en `Re_modo`).
- `src/sistema.jl` acepta una malla cualquiera con el argumento opcional `malla`.
  Por defecto sigue siendo uniforme, así que todo lo anterior da lo mismo.

| Script | Qué calcula | Tiempo |
|--------|-------------|--------|
| `scripts/tabla_alpha_k.jl` | Re umbral para k = 0…5 y α = π/2, π, …, 3π, con η = 1/2 (malla uniforme, N = 256 por defecto) | ≈ 4 min (`… 64`: segundos) |
| `scripts/tabla_eta.jl` | Para cada η: Re_E, α_E, k_E, L_E = 2π/α_E, Ta_E (malla graduada + extrapolación) | ≈ 10 min (o pasar los η como argumentos) |

```
julia --project scripts/tabla_alpha_k.jl          # N = 256
julia --project scripts/tabla_alpha_k.jl 64       # N = 64, rápido
julia --project scripts/tabla_eta.jl              # los 17 valores de η
julia --project scripts/tabla_eta.jl 0.5 0.04     # solo esos η
```

Los resultados se guardan en `resultados/tabla_alpha_k.csv` y `resultados/tabla_eta.csv`.

**Valores esperados.** Tabla α/k (N = 256), por ejemplo: k = 0, α = π → 67.29;
k = 1, α = π → 68.41. Tabla en η, por ejemplo: η = 0.5 → Re_E = 67.28, α_E = 3.171,
k_E = 0; η = 0.04 → Re_E = 171.82, α_E = 2.868, k_E = 1. El modo crítico pasa de
k_E = 0 a k_E = 1 entre η = 0.1 y η = 0.08.

**Notación.** El número de onda azimutal se llama `k` en la pizarra y en las tablas,
y `m` en el código.

**Tests.** La etapa `D` de `test/runtests.jl` verifica la escala nueva:
`julia --project test/runtests.jl D`.
