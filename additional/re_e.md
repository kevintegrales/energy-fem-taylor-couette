El artículo define (ecuación 1)
$$
\mathrm{Re}_{i,o}=\frac{r_{i,o}\,\omega_{i,o}\,d}{\nu},\qquad d=r_o-r_i,\qquad \eta=\frac{r_i}{r_o},
$$
un Reynolds para cada cilindro, y además el número de Taylor $Ta$ (ec. 2) y el Reynolds de cizalle $\mathrm{Re}_s$ (ec. 12). Calculo $\hat\mu$ para dos geometrías: la nuestra ($\eta=0.5$) y la que usa el artículo en sus figuras ($\eta=0.714$).

En $\eta=0.714$ el máximo quedó en el borde de la grilla de $\alpha$ (el hueco es más angosto, así que el $\alpha$ óptimo es mayor). Repito barriendo $\alpha d$ en vez de $\alpha$.

La conclusión principal es que la cota de energía resulta ser una cota sobre el **Reynolds de cizalle** $\mathrm{Re}_s$ de la ecuación 12 del artículo, y que el número de Taylor que obtenemos es del mismo orden que el que el artículo da para la aparición de los vórtices de Taylor.

### De $\mu_{\max}$ a los números del artículo

El criterio de energía es $\nu>|A|\,\hat\mu$, con $|A|=\dfrac{|\omega_i-\omega_o|\,r_i^2r_o^2}{r_o^2-r_i^2}$ y $\hat\mu$ el máximo sobre $(m,\alpha)$ calculado con $A=1$. Como $\hat\mu$ es adimensional, solo depende de la geometría a través de $\eta$.

Para pasar a los Reynolds del artículo, despeja las velocidades angulares de la ecuación 1, $\omega_{i,o}=\dfrac{\nu\,\mathrm{Re}_{i,o}}{r_{i,o}\,d}$:
$$
\omega_i-\omega_o=\frac{\nu}{d\,r_i}\big(\mathrm{Re}_i-\eta\,\mathrm{Re}_o\big).
$$
Reemplazando en el criterio y simplificando con $r_o=1$, $r_i=\eta$, $d=1-\eta$:
$$
\big|\mathrm{Re}_i-\eta\,\mathrm{Re}_o\big|<\frac{(1-\eta)^2(1+\eta)}{\eta\,\hat\mu}.
$$
El lado izquierdo es, salvo una constante, exactamente el $\mathrm{Re}_s=\frac{2}{1+\eta}|\eta\mathrm{Re}_o-\mathrm{Re}_i|$ de la ecuación 12, así que
$$
\mathrm{Re}_s<\mathrm{Re}_{s,E}=\frac{2(1-\eta)^2}{\eta\,\hat\mu},\qquad\text{y como }\ Ta^{1/2}=\frac{(1+\eta)^4}{16\eta^2}\,\mathrm{Re}_s,\ \text{también }\ Ta<Ta_E .
$$
(La relación entre $Ta$ y $\mathrm{Re}_s$ sale de las ecuaciones 2 y 12; vale la pena que la verifiques.)

### Los números

Calculé $\hat\mu$ con tu código ($N=64$, refinando cerca del máximo); en ambos casos el modo más peligroso es axisimétrico ($m=0$):

| | $\eta=0.5$ (nuestro caso) | $\eta=0.714$ (Figs. 4–5 del artículo) |
|---|---|---|
| $\hat\mu$ | 0.01114 | 0.002717 |
| $\alpha d$ del modo más peligroso | 3.17 | 3.13 |
| $\mathrm{Re}_{s,E}$ | 89.8 | 84.3 |
| $\mathrm{Re}_{i,E}$ (cilindro exterior quieto) | 67.3 | 72.3 |
| $Ta_E$ | $1.29\times10^4$ | $7.96\times10^3$ |

Para cualquier par de rotaciones con $\mathrm{Re}_s$ bajo esos valores, el flujo de Couette es estable frente a toda perturbación.

### Cómo se compara con el artículo

- **Con la aparición de los vórtices de Taylor.** En el §4.1 y el §5.1, para $\eta\approx0.71$, el artículo sitúa el inicio de los vórtices en $Ta_c\approx10^4$. Nuestra cota, $Ta_E\approx8\times10^3$, queda por debajo, como debe ser (la teoría de energía nunca puede predecir estabilidad donde ya hay inestabilidad), y muy cerca. Con el cilindro exterior quieto, la cota de energía es casi exacta.
- **Con la rotación del cilindro exterior.** El criterio solo depende de $|\omega_i-\omega_o|$. En el plano $(\mathrm{Re}_o,\mathrm{Re}_i)$ de las Figs. 2 y 4, la región garantizada es una franja estrecha alrededor de la recta $\mathrm{Re}_i=\eta\,\mathrm{Re}_o$, que es la rotación rígida ($\omega_i=\omega_o$). La razón es la que vimos en el Cap. 1: la rotación rígida no aparece en $\bm D$, así que la teoría de energía no ve el efecto estabilizador de la rotación (el criterio de Rayleigh, «Rayleigh stable» en las figuras).
- **Con el régimen cuasi-kepleriano (§6).** Allí los experimentos y simulaciones encuentran flujos estables hasta $\mathrm{Re}_s\sim10^5$–$10^6$, mientras que nuestra cota solo garantiza estabilidad hasta $\mathrm{Re}_s\approx85$–$90$. Esa brecha enorme es justamente la zona donde podría haber una transición subcrítica, que es la pregunta abierta que discute el artículo.

Esto también corrige lo que te dije antes «de memoria» ($\mathrm{Re}\approx68$ para los vórtices con $\eta=0.5$): ahora el respaldo es el $Ta_c\approx10^4$ del artículo, aunque ese valor es para $\eta\approx0.71$ y es aproximado. Para una comparación precisa, el número que hay que contrastar es el que calcule el compañero que hace estabilidad lineal.