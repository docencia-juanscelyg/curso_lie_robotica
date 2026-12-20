# 5. Controlabilidad de sistemas no holónomos

[← 4. Distribuciones, Frobenius y Chow–Rashevskii](04_distribuciones.md) · [Índice](../teoria.md) · [6. El uniciclo en SE(2): corchetes y límites de la linealización →](06_uniciclo_se2.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

## 5.1 La filtración de una distribución

Chow–Rashevskii ([§4.3](04_distribuciones.md#43-accesibilidad-y-controlabilidad)) pide que los
corchetes llenen el espacio, pero no dice **cuántos niveles** de corchetes hacen falta. Esa
información la da la **filtración** (Murray, Li y Sastry, 1994, cap. 7):

$$
\Delta_1 = \mathrm{span}\{g_1, \ldots, g_m\},\qquad
\Delta_{k+1} = \Delta_k + [\Delta_1, \Delta_k],
$$

donde $[\Delta_1, \Delta_k] = \mathrm{span}\{[f, g] : f\in\Delta_1,\ g\in\Delta_k\}$. Por la
identidad de Jacobi, $\Delta_k$ contiene todos los corchetes de longitud $\le k$ de los $g_i$, no
solo los de la forma $[g_i, [g_j, [\ldots]]]$.

- El **vector de crecimiento** en $q$ es $r(q) = (r_1, r_2, \ldots)$ con $r_k = \dim\Delta_k(q)$.
- $q$ es un **punto regular** si $r$ es constante en un entorno de $q$.
- Si $r_\kappa = n$ en $q$, el menor $\kappa$ con esa propiedad es el **grado de no holonomía**.

El grado de no holonomía mide lo «difícil» que es moverse en la dirección peor: un desplazamiento
de tamaño $\varepsilon$ en una dirección que solo aparece en $\Delta_\kappa$ requiere maniobras de
amplitud $\varepsilon^{1/\kappa}$. Aparcar un coche con remolque exige maniobras más amplias que
aparcar un coche solo, por esta razón.

## 5.2 Base de Philip Hall

Para calcular $\Delta_k$ no hace falta evaluar todos los corchetes posibles: muchos son
redundantes por la antisimetría ($[A, A] = 0$, $[B, A] = -[A, B]$) y por la identidad de Jacobi.
Una **base de Philip Hall** es una selección de corchetes formales que es una base del **álgebra de
Lie libre** generada por $m$ símbolos (Murray, Li y Sastry, 1994, cap. 7). Se construye así:

1. Los generadores $g_1 < g_2 < \cdots < g_m$ están en la base.
2. Las palabras se ordenan primero por longitud; dentro de una misma longitud, por orden de
   generación.
3. $[A, B]$ está en la base si $A$ y $B$ lo están, $A < B$, y o bien $B$ es un generador, o bien
   $B = [C, D]$ con $C\le A$.

Para dos generadores, hasta longitud 4:

| longitud | elementos | número |
|---|---|---|
| 1 | $g_1,\ g_2$ | 2 |
| 2 | $[g_1, g_2]$ | 1 |
| 3 | $[g_1,[g_1,g_2]],\ [g_2,[g_1,g_2]]$ | 2 |
| 4 | $[g_1,[g_1,[g_1,g_2]]],\ [g_2,[g_1,[g_1,g_2]]],\ [g_2,[g_2,[g_1,g_2]]]$ | 3 |

El elemento que «falta» en longitud 4, $[g_1,[g_2,[g_1,g_2]]]$, no es independiente: por Jacobi
es igual a $[g_2,[g_1,[g_1,g_2]]]$ (ejercicio 12). El número de elementos de longitud $L$ con $m$
generadores lo da la **fórmula de Witt**,

$$
d_m(L) = \frac1L\sum_{d\mid L}\mu(d)\,m^{L/d},
$$

con $\mu$ la función de Möbius: $d_2 = 2, 1, 2, 3, 6, 9,\ldots$ y $d_3 = 3, 3, 8, 18,\ldots$

Evaluados en los campos de un sistema concreto, los elementos de la base de Hall de longitud
$\le k$ **generan** $\Delta_k$; en general no son independientes, porque los campos concretos
cumplen relaciones adicionales a las del álgebra libre. El algoritmo práctico de
`lielib.noholonomos.filtracion` recorre la base de Hall por longitudes y se queda con los
elementos que aumentan el rango en el punto.

## 5.3 Cuatro ejemplos

**Uniciclo**, $q = (x, y, \theta)$: $g_1 = (\cos\theta, \sin\theta, 0)$, $g_2 = (0, 0, 1)$,
$[g_1, g_2] = (\sin\theta, -\cos\theta, 0)$. Crecimiento $(2, 3)$, grado 2, en todos los puntos.

**Coche** (tracción trasera, ángulo de dirección $\phi$, batalla $l$), $q = (x, y, \theta, \phi)$:

$$
g_1 = \Big(\cos\theta,\ \sin\theta,\ \tfrac{\tan\phi}{l},\ 0\Big),\qquad g_2 = (0, 0, 0, 1),
$$

$$
[g_1, g_2] = \Big(0, 0, -\tfrac{1}{l\cos^2\phi}, 0\Big),\qquad
[g_1, [g_1, g_2]] = \tfrac{1}{l\cos^2\phi}\,\big(-\sin\theta,\ \cos\theta,\ 0,\ 0\big).
$$

El primer corchete es «girar», el segundo es «moverse de lado». Crecimiento $(2, 3, 4)$, grado 3:
el determinante de los cuatro campos es $1/(l^2\cos^4\phi)\ne 0$ para $|\phi|<\pi/2$.

**Coche con remolque** (distancia $d$ al eje del remolque), $q = (x, y, \phi, \theta_0, \theta_1)$,
con $\dot\theta_1 = \tfrac{v}{d}\sin(\theta_0 - \theta_1)$ (Murray, Li y Sastry, 1994, cap. 7):
crecimiento $(2, 3, 4, 5)$, grado 4. Los campos que completan la base son
$[g_1, g_2]$, $[g_1, [g_1, g_2]]$ y $[g_1, [g_1, [g_1, g_2]]]$; el determinante vale
$-1/(d^2 l^3\cos^6\phi)$, distinto de cero en todo el dominio. Cada remolque añade un nivel de
corchetes.

**Forma encadenada** (chained form) de dimensión $n$:

$$
\dot z_1 = u_1,\quad \dot z_2 = u_2,\quad \dot z_k = z_{k-1}\,u_1\quad (k = 3, \ldots, n).
$$

$g_1 = (1, 0, z_2, \ldots, z_{n-1})$, $g_2 = e_2$, y
$\mathrm{ad}_{g_1}^k g_2 = (-1)^k e_{k+2}$: cada corchete con $g_1$ «sube» un escalón de la cadena.
Crecimiento $(2, 3, \ldots, n)$, grado $n - 1$.

## 5.4 Transformación a forma encadenada

La forma encadenada es útil porque es casi lineal: con $u_1$ fijado, la cadena es lineal en $z$ y
se puede guiar con senoides (Murray y Sastry, 1993). Muchos robots se transforman a ella con un
cambio de coordenadas y de entradas:

- **Uniciclo** (ejercicio 11): $z_1 = \theta$, $z_2 = x\cos\theta + y\sin\theta$,
  $z_3 = x\sin\theta - y\cos\theta$, con $u_1 = \omega$, $u_2 = v - z_3\,\omega$. En lenguaje de
  grupo, $(z_2, -z_3) = R(\theta)^\top p$ es la posición expresada en los ejes del robot, es
  decir, la traslación de $X^{-1}$ cambiada de signo.
- **Coche** (Murray y Sastry, 1993): $z_1 = x$, $z_2 = \tfrac{\tan\phi}{l\cos^3\theta}$,
  $z_3 = \tan\theta$, $z_4 = y$, con $u_1 = v\cos\theta$ y $u_2 = \dot z_2$. Válida para
  $|\theta| < \pi/2$.

**Relación con la linealización exacta.** La transformación a forma encadenada es un cambio de
coordenadas y una realimentación estática, como en la linealización exacta. La diferencia es el
destino: en vez de un sistema lineal controlable (imposible para un sistema sin deriva con
$m < n$, Fase 1, §12.3), se llega a la forma normal no lineal más sencilla que tiene el vector de
crecimiento del sistema. Las condiciones para que exista la transformación son, otra vez, de
involutividad de ciertas distribuciones (Murray, Li y Sastry, 1994, cap. 8).

![Figura 5](../figuras/05_crecimiento.svg)

*Figura 5. (a) Vectores de crecimiento de los cuatro ejemplos, calculados con
`lielib.noholonomos.filtracion`. (b) Una maniobra de aparcamiento en paralelo del coche
(adelante girando a la izquierda, adelante girando a la derecha y atrás en línea recta) deja el
coche con el mismo rumbo y desplazado de lado: la dirección $[g_1,[g_1,g_2]]$, que ninguna entrada
produce directamente.*

## Material relacionado

- **Código:** [`lielib/noholonomos.py`](../../lielib/noholonomos.py) (`base_hall`, `witt`,
  `filtracion`, `coche`, `coche_remolque`, `encadenada`).
- **Tests:** `test_base_hall_y_witt`, `test_vector_de_crecimiento`, `test_uniciclo_a_forma_encadenada`,
  `test_coche_a_forma_encadenada`.
- **Notebook 10:** [§2](../../notebooks/10_uniciclo_controlabilidad.ipynb).
- **Ejercicios 10–12**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 4. Distribuciones, Frobenius y Chow–Rashevskii](04_distribuciones.md) · [Índice](../teoria.md) · [6. El uniciclo en SE(2): corchetes y límites de la linealización →](06_uniciclo_se2.md)
