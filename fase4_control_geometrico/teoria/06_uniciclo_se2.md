# 6. El uniciclo en SE(2): corchetes y límites de la linealización

[← 5. Controlabilidad de sistemas no holónomos](05_controlabilidad_noholonomos.md) · [Índice](../teoria.md) · [7. Seguimiento del uniciclo con error en SE(2) →](07_seguimiento_uniciclo.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

## 6.1 Un sistema invariante por la izquierda

Con $X = \begin{bmatrix}R(\theta) & p\\ 0 & 1\end{bmatrix}\in SE(2)$, el uniciclo es

$$
\dot X = X\,(v\,E_1 + \omega\,E_3),\qquad E_i = e_i^\wedge,
$$

con $u = (v, 0, \omega)$ la velocidad en el cuerpo en el orden $(\rho_x, \rho_y, \theta)$. Los
campos de control son los campos invariantes por la izquierda $\tilde E_1$ y $\tilde E_3$, y por la
proposición de la Fase 1 ([§12.2](../../fase1_grupos_de_lie/teoria/12_puente_campos.md#122-campos-invariantes-por-la-izquierda)),
con el corchete de Isidori,

$$
[\tilde A, \tilde B] = \widetilde{[A, B]} .
$$

Así que **los corchetes de campos se calculan con conmutadores de matrices**. En $\mathfrak{se}(2)$:

$$
[E_1, E_2] = 0,\qquad [E_1, E_3] = -E_2,\qquad [E_2, E_3] = E_1 .
$$

Para el uniciclo:

- $[g_1, g_2] = \widetilde{[E_1, E_3]} = -\tilde E_2$, el movimiento lateral, en coordenadas
  $(\sin\theta, -\cos\theta, 0)$.
- $[g_2, [g_1, g_2]] = -\widetilde{[E_3, E_2]} = \tilde E_1 = g_1$, y $[g_1, [g_1, g_2]] = 0$.

El álgebra de Lie generada por $\{E_1, E_3\}$ es todo $\mathfrak{se}(2)$, de dimensión 3: el
sistema es controlable en todo $SE(2)$ por Chow–Rashevskii, y la comprobación no necesita derivar
nada. A diferencia del coche, aquí los corchetes de orden alto no aportan direcciones nuevas: se
cierran sobre un álgebra de dimensión finita, la del grupo.

En general, para un sistema invariante por la izquierda $\dot X = X\sum_i u_iA_i$ en un grupo
conexo, el sistema es controlable si y solo si $\{A_i\}$ genera el álgebra $\mathfrak g$ entera.
La condición de rango del álgebra de Lie se convierte en una cuestión de álgebra lineal.

## 6.2 Linealizar en un equilibrio no funciona

Cualquier $X_0$ con $u = 0$ es un equilibrio. Linealizando $\dot q = g_1(q)v + g_2(q)\omega$ en
$(q_0, 0)$:

$$
\delta\dot q = \underbrace{0}_{A}\,\delta q + \underbrace{\big[g_1(q_0)\ \ g_2(q_0)\big]}_{B}\,\delta u .
$$

$A = 0$ y $B$ tiene rango 2: la matriz de controlabilidad $[B\ AB\ A^2B]$ tiene rango 2 y el
**linealizado no es controlable**, aunque el sistema no lineal sí lo sea. La linealización solo ve
los efectos de primer orden; los corchetes son efectos de **segundo orden** (desplazamientos de
tamaño $t^2[g_1,g_2]$) y desaparecen.

La linealización exacta por realimentación estática tampoco funciona (Fase 1, §12.3): un sistema
sin deriva con $m < n$ no tiene distribuciones $\mathrm{ad}_f^k g$ que crezcan, porque $f = 0$. Se
puede linealizar con una extensión dinámica (un integrador en $v$) usando la salida plana $(x, y)$,
pero la ley resultante es singular en $v = 0$; no lo desarrollamos aquí.

## 6.3 La condición de Brockett

El fallo de la linealización no es un artefacto: el uniciclo no se puede estabilizar en un punto con
**ninguna** realimentación continua e invariante en el tiempo.

**Teorema (Brockett, 1983).** Si $\dot q = F(q, u)$, con $F$ de clase $C^1$ y $F(q_0, 0) = 0$, admite
una realimentación $u = k(q)$ de clase $C^1$ (o continua, si el lazo cerrado tiene soluciones
únicas) que hace a $q_0$ localmente asintóticamente estable, entonces
la imagen de $(q, u)\mapsto F(q, u)$ contiene un entorno de $0$.

Para el uniciclo, $F(q, u) = (v\cos\theta, v\sin\theta, \omega)$. Para $q$ cerca de $q_0 = 0$
($|\theta| < \pi/2$), el vector $(0, \varepsilon, 0)$ con $\varepsilon\neq 0$ no está en la imagen:
haría falta $v\cos\theta = 0$, luego $v = 0$, luego $v\sin\theta = 0\ne\varepsilon$ (ejercicio 13).
La condición falla, y no existe tal estabilizador. El argumento vale para cualquier sistema sin
deriva con $m < n$ y campos linealmente independientes en $q_0$.

**Qué queda permitido:**

- realimentaciones **variantes en el tiempo** (por ejemplo, periódicas) o **discontinuas**, para
  estabilizar una postura (aparcar);
- **seguir una trayectoria** que no se detiene: la referencia aporta el movimiento que falta, la
  linealización a lo largo de ella sí es controlable y una realimentación suave funciona. Es lo que
  hace el [§7](07_seguimiento_uniciclo.md), y la elección de este curso.

## 6.4 Dos obstrucciones distintas

| | actitud en $SO(3)$ ([§1.4](01_funciones_error.md#14-la-obstrucción-topológica)) | postura del uniciclo |
|---|---|---|
| tipo | **global** (topología de $SO(3)$) | **local** (falta de direcciones de primer orden) |
| qué impide | estabilidad global con control continuo | estabilidad, incluso local, con control continuo invariante |
| linealizado en el equilibrio | controlable | no controlable |
| salida | estabilidad casi global | control variante en el tiempo, discontinuo o seguimiento |

![Figura 6](../figuras/06_uniciclo_se2.svg)

*Figura 6. (a) Campos invariantes por la izquierda $\tilde E_1$ (avanzar), $\tilde E_3$ (girar)
y el corchete $[\tilde E_1, \tilde E_3] = -\tilde E_2$ (desplazarse a la derecha) en varias poses.
(b) Condición de Brockett: para $|\theta|\le 0{,}3$ rad, las velocidades $(\dot x, \dot y)$
disponibles llenan un sector alrededor del eje $x$; la velocidad lateral $(0, \varepsilon)$ queda
fuera.*

## Material relacionado

- **Código:** [`lielib/noholonomos.py`](../../lielib/noholonomos.py) (`uniciclo`),
  [`lielib/se2.py`](../../lielib/se2.py) (`hat`, `ad`).
- **Tests:** `test_uniciclo_corchete_y_se2`.
- **Notebook 10:** [§1 y §3](../../notebooks/10_uniciclo_controlabilidad.ipynb).
- **Ejercicio 13**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 5. Controlabilidad de sistemas no holónomos](05_controlabilidad_noholonomos.md) · [Índice](../teoria.md) · [7. Seguimiento del uniciclo con error en SE(2) →](07_seguimiento_uniciclo.md)
