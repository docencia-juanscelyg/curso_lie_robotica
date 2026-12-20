# 2. Tornillos: ejes helicoidales y teorema de Chasles

[← 1. Twists: la velocidad de un sólido rígido](01_twists.md) · [Índice](../teoria.md) · [3. Wrenches: fuerzas y momentos →](03_wrenches.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

## 2.1 Eje de tornillo

Un **eje de tornillo** (screw axis) es una recta del espacio con un **paso** (pitch) $h$: el
movimiento asociado gira alrededor de la recta y, a la vez, avanza a lo largo de ella $h$ unidades
de longitud por radián girado, como un tornillo en su tuerca. Si la recta tiene dirección unitaria
$\hat s$ y pasa por el punto $q$:

$$
\mathcal S = \begin{bmatrix} -\hat s\times q + h\,\hat s \\ \hat s\end{bmatrix} \quad (\|\omega\| = 1),
\qquad\qquad
\mathcal S = \begin{bmatrix} \hat v \\ 0\end{bmatrix} \quad (h = \infty,\ \|\hat v\| = 1).
$$

El primer caso con $h = 0$ es una articulación de rotación (revolute); el segundo, una articulación
prismática (prismatic), una traslación pura. Cambiar $q$ por otro punto del eje,
$q + \lambda\hat s$, no cambia $\mathcal S$, porque $\hat s\times\hat s = 0$.

Un twist es un eje de tornillo multiplicado por una velocidad: $\mathcal V = \mathcal S\,\dot\theta$,
con $\dot\theta$ la velocidad angular (o lineal, si $h=\infty$) alrededor del eje.

## 2.2 Del twist al eje

Recíprocamente, todo twist $\mathcal V = (v, \omega)$ con $\omega\neq 0$ es un movimiento helicoidal.
Normalizando, $\hat s = \omega/\|\omega\|$, $\dot\theta = \|\omega\|$ y $v_u = v/\|\omega\|$. Si
escribimos $v_u = -\hat s\times q + h\hat s$ con $q\perp\hat s$:

- el paso es la componente de $v_u$ a lo largo del eje: $h = \hat s\cdot v_u$;
- el punto del eje más cercano al origen es $q = \hat s\times v_u$, porque
  $\hat s\times(-\hat s\times q) = q - (\hat s\cdot q)\hat s = q$.

Si $\omega = 0$ el movimiento es una traslación pura de dirección $v/\|v\|$ y paso infinito. En
código: `lielib.poe.screw_params`.

## 2.3 La exponencial de un tornillo

Con $\|\hat s\| = 1$, el movimiento $\mathrm{Exp}(\mathcal S\theta)$ se obtiene en tres pasos:
trasladar el eje al origen, girar y avanzar a lo largo de $\hat s$, y deshacer la traslación.
Con $X_q = \begin{bmatrix} I & q\\ 0 & 1\end{bmatrix}$:

$$
\mathrm{Exp}(\mathcal S\theta)
= X_q\,\mathrm{Exp}\!\left(\begin{bmatrix} h\hat s\\ \hat s\end{bmatrix}\theta\right) X_q^{-1}
= \begin{bmatrix} \mathrm{Exp}(\hat s\theta) & (I - \mathrm{Exp}(\hat s\theta))\,q + h\theta\,\hat s\\ 0 & 1\end{bmatrix}.
$$

La primera igualdad es la propiedad $X\,\mathrm{Exp}(\tau)X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\tau)$ de
la Fase 1. En efecto, $\mathrm{Ad}_{X_q}(h\hat s, \hat s) = (h\hat s + q\times\hat s, \hat s) = \mathcal S$:
**un eje de tornillo es la adjunta de un tornillo que pasa por el origen**. La segunda igualdad se
comprueba multiplicando las tres matrices: el factor central es una rotación pura alrededor de
$\hat s$ seguida de una traslación $h\theta\hat s$, y ambas conmutan.

Un punto del eje, $q$, va a $q + h\theta\hat s$: avanza a lo largo del eje sin girar. Cualquier otro
punto describe una hélice alrededor del eje.

![Figura 2](../figuras/02_tornillos.svg)

*Figura 2. (a) $s\mapsto\mathrm{Exp}(s\,\mathcal S\theta)$ para un eje vertical con paso
$h = 0{,}08$ m/rad: el marco recorre una hélice. (b) Teorema de Chasles: una pose cualquiera $T$ se
alcanza desde la identidad con un único movimiento helicoidal, cuyo eje, paso y ángulo se obtienen
de $\mathrm{Log}(T)$.*

## 2.4 Teorema de Chasles

> **Teorema (Mozzi–Chasles).** Todo desplazamiento rígido es un movimiento helicoidal: para cada
> $T\in SE(3)$ existen un eje de tornillo $\mathcal S$ y un ángulo $\theta$ con
> $T = \mathrm{Exp}(\mathcal S\theta)$.

Con las herramientas de la Fase 1 la demostración es inmediata: $\mathrm{Exp}$ es suprayectiva en
$SE(3)$, así que $\tau = \mathrm{Log}(T)$ cumple $T = \mathrm{Exp}(\tau)$, y por el §2.2 el twist
$\tau$ es $\mathcal S\theta$ para un eje de tornillo $\mathcal S$ (o una traslación pura si la parte
angular es nula). El eje es único salvo en dos casos: la traslación pura, y una rotación de
$\theta = \pi$, donde los dos sentidos de giro dan el mismo resultado.

Consecuencia práctica: $\mathrm{Log}$ en $SE(3)$ no devuelve «un vector de traslación y uno de
rotación por separado», sino un único movimiento helicoidal. Por eso
$\rho\neq t$ en general, igual que en la advertencia de la
[Fase 1, §5.3](../../fase1_grupos_de_lie/teoria/05_exp_log.md#53-formas-cerradas) para $SE(2)$.

## Material relacionado

- **Ejercicios 2, 4 y 5**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** `lielib.poe.screw_revolute`, `screw_prismatic`, `screw_params`.
- **Tests:** `test_exp_de_tornillo_avanza_h_por_radian`, `test_chasles_todo_movimiento_es_un_tornillo`.
- **Notebook 03**, sección 2: [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 1. Twists: la velocidad de un sólido rígido](01_twists.md) · [Índice](../teoria.md) · [3. Wrenches: fuerzas y momentos →](03_wrenches.md)
