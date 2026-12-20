# 2. EKF en SE(2) con landmarks

[← 1. El error-state EKF en la variedad](01_eskf.md) · [Índice](../teoria.md) · [3. Sistemas afines en el grupo y errores invariantes →](03_sistemas_afines.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

Aplicamos el ESKF al problema de localización más sencillo con estructura de grupo: un robot
plano con odometría y un mapa de landmarks conocidos. Lo comparamos con el EKF clásico en
$(x, y, \theta)$, que usa exactamente los mismos modelos.

## 2.1 Modelos

**Movimiento.** La odometría mide el incremento de pose en el marco del robot,
$u_k = (\rho_x, \rho_y, \theta)$, con ruido en el tangente:

$$
X_{k+1} = X_k\,\mathrm{Exp}(u_k + w_k),\qquad w_k\sim\mathcal N(0, Q).
$$

Para un uniciclo con velocidades $(v,\omega)$ durante $\Delta t$, $u = (v\Delta t, 0, \omega\Delta t)$,
y $\mathrm{Exp}$ integra exactamente el arco de circunferencia
([Fase 1, §11](../../fase1_grupos_de_lie/teoria/11_cinematica.md)).

**Observación.** Un sensor (láser, cámara estéreo) mide la posición del landmark $\ell_j\in\mathbb{R}^2$
en el marco del robot:

$$
y = X^{-1}\cdot\ell_j + v = R^\top(\ell_j - t) + v,\qquad v\sim\mathcal N(0, R_y).
$$

Elegimos medir coordenadas cartesianas y no distancia y rumbo para que el modelo sea una acción del
grupo; con distancia y rumbo basta componer con la conversión polar, y nada esencial cambia.

## 2.2 Jacobianos del ESKF

Con $X = \hat X\,\mathrm{Exp}(\delta)$:

- **Movimiento:** $F = \mathrm{Ad}_{\mathrm{Exp}(u)}^{-1}$, $G = J_r(u)$ (§1.2).
- **Observación:** $X^{-1}\cdot\ell = \mathrm{Exp}(-\delta)\,\hat X^{-1}\cdot\ell$. Con
  $\hat y = \hat X^{-1}\cdot\ell$ y $\mathrm{Exp}(-\delta)\cdot p\approx p - \rho - \theta\,[1]_\times p$,

$$
H = \frac{\partial(X^{-1}\cdot\ell)}{\partial\delta} = \begin{bmatrix}-I_2 & -[1]_\times\hat y\end{bmatrix}.
$$

  Es la regla de la cadena de la Fase 1 con los bloques de la inversa y de la acción
  (ejercicio 2).

## 2.3 Jacobianos del EKF clásico

En coordenadas $x = (x, y, \theta)$ el modelo de movimiento es
$f(x,u) = (t + R(\theta)\,t_u,\ \theta + \theta_u)$, con $\mathrm{Exp}(u) = (R_u, t_u)$:

$$
\frac{\partial f}{\partial x} = \begin{bmatrix}I_2 & [1]_\times R(\theta)\,t_u\\ 0 & 1\end{bmatrix},\qquad
\frac{\partial f}{\partial u} = \begin{bmatrix}R(\theta') & 0\\0&1\end{bmatrix}J_r(u),
$$

y la observación $h(x) = R(\theta)^\top(\ell - t)$ tiene
$\frac{\partial h}{\partial x} = \begin{bmatrix}-R^\top & -[1]_\times R^\top(\ell - t)\end{bmatrix}$.
La corrección es aditiva, $\hat x\leftarrow\hat x + Kz$, y el ángulo se envuelve al comparar.

## 2.4 ¿En qué se diferencian?

A primer orden, los dos errores están relacionados por un cambio lineal:
$e\approx\mathrm{diag}(R(\hat\theta), 1)\,\delta$. Con incertidumbre pequeña los dos filtros dan casi
lo mismo. Las diferencias aparecen cuando el rumbo es incierto:

- La gaussiana en $(x,y,\theta)$ no puede representar la «banana» que genera la odometría
  ([Fase 1, §10.3](../../fase1_grupos_de_lie/teoria/10_incertidumbre.md#103-la-distribución-banana)).
  La del tangente sí, porque se dibuja en el plano a través de $\mathrm{Exp}$.
- La corrección aditiva mueve $(x, y)$ en línea recta; la del ESKF, a lo largo de una curva del
  grupo, coherente con la rotación corregida.

El notebook 04 lo mide con un Monte Carlo: con un rumbo inicial poco incierto los dos son
consistentes; al aumentar esa incertidumbre, el NEES del clásico crece bastante más que el del
ESKF ([§6](06_consistencia_nees.md)).

## 2.5 Un anticipo: el RIEKF aquí no aporta nada

Si en lugar del error a la derecha usamos el error a la izquierda $\xi$, con $X = \mathrm{Exp}(\xi)\hat X$,
obtenemos el Invariant EKF de [§4](04_iekf.md). Como $\xi = \mathrm{Ad}_{\hat X}\delta$ es una
relación **lineal y exacta**, todas las linealizaciones se transforman de forma coherente y, si
ambos filtros aplican el reset, producen **la misma estimación y covarianzas equivalentes** en cada
instante (ejercicio 6; `test_eskf_y_riekf_equivalentes_en_localizacion`). La ventaja del IEKF aparece
cuando el estado tiene partes que el error a la derecha no trata de forma invariante, como los
landmarks desconocidos del SLAM ([§4.4](04_iekf.md#44-slam-el-grupo-se_1k2)).

![Figura 2](../figuras/02_ekf_se2.svg)

*Figura 2. (a) Localización con landmarks conocidos (cuadrados) y rumbo inicial muy incierto
($\sigma_\theta = 0.9$ rad): trayectoria real y estimaciones del EKF clásico y del ESKF. (b) Dónde
puede estar el robot tras 20 predicciones sin landmarks: nube de Monte Carlo y su región del 95 %,
la región del ESKF (gaussiana en el tangente, empujada por $\mathrm{Exp}$) y la elipse del EKF
clásico. La primera sigue la curva; la segunda no puede.*

## Material relacionado

- **Código:** `lielib.ekf_se2` (modelos, `clasico_*`, `eskf_*`, `simular`, `ejecutar`).
- **Tests:** `test_clasico_jacobianos`, `test_eskf_jacobianos`.
- **Notebook 04:** [04_ekf_se2.ipynb](../../notebooks/04_ekf_se2.ipynb).
- **Ejercicios 2 y 6**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 1. El error-state EKF en la variedad](01_eskf.md) · [Índice](../teoria.md) · [3. Sistemas afines en el grupo y errores invariantes →](03_sistemas_afines.md)
