# 7. Mínimos cuadrados en variedades

[← 6. Consistencia y NEES](06_consistencia_nees.md) · [Índice](../teoria.md) · [8. Pose graphs y factor graphs →](08_pose_graphs.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

El filtrado procesa las medidas una vez y olvida. La alternativa es plantear un **problema de
optimización** sobre todo el conjunto de estados y medidas, y resolverlo de nuevo cuando llegan
datos que lo cambian (por ejemplo, un cierre de lazo). Con ruido gaussiano, la estimación de
máxima verosimilitud es un problema de mínimos cuadrados no lineales.

## 7.1 El problema

Variables $\mathcal X = (X_1, \dots, X_N)$, cada una en un grupo. Residuos $r_k(\mathcal X)$ que
dependen de unas pocas variables, con matrices de información $\Omega_k = \Sigma_k^{-1}$:

$$
\hat{\mathcal X} = \arg\min_{\mathcal X}\ F(\mathcal X),\qquad
F(\mathcal X) = \frac12\sum_k r_k(\mathcal X)^\top\Omega_k\,r_k(\mathcal X).
$$

Si las medidas también viven en un grupo, el residuo se escribe con $\ominus$, por ejemplo
$r = Z\ominus h(\mathcal X)$, y es un vector.

## 7.2 Gauss–Newton en el grupo

La idea es la de siempre, pero las variables se perturban con $\oplus$ y no con $+$. Alrededor de la
estimación actual, $X_i = \bar X_i\oplus\delta_i$ y

$$
r_k(\bar{\mathcal X}\oplus\delta)\approx r_k(\bar{\mathcal X}) + J_k\,\delta,
$$

con $J_k$ formado por los jacobianos derechos de la Fase 1. Sustituyendo en $F$ y minimizando la
cuadrática en $\delta$:

$$
\Big(\underbrace{\sum_kJ_k^\top\Omega_kJ_k}_{H}\Big)\,\delta = -\underbrace{\sum_kJ_k^\top\Omega_kr_k}_{b},
\qquad \bar X_i\leftarrow\bar X_i\oplus\delta_i .
$$

Es la iteración de Newton de la Fase 2 ([§8](../../fase2_cinematica_screw/teoria/08_ik_newton.md))
con una métrica y varios residuos. Los términos de segundo orden del hessiano, que Gauss–Newton
desprecia, son proporcionales a los residuos. Por eso, si el problema es consistente (residuos
pequeños en el óptimo), la convergencia local es casi cuadrática.

**Retracciones.** Todo el razonamiento usa solo que $\delta\mapsto\bar X\oplus\delta$ es una
parametrización local con $\bar X\oplus0 = \bar X$ y derivada la identidad en $0$: una
**retracción** (Absil, Mahony y Sepulchre, 2008, def. 4.1.1). $\mathrm{Exp}$ es la natural, pero sirve
cualquier otra, como la transformada de Cayley o una aproximación de primer orden, con el mismo
óptimo y la misma convergencia local.

## 7.3 Levenberg–Marquardt

Lejos del óptimo, Gauss–Newton puede dar pasos demasiado largos. Levenberg–Marquardt resuelve

$$
(H + \lambda D)\,\delta = -b,\qquad D = \mathrm{diag}(H),
$$

y ajusta $\lambda$ con el cociente $\varrho$ entre la reducción real de $F$ y la predicha por el
modelo cuadrático: si $\varrho\le0$ se rechaza el paso y se aumenta $\lambda$; si no, se acepta y
se reduce. Con $\lambda\to0$ es Gauss–Newton; con $\lambda$ grande, un descenso por gradiente
escalado. `lielib.pose_graph.optimizar` usa la regla de actualización recogida por Madsen, Nielsen y
Tingleff (2004), $\lambda\leftarrow\lambda\max\{1/3,\ 1-(2\varrho-1)^3\}$, que evita los
saltos bruscos de la regla clásica de multiplicar o dividir por 10.

## 7.4 Libertad de gauge

Si todos los residuos son relativos ($X_i^{-1}X_j$), $F$ no cambia al multiplicar todas las
variables por la izquierda por un mismo $G$. $H$ es entonces singular, con un núcleo de dimensión
igual a la del grupo (ejercicio 11). La solución estándar es **fijar** una variable (su $\delta$ se
quita del sistema) o añadir un prior sobre ella.

![Figura 7](../figuras/07_gn_lm.svg)

*Figura 7. Coste frente a iteración para Gauss–Newton y Levenberg–Marquardt en el pose graph del
notebook 06, desde la inicialización por odometría (escala logarítmica).*

## Material relacionado

- **Código:** `lielib.pose_graph.optimizar` (`metodo='gn'` o `'lm'`).
- **Tests:** `test_pose_graph_converge`.
- **Notebook 06**, secciones 3 y 4.
- **Ejercicio 11**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 6. Consistencia y NEES](06_consistencia_nees.md) · [Índice](../teoria.md) · [8. Pose graphs y factor graphs →](08_pose_graphs.md)
