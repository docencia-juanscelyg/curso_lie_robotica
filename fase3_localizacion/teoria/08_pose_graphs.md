# 8. Pose graphs y factor graphs

[← 7. Mínimos cuadrados en variedades](07_minimos_cuadrados.md) · [Índice](../teoria.md) · [9. El grupo $SE_2(3)$ de poses extendidas →](09_se23.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

## 8.1 El pose graph

Un **pose graph** es el caso más sencillo de §7: las variables son poses $X_0, \dots, X_{N-1}$ y cada
medida es una pose relativa $Z_{ij}\approx X_i^{-1}X_j$, procedente de la odometría ($j = i+1$) o de
un **cierre de lazo** (loop closure), cuando el robot reconoce un lugar ya visitado. El residuo de un
factor es

$$
r_{ij} = \mathrm{Log}\big(Z_{ij}^{-1}X_i^{-1}X_j\big) = X_j\ominus(X_iZ_{ij}),
$$

nulo si la medida es exacta. Con la tabla de bloques elementales de la Fase 1,

$$
\frac{\partial r_{ij}}{\partial X_j} = J_r^{-1}(r_{ij}),\qquad
\frac{\partial r_{ij}}{\partial X_i} = -J_l^{-1}(r_{ij})\,\mathrm{Ad}_{Z_{ij}}^{-1}
= -J_r^{-1}(r_{ij})\,\mathrm{Ad}_{X_j^{-1}X_i}.
$$

La segunda forma de $\partial r/\partial X_i$ sale de $J_l = \mathrm{Ad}_{\mathrm{Exp}(r)}J_r$
(ejercicio 11). Con residuos pequeños, $J_r^{-1}(r)\approx I$ y los jacobianos son casi
$\pm$ adjuntas: muchas implementaciones aproximan así, a costa de una convergencia algo peor lejos
del óptimo.

## 8.2 Estructura dispersa

Cada factor toca dos variables, así que su contribución $J^\top\Omega J$ a $H$ ocupa solo cuatro
bloques: $(i,i)$, $(i,j)$, $(j,i)$ y $(j,j)$. $H$ es la **matriz de adyacencia** del grafo,
inflada por bloques. En una trayectoria sin cierres es tridiagonal por bloques; cada cierre añade
un par de bloques lejos de la diagonal. Resolver $H\delta = -b$ con factorización dispersa (Cholesky
o LU) cuesta casi lineal en $N$ si el grafo es poco denso, frente a $O(N^3)$ con matrices densas.
`lielib.pose_graph` monta $H$ en formato COO y resuelve con `scipy.sparse.linalg.spsolve`.

## 8.3 Factor graphs

Un **factor graph** generaliza la idea: un grafo bipartito con nodos-variable (poses, velocidades,
sesgos, landmarks) y nodos-factor (cada residuo con su información). Es la representación de
GTSAM y de los sistemas modernos de SLAM y odometría visual-inercial (Dellaert y Kaess, 2017):

- un factor de odometría o de cierre une dos poses;
- un factor de landmark une una pose y un punto;
- un **factor IMU preintegrado** une dos estados inerciales $(R, v, p)$ y los sesgos
  ([§10](10_preintegracion.md));
- un prior fija la gauge.

Optimizar el grafo completo cada vez es caro. Los métodos incrementales (iSAM2) reutilizan la
factorización y solo rehacen la parte afectada por los factores nuevos (Dellaert y Kaess, 2017).

## 8.4 Por qué la optimización corrige lo que el filtro no puede

Un EKF ya ha linealizado y olvidado las medidas antiguas cuando llega un cierre de lazo: solo puede
corregir el estado actual a través de las correlaciones de su covarianza. La optimización vuelve a
linealizar **todas** las medidas en la nueva estimación, de modo que la trayectoria completa se
deforma de forma coherente. En el notebook 06, la odometría pura acumula un error medio de posición
(ATE) de 1.7 m tras tres vueltas, y la optimización con los cierres lo reduce a unos 0.4 m, el
nivel que permite el ruido de las propias medidas.

![Figura 8](../figuras/08_pose_graph.svg)

*Figura 8. (a) Pose graph sintético: trayectoria real, inicialización por odometría y resultado de
Gauss–Newton; los puntos marcan las poses unidas por un cierre de lazo. (b) Patrón de no nulos de la
matriz $H$: banda tridiagonal (odometría) más los bloques de los cierres.*

## Material relacionado

- **Código:** `lielib.pose_graph` (`residuo`, `jacobianos`, `sistema_normal`, `optimizar`,
  `generar_se2`, `ate`).
- **Tests:** `test_pose_graph_jacobianos` ($SE(2)$ y $SE(3)$), `test_pose_graph_converge`,
  `test_pose_graph_contra_gtsam` (entorno `fase3`).
- **Notebook 06:** [06_pose_graph_gauss_newton.ipynb](../../notebooks/06_pose_graph_gauss_newton.ipynb).
- **Ejercicio 11**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 7. Mínimos cuadrados en variedades](07_minimos_cuadrados.md) · [Índice](../teoria.md) · [9. El grupo $SE_2(3)$ de poses extendidas →](09_se23.md)
