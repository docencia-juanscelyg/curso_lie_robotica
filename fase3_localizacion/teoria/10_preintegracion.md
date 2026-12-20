# 10. Preintegración de la IMU en la variedad

[← 9. El grupo $SE_2(3)$ de poses extendidas](09_se23.md) · [Índice](../teoria.md) · [11. Observadores no lineales en SO(3) →](11_observadores_so3.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

## 10.1 El problema

Una IMU mide a 200–1000 Hz; las cámaras o el LiDAR, a 10–30 Hz. En un factor graph
([§8.3](08_pose_graphs.md#83-factor-graphs)) no queremos una variable por cada muestra de IMU, sino
un **único factor** entre dos instantes clave $i$ y $j$. Integrar las medidas desde el estado $X_i$
no sirve: cada vez que el optimizador cambia $X_i$ habría que volver a integrar. La
**preintegración** (Lupton y Sukkarieh, 2012; Forster et al., 2017) separa lo que depende de las
medidas de lo que depende del estado.

## 10.2 Preintegración en $SE_2(3)$

Partimos de la integración discreta de [§9.4](09_se23.md#94-integración-en-tiempo-discreto),
$X_{k+1} = \Gamma_{\Delta t}\Phi_{\Delta t}(X_k)\Upsilon_k$. Usando que $\Phi$ es un automorfismo,
$\Phi_s\circ\Phi_t = \Phi_{s+t}$ y $\Gamma_{\Delta t}\Phi_{\Delta t}(\Gamma_{\Delta t}) = \Gamma_{2\Delta t}$,
se encadenan los pasos (ejercicio 12):

$$
X_j = \Gamma_{\Delta t_{ij}}\ \Phi_{\Delta t_{ij}}(X_i)\ \Delta X_{ij},
\qquad
\Delta X_{ij} = \Phi\big(\cdots\Phi(\Phi(\Upsilon_i)\,\Upsilon_{i+1})\cdots\big)\,\Upsilon_{j-1}.
$$

$\Delta X_{ij}\in SE_2(3)$ es la **medida preintegrada**: depende solo de las medidas de la IMU (y
del sesgo), no del estado ni de la gravedad. Sus componentes son las de Forster et al. (2017):
$\Delta R_{ij}$, $\Delta v_{ij}$ y $\Delta p_{ij}$, que aquí forman un solo elemento del grupo
(Brossard et al., 2022). Se calcula con la recursión

$$
\Delta X_{k+1} = \Phi_{\Delta t}(\Delta X_k)\,\Upsilon_k,\qquad \Delta X_i = I .
$$

## 10.3 Propagación de la incertidumbre

Escribimos el ruido de cada muestra como una perturbación de $\Upsilon$:
$\Upsilon_k = \hat\Upsilon_k\,\mathrm{Exp}(B_k\eta_k)$, con $\eta_k = (\eta_a, \eta_g)$ y

$$
B_k = \begin{bmatrix}\tfrac12\Delta t^2\,\hat R_\Upsilon^\top & 0\\ \Delta t\,\hat R_\Upsilon^\top & 0\\ 0 & \Delta t\,J_r(\omega\Delta t)\end{bmatrix},
\qquad \hat R_\Upsilon = \mathrm{Exp}(\omega\Delta t).
$$

Con el error a la derecha $\Delta X = \Delta\hat X\,\mathrm{Exp}(\delta)$ y $\Phi(\mathrm{Exp}(\delta)) = \mathrm{Exp}(F\delta)$,

$$
\Delta X_{k+1} = \Phi(\Delta\hat X_k)\,\mathrm{Exp}(F\delta_k)\,\hat\Upsilon_k\,\mathrm{Exp}(B_k\eta_k)
= \Delta\hat X_{k+1}\,\mathrm{Exp}\big(\mathrm{Ad}_{\hat\Upsilon_k^{-1}}F\delta_k\big)\,\mathrm{Exp}(B_k\eta_k),
$$

y a primer orden en el ruido

$$
\delta_{k+1} = A_k\,\delta_k + B_k\,\eta_k,\qquad A_k = \mathrm{Ad}_{\hat\Upsilon_k^{-1}}\,F,\qquad
F = \begin{bmatrix}I & \Delta t\,I & 0\\ 0&I&0\\0&0&I\end{bmatrix}.
$$

La parte $\delta_k\mapsto A_k\delta_k$ es **exacta**: es la propagación del error invariante por la
izquierda de [§3.4](03_sistemas_afines.md#34-versión-en-tiempo-discreto). La única aproximación está
en sumar $\mathrm{Exp}(\cdot)\mathrm{Exp}(B\eta)$, que es de primer orden en el ruido de una muestra,
un ruido pequeño. La covarianza se propaga con

$$
P_{k+1} = A_kP_kA_k^\top + B_k\Sigma_\eta B_k^\top,\qquad P_i = 0 .
$$

En la formulación original (Forster et al., 2017) los errores de $\Delta v$ y $\Delta p$ son
aditivos y la matriz de propagación se obtiene derivando término a término. Aquí sale de una sola
adjunta, y $A_k$ no depende de $\Delta\hat X_k$.

## 10.4 Corrección del sesgo a primer orden

Las medidas se corrigen con un sesgo estimado $\hat b = (\hat b_a, \hat b_g)$. Si el optimizador cambia
el sesgo a $\hat b + \delta b$, habría que volver a preintegrar. En su lugar, como $\delta b$ entra
igual que el ruido pero con signo opuesto ($\tilde\omega - b_g = (\tilde\omega - \hat b_g) - \delta b_g$),

$$
\Delta X_{ij}(\hat b + \delta b)\approx\Delta X_{ij}(\hat b)\,\mathrm{Exp}(J_b\,\delta b),\qquad
J_{b,k+1} = A_k\,J_{b,k} - B_k,\qquad J_{b,i} = 0 .
$$

$J_b$ ($9\times6$) se acumula durante la preintegración con la misma $A_k$, sin coste adicional. En
el notebook 07, un sesgo de hasta $0.05\ \mathrm{m/s^2}$ y $0.02\ \mathrm{rad/s}$ produce, en 1 s de
medidas, un error de $\Delta X$ del orden de $10^{-1}$ si no se corrige, y unas doscientas veces
menor con la corrección de primer orden, que deja un error cuadrático en el sesgo.

## 10.5 El factor IMU

El residuo del factor entre los estados $X_i$, $X_j$ y el sesgo $b = \hat b + \delta b$ compara el
estado $X_j$ con el que predice la medida preintegrada:

$$
r_{ij} = \mathrm{Log}\Big(\big(\Delta X_{ij}(\hat b)\,\mathrm{Exp}(J_b\,\delta b)\big)^{-1}\ \Phi_{\Delta t_{ij}}(X_i)^{-1}\ \Gamma_{\Delta t_{ij}}^{-1}\ X_j\Big),
$$

con información $P^{-1}$. Sus jacobianos respecto a $X_i$, $X_j$ y $b$ salen de la tabla de la
Fase 1 y de $F$, igual que en el pose graph de [§8](08_pose_graphs.md).

![Figura 10](../figuras/10_preintegracion.svg)

*Figura 10. (a) Medidas de la IMU entre dos instantes clave y la medida preintegrada que las resume.
(b) Desviaciones típicas de las componentes de $\delta$ predichas por $P$ frente a las de un Monte
Carlo, en función del tiempo de preintegración.*

## Material relacionado

- **Código:** `lielib.imu` (`Upsilon`, `Phi`, `F_Phi`, `Gamma`, `B_ruido`, `preintegrar`,
  `Preintegrada.corregir`, `Preintegrada.predecir`, `simular_imu`).
- **Tests:** `test_jacobianos_de_un_paso_de_preintegracion`,
  `test_preintegracion_igual_a_integracion_directa`, `test_jacobiano_del_sesgo`,
  `test_covarianza_preintegrada_monte_carlo`.
- **Notebook 07:** [07_preintegracion_imu.ipynb](../../notebooks/07_preintegracion_imu.ipynb).
- **Ejercicios 12 y 13**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 9. El grupo $SE_2(3)$ de poses extendidas](09_se23.md) · [Índice](../teoria.md) · [11. Observadores no lineales en SO(3) →](11_observadores_so3.md)
