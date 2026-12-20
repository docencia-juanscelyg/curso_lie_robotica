# 4. El Invariant EKF

[← 3. Sistemas afines en el grupo y errores invariantes](03_sistemas_afines.md) · [Índice](../teoria.md) · [5. Puente: error log-lineal frente a linealización exacta →](05_puente_linealizacion_exacta.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

## 4.1 Nombres: qué lado es cuál

Los nombres se cruzan y conviene fijarlos:

| error | definición | perturbación de la estimación | en este curso |
|---|---|---|---|
| invariante por la izquierda | $\eta^L = \hat X^{-1}X$ | $X = \hat X\,\mathrm{Exp}(\delta)$, por la derecha | ESKF, `eskf_*` |
| invariante por la derecha | $\eta^R = X\hat X^{-1}$ | $X = \mathrm{Exp}(\xi)\,\hat X$, por la izquierda | RIEKF, `riekf_*` |

«Invariante por la izquierda» significa que $\eta^L$ no cambia si se multiplican $X$ y $\hat X$ por
la izquierda por un mismo elemento $G$: $(G\hat X)^{-1}(GX) = \hat X^{-1}X$. La perturbación
correspondiente actúa por la derecha, y al revés para $\eta^R$.

## 4.2 Observaciones invariantes

Barrau y Bonnabel (2017, §3.1) distinguen dos formas de observación:

- **invariante por la izquierda:** $y = X\cdot b + v$, con $b$ conocido (p. ej. GPS: $b$ es el
  origen del cuerpo, $y$ su posición en el mundo);
- **invariante por la derecha:** $y = X^{-1}\cdot b + v$ (p. ej. un landmark conocido $b$ medido en
  el marco del robot).

A cada forma le corresponde un error. Para $y = X^{-1}\cdot b + v$ usamos $\eta^R$ y la innovación
llevada al marco del mundo:

$$
z = b - \hat X\cdot y = b - \eta^{-1}\cdot b - \hat R v\approx \xi^\wedge b - \hat Rv
\quad\Longrightarrow\quad H\xi = (\xi^\wedge b)_{1:n} .
$$

En $SE(2)$, con $b = \ell$, $H = \begin{bmatrix}I_2 & [1]_\times\ell\end{bmatrix}$. El punto clave:
**$H$ no depende de la estimación**, igual que la propagación (Teorema 1). Las dos mitades del
filtro linealizan alrededor de algo que no es la estimación, y el error de linealización ya no
crece con el error de estimación. Con $y = X\cdot b$ ocurre lo mismo con $\eta^L$.

## 4.3 El algoritmo (RIEKF)

```
predicción:   X̂ ← f(X̂, u)                         P ← F P Fᵀ + Ĝ Q Ĝᵀ        (F autónoma)
corrección:   z = b − X̂·y                          N = R̂ R R̂ᵀ
              K = P Hᵀ (H P Hᵀ + N)⁻¹               ξ̂ = K z
              P ← (I − K H) P (I − K H)ᵀ + K N Kᵀ
inyección:    X̂ ← Exp(ξ̂) · X̂
```

En la odometría, $F = I$ y $\hat G = \mathrm{Ad}_{\hat X_{k+1}}J_r(u)$: el ruido, medido en el cuerpo,
se lleva al marco del mundo. El ruido de proceso y el de medida sí dependen de $\hat X$, pero solo
como rotaciones de covarianzas, no como linealizaciones.

**Propiedad de estabilidad.** Barrau y Bonnabel (2017, Th. 4, §3.4) demuestran que, bajo hipótesis de
observabilidad uniforme, el RIEKF es un observador **localmente asintóticamente estable** en torno
a cualquier trayectoria, propiedad que el EKF clásico no tiene en general.

## 4.4 SLAM: el grupo $SE_{1+K}(2)$

En localización con landmarks conocidos, el ESKF y el RIEKF son equivalentes (§2.5). La diferencia
aparece al estimar también el mapa. El truco de Barrau y Bonnabel (2015) es meter los landmarks en
el grupo:

$$
X = \begin{bmatrix}R & t & \ell_1 & \cdots & \ell_K\\ 0 & 1 & 0 & \cdots & 0\\ \vdots & & \ddots\\ 0 & 0 & 0 & \cdots & 1\end{bmatrix}\in SE_{1+K}(2),
\qquad \xi = (\rho, \rho_1, \dots, \rho_K, \theta)\in\mathbb{R}^{3+2K}.
$$

Es un grupo de Lie: el producto rota y traslada todos los vectores a la vez, y
$\mathrm{Exp}(\xi) = (\mathrm{Exp}(\theta), V(\theta)\rho, V(\theta)\rho_1, \dots)$. Con él:

- **Movimiento.** El robot se mueve y los landmarks no: $X_{k+1} = X_k\,\tilde U_k$, con
  $\tilde U = (\mathrm{Exp}(u), 0, \dots, 0)$. Es invariante por la izquierda, y por tanto $F = I$
  para $\xi$.
- **Observación.** $y_i = R^\top(\ell_i - t)$ es invariante por la derecha. La innovación
  $z = \hat X\cdot y - \hat\ell_i$ tiene jacobiano

$$
H_i = \begin{bmatrix}-I_2 & 0 & \cdots & \underbrace{I_2}_{\ell_i} & \cdots & 0\end{bmatrix},
$$

  **constante**: no depende ni de la estimación ni del rumbo.
- **Inicialización de un landmark.** $\hat\ell = \hat X\cdot y$ y su error es
  $\rho_\ell\approx\rho - \hat Rv$, independiente del rumbo (ejercicio 9).

**Observabilidad.** Un desplazamiento o giro global de todo (robot y mapa) no cambia ninguna
medida. En el RIEKF esas direcciones son vectores **constantes** del tangente:
$(a, a, \dots, a, 0)$ y $(0, \dots, 0, \alpha)$. Además $H_iu = 0$ para todos ellos y todas las
estimaciones. En el EKF clásico las direcciones no observables dependen del estado, y como $F$ y
$H$ se evalúan en estimaciones distintas en cada paso, el filtro «ve» información sobre el rumbo
global que no existe. Esa es la causa conocida de la inconsistencia del EKF-SLAM (Barrau y
Bonnabel, 2015, §3.2), que el RIEKF elimina por construcción.

## 4.5 El reset puede romper la consistencia

El reset de [§1.4](01_eskf.md#14-inyección-y-reset) tiene su versión para $\xi$:
$\eta^{+} = X(\hat X^{+})^{-1} = \mathrm{Exp}(\xi)\,\mathrm{Exp}(-\hat\xi)$, de donde
$P\leftarrow J_l(\hat\xi)P J_l(\hat\xi)^\top$. Es correcto a primer orden. Sin embargo, en SLAM
**empeora mucho el filtro**: el notebook 05 y `test_riekf_slam_reset_rompe_consistencia` muestran
que, con el reset, el NEES de la pose se dispara y la desviación estimada del rumbo cae muy por
debajo del error real.

La razón es algebraica (ejercicio 10): $J_l(\hat\xi) = I + \tfrac12\mathrm{ad}_{\hat\xi} + \dots$ y,
para una dirección no observable $u$, $\mathrm{ad}_{\hat\xi}u$ **no** es en general no observable
($[\hat\xi, U]\not\subset U$). Cada reset gira un poco el subespacio no observable hacia direcciones
que las medidas sí ven, y tras miles de correcciones el filtro ha «aprendido» un rumbo global
inexistente. El resultado práctico, de acuerdo con Barrau y Bonnabel (2015), es **no aplicar el
reset en el RIEKF-SLAM** (es la opción por defecto en `lielib.slam_se2`).

En localización con landmarks conocidos no hay direcciones no observables, y el reset es inocuo.
Allí, además, hace que el ESKF y el RIEKF sean exactamente equivalentes (ejercicio 6).

![Figura 4](../figuras/04_iekf_slam.svg)

*Figura 4. EKF-SLAM con los tres filtros (Monte Carlo del notebook 05). (a) NEES medio de la pose
frente al tiempo, con la banda de confianza del 95 % para un filtro consistente. (b) Desviación
típica estimada del rumbo frente al error cuadrático medio real. El RIEKF sin reset es el único
cuya desviación estimada se mantiene a la altura del error real; los otros dos se vuelven
optimistas.*

## Material relacionado

- **Código:** `lielib.ekf_se2.riekf_*`; `lielib.slam_se2` (grupo $SE_{1+K}(2)$ y los tres filtros).
- **Tests:** `test_riekf_jacobianos_independientes_del_estado`, `test_grupo_sek2_exp_ad`,
  `test_slam_jacobiano_de_observacion`, `test_riekf_slam_subespacio_no_observable`,
  `test_riekf_slam_reset_rompe_consistencia`.
- **Notebook 05:** [05_invariant_ekf.ipynb](../../notebooks/05_invariant_ekf.ipynb).
- **Ejercicios 6, 9 y 10**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 3. Sistemas afines en el grupo y errores invariantes](03_sistemas_afines.md) · [Índice](../teoria.md) · [5. Puente: error log-lineal frente a linealización exacta →](05_puente_linealizacion_exacta.md)
