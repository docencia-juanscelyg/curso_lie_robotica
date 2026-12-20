# 1. El error-state EKF en la variedad

[← 0. Estimar en un grupo de Lie](00_estimar_en_grupos.md) · [Índice](../teoria.md) · [2. EKF en SE(2) con landmarks →](02_ekf_se2.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

El **error-state Kalman filter** (ESKF) separa el estado en dos partes: un **estado nominal**
$\hat X$, que vive en el grupo y se integra sin ruido, y un **estado de error** $\delta$, pequeño,
que vive en el tangente y lleva toda la incertidumbre. El filtro de Kalman solo ve $\delta$, un
vector de $\mathbb{R}^n$ con media cero, así que todo el álgebra lineal habitual se aplica sin
cambios. Seguimos la presentación de Solà (2017, cap. 5–7), escrita aquí con $\oplus/\ominus$ para
cualquier grupo.

## 1.1 Modelo y gaussiana concentrada

Sistema en tiempo discreto, con entradas $u_k$ y ruidos $w_k\sim\mathcal N(0,Q)$,
$v_k\sim\mathcal N(0,R)$:

$$
X_{k+1} = f(X_k, u_k, w_k),\qquad y_k = h(X_k) + v_k .
$$

La creencia sobre el estado es una gaussiana concentrada a la derecha:

$$
X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta),\qquad \delta\sim\mathcal N(0, P).
$$

$\hat X$ es la media (en el sentido del grupo) y $P$ la covarianza **en el marco local de**
$\hat X$. Si se quiere en el marco del mundo, $P_{\text{global}} = \mathrm{Ad}_{\hat X}P\,\mathrm{Ad}_{\hat X}^\top$
(ejercicio 1).

## 1.2 Predicción

El nominal se integra con el modelo sin ruido: $\hat X_{k+1} = f(\hat X_k, u_k, 0)$. Para el error,
escribimos $X_{k+1} = \hat X_{k+1}\oplus\delta_{k+1}$ y linealizamos:

$$
\delta_{k+1}\approx F\,\delta_k + G\,w_k,\qquad
F = \frac{\partial f}{\partial X}\Big|_{\hat X_k},\quad
G = \frac{\partial f}{\partial w}\Big|_{\hat X_k},
$$

con los jacobianos derechos de la Fase 1. La covarianza se propaga como siempre:
$P\leftarrow FPF^\top + GQG^\top$.

*Ejemplo.* Odometría $f(X,u,w) = X\,\mathrm{Exp}(u + w)$. Por la tabla de bloques elementales
([Fase 1, §8.3](../../fase1_grupos_de_lie/teoria/08_jacobianos.md#83-jacobianos-de-los-bloques-elementales)),
$F = \mathrm{Ad}_{\mathrm{Exp}(u)}^{-1}$ y $G = J_r(u)$. Ninguno de los dos depende de $\hat X$:
volveremos sobre ello en [§3](03_sistemas_afines.md).

## 1.3 Corrección

La innovación se calcula en el espacio de la medida (un vector), $z = y - h(\hat X)$, y se
linealiza respecto al error: $z\approx H\delta + v$ con
$H = \frac{\partial h}{\partial X}\big|_{\hat X}$. Las ecuaciones de Kalman dan la estimación del
error y su covarianza:

$$
S = HPH^\top + R,\qquad K = PH^\top S^{-1},\qquad \hat\delta = Kz,\qquad
P^{+} = (I-KH)P(I-KH)^\top + KRK^\top .
$$

(Usamos la forma de Joseph, que conserva la simetría y la definición positiva.) Si la medida vive
también en un grupo, $z = y\ominus h(\hat X)$ y $H$ es el jacobiano de esa composición.

## 1.4 Inyección y reset

El error estimado se **inyecta** en el nominal, $\hat X^{+} = \hat X\oplus\hat\delta$, y la media
del error vuelve a cero. Queda un detalle: $P^{+}$ describe $\delta$ referido al nominal *antiguo*
$\hat X$, pero a partir de ahora el error se mide respecto a $\hat X^{+}$. El nuevo error es

$$
\delta^{+} = X\ominus\hat X^{+} = \mathrm{Log}\big(\mathrm{Exp}(-\hat\delta)\,\mathrm{Exp}(\delta)\big)
\approx J_r(\hat\delta)\,(\delta - \hat\delta),
$$

por la propiedad de $J_r$ de la Fase 1 (ejercicio 4). Por tanto el **reset** es
$P\leftarrow J_r(\hat\delta)\,P^{+}J_r(\hat\delta)^\top$. Como $J_r(\hat\delta) = I - \tfrac12\mathrm{ad}_{\hat\delta} + \dots$,
la corrección es de segundo orden y muchas implementaciones la omiten. No siempre es inocua: en
[§4.5](04_iekf.md#45-el-reset-puede-romper-la-consistencia) veremos un caso en que aplicarla, aun
siendo correcta a primer orden, estropea el filtro.

## 1.5 El algoritmo

```
predicción:   X̂ ← f(X̂, u, 0)                      P ← F P Fᵀ + G Q Gᵀ
corrección:   z = y ⊖ h(X̂)                         K = P Hᵀ (H P Hᵀ + R)⁻¹
              δ̂ = K z                              P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ
inyección:    X̂ ← X̂ ⊕ δ̂                            P ← J_r(δ̂) P J_r(δ̂)ᵀ   (reset)
```

Comparado con un EKF en coordenadas, el ESKF:

- no tiene singularidades de parametrización (el error es pequeño y vive en un espacio vectorial);
- trata los ángulos sin envolverlos a mano;
- linealiza un modelo de error que casi siempre es más simple que el modelo completo.

Su debilidad es la misma que la de cualquier EKF: $F$ y $H$ se evalúan en la estimación, y si esta
es mala la linealización también lo es. El IEKF ataca exactamente ese punto.

![Figura 1](../figuras/01_eskf.svg)

*Figura 1. Un ciclo del ESKF en $SE(2)$. (a) Predicción: el nominal avanza con la odometría y la
elipse de incertidumbre, dibujada en el plano como imagen de la gaussiana del tangente, crece y se
curva. (b) Corrección con un landmark: la estimación salta a $\hat X\oplus\hat\delta$ y la
incertidumbre se contrae.*

## Material relacionado

- **Código:** `lielib.ekf_se2.eskf_predecir`, `eskf_actualizar` (opción `reset`).
- **Tests:** `test_eskf_jacobianos`, `test_nees_chi2_medio_con_ruido_pequeno`.
- **Notebook 04**, secciones 2 y 3.
- **Ejercicios 1 y 4**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 0. Estimar en un grupo de Lie](00_estimar_en_grupos.md) · [Índice](../teoria.md) · [2. EKF en SE(2) con landmarks →](02_ekf_se2.md)
