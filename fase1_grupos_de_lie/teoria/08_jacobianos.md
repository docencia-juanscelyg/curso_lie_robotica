# 8. Derivadas en el grupo: jacobianos

[← 7. La adjunta](07_adjunta.md) · [Índice](../teoria.md) · [9. La fórmula de Baker–Campbell–Hausdorff →](09_bch.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

## 8.1 Jacobiano derecho de una función

Sea $f: \mathcal M \to \mathcal N$ entre grupos (o espacios vectoriales, que son grupos con la suma).
Copiamos la definición de derivada sustituyendo $+$ y $-$ por $\oplus$ y $\ominus$
(Solà et al., 2018, §II-G):

$$
\frac{{}^{X}Df(X)}{DX} = \lim_{\tau\to 0}\frac{f(X\oplus\tau)\ominus f(X)}{\tau} \in \mathbb{R}^{n_{\mathcal N}\times n_{\mathcal M}} .
$$

Es la matriz $J$ tal que $f(X \oplus \tau) \approx f(X) \oplus J\tau$: lleva perturbaciones locales
de la entrada a perturbaciones locales de la salida. Con ⊕/⊖ por la izquierda se obtiene el
**jacobiano izquierdo** de $f$, y ambos se relacionan mediante las adjuntas:
$J^{\text{izq}} = \mathrm{Ad}_{f(X)}\, J^{\text{der}}\, \mathrm{Ad}_X^{-1}$.

La **regla de la cadena** (chain rule) se mantiene: si $Z = g(f(X))$,

$$
\frac{DZ}{DX} = \frac{DZ}{DY}\frac{DY}{DX}, \qquad Y = f(X).
$$

Esta regla es lo que hace práctico el formalismo: cualquier modelo de medida o de movimiento se
descompone en bloques elementales ([§8.3](#83-jacobianos-de-los-bloques-elementales)) y su jacobiano es el producto de los jacobianos de los
bloques.

![Figura 8](../figuras/08_jacobianos.svg)

*Figura 8. (a) El jacobiano en el grupo lleva una perturbación local de la entrada a una perturbación local de la salida. (b) El modelo de medida de un landmark, $z = X^{-1}\cdot p$, como cadena de dos bloques (ejercicio 8d).*

## 8.2 Los jacobianos derecho e izquierdo de Exp

El caso más importante es $f = \mathrm{Exp}$, con dominio $\mathbb{R}^n$:

$$
\mathrm{Exp}(\tau + \delta\tau) \approx \mathrm{Exp}(\tau)\,\mathrm{Exp}(J_r(\tau)\,\delta\tau),
\qquad
\mathrm{Exp}(\tau + \delta\tau) \approx \mathrm{Exp}(J_l(\tau)\,\delta\tau)\,\mathrm{Exp}(\tau).
$$

$J_r$ y $J_l$ son el **jacobiano derecho** (right Jacobian) y el **jacobiano izquierdo**
(left Jacobian) del grupo. Sus inversas dan las fórmulas «al revés», muy usadas para actualizar
estados:

$$
\mathrm{Exp}(\tau)\,\mathrm{Exp}(\delta\tau) \approx \mathrm{Exp}(\tau + J_r^{-1}(\tau)\,\delta\tau),
\qquad
\mathrm{Log}(\mathrm{Exp}(\tau)\,\mathrm{Exp}(\delta\tau)) \approx \tau + J_r^{-1}(\tau)\,\delta\tau .
$$

Propiedades (ejercicios 11 y 14):

1. $J_l(\tau) = J_r(-\tau)$.
2. $J_l(\tau) = \mathrm{Ad}_{\mathrm{Exp}(\tau)}\, J_r(\tau)$.
3. Serie universal, válida en cualquier grupo:
   $$
   J_r(\tau) = \sum_{k\ge 0}\frac{(-\mathrm{ad}_\tau)^k}{(k+1)!} = \int_0^1 \mathrm{Ad}_{\mathrm{Exp}(-s\tau)}\,ds,
   \qquad
   J_l(\tau) = \sum_{k\ge 0}\frac{(\mathrm{ad}_\tau)^k}{(k+1)!}.
   $$
4. $J_r(0) = J_l(0) = I$.

Formas cerradas:

- $SO(2)$: $J_r = J_l = 1$.
- $SO(3)$:
  $$
  J_r(\boldsymbol\theta) = I - \frac{1-\cos\theta}{\theta^2}\boldsymbol\theta^\wedge + \frac{\theta-\sin\theta}{\theta^3}(\boldsymbol\theta^\wedge)^2,
  \qquad
  J_r^{-1}(\boldsymbol\theta) = I + \tfrac12\boldsymbol\theta^\wedge + \left(\frac{1}{\theta^2} - \frac{1+\cos\theta}{2\theta\sin\theta}\right)(\boldsymbol\theta^\wedge)^2 .
  $$
  Como $\boldsymbol\theta^\wedge$ es antisimétrica, $J_l = J_r^\top$.
- $SE(2)$, con $a = \frac{\sin\theta}{\theta}$, $b = \frac{1-\cos\theta}{\theta}$,
  $c_2 = \frac{1-\cos\theta}{\theta^2}$, $c_3 = \frac{\theta-\sin\theta}{\theta^3}$:
  $$
  J_r(\tau) = \begin{bmatrix} a & b & \theta c_3\rho_x - c_2\rho_y \\ -b & a & c_2\rho_x + \theta c_3\rho_y \\ 0 & 0 & 1\end{bmatrix}.
  $$
- $SE(3)$: $J_l(\tau) = \begin{bmatrix} J_l(\boldsymbol\theta) & Q(\boldsymbol\rho, \boldsymbol\theta) \\ 0 & J_l(\boldsymbol\theta)\end{bmatrix}$,
  con el bloque $Q$ de Barfoot y Furgale (2014), implementado en `lielib/se3.py`, y
  $J_r(\tau) = J_l(-\tau)$.

## 8.3 Jacobianos de los bloques elementales

Todos se deducen con la misma técnica: perturbar por la derecha, usar la adjunta para «mover» el
$\mathrm{Exp}$ al final y leer el coeficiente (ejercicios 7, 8 y 14).

| Operación | Jacobiano respecto al primer argumento | Respecto al segundo |
|-----------|----------------------------------------|---------------------|
| $X^{-1}$ | $-\mathrm{Ad}_X$ | — |
| $XY$ | $\mathrm{Ad}_Y^{-1}$ | $I$ |
| $\mathrm{Exp}(\tau)$ | $J_r(\tau)$ | — |
| $\mathrm{Log}(X)$ | $J_r^{-1}(\mathrm{Log}\,X)$ | — |
| $X \oplus \tau$ | $\mathrm{Ad}_{\mathrm{Exp}(\tau)}^{-1}$ | $J_r(\tau)$ |
| $Y \ominus X$ ($=\tau$) | $J_r^{-1}(\tau)$ (resp. $Y$) | $-J_l^{-1}(\tau)$ (resp. $X$) |
| $X\cdot p$ en $SO(3)$ | $-R\,p^\wedge$ | $R$ |
| $X\cdot p$ en $SE(2)$ | $\begin{bmatrix} R & R[1]_\times p\end{bmatrix}$ | $R$ |
| $X\cdot p$ en $SE(3)$ | $\begin{bmatrix} R & -R\,p^\wedge\end{bmatrix}$ | $R$ |

Ejemplo de deducción, la inversa:
$(X\,\mathrm{Exp}(\tau))^{-1} = \mathrm{Exp}(-\tau)X^{-1} = X^{-1}\,(X\mathrm{Exp}(-\tau)X^{-1}) = X^{-1}\mathrm{Exp}(-\mathrm{Ad}_X\tau)$,
luego $J = -\mathrm{Ad}_X$.

## 8.4 Cómo se verifica un jacobiano

Cada jacobiano de `lielib` se compara con su versión por **diferencias finitas centradas en la
variedad** (`lielib.utils.numerical_jacobian`):

$$
J_{:,i} \approx \frac{f(X\oplus h e_i)\ominus f(X\oplus(-h e_i))}{2h}, \qquad h \approx 10^{-6}.
$$

El error de truncamiento es $O(h^2)$ y el de redondeo $O(\varepsilon/h)$; con $h=10^{-6}$ ambos
quedan por debajo de $10^{-9}$. Los tests (`tests/test_grupos.py`) recorren ángulos desde $0$
hasta $3$ rad para cubrir las ramas de Taylor y la zona cercana a $\pi$.

## Material relacionado

- **Ejercicios 8, 11 y 14**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Notebook 01**: [01_se2_desde_cero.ipynb](../../notebooks/01_se2_desde_cero.ipynb).

---

[← 7. La adjunta](07_adjunta.md) · [Índice](../teoria.md) · [9. La fórmula de Baker–Campbell–Hausdorff →](09_bch.md)
