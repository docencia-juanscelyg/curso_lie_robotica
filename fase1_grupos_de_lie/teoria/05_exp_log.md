# 5. Exponencial y logaritmo

[← 4. Espacio tangente y álgebra de Lie](04_tangente_algebra.md) · [Índice](../teoria.md) · [6. Los operadores ⊕ y ⊖ →](06_oplus_ominus.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

## 5.1 De dónde sale la exponencial

Supongamos que el robot se mueve con velocidad local **constante** $v$: $\dot X = X v^\wedge$. Es una
EDO lineal en $X$ con solución

$$
X(t) = X(0)\, \exp(t\, v^\wedge), \qquad \exp(A) = \sum_{k=0}^{\infty} \frac{A^k}{k!} .
$$

La exponencial de matrices lleva el álgebra al grupo: es el punto al que se llega moviéndose durante
una unidad de tiempo con velocidad constante $\tau$. Por eso $\tau$ se puede leer como un
«incremento» en el grupo.

Propiedades que usaremos sin cesar (todas salen de la serie):

- $\exp((s+t)A) = \exp(sA)\exp(tA)$ y $\exp(-A) = \exp(A)^{-1}$.
- $X \exp(A) X^{-1} = \exp(X A X^{-1})$, porque $(XAX^{-1})^k = XA^kX^{-1}$.
- En general $\exp(A)\exp(B) \neq \exp(A+B)$, salvo que $[A,B] = 0$.

## 5.2 Exp y Log

Componiendo con hat y vee:

$$
\mathrm{Exp}(\tau) = \exp(\tau^\wedge), \qquad \mathrm{Log}(X) = \log(X)^\vee .
$$

$\mathrm{Exp}$ es suprayectiva en todos nuestros grupos, pero no inyectiva: en $SO(2)$,
$\theta$ y $\theta + 2\pi$ dan la misma rotación. $\mathrm{Log}$ se define en un dominio principal
(ángulo en $(-\pi, \pi]$) y es la inversa de $\mathrm{Exp}$ allí.

![Figura 5.1](../figuras/05_mapa_exp_log.svg)

*Figura 5.1. Los seis mapas entre $\mathbb{R}^n$, el álgebra $\mathfrak m$ y el grupo $\mathcal M$. Con mayúscula, entre el grupo y los vectores; con minúscula, entre el grupo y las matrices del álgebra.*

## 5.3 Formas cerradas

La serie converge siempre, pero en la práctica se usan formas cerradas que se deducen con una sola
idea: **las potencias de $\tau^\wedge$ son periódicas** y la serie se agrupa en senos y cosenos.

**$SO(2)$.** Con $[1]_\times = \begin{bmatrix}0 & -1\\ 1 & 0\end{bmatrix}$ se tiene $[1]_\times^2 = -I$,
así que $\mathrm{Exp}(\theta) = \cos\theta\, I + \sin\theta\, [1]_\times = R(\theta)$ y
$\mathrm{Log}(R) = \mathrm{atan2}(R_{21}, R_{11})$.

**$SO(3)$: fórmula de Rodrigues.** Con $\boldsymbol\theta = \theta \mathbf u$,
$\|\mathbf u\| = 1$, se cumple $(\boldsymbol\theta^\wedge)^3 = -\theta^2 \boldsymbol\theta^\wedge$
y la serie se reduce a (ejercicio 4)

$$
\mathrm{Exp}(\boldsymbol\theta) = I + \frac{\sin\theta}{\theta}\boldsymbol\theta^\wedge + \frac{1-\cos\theta}{\theta^2}(\boldsymbol\theta^\wedge)^2 .
$$

El logaritmo usa $\operatorname{tr} R = 1 + 2\cos\theta$ y
$R - R^\top = 2\sin\theta\,\mathbf u^\wedge$:

$$
\theta = \mathrm{atan2}\!\left(\tfrac12\|(R - R^\top)^\vee\|,\ \tfrac12(\operatorname{tr} R - 1)\right),
\qquad
\boldsymbol\theta = \frac{\theta}{2\sin\theta}(R - R^\top)^\vee .
$$

**$SE(2)$ y $SE(3)$: la matriz $V$.** Para $\tau^\wedge = \begin{bmatrix} \Theta & \rho\\ 0 & 0\end{bmatrix}$
las potencias son $(\tau^\wedge)^k = \begin{bmatrix} \Theta^k & \Theta^{k-1}\rho \\ 0 & 0\end{bmatrix}$
para $k \ge 1$. Sumando la serie,

$$
\mathrm{Exp}(\tau) = \begin{bmatrix} \exp(\Theta) & V\rho \\ 0 & 1 \end{bmatrix},
\qquad
V = \sum_{k\ge 0} \frac{\Theta^k}{(k+1)!} = \int_0^1 \exp(s\Theta)\, ds .
$$

La integral tiene una lectura física: $V\rho$ es el desplazamiento acumulado al avanzar con
velocidad lineal $\rho$ (en ejes del cuerpo) mientras el cuerpo gira uniformemente. Para el caso
plano (ejercicio 5):

$$
V(\theta) = \frac{\sin\theta}{\theta} I + \frac{1-\cos\theta}{\theta}[1]_\times,
\qquad
\mathrm{Log}\begin{bmatrix} R & t \\ 0 & 1\end{bmatrix} = \begin{bmatrix} V(\theta)^{-1} t \\ \theta \end{bmatrix},\ \ \theta = \mathrm{Log}(R).
$$

En $SE(3)$, $V(\boldsymbol\theta)$ coincide con el jacobiano izquierdo de $SO(3)$ ([§8](08_jacobianos.md)):
$V = I + \frac{1-\cos\theta}{\theta^2}\boldsymbol\theta^\wedge + \frac{\theta - \sin\theta}{\theta^3}(\boldsymbol\theta^\wedge)^2$.

> **Atención.** El vector tangente de $SE(2)$ **no es** $(x, y, \theta)$. Solo coinciden si
> $\theta = 0$: $\mathrm{Log}$ devuelve la velocidad constante que lleva de la identidad a la pose
> en tiempo unidad, que recorre un arco de circunferencia, no una recta.

![Figura 5.2](../figuras/05_exp_log.svg)

*Figura 5.2. (a) $\mathrm{Exp}$ enrolla la recta tangente sobre $SO(2)$: $\theta$ y $\theta + 2\pi$ caen en el mismo punto. (b) En $SE(2)$, $s\mapsto\mathrm{Exp}(s\tau)$ con $\tau = (1{,}5;\ 0;\ \omega)$: velocidad constante en el cuerpo, arcos de circunferencia en el plano.*

## 5.4 Singularidades numéricas

Las formas cerradas contienen cocientes como $\sin\theta/\theta$ o $(\theta - \sin\theta)/\theta^3$,
que son analíticos en $\theta = 0$ pero se evalúan mal cerca de 0 por **cancelación catastrófica**
(catastrophic cancellation): $\theta - \sin\theta \approx \theta^3/6$ pierde unos
$2\log_{10}(1/\theta)$ dígitos. `lielib.utils` usa la serie de Taylor por debajo de un umbral y la
expresión cerrada por encima, y los tests comprueban ambas ramas contra aritmética de 150 dígitos.

El logaritmo de $SO(3)$ tiene además un problema cerca de $\theta = \pi$: $R - R^\top \to 0$ y el
eje ya no se puede sacar de la parte antisimétrica. Se obtiene de la parte simétrica,
$R + R^\top = 2\cos\theta\, I + 2(1-\cos\theta)\,\mathbf u\mathbf u^\top$ (ver `lielib/so3.py`).

## Material relacionado

- **Ejercicios 3, 4 y 5**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Notebook 01**: [01_se2_desde_cero.ipynb](../../notebooks/01_se2_desde_cero.ipynb).

---

[← 4. Espacio tangente y álgebra de Lie](04_tangente_algebra.md) · [Índice](../teoria.md) · [6. Los operadores ⊕ y ⊖ →](06_oplus_ominus.md)
