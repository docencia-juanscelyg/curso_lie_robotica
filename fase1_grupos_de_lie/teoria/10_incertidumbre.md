# 10. Incertidumbre en el espacio tangente

[← 9. La fórmula de Baker–Campbell–Hausdorff](09_bch.md) · [Índice](../teoria.md) · [11. Cinemática e integración en el grupo →](11_cinematica.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

## 10.1 Gaussianas concentradas

Una variable aleatoria en el grupo se define perturbando una media:

$$
X = \bar X \oplus \tau, \qquad \tau \sim \mathcal N(0, \Sigma), \qquad \Sigma \in \mathbb{R}^{n\times n}.
$$

Se llama **gaussiana concentrada** (concentrated Gaussian) porque tiene sentido si $\Sigma$ es
«pequeña» frente al radio de inyectividad del Exp. La covarianza $\Sigma$ vive en el tangente
**local** de $\bar X$; su versión global es $\Sigma_g = \mathrm{Ad}_{\bar X}\Sigma\,\mathrm{Ad}_{\bar X}^\top$.

## 10.2 Propagación a primer orden

Si $Y = f(X)$ con $X = \bar X\oplus\tau$, entonces $Y \approx f(\bar X)\oplus J\tau$ y

$$
\Sigma_Y = J\,\Sigma_X\,J^\top, \qquad J = \frac{Df}{DX}\Big|_{\bar X}.
$$

Para la odometría $X_{k+1} = X_k \oplus u_k$, con $X_k$ incierto ($\Sigma_k$) y $u_k = \bar u_k + n_k$,
$n_k\sim\mathcal N(0,\Sigma_u)$:

$$
\Sigma_{k+1} = \mathrm{Ad}_{\mathrm{Exp}(\bar u_k)}^{-1}\,\Sigma_k\,\mathrm{Ad}_{\mathrm{Exp}(\bar u_k)}^{-\top} + J_r(\bar u_k)\,\Sigma_u\,J_r(\bar u_k)^\top .
$$

Es la fórmula del paso de predicción del EKF en el grupo (Fase 3, notebook 04).

## 10.3 La distribución «banana»

Simulemos un robot que avanza en línea recta con ruido pequeño en el avance y ruido apreciable en
el rumbo. Al cabo de muchos pasos, las posiciones finales forman un **arco** de circunferencia:
cada error de rumbo desvía todo el camino posterior. Una gaussiana en coordenadas $(x, y, \theta)$
tiene contornos elípticos y no puede capturar esa curvatura: o deja fuera los extremos del arco o
asigna probabilidad a zonas vacías. En cambio, la gaussiana concentrada en $SE(2)$, con covarianza
propagada por la fórmula anterior, reproduce el arco, porque $\mathrm{Exp}$ convierte rectas del
tangente en arcos del plano (Long et al., 2012; ejercicio 10; notebook 02).

![Figura 10](../figuras/10_incertidumbre.svg)

*Figura 10. (a) Muestras de la gaussiana tangente propagada con la fórmula del [§10.2](#102-propagación-a-primer-orden) (50 pasos). Obsérvese la correlación entre $\rho_y$ y $\theta$. (b) Su imagen por $\bar X\oplus\tau$ (región del 95 %) sigue la nube de Monte Carlo; la elipse de la gaussiana en $(x, y, \theta)$ con la misma covarianza no.*

## Material relacionado

- **Ejercicios 9 y 10**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Notebook 02**: [02_propagacion_incertidumbre.ipynb](../../notebooks/02_propagacion_incertidumbre.ipynb).

---

[← 9. La fórmula de Baker–Campbell–Hausdorff](09_bch.md) · [Índice](../teoria.md) · [11. Cinemática e integración en el grupo →](11_cinematica.md)
