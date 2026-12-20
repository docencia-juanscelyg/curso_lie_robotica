# 6. Los operadores ⊕ y ⊖

[← 5. Exponencial y logaritmo](05_exp_log.md) · [Índice](../teoria.md) · [7. La adjunta →](07_adjunta.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

Definimos, para $X, Y \in \mathcal M$ y $\tau \in \mathbb{R}^n$:

| | Por la derecha (local) | Por la izquierda (global) |
|---|---|---|
| ⊕ | $X \oplus \tau = X\,\mathrm{Exp}(\tau)$ | $\tau \oplus X = \mathrm{Exp}(\tau)\,X$ |
| ⊖ | $Y \ominus X = \mathrm{Log}(X^{-1} Y)$ | $Y \ominus X = \mathrm{Log}(Y X^{-1})$ |

Por la derecha, $\tau$ está expresado en el **marco local** de $X$: «desde donde estoy, avanzo
$\tau$». Por la izquierda, en el **marco global**. El curso usa la derecha por defecto, como
Solà et al. (2018) y `manif`. Barfoot (2024) usa la izquierda: al comparar fórmulas hay que
intercambiar $J_r \leftrightarrow J_l$.

![Figura 6](../figuras/06_oplus_ominus.svg)

*Figura 6. (a) $X\oplus\tau$ sigue el tangente de $X$ y vuelve al grupo con $\mathrm{Exp}$; $Y\ominus X$ es el camino inverso. (b) El mismo $\tau = (0{,}8;\ 0;\ 0)$ aplicado por la derecha avanza en la dirección del robot; por la izquierda, en la dirección $+x$ del mundo.*

Con estos operadores se escriben las reglas de la geometría como si fueran de un espacio vectorial:
$X \oplus (Y \ominus X) = Y$. Es la base de todos los estimadores de la Fase 3: el estado se
actualiza con $\hat X \leftarrow \hat X \oplus \delta$, y el error se mide con $X \ominus \hat X$.

## Material relacionado

- **Ejercicios 3 y 7**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Notebook 01**: [01_se2_desde_cero.ipynb](../../notebooks/01_se2_desde_cero.ipynb).

---

[← 5. Exponencial y logaritmo](05_exp_log.md) · [Índice](../teoria.md) · [7. La adjunta →](07_adjunta.md)
