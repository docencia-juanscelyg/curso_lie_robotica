# 7. La adjunta

[← 6. Los operadores ⊕ y ⊖](06_oplus_ominus.md) · [Índice](../teoria.md) · [8. Derivadas en el grupo: jacobianos →](08_jacobianos.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

## 7.1 Definición

¿Qué incremento global $\tau_g$ produce el mismo efecto que un incremento local $\tau$?
$\mathrm{Exp}(\tau_g) X = X\,\mathrm{Exp}(\tau)$ implica
$\mathrm{Exp}(\tau_g) = X\,\mathrm{Exp}(\tau)\,X^{-1} = \exp(X\tau^\wedge X^{-1})$, y como
$X\tau^\wedge X^{-1}$ es lineal en $\tau$, define una matriz:

$$
\boxed{\ (X \tau^\wedge X^{-1})^\vee = \mathrm{Ad}_X\, \tau\ }
\qquad\Longrightarrow\qquad
X \oplus \tau = (\mathrm{Ad}_X \tau) \oplus X .
$$

La **adjunta** (adjoint) $\mathrm{Ad}_X$ transforma vectores tangentes del marco local de $X$ al
marco global. Las fórmulas (deducidas en el ejercicio 6) son:

| Grupo | $\mathrm{Ad}_X$ |
|-------|-----------------|
| $SO(2)$ | $1$ |
| $SO(3)$ | $R$ |
| $SE(2)$ | $\begin{bmatrix} R & -[1]_\times t \\ 0 & 1 \end{bmatrix}$ |
| $SE(3)$ | $\begin{bmatrix} R & t^\wedge R \\ 0 & R \end{bmatrix}$ |

![Figura 7](../figuras/07_adjunta.svg)

*Figura 7. (a) Un giro $\tau = (0, 0, \delta)$ por la derecha hace girar al robot sobre sí mismo; por la izquierda lo hace girar en torno al origen del mundo. Para reproducir el primero desde el marco global hay que usar $\mathrm{Ad}_X\tau$. (b) La adjunta como cambio de marco de vectores y covarianzas tangentes.*

## 7.2 Propiedades

- $\mathrm{Ad}_{XY} = \mathrm{Ad}_X\mathrm{Ad}_Y$ y $\mathrm{Ad}_{X^{-1}} = \mathrm{Ad}_X^{-1}$
  (es una representación del grupo).
- $\mathrm{Ad}_{\mathrm{Exp}(\tau)} = \exp(\mathrm{ad}_\tau)$: la adjunta del grupo es la
  exponencial de la adjunta del álgebra, y $\mathrm{ad}_\tau = \frac{d}{dt}\mathrm{Ad}_{\mathrm{Exp}(t\tau)}\big|_{t=0}$.
- En $SE(3)$ la adjunta transforma twists (Fase 2): es la matriz que pasa de un twist del cuerpo a
  uno espacial, ${}^{s}\mathcal V = \mathrm{Ad}_{T_{sb}}\,{}^{b}\mathcal V$.

## Material relacionado

- **Ejercicios 6 y 7**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Notebook 01**: [01_se2_desde_cero.ipynb](../../notebooks/01_se2_desde_cero.ipynb).

---

[← 6. Los operadores ⊕ y ⊖](06_oplus_ominus.md) · [Índice](../teoria.md) · [8. Derivadas en el grupo: jacobianos →](08_jacobianos.md)
