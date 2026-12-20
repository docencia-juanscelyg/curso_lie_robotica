# 3. Los grupos matriciales de la robótica

[← 2. Grupos, variedades y grupos de Lie](02_grupos_variedades.md) · [Índice](../teoria.md) · [4. Espacio tangente y álgebra de Lie →](04_tangente_algebra.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

| Grupo | Elemento | Restricciones | Dim. matriz | DoF |
|-------|----------|---------------|-------------|-----|
| $SO(2)$ | $R$ | $R^\top R = I$, $\det R = 1$ | $2\times 2$ | 1 |
| $SO(3)$ | $R$ | $R^\top R = I$, $\det R = 1$ | $3\times 3$ | 3 |
| $SE(2)$ | $\begin{bmatrix} R & t \\ 0 & 1\end{bmatrix}$, $R \in SO(2)$, $t \in \mathbb{R}^2$ | — | $3 \times 3$ | 3 |
| $SE(3)$ | $\begin{bmatrix} R & t \\ 0 & 1\end{bmatrix}$, $R \in SO(3)$, $t \in \mathbb{R}^3$ | — | $4 \times 4$ | 6 |
| $SE_2(3)$ | $\begin{bmatrix} R & v & p \\ 0 & 1 & 0 \\ 0 & 0 & 1\end{bmatrix}$ | — | $5 \times 5$ | 9 |

$SE_2(3)$ (poses extendidas, extended poses) aparece en la Fase 3 para la navegación inercial.

**Composición e inversa en $SE(n)$.** Con matrices homogéneas,

$$
X_1 X_2 = \begin{bmatrix} R_1 R_2 & R_1 t_2 + t_1 \\ 0 & 1 \end{bmatrix},
\qquad
X^{-1} = \begin{bmatrix} R^\top & -R^\top t \\ 0 & 1 \end{bmatrix}.
$$

La primera fórmula muestra la no conmutatividad: la traslación $t_2$ se gira con $R_1$.

**Interpretación.** Si $X = {}^{W}\!X_{B}$ es la pose del cuerpo $B$ en el mundo $W$, la acción
$X \cdot {}^{B}p = {}^{W}p$ pasa un punto del cuerpo al mundo, y la composición
${}^{W}X_{C} = {}^{W}X_{B}\,{}^{B}X_{C}$ encadena marcos.

![Figura 3](../figuras/03_composicion.svg)

*Figura 3. (a) Encadenar marcos es multiplicar matrices homogéneas. (b) Avanzar 1 m y girar 90° no lleva al mismo sitio que girar 90° y avanzar 1 m.*

## Material relacionado

- **Ejercicios 1 y 3**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 2. Grupos, variedades y grupos de Lie](02_grupos_variedades.md) · [Índice](../teoria.md) · [4. Espacio tangente y álgebra de Lie →](04_tangente_algebra.md)
