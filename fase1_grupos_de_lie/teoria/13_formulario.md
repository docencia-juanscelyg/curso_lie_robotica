# 13. Formulario

[← 12. Puente: el álgebra de Lie de campos vectoriales](12_puente_campos.md) · [Índice](../teoria.md) · [14. Lecturas →](14_lecturas.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

| | $SO(2)$ | $SO(3)$ | $SE(2)$ | $SE(3)$ |
|---|---|---|---|---|
| $\tau$ | $\theta$ | $\boldsymbol\theta$ | $(\rho_x,\rho_y,\theta)$ | $(\boldsymbol\rho,\boldsymbol\theta)$ |
| $\mathrm{Exp}$ | $R(\theta)$ | Rodrigues | $\begin{bmatrix}R(\theta) & V(\theta)\rho\\0&1\end{bmatrix}$ | $\begin{bmatrix}\mathrm{Exp}(\boldsymbol\theta) & J_l(\boldsymbol\theta)\boldsymbol\rho\\0&1\end{bmatrix}$ |
| $\mathrm{Ad}_X$ | $1$ | $R$ | $\begin{bmatrix}R & -[1]_\times t\\0&1\end{bmatrix}$ | $\begin{bmatrix}R & t^\wedge R\\0&R\end{bmatrix}$ |
| $\mathrm{ad}_\tau$ | $0$ | $\boldsymbol\theta^\wedge$ | [§4.4](04_tangente_algebra.md#44-el-corchete-de-lie-de-matrices) | $\begin{bmatrix}\boldsymbol\theta^\wedge & \boldsymbol\rho^\wedge\\0&\boldsymbol\theta^\wedge\end{bmatrix}$ |
| $J_r$ | $1$ | [§8.2](08_jacobianos.md#82-los-jacobianos-derecho-e-izquierdo-de-exp) | [§8.2](08_jacobianos.md#82-los-jacobianos-derecho-e-izquierdo-de-exp) | $J_l(-\tau)$ |
| Módulo | `so2.py` | `so3.py` | `se2.py` | `se3.py` |

![Figura 13](../figuras/13_mapa_operaciones.svg)

*Figura 13. Mapa de operaciones: tangente local, tangente global y grupo.*

---

[← 12. Puente: el álgebra de Lie de campos vectoriales](12_puente_campos.md) · [Índice](../teoria.md) · [14. Lecturas →](14_lecturas.md)
