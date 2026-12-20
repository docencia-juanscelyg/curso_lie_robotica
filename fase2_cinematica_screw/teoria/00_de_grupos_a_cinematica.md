# 0. De los grupos de Lie a la cinemática

[← Fase 1 · 14. Lecturas](../../fase1_grupos_de_lie/teoria/14_lecturas.md) · [Índice](../teoria.md) · [1. Twists: la velocidad de un sólido rígido →](01_twists.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

La Fase 1 construyó una caja de herramientas: vectores tangentes, $\mathrm{Exp}$/$\mathrm{Log}$, la
adjunta y los jacobianos en el grupo. Esta fase la aplica a la cinemática de manipuladores serie.
Casi nada es nuevo. Cambian los nombres, porque la robótica de manipuladores desarrolló su propio
vocabulario, el de la teoría de tornillos (screw theory), antes de que la estimación adoptara el de
Solà et al. El único objeto que no aparecía en la Fase 1 es el **wrench**, que vive en el espacio
dual del álgebra.

![Figura 0](../figuras/00_diccionario.svg)

*Figura 0. Cada concepto de la Fase 2 es un concepto de la Fase 1 con otro nombre. La columna de la
derecha indica dónde se desarrolla en esta fase.*

## 0.1 Diccionario

| Fase 1 (grupos de Lie) | Fase 2 (cinemática) | Dónde |
|---|---|---|
| vector tangente $\tau\in\mathbb{R}^6$ de $SE(3)$ | twist $\mathcal V$; eje de tornillo $\mathcal S$ | [§1](01_twists.md), [§2](02_tornillos.md) |
| velocidad local ${}^{X}v$ y global ${}^{\mathcal E}v$ | twist del cuerpo $\mathcal V_b$ y espacial $\mathcal V_s$ | [§1](01_twists.md) |
| $\mathrm{Ad}_X$ | cambio de marco de un twist | [§1](01_twists.md) |
| dual del álgebra (nuevo) | wrench $\mathcal F$, que cambia de marco con $\mathrm{Ad}_X^\top$ | [§3](03_wrenches.md) |
| $\mathrm{Exp}(\tau)$ | movimiento helicoidal; producto de exponenciales | [§2](02_tornillos.md), [§4](04_poe.md) |
| $X\,\mathrm{Exp}(\tau)\,X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\tau)$ | ejes en el marco de la herramienta, $\mathcal B_i = \mathrm{Ad}_{M^{-1}}\mathcal S_i$ | [§4](04_poe.md) |
| jacobianos derecho e izquierdo de una función | jacobiano del cuerpo $J_b$ y espacial $J_s$ | [§6](06_jacobianos.md) |
| $\mathrm{ad}_\tau$, corchete de Lie | segunda derivada de la cinemática | [§6](06_jacobianos.md) |
| $Y\ominus X$ y su jacobiano | cinemática inversa por Newton | [§8](08_ik_newton.md) |

## 0.2 Convenciones y conversión a los libros

Seguimos el orden de la Fase 1, **traslación primero**:

$$
\mathcal V = \begin{bmatrix} v \\ \omega\end{bmatrix}, \qquad
\mathcal S = \begin{bmatrix} v \\ \omega\end{bmatrix}, \qquad
\mathcal F = \begin{bmatrix} f \\ m\end{bmatrix},
$$

con el wrench en el orden dual (fuerza, momento) para que la potencia sea simplemente
$\mathcal V^\top\mathcal F = v\cdot f + \omega\cdot m$. Es el orden de Murray, Li & Sastry
($\xi = (v, \omega)$), de `manif` y de `jaxlie`.

**Lynch & Park ponen la rotación primero**: $\mathcal V = (\omega, v)$ y $\mathcal F = (m, f)$. Para
pasar de un orden a otro basta la permutación

$$
P = \begin{bmatrix} 0 & I_3 \\ I_3 & 0\end{bmatrix}, \qquad P = P^\top = P^{-1}:
\qquad
\mathcal V_{\mathrm{LP}} = P\,\mathcal V, \quad
J_{\mathrm{LP}} = P\,J, \quad
[\mathrm{Ad}_X]_{\mathrm{LP}} = P\,\mathrm{Ad}_X\,P = \begin{bmatrix} R & 0 \\ [t]_\times R & R\end{bmatrix}.
$$

En código: `lielib.poe.to_lp`, `from_lp` y `ad_matrix_to_lp`. Los tests comparan `lielib` con la
librería oficial del libro, `modern_robotics`, a través de esta permutación.

Notación de las fuentes: Lynch & Park escriben $[\mathcal S]$ y $e^{[\mathcal S]\theta}$ donde aquí
ponemos $\mathcal S^\wedge$ y $\mathrm{Exp}(\mathcal S\theta)$; Murray, Li & Sastry escriben
$\hat\xi$ y $e^{\hat\xi\theta}$. Los tres usan la notación $T_{sb}$ (o $g_{st}$) para la pose del
marco $\{b\}$ visto desde $\{s\}$, que en la Fase 1 escribíamos ${}^{s}X_{b}$.

## 0.3 Marcos

- $\{s\}$: marco espacial (space frame), fijo, normalmente en la base del robot.
- $\{b\}$: marco del cuerpo (body frame), unido al sólido; en un manipulador, a la herramienta.
- $T = T_{sb}\in SE(3)$: pose de $\{b\}$ en $\{s\}$.

«Espacial» y «del cuerpo» corresponden exactamente a «global» y «local» de la Fase 1: un twist
espacial está en el tangente global; uno del cuerpo, en el tangente local de $T$.

## Material relacionado

- **Ejercicio 13**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** [`lielib/poe.py`](../../lielib/poe.py).
- **Notebook 03:** [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).
- **Fase 1:** [adjunta](../../fase1_grupos_de_lie/teoria/07_adjunta.md) y
  [jacobianos](../../fase1_grupos_de_lie/teoria/08_jacobianos.md).

---

[← Fase 1 · 14. Lecturas](../../fase1_grupos_de_lie/teoria/14_lecturas.md) · [Índice](../teoria.md) · [1. Twists: la velocidad de un sólido rígido →](01_twists.md)
