# 2. Grupos, variedades y grupos de Lie

[← 1. Motivación: el estado del robot no vive en ℝⁿ](01_motivacion.md) · [Índice](../teoria.md) · [3. Los grupos matriciales de la robótica →](03_grupos_matriciales.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

## 2.1 Grupo

Un **grupo** $(\mathcal G, \circ)$ es un conjunto con una operación interna que cumple:

| Axioma | Enunciado |
|--------|-----------|
| Clausura | $X \circ Y \in \mathcal G$ |
| Identidad | existe $\mathcal E$ con $\mathcal E \circ X = X \circ \mathcal E = X$ |
| Inverso | existe $X^{-1}$ con $X^{-1} \circ X = X \circ X^{-1} = \mathcal E$ |
| Asociatividad | $(X \circ Y) \circ Z = X \circ (Y \circ Z)$ |

La conmutatividad **no** se exige. Casi todos los grupos de este curso son no conmutativos
(no abelianos): girar y luego avanzar no es lo mismo que avanzar y luego girar.

## 2.2 Variedad

Una **variedad suave** (smooth manifold) de dimensión $m$ es un espacio que, cerca de cada punto,
se parece a $\mathbb{R}^m$ mediante cartas (charts) suaves y compatibles entre sí. La superficie de
una esfera es una variedad de dimensión 2: localmente es un plano, globalmente no.

En robótica las variedades aparecen casi siempre como conjuntos definidos por ecuaciones dentro de
un espacio de matrices. El **teorema del valor regular** (regular value theorem) dice que si
$F: \mathbb{R}^N \to \mathbb{R}^k$ es suave y su diferencial tiene rango $k$ en todos los puntos de
$F^{-1}(0)$, entonces $F^{-1}(0)$ es una variedad de dimensión $N - k$. Así se demuestra en el
ejercicio 1 que $SO(3)$ tiene dimensión $9 - 6 = 3$.

## 2.3 Grupo de Lie

Un **grupo de Lie** (Lie group) es un grupo que además es una variedad suave, de modo que la
composición $(X, Y) \mapsto XY$ y la inversión $X \mapsto X^{-1}$ son funciones suaves. Esa
compatibilidad es lo que permite derivar: «moverse un poco» en la variedad equivale a componer con un
elemento cercano a la identidad.

Todos los grupos del curso son **grupos de Lie matriciales** (matrix Lie groups): subgrupos de
$GL(n)$, el grupo de matrices invertibles, con el producto de matrices como operación.

## 2.4 Acción de grupo

Un grupo **actúa** (group action) sobre un conjunto $\mathcal V$ si hay una función
$\cdot: \mathcal G \times \mathcal V \to \mathcal V$ con $\mathcal E \cdot v = v$ y
$(XY) \cdot v = X \cdot (Y \cdot v)$. Ejemplos:

- $SO(3)$ actúa sobre $\mathbb{R}^3$ rotando vectores: $R \cdot p = Rp$.
- $SE(3)$ actúa sobre puntos: $X \cdot p = Rp + t$. Es la transformación de un punto del marco del
  cuerpo al marco del mundo.
- Todo grupo actúa sobre sí mismo por composición (el caso de los [§6](06_oplus_ominus.md)–[§8](08_jacobianos.md)).

![Figura 2](../figuras/02_variedad_accion.svg)

*Figura 2. (a) Una carta lleva un trozo de la circunferencia a un intervalo de ℝ: localmente es una recta, globalmente no. (b) La pose $X = {}^{W}\!X_{B}$ actúa sobre un punto expresado en el cuerpo y lo devuelve expresado en el mundo.*

## Material relacionado

- **Ejercicio 1**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 1. Motivación: el estado del robot no vive en ℝⁿ](01_motivacion.md) · [Índice](../teoria.md) · [3. Los grupos matriciales de la robótica →](03_grupos_matriciales.md)
