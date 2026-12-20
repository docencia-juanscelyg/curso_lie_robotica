# 4. Espacio tangente y álgebra de Lie

[← 3. Los grupos matriciales de la robótica](03_grupos_matriciales.md) · [Índice](../teoria.md) · [5. Exponencial y logaritmo →](05_exp_log.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

## 4.1 El espacio tangente en la identidad

Sea $R(t)$ una curva en $SO(3)$ con $R(0) = I$. Derivando la restricción $R^\top R = I$ en $t=0$:

$$
\dot R(0)^\top + \dot R(0) = 0 .
$$

Las velocidades en la identidad son las matrices **antisimétricas** (skew-symmetric). Ese espacio
vectorial, de dimensión 3, es el **espacio tangente en la identidad** $T_{\mathcal E}SO(3)$. Con el
corchete del [§4.4](#44-el-corchete-de-lie-de-matrices) se convierte en el **álgebra de Lie** $\mathfrak{so}(3)$.

Para $SE(n)$, derivando la estructura por bloques:

$$
\mathfrak{se}(3) = \left\{ \begin{bmatrix} \boldsymbol\theta^\wedge & \boldsymbol\rho \\ 0 & 0 \end{bmatrix} \right\},
\qquad
\mathfrak{se}(2) = \left\{ \begin{bmatrix} 0 & -\theta & \rho_x \\ \theta & 0 & \rho_y \\ 0 & 0 & 0 \end{bmatrix} \right\}.
$$

## 4.2 El espacio tangente en un punto cualquiera

Sea ahora $X(t)$ una curva con $X(0) = X$. Su velocidad $\dot X$ no es antisimétrica, pero se puede
llevar a la identidad de dos formas:

$$
\dot X = X\, {}^{X}\!v^\wedge \quad \text{(velocidad local, o del cuerpo)},
\qquad
\dot X = {}^{\mathcal E}v^\wedge\, X \quad \text{(velocidad global, o espacial)} .
$$

En $SO(3)$, ${}^{X}v$ es la velocidad angular medida en ejes del cuerpo (la que da un giróscopo) y
${}^{\mathcal E}v$ la medida en ejes del mundo. **Todo espacio tangente se identifica con el álgebra**,
y el curso trabaja siempre con vectores de $\mathbb{R}^n$ en el álgebra, nunca con $\dot X$ directamente.

![Figura 4](../figuras/04_tangente.svg)

*Figura 4. (a) El tangente en la identidad es el álgebra $\mathfrak m$; el de cualquier otro punto se identifica con ella mediante $\dot X = X v^\wedge$. (b) Hat y vee como isomorfismos entre $\mathbb{R}^3$ y $\mathfrak{so}(3)$.*

## 4.3 Hat y vee

El álgebra es un espacio vectorial de dimensión $n$ (los grados de libertad). Fijada una base
$\{E_1, \dots, E_n\}$ (los **generadores**, generators), los isomorfismos

$$
(\cdot)^\wedge: \mathbb{R}^n \to \mathfrak m, \quad \tau \mapsto \tau^\wedge = \textstyle\sum_i \tau_i E_i,
\qquad
(\cdot)^\vee: \mathfrak m \to \mathbb{R}^n, \quad (\tau^\wedge)^\vee = \tau
$$

permiten trabajar con vectores. En $SO(3)$, $\boldsymbol\theta^\wedge = [\boldsymbol\theta]_\times$
es la matriz del producto vectorial: $\boldsymbol\theta^\wedge p = \boldsymbol\theta \times p$.

El **orden de los generadores es una convención**, y la causa más frecuente de errores al mezclar
librerías: este curso, `manif`, `jaxlie` y Murray, Li & Sastry ponen la traslación primero;
Lynch & Park ponen la rotación primero.

## 4.4 El corchete de Lie de matrices

El **corchete** (o conmutador) de dos elementos del álgebra es

$$
[A, B] = AB - BA .
$$

Es bilineal, antisimétrico ($[A,B] = -[B,A]$) y cumple la identidad de Jacobi,
$[A,[B,C]] + [B,[C,A]] + [C,[A,B]] = 0$. Que el resultado vuelva a estar en el álgebra no es
evidente: en $\mathfrak{so}(3)$ se comprueba porque el conmutador de antisimétricas es antisimétrico,
y de hecho $[\mathbf a^\wedge, \mathbf b^\wedge] = (\mathbf a \times \mathbf b)^\wedge$ (ejercicio 2).

Escrito con vectores, el corchete define la **adjunta del álgebra** (adjoint of the algebra)
$\mathrm{ad}_a$, una matriz $n\times n$:

$$
[a^\wedge, b^\wedge]^\vee = \mathrm{ad}_a\, b .
$$

| Grupo | $\mathrm{ad}_\tau$ |
|-------|---------------------|
| $SO(2)$ | $0$ (abeliano) |
| $SO(3)$ | $\boldsymbol\theta^\wedge$ |
| $SE(2)$ | $\begin{bmatrix} 0 & -\theta & \rho_y \\ \theta & 0 & -\rho_x \\ 0 & 0 & 0 \end{bmatrix}$ |
| $SE(3)$ | $\begin{bmatrix} \boldsymbol\theta^\wedge & \boldsymbol\rho^\wedge \\ 0 & \boldsymbol\theta^\wedge \end{bmatrix}$ |

El corchete mide cuánto falla la conmutatividad a segundo orden: lo veremos en la fórmula BCH ([§9](09_bch.md))
y, en el lenguaje de campos vectoriales, en el conmutador de flujos ([§12](12_puente_campos.md)).

## Material relacionado

- **Ejercicio 2**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 3. Los grupos matriciales de la robótica](03_grupos_matriciales.md) · [Índice](../teoria.md) · [5. Exponencial y logaritmo →](05_exp_log.md)
