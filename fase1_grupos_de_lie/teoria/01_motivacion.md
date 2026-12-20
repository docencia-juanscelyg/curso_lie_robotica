# 1. Motivación: el estado del robot no vive en ℝⁿ

[← 0. Dos álgebras de Lie](00_dos_algebras_de_lie.md) · [Índice](../teoria.md) · [2. Grupos, variedades y grupos de Lie →](02_grupos_variedades.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

Tres ejemplos con un robot plano de pose $(x, y, \theta)$:

1. **Promediar orientaciones.** La media aritmética de $\theta_1 = 179^\circ$ y
   $\theta_2 = -179^\circ$ es $0^\circ$, el rumbo opuesto. El ángulo vive en una circunferencia,
   no en una recta.
2. **Componer movimientos.** Si el robot avanza 1 m, gira 90° y vuelve a avanzar 1 m, la pose
   final no es la suma de los incrementos: el segundo avance ocurre en otra dirección. La
   composición de poses es una multiplicación de matrices, no una suma de vectores.
3. **Representar la incertidumbre.** Tras muchos pasos de odometría con ruido en el rumbo, la nube
   de posiciones posibles tiene forma de arco (la «banana»). Ninguna gaussiana en $(x, y, \theta)$
   tiene esa forma ([§10](10_incertidumbre.md) y notebook 02).

![Figura 1](../figuras/01_motivacion.svg)

*Figura 1. Los tres síntomas. (a) La media aritmética de 179° y −179° apunta al lado contrario. (b) Sumar los incrementos (1, 0, 0) + (0, 0, 90°) + (1, 0, 0) no da la pose real. (c) 1500 trayectorias de odometría ruidosa (50 pasos de 0,2 m) frente a la elipse del 95 % de una gaussiana en (x, y, θ) ajustada a ellas.*

La solución es tratar el estado como un elemento de un **grupo de Lie** y hacer el cálculo
(perturbaciones, derivadas, covarianzas) en su **espacio tangente**, que sí es un espacio vectorial.

## Material relacionado

- **Ejercicios 3 y 10**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Notebook 02**: [02_propagacion_incertidumbre.ipynb](../../notebooks/02_propagacion_incertidumbre.ipynb).

---

[← 0. Dos álgebras de Lie](00_dos_algebras_de_lie.md) · [Índice](../teoria.md) · [2. Grupos, variedades y grupos de Lie →](02_grupos_variedades.md)
