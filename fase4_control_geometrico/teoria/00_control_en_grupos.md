# 0. Controlar en un grupo de Lie

[← Fase 3 · 13. Lecturas](../../fase3_localizacion/teoria/13_lecturas.md) · [Índice](../teoria.md) · [1. Funciones de error en SO(3) y SE(3) →](01_funciones_error.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

En la Fase 3 el estado vivía en un grupo y la pregunta era **dónde vive el error de estimación**.
En esta fase la pregunta es la misma, pero para el error de **seguimiento**: el robot debe ir a
una configuración deseada, y tanto la configuración real como la deseada son elementos de un grupo
($SO(3)$, $SE(3)$, $SE(2)$). Restarlas «componente a componente» no tiene sentido. Hay que elegir
una **función de error** en el grupo y diseñar el controlador con ella.

La fase tiene dos partes, que corresponden a los dos usos de la teoría de Lie del curso.

1. **Grupos matriciales: control geométrico** ([§1](01_funciones_error.md)–[§3](03_cuadrotor.md)).
   El vehículo es un sólido rígido, su actitud está en $SO(3)$ y su pose en $SE(3)$. Se diseñan
   leyes de control con errores intrínsecos ($e_R$, $e_\Omega$) que evitan las singularidades de
   los ángulos de Euler y la ambigüedad de los cuaterniones. El resultado central es el
   controlador de seguimiento de un cuadrotor de Lee, Leok y McClamroch (2010).
2. **Campos vectoriales: controlabilidad no holónoma** ([§4](04_distribuciones.md)–[§6](06_uniciclo_se2.md)).
   El robot no se puede mover en todas las direcciones (una rueda no derrapa), pero los corchetes
   de Lie de sus campos de control generan las direcciones que faltan. Aquí se usa el álgebra de
   Lie de campos vectoriales, la de la linealización exacta: distribuciones, Frobenius,
   Chow–Rashevskii, filtraciones y base de Philip Hall.

El punto de unión es el **uniciclo en $SE(2)$** ([§6](06_uniciclo_se2.md)–[§7](07_seguimiento_uniciclo.md)).
Es a la vez un sistema sin deriva cuyos corchetes de campos explican su controlabilidad y un sistema
invariante por la izquierda en un grupo de Lie, cuyo error de seguimiento $X^{-1}X_d$ se maneja con
la adjunta. El [§8](08_cierre.md) cierra el curso juntando las dos miradas.

## 0.1 Tres ideas que se repiten

- **El error vive en el grupo.** Para $SO(3)$, $\tilde R = R_d^\top R$; para el uniciclo,
  $E = X^{-1}X_d$. Una función escalar del error (como $\Psi$) hace de energía potencial y su
  gradiente en el grupo (como $e_R$) hace de «muelle».
- **La topología pone límites.** Ningún controlador continuo estabiliza globalmente una actitud
  ([§1.4](01_funciones_error.md#14-la-obstrucción-topológica)), y ningún controlador continuo e
  invariante en el tiempo estabiliza una pose del uniciclo ([§6.3](06_uniciclo_se2.md#63-la-condición-de-brockett)).
  Son dos obstrucciones distintas, una global y otra local.
- **Linealizar alrededor de qué.** El uniciclo linealizado en un punto de equilibrio no es
  controlable, pero linealizado a lo largo de una trayectoria que se mueve sí lo es. La matriz de
  esa linealización es $-\mathrm{ad}_{u_d}$, la misma estructura que en el error invariante de la
  Fase 3.

![Figura 0](../figuras/00_mapa.svg)

*Figura 0. Mapa de la fase. A la izquierda, el control geométrico en $SO(3)$ y $SE(3)$; a la
derecha, la controlabilidad con corchetes de campos. Las dos ramas se encuentran en el uniciclo,
que es un sistema sin deriva y a la vez un sistema invariante en $SE(2)$.*

## Material relacionado

- **Código:** [`lielib/cuadrotor.py`](../../lielib/cuadrotor.py),
  [`lielib/noholonomos.py`](../../lielib/noholonomos.py),
  [`lielib/uniciclo.py`](../../lielib/uniciclo.py).
- **Notebooks:** [09_control_geometrico_so3_se3.ipynb](../../notebooks/09_control_geometrico_so3_se3.ipynb),
  [10_uniciclo_controlabilidad.ipynb](../../notebooks/10_uniciclo_controlabilidad.ipynb).

---

[← Fase 3 · 13. Lecturas](../../fase3_localizacion/teoria/13_lecturas.md) · [Índice](../teoria.md) · [1. Funciones de error en SO(3) y SE(3) →](01_funciones_error.md)
