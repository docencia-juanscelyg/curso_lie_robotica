# Fase 1 — Grupos de Lie «para ingenieros»

[Mapa del curso](../README.md#mapa-del-curso) · [Fase 2 — Cinemática y screw theory →](../fase2_cinematica_screw/teoria.md)

La teoría de esta fase está dividida en un archivo por tema dentro de [`teoria/`](teoria/). Cada
archivo empieza con un recordatorio de las convenciones, incluye sus diagramas y termina con los
ejercicios y notebooks relacionados. Se recomienda leerlos en orden. Los ejercicios están en
[ejercicios.md](ejercicios.md) y las soluciones en [soluciones.md](soluciones.md).

## Convenciones

> - Notación de Solà et al. (2018): $\mathrm{Exp}/\mathrm{Log}$ entre el grupo y $\mathbb{R}^n$;
>   $\exp/\log$ entre el grupo y el álgebra; $(\cdot)^\wedge$ (hat) y $(\cdot)^\vee$ (vee).
> - Perturbación por la **derecha** por defecto: $X \oplus \tau = X\,\mathrm{Exp}(\tau)$,
>   $Y \ominus X = \mathrm{Log}(X^{-1}Y)$.
> - **Orden del vector tangente** (traslación primero, rotación al final):
>   - $SO(2)$: $\tau = \theta \in \mathbb{R}$.
>   - $SO(3)$: $\tau = \boldsymbol\theta = \theta\,\mathbf u \in \mathbb{R}^3$.
>   - $SE(2)$: $\tau = (\rho_x, \rho_y, \theta) \in \mathbb{R}^3$.
>   - $SE(3)$: $\tau = (\boldsymbol\rho, \boldsymbol\theta) \in \mathbb{R}^6$.
> - Corchete de campos vectoriales (convención de Isidori):
>   $[f,g] = \frac{\partial g}{\partial x} f - \frac{\partial f}{\partial x} g$.
> - Código: [`lielib/`](../lielib/) (módulos `so2`, `se2`, `so3`, `se3`, `utils`);
>   notebooks [01](../notebooks/01_se2_desde_cero.ipynb) y
>   [02](../notebooks/02_propagacion_incertidumbre.ipynb).

## Contenido

| § | Tema | Figuras | Ejercicios | Notebook |
|---|------|---------|------------|----------|
| 0 | [Dos álgebras de Lie](teoria/00_dos_algebras_de_lie.md) | 0 | 13 | — |
| 1 | [Motivación: el estado del robot no vive en ℝⁿ](teoria/01_motivacion.md) | 1 | 3, 10 | 02 |
| 2 | [Grupos, variedades y grupos de Lie](teoria/02_grupos_variedades.md) | 2 | 1 | — |
| 3 | [Los grupos matriciales de la robótica](teoria/03_grupos_matriciales.md) | 3 | 1, 3 | — |
| 4 | [Espacio tangente y álgebra de Lie](teoria/04_tangente_algebra.md) | 4 | 2 | — |
| 5 | [Exponencial y logaritmo](teoria/05_exp_log.md) | 5.1, 5.2 | 3, 4, 5 | 01 |
| 6 | [Los operadores ⊕ y ⊖](teoria/06_oplus_ominus.md) | 6 | 3, 7 | 01 |
| 7 | [La adjunta](teoria/07_adjunta.md) | 7 | 6, 7 | 01 |
| 8 | [Derivadas en el grupo: jacobianos](teoria/08_jacobianos.md) | 8 | 8, 11, 14 | 01 |
| 9 | [La fórmula de Baker–Campbell–Hausdorff](teoria/09_bch.md) | 9 | 12 | — |
| 10 | [Incertidumbre en el espacio tangente](teoria/10_incertidumbre.md) | 10 | 9, 10 | 02 |
| 11 | [Cinemática e integración en el grupo](teoria/11_cinematica.md) | 11 | 5 | 01 |
| 12 | [Puente: el álgebra de Lie de campos vectoriales](teoria/12_puente_campos.md) | 12 | 13 | (10) |
| 13 | [Formulario](teoria/13_formulario.md) | 13 | — | — |
| 14 | [Lecturas](teoria/14_lecturas.md) | 14 | — | — |

El notebook 10 (uniciclo) pertenece a la Fase 4, pero desarrolla el §12.

## Figuras

Los diagramas están en [`figuras/`](figuras/) como SVG y se generan con `lielib`, de modo que las
curvas, las nubes de Monte Carlo y las regiones de confianza son cálculos reales, no dibujos a mano:

```bash
pixi run python fase1_grupos_de_lie/figuras/generar_figuras.py
```

El script es determinista (semillas fijas). Si se cambia una fórmula de `lielib`, basta con
volver a ejecutarlo.

---

[Mapa del curso](../README.md#mapa-del-curso) · [Fase 2 — Cinemática y screw theory →](../fase2_cinematica_screw/teoria.md)
