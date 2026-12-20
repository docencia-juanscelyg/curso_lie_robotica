# Fase 4 — Control geométrico

[← Fase 3 — Localización](../fase3_localizacion/teoria.md) · [Mapa del curso](../README.md#mapa-del-curso)

Esta fase diseña controladores que respetan la geometría del grupo y cierra el círculo con el
álgebra de Lie de campos vectoriales. En la primera parte el estado es un sólido rígido en $SO(3)$
o $SE(3)$, y el resultado central es el controlador de seguimiento de un cuadrotor de Lee, Leok y
McClamroch (2010). En la segunda, los corchetes de campos explican por qué un robot con ruedas puede
llegar a cualquier configuración aunque no se pueda mover de lado, y qué límites tiene la
linealización. Las dos partes se encuentran en el **uniciclo en $SE(2)$**, cuyo error de
seguimiento $X^{-1}X_d$ se linealiza con la adjunta y cuya matriz de controlabilidad contiene el
corchete $[e_1, e_3]$.

La teoría está dividida en un archivo por tema dentro de [`teoria/`](teoria/). Cada archivo empieza
con un recordatorio de las convenciones, incluye sus diagramas y termina con el código, los tests,
los ejercicios y la sección del notebook relacionados. Los 15 ejercicios (★/★★/★★★) están en
[ejercicios.md](ejercicios.md) y las soluciones, verificadas con SymPy y NumPy, en
[soluciones.md](soluciones.md).

## Convenciones

> - Todas las de la Fase 1: notación de Solà et al. (2018), $X\oplus\tau = X\,\mathrm{Exp}(\tau)$,
>   $Y\ominus X = \mathrm{Log}(X^{-1}Y)$.
> - **Orden del vector tangente:** $SE(2)$: $(\rho_x, \rho_y, \theta)$; $SE(3)$: $(\rho, \theta)$.
> - **Eje $z$ del mundo hacia arriba**, como en la IMU de la Fase 3: empuje $+fRe_3$, gravedad
>   $-mge_3$. Lee, Leok y McClamroch (2010) usan $z$ hacia abajo; las diferencias de signo están en
>   el [§3.1](teoria/03_cuadrotor.md#31-modelo-z-hacia-arriba).
> - **Velocidades en el cuerpo:** $\dot R = R\Omega^\wedge$, $\dot X = Xu^\wedge$. Momentos e
>   inercias, también en el cuerpo.
> - **Errores.** En $SO(3)$: $\Psi = \tfrac12\mathrm{tr}(I - R_d^\top R)$,
>   $e_R = \tfrac12(R_d^\top R - R^\top R_d)^\vee$, $e_\Omega = \Omega - R^\top R_d\Omega_d$ (en el
>   cuerpo). Para el uniciclo: $E = X^{-1}X_d$, con coordenadas $(x_e, y_e, \theta_e)$ en el marco
>   del robot.
> - **Corchete de campos (Isidori):** $[f, g] = \frac{\partial g}{\partial q}f - \frac{\partial f}{\partial q}g$.
>   Con él, para campos invariantes por la izquierda, $[\tilde A, \tilde B] = \widetilde{[A, B]}$
>   (Fase 1, §12).
> - Código: `lielib/cuadrotor.py`, `noholonomos.py`, `uniciclo.py`; tests en
>   `tests/test_control.py` y `tests/test_soluciones_fase4.py`.

## Contenido

| § | Tema | Figura | Ejercicios | Notebook |
|---|------|--------|------------|----------|
| 0 | [Controlar en un grupo de Lie](teoria/00_control_en_grupos.md) | 0 | — | 09, 10 |
| 1 | [Funciones de error en SO(3) y SE(3)](teoria/01_funciones_error.md) | 1 | 1–4 | 09 |
| 2 | [Control geométrico de actitud](teoria/02_control_actitud.md) | 2 | 5, 6 | 09 |
| 3 | [Seguimiento de un cuadrotor en SE(3)](teoria/03_cuadrotor.md) | 3 | 7, 8 | 09 |
| 4 | [Distribuciones, Frobenius y Chow–Rashevskii](teoria/04_distribuciones.md) | 4 | 9 | 10 |
| 5 | [Controlabilidad de sistemas no holónomos](teoria/05_controlabilidad_noholonomos.md) | 5 | 10–12 | 10 |
| 6 | [El uniciclo en SE(2): corchetes y límites de la linealización](teoria/06_uniciclo_se2.md) | 6 | 13 | 10 |
| 7 | [Seguimiento del uniciclo con error en SE(2)](teoria/07_seguimiento_uniciclo.md) | 7 | 14, 15 | 10 |
| 8 | [Cierre del curso: las dos álgebras de Lie](teoria/08_cierre.md) | 8 | — | — |
| 9 | [Formulario](teoria/09_formulario.md) | 9 | — | — |
| 10 | [Lecturas](teoria/10_lecturas.md) | 10 | — | — |

## Figuras

Los diagramas están en [`figuras/`](figuras/) como SVG y se generan con `lielib`:

```bash
pixi run python fase4_control_geometrico/figuras/generar_figuras.py
```

El script es determinista. Las figuras de resultados usan las mismas simulaciones que los
notebooks, con horizontes más cortos.

---

[← Fase 3 — Localización](../fase3_localizacion/teoria.md) · [Mapa del curso](../README.md#mapa-del-curso)
