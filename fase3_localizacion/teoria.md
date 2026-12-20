# Fase 3 — Localización

[← Fase 2 — Cinemática y screw theory](../fase2_cinematica_screw/teoria.md) · [Mapa del curso](../README.md#mapa-del-curso) · [Fase 4 — Control geométrico →](../fase4_control_geometrico/teoria.md)

Esta fase construye estimadores que viven en el grupo: filtros (ESKF, Invariant EKF), optimización
en variedades (Gauss–Newton, pose graphs), preintegración de la IMU en $SE_2(3)$ y observadores no
lineales en $SO(3)$. El hilo conductor es una pregunta: **¿dónde vive el error?** La respuesta
explica por qué el Invariant EKF es consistente donde el EKF no lo es, y por qué la preintegración
propaga la incertidumbre sin aproximación. Al final se conecta con la linealización exacta por
realimentación de la teoría de control no lineal.

La teoría está dividida en un archivo por tema dentro de [`teoria/`](teoria/). Cada archivo empieza
con un recordatorio de las convenciones, incluye sus diagramas y termina con el código, los tests,
los ejercicios y la sección del notebook relacionados. Los 15 ejercicios (★/★★/★★★) están en
[ejercicios.md](ejercicios.md) y las soluciones, verificadas con SymPy y NumPy, en
[soluciones.md](soluciones.md).

## Convenciones

> - Todas las de la Fase 1: notación de Solà et al. (2018), $X\oplus\tau = X\,\mathrm{Exp}(\tau)$,
>   $Y\ominus X = \mathrm{Log}(X^{-1}Y)$.
> - **Orden del vector tangente:** $SE(2)$: $(\rho_x, \rho_y, \theta)$; $SE(3)$: $(\rho, \theta)$;
>   **$SE_2(3)$: $\tau = (\rho, \nu, \theta)$** (posición, velocidad, rotación). `manif` ordena
>   $SE_2(3)$ como $(\rho, \theta, \nu)$: `lielib.se23.to_manif` convierte.
> - **Pose extendida:** $X = \begin{bmatrix}R & v & p\\0&1&0\\0&0&1\end{bmatrix}$ (columnas de
>   Barrau y Bonnabel). Sesgos de la IMU en el orden $b = (b_a, b_g)$.
> - **Errores.** El ESKF usa la perturbación por la derecha, $X = \hat X\,\mathrm{Exp}(\delta)$, cuyo
>   error $\hat X^{-1}X$ es *invariante por la izquierda*. El RIEKF usa la perturbación por la
>   izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$, con error $X\hat X^{-1}$ *invariante por la derecha*.
>   Relación exacta: $\xi = \mathrm{Ad}_{\hat X}\delta$.
> - Ruidos: $w\sim\mathcal N(0,Q)$ de proceso, $v\sim\mathcal N(0,R)$ de medida; covarianzas
>   **por muestra** (discretas).
> - Código: `lielib/ekf_se2.py`, `slam_se2.py`, `pose_graph.py`, `se23.py`, `imu.py`,
>   `observadores.py`; tests en `tests/test_estimacion.py`, `tests/test_soluciones_fase3.py` y los
>   genéricos de `tests/test_grupos.py`.
> - GTSAM es opcional: el entorno `pixi run -e fase3 …` lo incluye.

## Contenido

| § | Tema | Figura | Ejercicios | Notebook |
|---|------|--------|------------|----------|
| 0 | [Estimar en un grupo de Lie](teoria/00_estimar_en_grupos.md) | 0 | 1 | — |
| 1 | [El error-state EKF en la variedad](teoria/01_eskf.md) | 1 | 1, 4 | 04 |
| 2 | [EKF en SE(2) con landmarks](teoria/02_ekf_se2.md) | 2 | 2, 6 | 04 |
| 3 | [Sistemas afines en el grupo y errores invariantes](teoria/03_sistemas_afines.md) | 3 | 5, 7, 8 | 05 |
| 4 | [El Invariant EKF](teoria/04_iekf.md) | 4 | 6, 9, 10 | 05 |
| 5 | [Puente: error log-lineal frente a linealización exacta](teoria/05_puente_linealizacion_exacta.md) | 5 | 15 | 05 |
| 6 | [Consistencia y NEES](teoria/06_consistencia_nees.md) | 6 | 3 | 04, 05 |
| 7 | [Mínimos cuadrados en variedades](teoria/07_minimos_cuadrados.md) | 7 | 11 | 06 |
| 8 | [Pose graphs y factor graphs](teoria/08_pose_graphs.md) | 8 | 11 | 06 |
| 9 | [El grupo $SE_2(3)$ de poses extendidas](teoria/09_se23.md) | 9 | 5, 12 | 07 |
| 10 | [Preintegración de la IMU en la variedad](teoria/10_preintegracion.md) | 10 | 12, 13 | 07 |
| 11 | [Observadores no lineales en SO(3)](teoria/11_observadores_so3.md) | 11 | 14 | 08 |
| 12 | [Formulario](teoria/12_formulario.md) | 12 | — | — |
| 13 | [Lecturas](teoria/13_lecturas.md) | 13 | — | — |

## Figuras

Los diagramas están en [`figuras/`](figuras/) como SVG y se generan con `lielib`:

```bash
pixi run python fase3_localizacion/figuras/generar_figuras.py
```

El script es determinista (semillas fijas). Las figuras de resultados (Monte Carlo) usan
versiones reducidas de los experimentos de los notebooks.

---

[← Fase 2 — Cinemática y screw theory](../fase2_cinematica_screw/teoria.md) · [Mapa del curso](../README.md#mapa-del-curso) · [Fase 4 — Control geométrico →](../fase4_control_geometrico/teoria.md)
