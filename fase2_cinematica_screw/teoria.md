# Fase 2 — Cinemática y screw theory

[← Fase 1 — Grupos de Lie «para ingenieros»](../fase1_grupos_de_lie/teoria.md) · [Mapa del curso](../README.md#mapa-del-curso) · [Fase 3 — Localización →](../fase3_localizacion/teoria.md)

Esta fase reinterpreta la cinemática de manipuladores serie con la maquinaria de la
[Fase 1](../fase1_grupos_de_lie/teoria.md): los twists son vectores tangentes de $SE(3)$, el
producto de exponenciales es una composición de $\mathrm{Exp}$, y los jacobianos espacial y del
cuerpo son los jacobianos izquierdo y derecho de la cinemática directa. El único objeto nuevo es el
wrench, que vive en el dual del álgebra.

La teoría está dividida en un archivo por tema dentro de [`teoria/`](teoria/). Cada archivo empieza
con un recordatorio de las convenciones, incluye sus diagramas y termina con el código, los tests y
la sección del notebook 03 relacionados. Los 13 ejercicios (★/★★/★★★) están en
[ejercicios.md](ejercicios.md) y las soluciones, verificadas con SymPy y NumPy, en
[soluciones.md](soluciones.md).

## Convenciones

> - Todas las de la Fase 1: notación de Solà et al. (2018), perturbación por la derecha,
>   $X\oplus\tau = X\,\mathrm{Exp}(\tau)$.
> - **Orden del vector tangente de $SE(3)$: $\tau = (\rho, \theta)$, traslación primero.** En esta
>   fase, los twists y los ejes de tornillo se escriben
>   $\mathcal V = (v, \omega)$ y $\mathcal S = (v, \omega)$.
> - **Wrenches en el orden dual: $\mathcal F = (f, m)$**, de modo que la potencia es
>   $\mathcal V^\top\mathcal F = v\cdot f + \omega\cdot m$.
> - **Lynch & Park usan $(\omega, v)$ y $(m, f)$.** Se convierte con
>   $P = \begin{bmatrix}0 & I_3\\ I_3 & 0\end{bmatrix}$: $\mathcal V_{\mathrm{LP}} = P\mathcal V$,
>   $J_{\mathrm{LP}} = PJ$, $[\mathrm{Ad}_X]_{\mathrm{LP}} = P\,\mathrm{Ad}_X P$. Murray, Li & Sastry
>   usan el mismo orden que el curso.
> - Marcos: $\{s\}$ espacial (fijo), $\{b\}$ del cuerpo (herramienta), $T = T_{sb}$. «Espacial» y
>   «del cuerpo» son «global» y «local» de la Fase 1.
> - Código: [`lielib/poe.py`](../lielib/poe.py); notebook
>   [03](../notebooks/03_cinematica_poe.ipynb); tests `tests/test_poe.py`.

## Contenido

| § | Tema | Figura | Ejercicios | Notebook 03 |
|---|------|--------|------------|-------------|
| 0 | [De los grupos de Lie a la cinemática](teoria/00_de_grupos_a_cinematica.md) | 0 | 13 | — |
| 1 | [Twists: la velocidad de un sólido rígido](teoria/01_twists.md) | 1 | 1 | sección 2 |
| 2 | [Tornillos: ejes helicoidales y teorema de Chasles](teoria/02_tornillos.md) | 2 | 2, 4, 5 | sección 2 |
| 3 | [Wrenches: fuerzas y momentos](teoria/03_wrenches.md) | 3 | 6, 10 | sección 6 |
| 4 | [Producto de exponenciales](teoria/04_poe.md) | 4 | 3, 7 | sección 3 |
| 5 | [Comparación con Denavit–Hartenberg](teoria/05_dh.md) | 5 | 8 | sección 3 |
| 6 | [Jacobianos espacial y del cuerpo](teoria/06_jacobianos.md) | 6 | 7, 9, 11, 13 | sección 4 |
| 7 | [Estática, singularidades y manipulabilidad](teoria/07_estatica_singularidades.md) | 7 | 9, 10 | secciones 5 y 6 |
| 8 | [Cinemática inversa: Newton en el grupo](teoria/08_ik_newton.md) | 8 | 12 | sección 7 |
| 9 | [Formulario](teoria/09_formulario.md) | 9 | — | — |
| 10 | [Lecturas](teoria/10_lecturas.md) | 10 | — | — |

## Figuras

Los diagramas están en [`figuras/`](figuras/) como SVG y se generan con `lielib`:

```bash
pixi run python fase2_cinematica_screw/figuras/generar_figuras.py
```

El script es determinista (semillas fijas).

---

[← Fase 1 — Grupos de Lie «para ingenieros»](../fase1_grupos_de_lie/teoria.md) · [Mapa del curso](../README.md#mapa-del-curso) · [Fase 3 — Localización →](../fase3_localizacion/teoria.md)
