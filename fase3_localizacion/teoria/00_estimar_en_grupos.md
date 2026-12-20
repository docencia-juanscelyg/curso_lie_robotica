# 0. Estimar en un grupo de Lie

[← Fase 2 · 10. Lecturas](../../fase2_cinematica_screw/teoria/10_lecturas.md) · [Índice](../teoria.md) · [1. El error-state EKF en la variedad →](01_eskf.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

En la Fase 1 vimos que el estado de un robot vive en un grupo y que la incertidumbre se describe
mejor con una **gaussiana concentrada** (concentrated Gaussian) en el espacio tangente que con una
gaussiana en coordenadas ([Fase 1, §10](../../fase1_grupos_de_lie/teoria/10_incertidumbre.md)). Esta
fase usa esa idea para construir estimadores: filtros que procesan medidas una a una y
optimizadores que ajustan una trayectoria completa.

## 0.1 La pregunta de fondo: dónde vive el error

Todo estimador lineal o linealizado compara una estimación $\hat X$ con el estado real $X$ y
modela el **error** entre ambos como una variable gaussiana de media cero. En $\mathbb{R}^n$ el error
es $x - \hat x$ y no hay más que decir. En un grupo hay al menos tres elecciones naturales:

| error | definición | se lee como |
|---|---|---|
| a la derecha (local) | $\delta = \mathrm{Log}(\hat X^{-1}X)$, $X = \hat X\,\mathrm{Exp}(\delta)$ | perturbación en el marco del cuerpo |
| a la izquierda (global) | $\xi = \mathrm{Log}(X\hat X^{-1})$, $X = \mathrm{Exp}(\xi)\,\hat X$ | perturbación en el marco del mundo |
| en coordenadas | $e = \varphi(X) - \varphi(\hat X)$ con una carta $\varphi$ | p. ej. $(x, y, \theta)$ |

La relación entre las dos primeras es exacta y lineal: $\xi = \mathrm{Ad}_{\hat X}\delta$
(Fase 1, ejercicio 7). La tercera solo coincide con ellas a primer orden.

Las tres dan filtros distintos, y la diferencia no es estética. Esta fase muestra cuándo la
elección es indiferente y cuándo decide entre un filtro consistente y uno que se cree más preciso
de lo que es:

- el **error-state EKF** (ESKF) usa el error a la derecha ([§1](01_eskf.md));
- el **EKF clásico** usa coordenadas ([§2](02_ekf_se2.md));
- el **Invariant EKF** (IEKF) elige el lado según la estructura del sistema, de modo que la
  dinámica del error no dependa de la estimación ([§3](03_sistemas_afines.md),
  [§4](04_iekf.md)).

## 0.2 Dos familias de estimadores

| | filtrado | suavizado / optimización |
|---|---|---|
| qué estima | el estado actual | toda la trayectoria (o una ventana) |
| cómo | predicción + corrección, recursivo | mínimos cuadrados no lineales |
| en el grupo | ESKF, IEKF ([§1](01_eskf.md)–[§6](06_consistencia_nees.md)) | Gauss–Newton con $\oplus$ ([§7](07_minimos_cuadrados.md), [§8](08_pose_graphs.md)) |
| notebooks | 04, 05 | 06 |

La preintegración de la IMU ([§10](10_preintegracion.md)) sirve a la segunda familia: resume cientos
de medidas inerciales en un solo factor. Los observadores de [§11](11_observadores_so3.md) son una
tercera vía, determinista, con garantías de convergencia global en lugar de óptimas en media
cuadrática.

## 0.3 Hilo conductor

El mismo hecho algebraico aparece en todos los temas: si la dinámica respeta la estructura de grupo
(es **afín en el grupo**, group-affine), la evolución del error es lineal en el tangente **sin
aproximación**. Lo usan el IEKF ([§3](03_sistemas_afines.md)), la preintegración
([§10](10_preintegracion.md)) y, en otra forma, los observadores ([§11](11_observadores_so3.md)).
En [§5](05_puente_linealizacion_exacta.md) lo comparamos con la linealización exacta por
realimentación de la teoría de control no lineal.

![Figura 0](../figuras/00_mapa.svg)

*Figura 0. Mapa de la fase. Los filtros (izquierda) y los optimizadores (derecha) comparten la
gaussiana concentrada y los jacobianos de la Fase 1; los sistemas afines en el grupo explican por
qué el IEKF y la preintegración propagan el error sin aproximación.*

## Material relacionado

- **Fase 1:** [incertidumbre en el tangente](../../fase1_grupos_de_lie/teoria/10_incertidumbre.md),
  [adjunta](../../fase1_grupos_de_lie/teoria/07_adjunta.md).
- **Ejercicio 1**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← Fase 2 · 10. Lecturas](../../fase2_cinematica_screw/teoria/10_lecturas.md) · [Índice](../teoria.md) · [1. El error-state EKF en la variedad →](01_eskf.md)
