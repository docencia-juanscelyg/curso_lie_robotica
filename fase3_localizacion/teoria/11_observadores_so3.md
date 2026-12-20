# 11. Observadores no lineales en SO(3)

[← 10. Preintegración de la IMU en la variedad](10_preintegracion.md) · [Índice](../teoria.md) · [12. Formulario →](12_formulario.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

Los filtros de Kalman buscan la estimación óptima bajo hipótesis gaussianas, pero solo garantizan
convergencia local. Un **observador no lineal** renuncia a la optimalidad estadística a cambio de
garantías deterministas de convergencia (casi) global, demostradas con una función de Lyapunov. El
ejemplo canónico es el filtro complementario de actitud de Mahony, Hamel y Pflimlin (2008), que se
usa en casi todos los autopilotos pequeños.

## 11.1 Medidas

- Giróscopo: $\Omega_y = \Omega + b + \text{ruido}$, en el cuerpo, con un sesgo $b$ lento.
- Direcciones conocidas en el mundo $v_{0i}$ (gravedad con el acelerómetro, si el vehículo no acelera
  mucho; campo magnético con el magnetómetro), medidas en el cuerpo: $v_i = R^\top v_{0i}$.

El giróscopo es preciso a corto plazo pero deriva; las direcciones no derivan pero son ruidosas.
Un filtro **complementario** combina las dos fuentes: pasa-alto para el giróscopo, pasa-bajo para
las direcciones, con frecuencia de cruce $\approx k_P$.

## 11.2 El filtro pasivo

Con una actitud reconstruida $R_y$ (por ejemplo, con el método TRIAD a partir de dos direcciones),
el error es $\tilde R = \hat R^\top R_y$ y el filtro

$$
\dot{\hat R} = \hat R\,\big(\Omega_y - \hat b + k_P\,\omega\big)^\wedge,\qquad
\dot{\hat b} = -k_I\,\omega,\qquad
\omega = \mathrm{vex}\big(P_a(\tilde R)\big),
$$

donde $P_a(M) = \tfrac12(M - M^\top)$ y $\mathrm{vex} = (\cdot)^\vee$. El término $k_P\omega$ gira
$\hat R$ hacia $R_y$: para un error pequeño $\tilde R\approx I + \tilde\theta^\wedge$,
$\omega\approx\tilde\theta$. Es una corrección por la derecha, en el marco del cuerpo, del mismo
tipo que las del ESKF. Se llama **pasivo** porque la corrección se añade en el marco del cuerpo
sin rotar las medidas al mundo (la variante «directa» usa $\mathrm{Ad}_{\tilde R}$).

## 11.3 Análisis de Lyapunov

Sin ruido y con $R_y = R$, sea $\tilde b = b - \hat b$ y

$$
V = \tfrac12\,\mathrm{tr}(I - \tilde R) + \frac{1}{2k_I}\|\tilde b\|^2 .
$$

$\mathrm{tr}(I - \tilde R) = 2(1 - \cos\tilde\theta)$ mide el ángulo de error. Derivando
(ejercicio 14), los términos con $\Omega$ se cancelan, porque $\mathrm{tr}(\tilde R\Omega^\wedge - \Omega^\wedge\tilde R) = 0$.
Con la identidad $\mathrm{tr}(a^\wedge M) = -2\,a^\top\mathrm{vex}(P_a(M))$,

$$
\dot V = -(\tilde b + k_P\omega)^\top\omega + \tilde b^\top\omega = -k_P\,\|\omega\|^2\le0 .
$$

$V$ no crece. Por el principio de invariancia de LaSalle, las trayectorias tienden al conjunto donde
$\omega = 0$, es decir, $P_a(\tilde R) = 0$: $\tilde R = I$ o $\tilde R$ es un giro de $\pi$. Los
equilibrios de giro $\pi$ son inestables, y la convergencia de $\tilde R\to I$ es **casi global**:
desde cualquier condición inicial salvo un conjunto de medida nula. Con una excitación suficiente,
$\tilde b\to0$ (Mahony, Hamel y Pflimlin, 2008). No se puede hacer mejor con una realimentación
continua: $SO(3)$ no es contráctil y ningún campo continuo tiene un equilibrio globalmente
asintóticamente estable en él. El mismo obstáculo topológico reaparecerá en el control geométrico
de la Fase 4.

## 11.4 El filtro explícito

Reconstruir $R_y$ es incómodo (TRIAD prioriza una de las direcciones y falla si son casi
paralelas). La forma **explícita** usa las direcciones directamente:

$$
\omega = \sum_i k_i\, v_i\times\hat v_i,\qquad \hat v_i = \hat R^\top v_{0i},
$$

con las mismas ecuaciones para $\hat R$ y $\hat b$. Como $v\times\hat v = 2\,\mathrm{vex}\big(P_a(\hat R^\top v_0v_0^\top R)\big)$,

$$
\omega = 2\,\mathrm{vex}\big(P_a(\hat R^\top M R)\big),\qquad M = \sum_ik_i\,v_{0i}v_{0i}^\top .
$$

Con $M = \tfrac12I$ es exactamente el filtro pasivo. En general, $M$ pondera las direcciones, y el
análisis de Lyapunov es análogo al de §11.3 (Mahony, Hamel y Pflimlin, 2008). Hace falta que $M$
tenga al menos rango 2, es decir, al menos dos direcciones no colineales: con una sola dirección, el
giro alrededor de ella no es observable.

## 11.5 Comparación con un EKF

| | filtro complementario | EKF de actitud |
|---|---|---|
| ganancias | constantes, ajuste manual ($k_P$, $k_I$) | calculadas con $P$, $Q$, $R$ |
| convergencia | casi global, con Lyapunov | local |
| coste | unas pocas operaciones | matrices $6\times6$ |
| incertidumbre | no la estima | sí |

En la práctica el complementario es la referencia en vehículos pequeños, y el ESKF (con el error en
$SO(3)$ por la derecha) cuando se necesita covarianza, por ejemplo para fusionar con otros sensores.

![Figura 11](../figuras/11_observador.svg)

*Figura 11. Filtro complementario explícito desde un error inicial de unos 120°. (a) Ángulo de error
frente al tiempo, comparado con la integración del giróscopo sin corregir. (b) La función de
Lyapunov $V$, decreciente. (c) Estimación del sesgo del giróscopo.*

## Material relacionado

- **Código:** [`lielib/observadores.py`](../../lielib/observadores.py) (`triad`, `filtrar`,
  `lyapunov`).
- **Tests:** `test_triad`, `test_filtro_complementario_converge_y_lyapunov_decrece`.
- **Notebook 08:** [08_filtro_complementario_so3.ipynb](../../notebooks/08_filtro_complementario_so3.ipynb).
- **Ejercicio 14**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 10. Preintegración de la IMU en la variedad](10_preintegracion.md) · [Índice](../teoria.md) · [12. Formulario →](12_formulario.md)
