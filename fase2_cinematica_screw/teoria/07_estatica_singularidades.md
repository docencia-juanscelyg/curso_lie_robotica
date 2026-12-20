# 7. Estática, singularidades y manipulabilidad

[← 6. Jacobianos espacial y del cuerpo](06_jacobianos.md) · [Índice](../teoria.md) · [8. Cinemática inversa: Newton en el grupo →](08_ik_newton.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

## 7.1 Estática: $\tau = J^\top\mathcal F$

Supongamos que la herramienta ejerce sobre el entorno un wrench $\mathcal F$ y que el robot está en
equilibrio, sin aceleraciones ni gravedad. Por el principio de la potencia virtual, la potencia que
entregan los motores, $\tau^\top\dot\theta$, es la que la herramienta entrega al entorno,
$\mathcal F^\top\mathcal V = \mathcal F^\top J\dot\theta$. Como vale para todo $\dot\theta$:

$$
\boxed{\ \tau = J_b^\top\mathcal F_b = J_s^\top\mathcal F_s\ } .
$$

Las dos expresiones coinciden porque $\mathcal F_b = \mathrm{Ad}_T^\top\mathcal F_s$ y
$J_s = \mathrm{Ad}_TJ_b$ (`test_trabajo_virtual`). Cada componente,
$\tau_i = J_i^\top\mathcal F$, es el producto recíproco del eje de la articulación con el wrench
([§3.4](03_wrenches.md#34-tornillos-recíprocos)): el motor $i$ solo tiene que equilibrar la parte del
wrench que trabaja sobre su propio eje.

## 7.2 Singularidades

Una configuración es **singular** cuando $J$ pierde rango: hay direcciones del twist que la
herramienta no puede generar, por rápido que se muevan las articulaciones. La condición no depende
del marco ni de si se usa $J_s$ o $J_b$, porque $\mathrm{Ad}_T$ es invertible.

En el brazo 6R del curso aparecen las tres singularidades clásicas de un brazo antropomórfico,
todas comprobadas en los tests y en el notebook 03:

- **Muñeca**, $\theta_5\in\{0, \pm\pi\}$: los ejes 4 y 6 son colineales y sus columnas son
  proporcionales.
- **Codo**, $\theta_3 = \pm\pi/2 - \mathrm{atan2}(a_3, d_4)$: el brazo y el antebrazo están
  alineados y la muñeca está en el borde de su espacio de trabajo (workspace).
- **Hombro**: el centro de la muñeca está sobre el eje 1. Girar la base no mueve ese punto, y la
  columna 1 deja de aportar velocidad lineal en él.

En el brazo plano 3R, el caso de frontera es el brazo estirado, $\theta_2 = \theta_3 = 0$: la
herramienta no puede moverse en la dirección del propio brazo.

**Dualidad estática.** En una singularidad, $J^\top$ tiene núcleo no trivial. Los wrenches de ese
núcleo se equilibran con par cero, porque la estructura los soporta sola. Son justamente los que
actúan en las direcciones en que la herramienta no puede moverse. Es lo que hace un brazo humano
estirado al empujar una pared.

## 7.3 Elipsoides de manipulabilidad

La bola de velocidades articulares $\|\dot\theta\|\le 1$ se transforma, por $J$, en un elipsoide de
velocidades de la herramienta, cuyos semiejes son las raíces de los autovalores de $JJ^\top$ y cuyas
direcciones son sus autovectores. Medidas habituales:

$$
\mu_1 = \sqrt{\lambda_{\max}/\lambda_{\min}}\ \ \text{(condición; } \infty \text{ en una singularidad)},
\qquad
\mu_3 = \sqrt{\det(JJ^\top)}\ \ \text{(volumen)}.
$$

El **elipsoide de fuerzas**, imagen de $\|\tau\|\le 1$ por $J^{-\top}$, tiene los mismos ejes con
longitudes inversas: donde el robot se mueve rápido, ejerce poca fuerza, y al revés.

**Advertencia de unidades.** Un twist mezcla metros por segundo y radianes por segundo, y los
autovalores de $JJ^\top$ con $J$ completo dependen de la unidad de longitud elegida. Lo correcto es
analizar por separado el bloque lineal $J_v$ (con el punto de referencia en la herramienta) y el
angular $J_\omega$ (Lynch & Park, 2017, §5.4).

![Figura 7](../figuras/07_manipulabilidad.svg)

*Figura 7. Brazo plano 3R con $\theta_3 = 0$. (a) Elipses de velocidad lineal de la herramienta para
varias configuraciones: al estirar el brazo, la elipse degenera en un segmento perpendicular a él.
(b) Medida de volumen $\mu_3$ del bloque lineal en función de $\theta_2$: se anula con el brazo
estirado ($\theta_2 = 0$) y plegado ($\theta_2 = \pm\pi$).*

## Material relacionado

- **Ejercicios 9 y 10**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** `lielib.poe.joint_torques`, `manipulability`, `tool_point_velocity_jacobian`.
- **Tests:** `test_trabajo_virtual`, `test_singularidad_de_muneca`, `test_singularidad_de_codo`,
  `test_singularidad_brazo_estirado`.
- **Notebook 03**, secciones 5 y 6: [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 6. Jacobianos espacial y del cuerpo](06_jacobianos.md) · [Índice](../teoria.md) · [8. Cinemática inversa: Newton en el grupo →](08_ik_newton.md)
