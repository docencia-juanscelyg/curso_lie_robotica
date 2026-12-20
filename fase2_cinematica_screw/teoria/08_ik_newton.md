# 8. Cinemática inversa: Newton en el grupo

[← 7. Estática, singularidades y manipulabilidad](07_estatica_singularidades.md) · [Índice](../teoria.md) · [9. Formulario →](09_formulario.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

## 8.1 El problema y el residuo

Dada una pose deseada $T_d$, buscamos $\theta$ con $T(\theta) = T_d$. Algunas geometrías admiten
solución cerrada (por ejemplo, las muñecas esféricas, con los subproblemas de Paden–Kahan; Murray,
Li & Sastry, 1994, §3.3), pero el método general es numérico.

Lo primero es medir el error. Restar matrices $4\times 4$ o ángulos de Euler no respeta la geometría.
El error natural es el de la Fase 1, un vector tangente en el marco de la herramienta:

$$
r(\theta) = T_d\ominus T(\theta) = \mathrm{Log}\!\left(T(\theta)^{-1}T_d\right)\in\mathbb{R}^6 .
$$

Es el twist del cuerpo que, aplicado durante una unidad de tiempo, lleva la herramienta de
$T(\theta)$ a $T_d$ por un movimiento helicoidal ([§2.4](02_tornillos.md#24-teorema-de-chasles)).

## 8.2 Newton–Raphson

Linealizamos $r(\theta+\delta)\approx r(\theta) + \frac{\partial r}{\partial\theta}\delta$ y
pedimos que se anule. Con la tabla de bloques elementales de la
[Fase 1, §8.3](../../fase1_grupos_de_lie/teoria/08_jacobianos.md#83-jacobianos-de-los-bloques-elementales),
$\partial(Y\ominus X)/\partial X = -J_l^{-1}(r)$, y por la regla de la cadena,
$\partial X/\partial\theta = J_b$:

$$
\frac{\partial r}{\partial\theta} = -J_l^{-1}(r)\,J_b(\theta)
\qquad\Longrightarrow\qquad
\delta = \left(J_l^{-1}(r)\,J_b\right)^{+} r, \qquad \theta\leftarrow\theta + \delta .
$$

El algoritmo de Lynch & Park (2017, §6.2) usa directamente $\delta = J_b^{+}r$, como si
$J_l^{-1}(r)$ fuera la identidad. **No es una aproximación cuando $J_b$ tiene rango 6.** Como
$\mathrm{ad}_r r = 0$, la serie de $J_l$ da $J_l(r)\,r = r$. Si $J_b$ tiene rango completo de filas
($n\ge6$, fuera de singularidades), la pseudoinversa cumple
$(J_l^{-1}J_b)^{+} = J_b^{+}J_l$, y entonces

$$
\left(J_l^{-1}(r)\,J_b\right)^{+} r = J_b^{+}\,J_l(r)\,r = J_b^{+}r .
$$

Los dos pasos son idénticos y el método de Lynch & Park es Newton exacto, con su convergencia
cuadrática local. El notebook 03 lo comprueba: las dos curvas de convergencia se superponen y los
cocientes $e_{k+1}/e_k^2$ permanecen acotados (`test_ik_newton_convergencia_cuadratica`). Las
variantes solo difieren cuando $J_b$ pierde el rango completo de filas ($n<6$, o justo en una
singularidad). Entonces la pseudoinversa resuelve un problema de mínimos cuadrados, y la métrica que
introduce $J_l^{-1}(r)$ sí cambia la solución ([ejercicio 12](../ejercicios.md)).

Detalles prácticos:

- $(\cdot)^{+}$ es la pseudoinversa. Con un robot redundante ($n>6$), da el paso de norma mínima;
  con $n<6$, el de mínimos cuadrados.
- La convergencia es local. Las distintas soluciones (codo arriba o abajo, muñeca girada) se
  alcanzan desde semillas distintas.
- Cerca de una singularidad, $J^{+}$ produce pasos enormes. Los **mínimos cuadrados amortiguados**
  (damped least squares, Levenberg–Marquardt),
  $\delta = J^\top(JJ^\top + \lambda^2 I)^{-1}r$, sacrifican velocidad de convergencia a cambio de
  pasos acotados.

## 8.3 Puente con la Fase 3

El esquema «residuo en el tangente, jacobiano en el grupo, paso de Gauss–Newton, actualización con
$\oplus$» es exactamente el de la optimización en variedades de la Fase 3 (pose graphs, notebook 06).
Allí el residuo será la discrepancia entre poses estimadas y medidas, en lugar de entre la pose
actual y la deseada.

![Figura 8](../figuras/08_ik.svg)

*Figura 8. (a) Norma del residuo $\|r\|$ en cada iteración para el brazo 6R, desde la misma semilla:
Newton de Lynch & Park ($J_b^{+}$), Newton exacto ($(J_l^{-1}J_b)^{+}$) y mínimos cuadrados
amortiguados. Las dos primeras curvas coinciden, porque los pasos son idénticos con $n = 6$, y caen
en picado (convergencia cuadrática); la tercera es lineal.
(b) Iteraciones de Newton para el brazo plano 3R hacia una pose objetivo.*

## Material relacionado

- **Ejercicio 12**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** `lielib.poe.ik_newton` (opciones `exacto` y `amortiguamiento`).
- **Tests:** `test_ik_newton_converge`, `test_ik_newton_convergencia_cuadratica`,
  `test_mr_cinematica_inversa` (contra `modern_robotics.IKinBody`).
- **Notebook 03**, sección 7: [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 7. Estática, singularidades y manipulabilidad](07_estatica_singularidades.md) · [Índice](../teoria.md) · [9. Formulario →](09_formulario.md)
