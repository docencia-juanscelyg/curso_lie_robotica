# 6. Jacobianos espacial y del cuerpo

[← 5. Comparación con Denavit–Hartenberg](05_dh.md) · [Índice](../teoria.md) · [7. Estática, singularidades y manipulabilidad →](07_estatica_singularidades.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

## 6.1 Jacobiano espacial

Derivamos el PoE respecto al tiempo. Llamamos $E_i = \mathrm{Exp}(\mathcal S_i\theta_i)$. Como
$s\mapsto\mathrm{Exp}(\mathcal S s)$ es un subgrupo uniparamétrico,
$\frac{d}{dt}E_i = \mathcal S_i^\wedge E_i\,\dot\theta_i$ (en el lenguaje de la Fase 1,
$J_r(\mathcal S\theta)\,\mathcal S = \mathcal S$ porque $\mathrm{ad}_{\mathcal S}\mathcal S = 0$). Por
la regla del producto, cada término de $\dot T\,T^{-1}$ es

$$
(E_1\cdots E_{i-1})\,\mathcal S_i^\wedge\,(E_1\cdots E_{i-1})^{-1}\,\dot\theta_i
= \left(\mathrm{Ad}_{E_1\cdots E_{i-1}}\mathcal S_i\right)^\wedge\dot\theta_i ,
$$

y sumando:

$$
\mathcal V_s = J_s(\theta)\,\dot\theta, \qquad
J_{s,i}(\theta) = \mathrm{Ad}_{\mathrm{Exp}(\mathcal S_1\theta_1)\cdots\mathrm{Exp}(\mathcal S_{i-1}\theta_{i-1})}\,\mathcal S_i .
$$

La columna $i$ del **jacobiano espacial** (space Jacobian) es el eje de la articulación $i$ en la
configuración actual, expresado en $\{s\}$: el eje de referencia desplazado por las articulaciones
anteriores. La primera columna es constante, $J_{s,1} = \mathcal S_1$.

## 6.2 Jacobiano del cuerpo

Con la forma del cuerpo y $\mathcal V_b = T^{-1}\dot T$, el mismo cálculo por el otro lado da

$$
\mathcal V_b = J_b(\theta)\,\dot\theta, \qquad
J_{b,i}(\theta) = \mathrm{Ad}_{\left(\mathrm{Exp}(\mathcal B_{i+1}\theta_{i+1})\cdots\mathrm{Exp}(\mathcal B_n\theta_n)\right)^{-1}}\,\mathcal B_i .
$$

Ahora la última columna es constante, $J_{b,n} = \mathcal B_n$, y la columna $i$ es el eje de la
articulación $i$ visto desde la herramienta.

## 6.3 Relación entre los dos

De $\mathcal V_s = \mathrm{Ad}_T\mathcal V_b$ ([§1.2](01_twists.md#12-relación-entre-los-dos-twists)),
para todo $\dot\theta$:

$$
\boxed{\ J_s(\theta) = \mathrm{Ad}_{T(\theta)}\,J_b(\theta)\ } .
$$

Son el mismo objeto en dos marcos. Su rango, sus singularidades y la manipulabilidad de los
bloques angulares coinciden; los bloques lineales dependen del punto de referencia.

![Figura 6](../figuras/06_jacobianos.svg)

*Figura 6. (a) Brazo plano 3R: cada columna del jacobiano, con $\dot\theta_i = 1$, aporta a la
herramienta la velocidad $\omega_i\times(p - q_i)$, perpendicular a la recta que une la articulación
con la herramienta. La velocidad total es la suma. (b) Error de predecir $J_s(\theta + h e_i)$ a
primer orden con la derivada $\mathrm{ad}_{J_{s,i}}J_{s,j}$ del §6.5: decrece como $h^2$, la
firma de una derivada correcta.*

## 6.4 Lectura con la Fase 1: jacobianos derecho e izquierdo

La cinemática directa es una función $f:\mathbb{R}^n\to SE(3)$, $f(\theta) = T(\theta)$. Su jacobiano
**derecho** en el sentido de la
[Fase 1, §8.1](../../fase1_grupos_de_lie/teoria/08_jacobianos.md#81-jacobiano-derecho-de-una-función)
es la matriz $J$ con $f(\theta + \delta)\approx f(\theta)\,\mathrm{Exp}(J\delta)$. Como
$f(\theta)^{-1}\dot f = \mathcal V_b^\wedge$, esa matriz es $J_b$. Con la perturbación por la
izquierda, $f(\theta+\delta)\approx\mathrm{Exp}(J\delta)f(\theta)$, sale $J_s$:

$$
J_b = \frac{{}^{\theta}Df}{D\theta}\ \text{(derecho)}, \qquad
J_s = \frac{{}^{\mathcal E}Df}{D\theta}\ \text{(izquierdo)}, \qquad
J_s = \mathrm{Ad}_{f(\theta)}\,J_b\,\mathrm{Ad}_\theta^{-1},\ \ \mathrm{Ad}_\theta = I .
$$

La última igualdad es la relación general entre jacobianos izquierdo y derecho de la Fase 1, con
dominio $\mathbb{R}^n$ (cuya adjunta es la identidad). Consecuencia práctica: los dos jacobianos se
verifican con la misma `numerical_jacobian` de la Fase 1, cambiando solo el operador $\ominus$ de
salida (`se3.minus` o `se3.lminus`).

Un tercer jacobiano frecuente en los textos clásicos es el **jacobiano geométrico**, que da la
velocidad del origen de la herramienta y la velocidad angular, ambas en ejes del mundo:
$(\dot p, \omega_s) = \mathrm{diag}(R, R)\,J_b\,\dot\theta$. Mezcla marcos y no es un twist, pero
coincide con lo que mide un sistema de captura externo. El jacobiano «analítico», que deriva ángulos
de Euler, hereda además las singularidades de la parametrización y conviene evitarlo.

## 6.5 La segunda derivada es un corchete de Lie

Derivando $J_{s,j} = \mathrm{Ad}_{E_1\cdots E_{j-1}}\mathcal S_j$ respecto a $\theta_i$ con $i<j$, solo
cambia el factor $E_i$, y $\frac{\partial}{\partial\theta_i}(E_1\cdots E_{j-1}) = J_{s,i}^\wedge\,(E_1\cdots E_{j-1})$.
Como $\frac{d}{d\varepsilon}\mathrm{Ad}_{\mathrm{Exp}(\varepsilon a)}\big|_0 = \mathrm{ad}_a$:

$$
\frac{\partial J_{s,j}}{\partial\theta_i} =
\begin{cases} \mathrm{ad}_{J_{s,i}}\,J_{s,j} = [J_{s,i}, J_{s,j}] & i<j,\\ 0 & i\ge j. \end{cases}
$$

La derivada del jacobiano es el corchete de Lie entre columnas. Por eso la aceleración de la
herramienta es

$$
\dot{\mathcal V}_s = J_s\,\ddot\theta + \sum_{i<j}[J_{s,i}, J_{s,j}]\,\dot\theta_i\dot\theta_j ,
$$

donde el segundo término es la parte «de Coriolis» de la cinemática de segundo orden, que aparece
en la dinámica recursiva de Newton–Euler (Lynch & Park, 2017, cap. 8). Es la tercera aparición del
corchete en el curso, tras la BCH y el conmutador de flujos de la Fase 1.

## 6.6 Verificación

`tests/test_poe.py` comprueba $J_b$ y $J_s$ con diferencias finitas en el grupo, la relación
$J_s = \mathrm{Ad}_T J_b$, $\mathcal V_s = J_s\dot\theta$ derivando una trayectoria, y la fórmula del
corchete con diferencias finitas del propio jacobiano. `tests/test_validacion_externa.py` compara
además con `modern_robotics` y con la diferenciación automática de `jaxlie`.

## Material relacionado

- **Ejercicios 7, 9, 11 y 13**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** `lielib.poe.jacobian_space`, `jacobian_body`, `jacobian_space_derivative`,
  `tool_point_velocity_jacobian`.
- **Notebook 03**, sección 4: [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 5. Comparación con Denavit–Hartenberg](05_dh.md) · [Índice](../teoria.md) · [7. Estática, singularidades y manipulabilidad →](07_estatica_singularidades.md)
