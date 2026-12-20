# 7. Seguimiento del uniciclo con error en SE(2)

[← 6. El uniciclo en SE(2): corchetes y límites de la linealización](06_uniciclo_se2.md) · [Índice](../teoria.md) · [8. Cierre del curso: las dos álgebras de Lie →](08_cierre.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

## 7.1 Referencia factible

Una referencia para el uniciclo es una trayectoria $X_d(t)\in SE(2)$ que el propio uniciclo podría
recorrer: $\dot X_d = X_d\,u_d^\wedge$ con $u_d = (v_d, 0, \omega_d)$, **sin componente lateral**.
A partir de una curva plana $p_d(t)$ con $\dot p_d\ne 0$:

$$
\theta_d = \mathrm{atan2}(\dot y_d, \dot x_d),\qquad
v_d = \|\dot p_d\|,\qquad
\omega_d = \dot\theta_d = \frac{\dot x_d\ddot y_d - \dot y_d\ddot x_d}{v_d^2} .
$$

Es un caso sencillo de planitud diferencial: la salida plana $(x, y)$ y sus derivadas determinan la
pose y las entradas.

## 7.2 El error en el grupo

El error de seguimiento se define en el marco del robot:

$$
E = X^{-1}X_d = \begin{bmatrix}R(\theta_e) & (x_e, y_e)\\ 0 & 1\end{bmatrix},
$$

es decir, $(x_e, y_e)$ es la posición de la referencia vista desde el robot y
$\theta_e = \theta_d - \theta$. Es el error de Kanayama, Kimura, Miyazaki y Noguchi (1990),
que en coordenadas escribían como una rotación de $(x_d - x, y_d - y)$. Derivando, con
$\tfrac{d}{dt}X^{-1} = -u^\wedge X^{-1}$,

$$
\boxed{\ \dot E = -u^\wedge E + E\,u_d^\wedge\ }
$$

La velocidad del robot actúa por la **izquierda** y la de la referencia por la **derecha**. En
coordenadas (ejercicio 14):

$$
\dot x_e = \omega\,y_e - v + v_d\cos\theta_e,\qquad
\dot y_e = -\omega\,x_e + v_d\sin\theta_e,\qquad
\dot\theta_e = \omega_d - \omega .
$$

La dinámica depende solo del error y de las entradas, no de la pose absoluta: es la
**invariancia por la izquierda** del sistema. Un giro o traslación de toda la escena no cambia
el problema.

## 7.3 La ley de Kanayama

$$
v = v_d\cos\theta_e + k_x\,x_e,\qquad
\omega = \omega_d + v_d\big(k_y\,y_e + k_\theta\sin\theta_e\big),\qquad k_x, k_y, k_\theta > 0 .
$$

El primer término de cada entrada es la prealimentación: si $E = I$, entonces $u = u_d$ y el
error se queda en la identidad. Los segundos son la corrección.

**Lyapunov** (Kanayama et al., 1990). Con

$$
V = \tfrac12\big(x_e^2 + y_e^2\big) + \frac{1 - \cos\theta_e}{k_y},
$$

sustituyendo la ley en la dinámica del error, los términos cruzados se cancelan y queda (ejercicio 14)

$$
\dot V = -k_x\,x_e^2 - \frac{v_d\,k_\theta}{k_y}\,\sin^2\theta_e \;\le\; 0 \quad\text{si } v_d\ge 0 .
$$

La parte angular $(1 - \cos\theta_e)/k_y$ es la función de error $\Psi$ del [§1](01_funciones_error.md)
para $SO(2)$, escalada: el mismo ingrediente que en el control de actitud.

**Convergencia.** $V$ no crece, así que el error está acotado, y si $V(0) < 2/k_y$ el rumbo nunca
llega a $|\theta_e| = \pi$. Si $v_d$ y $\omega_d$ están acotados con derivadas acotadas y
$v_d(t)\ge v_{\min} > 0$, el lema de Barbalat da $x_e\to 0$ y $\sin\theta_e\to 0$. Aplicándolo otra
vez a $\dot\theta_e = -v_d(k_yy_e + k_\theta\sin\theta_e)$ se obtiene $y_e\to 0$. El error lateral
no aparece en $\dot V$, y converge **gracias a** que la referencia se mueve. Si $v_d\to 0$, la ley
pierde su capacidad de corregir $y_e$, y es la condición de Brockett ([§6.3](06_uniciclo_se2.md#63-la-condición-de-brockett))
la que aparece de nuevo.

## 7.4 Lectura en el álgebra: la linealización a lo largo de la referencia

Con $E = \mathrm{Exp}(\xi)$ pequeño y $u = u_d + w$, $w = (\delta v, 0, \delta\omega)$,

$$
\dot\xi^\wedge \approx -w^\wedge - u_d^\wedge\xi^\wedge + \xi^\wedge u_d^\wedge
\quad\Longrightarrow\quad
\dot\xi = -\mathrm{ad}_{u_d}\,\xi - w .
$$

Para $u_d = (v_d, 0, \omega_d)$ y el orden $(\rho_x, \rho_y, \theta)$:

$$
A = -\mathrm{ad}_{u_d} = \begin{bmatrix} 0 & \omega_d & 0\\ -\omega_d & 0 & v_d\\ 0 & 0 & 0\end{bmatrix},
\qquad
B = -\begin{bmatrix}1 & 0\\ 0 & 0\\ 0 & 1\end{bmatrix} .
$$

La matriz de controlabilidad $[B\ \ AB\ \ A^2B]$ tiene rango 3 **si y solo si $(v_d, \omega_d)\neq 0$**
(ejercicio 15). La columna que aporta la dirección lateral es
$AB\,e_2 = \mathrm{ad}_{u_d}e_3 = v_d\,[e_1, e_3] = -v_d\,e_2$: **el corchete de Lie aparece dentro
de la matriz de controlabilidad del linealizado**. En un equilibrio ($u_d = 0$) ese término se anula
y se recupera el fallo del [§6.2](06_uniciclo_se2.md#62-linealizar-en-un-equilibrio-no-funciona).

Para errores pequeños, la ley de Kanayama es la realimentación lineal
$\delta v = k_x x_e$, $\delta\omega = v_d(k_y y_e + k_\theta\theta_e)$. En una recta ($\omega_d = 0$),
el bloque $(y_e, \theta_e)$ en lazo cerrado tiene polinomio característico
$s^2 + v_dk_\theta\,s + v_d^2k_y$: polos proporcionales a $v_d$. **Cuanto más despacio va la
referencia, más lenta es la corrección lateral**, y a velocidad cero desaparece.

## 7.5 El mismo error que en la Fase 3

En la Fase 3 (ejercicio 15), dos copias del uniciclo con la **misma** entrada tenían un error
invariante por la izquierda $\xi^L$ que cumplía exactamente $\dot\xi^L = -\mathrm{ad}_u\,\xi^L$. Aquí
el robot y la referencia tienen entradas **distintas**, y la diferencia es el control:

| | estimación (Fase 3) | control (Fase 4) |
|---|---|---|
| error | $\hat X^{-1}X$ | $X^{-1}X_d$ |
| dinámica linealizada | $\dot\xi = -\mathrm{ad}_u\,\xi$ (exacta, log-lineal) | $\dot\xi = -\mathrm{ad}_{u_d}\,\xi - w$ |
| propiedad que se pide | observabilidad de $(-\mathrm{ad}_u, H)$ | controlabilidad de $(-\mathrm{ad}_{u_d}, B)$ |
| qué la da | medidas que «ven» la dirección lateral | el corchete $[e_1, e_3]$ con $u_d\ne 0$ |

Es la dualidad clásica entre observador y controlador, con la misma matriz $-\mathrm{ad}$ que viene
de la estructura del grupo.

![Figura 7](../figuras/07_kanayama.svg)

*Figura 7. Seguimiento de una lemniscata con la ley de Kanayama ($k_x = 1$, $k_y = 4$,
$k_\theta = 2$) desde tres poses iniciales. (a) Trayectorias en el plano; la referencia, en gris discontinuo.
(b) Componentes del error en el marco del robot para la primera condición inicial. (c) La función
de Lyapunov $V$ decrece hasta el nivel del error de discretización, $V\approx 10^{-6}$: la
simulación aplica cada entrada durante $\Delta t = 10$ ms (retención de orden cero) mientras la
referencia sigue moviéndose.*

## Material relacionado

- **Código:** [`lielib/uniciclo.py`](../../lielib/uniciclo.py) (`error`, `kanayama`, `lyapunov`,
  `dinamica_error`, `lineal_error`, `simular`).
- **Tests:** `test_dinamica_del_error`, `test_lyapunov_kanayama`,
  `test_referencia_factible_y_convergencia`, `test_linealizacion_del_error`.
- **Notebook 10:** [§4 y §5](../../notebooks/10_uniciclo_controlabilidad.ipynb).
- **Ejercicios 14 y 15**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 6. El uniciclo en SE(2): corchetes y límites de la linealización](06_uniciclo_se2.md) · [Índice](../teoria.md) · [8. Cierre del curso: las dos álgebras de Lie →](08_cierre.md)
