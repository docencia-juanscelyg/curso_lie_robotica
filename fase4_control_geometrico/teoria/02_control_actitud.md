# 2. Control geométrico de actitud

[← 1. Funciones de error en SO(3) y SE(3)](01_funciones_error.md) · [Índice](../teoria.md) · [3. Seguimiento de un cuadrotor en SE(3) →](03_cuadrotor.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

## 2.1 El modelo

Un sólido rígido con tensor de inercia $J$ (en el cuerpo) y momento de control $M$ (en el cuerpo):

$$
\dot R = R\,\Omega^\wedge,\qquad J\dot\Omega + \Omega\times J\Omega = M .
$$

La primera ecuación es la cinemática invariante por la izquierda de la Fase 1; la segunda, la
ecuación de Euler. El estado vive en $SO(3)\times\mathbb R^3$ (técnicamente, el fibrado tangente
$TSO(3)$ trivializado por la izquierda).

## 2.2 Regulación: un PD en el grupo

Para llevar $R$ a una actitud fija $R_d$ ($\Omega_d = 0$), la ley más sencilla es un PD con el error
del [§1](01_funciones_error.md):

$$
M = -k_R\,e_R - k_\Omega\,\Omega,\qquad k_R, k_\Omega > 0 .
$$

**Lyapunov.** Sea $V = k_R\,\Psi(R, R_d) + \tfrac12\,\Omega^\top J\Omega$: energía potencial más
energía cinética. Con $\dot\Psi = e_R\cdot\Omega$ y $\Omega\cdot(\Omega\times J\Omega) = 0$,

$$
\dot V = k_R\,e_R\cdot\Omega + \Omega\cdot\big(-k_R e_R - k_\Omega\Omega - \Omega\times J\Omega\big)
= -k_\Omega\,\|\Omega\|^2 \le 0 .
$$

El término giroscópico no hace falta cancelarlo: no trabaja. Por el principio de invariancia de
LaSalle, las trayectorias tienden al mayor conjunto invariante con $\Omega\equiv 0$. Ahí
$\dot\Omega = 0$, luego $M = -k_Re_R = 0$, luego $e_R = 0$: o bien $R = R_d$, o bien $R$ es un giro
de $\pi$ respecto a $R_d$.

**Los equilibrios espurios son inestables.** En ellos $V = 2k_R$, el máximo de la energía
potencial. Cualquier perturbación que reduzca $V$ (y casi todas lo hacen) impide volver, porque
$V$ no puede crecer. Las condiciones iniciales que acaban en ellos forman un conjunto de medida nula:
el lazo cerrado es **casi globalmente asintóticamente estable** (ejercicio 5). Es exactamente lo que
permite la obstrucción del [§1.4](01_funciones_error.md#14-la-obstrucción-topológica).

## 2.3 Seguimiento

Para seguir una actitud que se mueve, $\dot R_d = R_d\Omega_d^\wedge$, Lee, Leok y McClamroch (2010)
proponen

$$
M = -k_R\,e_R - k_\Omega\,e_\Omega + \Omega\times J\Omega
- J\big(\Omega^\wedge R^\top R_d\,\Omega_d - R^\top R_d\,\dot\Omega_d\big).
$$

Los dos últimos términos son una prealimentación (feedforward) que cancela la parte conocida de la
dinámica del error. Derivando $e_\Omega = \Omega - R^\top R_d\Omega_d$,

$$
\dot e_\Omega = \dot\Omega + \Omega^\wedge R^\top R_d\Omega_d - R^\top R_d\dot\Omega_d,
$$

y sustituyendo $J\dot\Omega = M - \Omega\times J\Omega$ se obtiene el **lazo cerrado**

$$
J\,\dot e_\Omega = -k_R\,e_R - k_\Omega\,e_\Omega,\qquad
\dot e_R = C(R_d^\top R)\,e_\Omega,
$$

un «oscilador amortiguado» en el grupo (ejercicio 6). Si $R$ y $R_d$ están cerca,
$e_R\approx\mathrm{Log}(R_d^\top R)$, $C\approx I$, y el error se comporta como
$J\ddot e + k_\Omega\dot e + k_R e = 0$.

**Estabilidad.** Con $V_0 = \tfrac12\,e_\Omega\cdot Je_\Omega + k_R\Psi$ se obtiene
$\dot V_0 = -k_\Omega\|e_\Omega\|^2$, igual que en regulación. Si al principio

$$
\tfrac12\,\lambda_{\max}(J)\,\|e_\Omega(0)\|^2 < k_R\,\big(2 - \Psi(0)\big),
$$

entonces $V_0(0) < 2k_R$ y $V_0$ no crece, así que $\Psi(t) \le V_0(t)/k_R < 2$ para siempre: la
actitud nunca llega a la región «al revés». En ese conjunto $\Psi\le\psi_1<2$ y las cotas del
[§1.2](01_funciones_error.md#12-el-vector-de-error-e_r) hacen que $\Psi$ y $\|e_R\|^2$ sean
equivalentes. Para la convergencia **exponencial**, Lee et al. añaden un término cruzado pequeño,

$$
V = \tfrac12\,e_\Omega\cdot Je_\Omega + k_R\,\Psi + c\;e_R\cdot e_\Omega,
$$

y, con $\|C\|\le 1$, eligen $c > 0$ suficientemente pequeño para que $V$ sea definida positiva y
$\dot V$ definida negativa en $(e_R, e_\Omega)$. El resultado es estabilidad exponencial en la
región $\Psi < 2$ con la condición de arriba sobre $e_\Omega(0)$.

## 2.4 Comparación con coordenadas

| | ángulos de Euler | cuaternión | geométrico ($SO(3)$) |
|---|---|---|---|
| singularidades | $\theta = \pm\pi/2$ (gimbal lock) | ninguna | ninguna |
| doble recubrimiento | no, pero hay saltos de $2\pi$ | $q$ y $-q$ | no |
| comportamiento global | toma el camino largo en ángulos que dan la vuelta | unwinding o control discontinuo | casi global; satura en $90°$ |
| cálculo | barato | barato | barato (una traza y un $\vee$) |

El notebook 09 reproduce las patologías:

- el PD en Euler toma la vuelta larga en guiñada y, con el sobrepaso, el salto de $\pm180°$ lo hace
  girar indefinidamente;
- para cruzar $\theta = \pi/2$ (un giro de $40°$), el PD en Euler recorre más de mil grados;
- el PD en cuaterniones que parte de $-q$ desenrolla una vuelta completa;
- el geométrico, en cambio, converge desde $179°$ sin ninguno de estos problemas.

![Figura 2](../figuras/02_actitud.svg)

*Figura 2. Regulación de actitud con el PD geométrico ($J$ del cuadrotor de Lee et al., 2010;
$k_R = 1$, $k_\Omega = 0{,}4$). (a) Ángulo de error frente al tiempo para errores iniciales de
$30°$ a $179°$, con el eje de giro fijo. Desde $179°$ el error tarda en «despegar», porque
$e_R = \sin\alpha\,n$ es casi cero cerca del equilibrio espurio. (b) La función de Lyapunov
$V = k_R\Psi + \tfrac12\Omega^\top J\Omega$, que nunca crece.*

## Material relacionado

- **Código:** [`lielib/cuadrotor.py`](../../lielib/cuadrotor.py) (`control_actitud`,
  `simular_actitud`).
- **Tests:** `test_control_actitud_lazo_cerrado`, `test_regulacion_actitud_casi_global`.
- **Notebook 09:** [§2](../../notebooks/09_control_geometrico_so3_se3.ipynb).
- **Ejercicios 5 y 6**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 1. Funciones de error en SO(3) y SE(3)](01_funciones_error.md) · [Índice](../teoria.md) · [3. Seguimiento de un cuadrotor en SE(3) →](03_cuadrotor.md)
