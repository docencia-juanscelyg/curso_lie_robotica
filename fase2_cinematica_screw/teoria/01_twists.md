# 1. Twists: la velocidad de un sólido rígido

[← 0. De los grupos de Lie a la cinemática](00_de_grupos_a_cinematica.md) · [Índice](../teoria.md) · [2. Tornillos: ejes helicoidales y teorema de Chasles →](02_tornillos.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

## 1.1 Twist del cuerpo y twist espacial

Sea $T(t) = \begin{bmatrix} R(t) & t(t)\\ 0 & 1\end{bmatrix}$ la pose de un sólido. Como en la
[Fase 1, §4.2](../../fase1_grupos_de_lie/teoria/04_tangente_algebra.md#42-el-espacio-tangente-en-un-punto-cualquiera),
la velocidad $\dot T$ se lleva al álgebra $\mathfrak{se}(3)$ multiplicando por $T^{-1}$ a un lado o al
otro. Las dos opciones dan los dos **twists** (velocidades generalizadas):

$$
\mathcal V_b^\wedge = T^{-1}\dot T = \begin{bmatrix} R^\top\dot R & R^\top\dot t\\ 0 & 0\end{bmatrix},
\qquad
\mathcal V_s^\wedge = \dot T\,T^{-1} = \begin{bmatrix} \dot R R^\top & \dot t - \dot R R^\top t\\ 0 & 0\end{bmatrix}.
$$

Leyendo los bloques:

- **Twist del cuerpo** (body twist) $\mathcal V_b = (v_b, \omega_b)$:
  $\omega_b^\wedge = R^\top\dot R$ es la velocidad angular en ejes del cuerpo (la que mide un
  giróscopo), y $v_b = R^\top\dot t$ es la velocidad del origen de $\{b\}$ expresada en ejes de
  $\{b\}$. Es la velocidad local ${}^{X}v$ de la Fase 1.
- **Twist espacial** (spatial twist) $\mathcal V_s = (v_s, \omega_s)$: $\omega_s^\wedge = \dot RR^\top$
  es la velocidad angular en ejes del mundo, y

  $$
  v_s = \dot t - \omega_s\times t = \dot t + \omega_s\times(0 - t).
  $$

  Es la velocidad del punto del sólido (imaginariamente extendido) que en ese instante pasa por el
  **origen del mundo**. No es la velocidad del origen de $\{b\}$, y este es el error de
  interpretación más frecuente.

![Figura 1](../figuras/01_twists.svg)

*Figura 1. Un sólido plano gira con $\omega = 0{,}6$ rad/s alrededor del punto $c$. (a) Campo de
velocidades de los puntos del sólido. $v_s$ es la velocidad del punto que coincide con el origen
de $\{s\}$, aunque ese punto esté fuera del cuerpo. (b) El mismo movimiento descrito con el twist
del cuerpo: $v_b$ es la velocidad del origen de $\{b\}$, en ejes de $\{b\}$.*

## 1.2 Relación entre los dos twists

De $\dot T T^{-1} = T\,(T^{-1}\dot T)\,T^{-1}$ y de la definición de la adjunta
([Fase 1, §7](../../fase1_grupos_de_lie/teoria/07_adjunta.md)):

$$
\boxed{\ \mathcal V_s = \mathrm{Ad}_T\,\mathcal V_b\ }, \qquad
\mathrm{Ad}_T = \begin{bmatrix} R & t^\wedge R\\ 0 & R\end{bmatrix}.
$$

Más en general, si conocemos el twist de un sólido expresado en un marco $\{b\}$ y queremos
expresarlo en otro marco $\{a\}$, ambos fijos durante el instante considerado,
$\mathcal V_a = \mathrm{Ad}_{T_{ab}}\mathcal V_b$. La fórmula explícita,
$v_a = R_{ab}v_b + t_{ab}\times(R_{ab}\omega_b)$, es la regla de transporte de velocidades del
sólido rígido: al cambiar el punto de referencia, la velocidad lineal gana un término $\omega\times r$.

## 1.3 El twist como campo de velocidades

Si $p$ es un punto del sólido expresado en $\{s\}$, $p(t) = T(t)\,{}^{b}p$ con ${}^{b}p$ constante,
y derivando:

$$
\dot p = \dot T\,T^{-1} p = \omega_s\times p + v_s .
$$

Un twist espacial define, por tanto, un **campo vectorial afín** en $\mathbb{R}^3$:
$X_{\mathcal V}(p) = \omega\times p + v$. Todos los puntos del sólido se mueven según ese campo.

**Puente con la Fase 1.** Con la convención de Isidori, el corchete de dos de estos campos es

$$
[X_a, X_b](p) = \omega_b^\wedge(\omega_a\times p + v_a) - \omega_a^\wedge(\omega_b\times p + v_b) = -X_{[a,b]}(p),
$$

donde $[a,b] = \mathrm{ad}_a b$ es el corchete de $\mathfrak{se}(3)$. El signo cambia, igual que para
los campos invariantes por la derecha del
[§12.2 de la Fase 1](../../fase1_grupos_de_lie/teoria/12_puente_campos.md#122-campos-invariantes-por-la-izquierda):
el grupo actúa sobre los puntos por la izquierda, $p\mapsto Tp$, y los campos de esa acción
heredan el signo de la invarianza por la derecha (`test_campo_de_velocidades_y_corchete`).

## 1.4 Ejemplo: rotación alrededor de un eje que no pasa por el origen

Un sólido gira con velocidad angular $\dot\theta$ alrededor de un eje de dirección unitaria
$\hat s$ que pasa por el punto $q$. Los puntos del eje no se mueven:
$0 = \omega_s\times q + v_s$. Por tanto

$$
\mathcal V_s = \begin{bmatrix} -\hat s\times q \\ \hat s\end{bmatrix}\dot\theta .
$$

El vector entre corchetes solo depende de la geometría del eje: es el **eje de tornillo** de una
articulación de rotación, el protagonista del [§2](02_tornillos.md) y del producto de exponenciales.

## Material relacionado

- **Ejercicio 1**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** `lielib.se3.Ad`; `tests/test_poe.py::test_twists_espacial_y_del_cuerpo`.
- **Notebook 03**, sección 2: [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 0. De los grupos de Lie a la cinemática](00_de_grupos_a_cinematica.md) · [Índice](../teoria.md) · [2. Tornillos: ejes helicoidales y teorema de Chasles →](02_tornillos.md)
