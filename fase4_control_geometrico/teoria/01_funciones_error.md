# 1. Funciones de error en SO(3) y SE(3)

[← 0. Controlar en un grupo de Lie](00_control_en_grupos.md) · [Índice](../teoria.md) · [2. Control geométrico de actitud →](02_control_actitud.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

## 1.1 Qué se le pide a una función de error

Sea $R$ la actitud del vehículo y $R_d$ la deseada. Un controlador por «energía» necesita una
**función de error de configuración** (configuration error function) $\Psi: SO(3)\times SO(3)\to\mathbb R$
que haga de energía potencial (Bullo y Lewis, 2005, cap. 11; Lee, Leok y McClamroch, 2010):

1. $\Psi(R, R_d)\ge 0$ y $\Psi = 0$ solo si $R = R_d$;
2. es **invariante por la izquierda**: $\Psi(QR, QR_d) = \Psi(R, R_d)$ para todo $Q\in SO(3)$, de
   modo que solo depende del error relativo $R_d^\top R$ y no del marco del mundo;
3. es diferenciable, y su gradiente en el grupo da un **vector de error** que se anula solo en
   puntos críticos aislados o «pequeños».

La elección estándar, y la de este curso, es

$$
\Psi(R, R_d) = \tfrac12\,\mathrm{tr}\big(I - R_d^\top R\big).
$$

Si $R_d^\top R = \mathrm{Exp}(\alpha\,n)$ con $\|n\| = 1$ y $\alpha\in[0,\pi]$, entonces
$\mathrm{tr}(R_d^\top R) = 1 + 2\cos\alpha$ y

$$
\Psi = 1 - \cos\alpha\ \in [0, 2].
$$

Es decir, $\Psi$ solo mide el **ángulo** de la rotación relativa. Vale 0 en $R = R_d$ y 2 cuando
$R$ está «al revés» respecto a $R_d$ (giro de $\pi$ alrededor de cualquier eje).

## 1.2 El vector de error $e_R$

Perturbemos $R$ por la derecha, $R\,\mathrm{Exp}(\sigma)\approx R(I + \sigma^\wedge)$. Entonces

$$
\Psi(R\,\mathrm{Exp}(\sigma), R_d) - \Psi(R, R_d) \approx -\tfrac12\,\mathrm{tr}\big(R_d^\top R\,\sigma^\wedge\big)
= e_R\cdot\sigma,
\qquad
e_R = \tfrac12\big(R_d^\top R - R^\top R_d\big)^\vee .
$$

La igualdad usa que $-\tfrac12\mathrm{tr}(M\sigma^\wedge) = \tfrac12\big((M - M^\top)^\vee\big)\cdot\sigma$
para cualquier matriz $M$ (ejercicio 1). Por tanto $e_R$ es el **gradiente de $\Psi$ con la
perturbación por la derecha**, expresado en el marco del cuerpo. En ángulo-eje,

$$
e_R = \sin\alpha\; n .
$$

Para errores pequeños $e_R\approx\alpha n = \mathrm{Log}(R_d^\top R) = R\ominus R_d$, es decir, el
error «de Lie» de la Fase 1. Para errores grandes $e_R$ satura: crece hasta $\alpha = \pi/2$ y luego
decrece, y se anula en $\alpha = \pi$. Ese cero espurio es inevitable (§1.4).

Hay una identidad exacta que lo dice todo:

$$
\|e_R\|^2 = \sin^2\alpha = (1-\cos\alpha)(1+\cos\alpha) = \Psi\,(2 - \Psi).
$$

De ella salen las cotas que usa Lee et al. (2010): si $\Psi\le\psi_1 < 2$,

$$
\tfrac12\|e_R\|^2 \;\le\; \Psi \;\le\; \frac{1}{2-\psi_1}\,\|e_R\|^2
$$

(ejercicio 3). La cota superior es la que permite usar $\Psi$ como parte de una función de Lyapunov
cuadrática en $e_R$: lejos de $\Psi = 2$, $\Psi$ y $\|e_R\|^2$ son equivalentes.

## 1.3 Error de velocidad y derivadas

Si $\dot R = R\,\Omega^\wedge$ y $\dot R_d = R_d\,\Omega_d^\wedge$ (velocidades en el cuerpo), las
velocidades no se pueden restar directamente porque viven en tangentes distintas. Se transporta
$\Omega_d$ al marco de $R$:

$$
e_\Omega = \Omega - R^\top R_d\,\Omega_d .
$$

Es la velocidad angular del error relativo: si $\tilde R = R_d^\top R$, entonces
$\dot{\tilde R} = \tilde R\, e_\Omega^\wedge$. Con ella (ejercicio 2),

$$
\dot\Psi = e_R\cdot e_\Omega,
\qquad
\dot e_R = C(R_d^\top R)\,e_\Omega,\quad
C(\tilde R) = \tfrac12\big(\mathrm{tr}(\tilde R^\top)\,I - \tilde R^\top\big),
\qquad \|C\|\le 1 .
$$

La primera igualdad es la regla de la cadena con el gradiente $e_R$; la segunda dice que $e_R$ se
comporta como una «posición» cuya velocidad es $e_\Omega$ salvo una matriz acotada. Son las dos
piezas del análisis de Lyapunov del [§2](02_control_actitud.md).

## 1.4 La obstrucción topológica

$\Psi$ tiene más puntos críticos que el mínimo: $e_R = \sin\alpha\,n = 0$ también en $\alpha = \pi$,
es decir, en todas las rotaciones de $\pi$ respecto a $R_d$. Con esta $\Psi$ forman una superficie
(una copia del plano proyectivo $\mathbb{RP}^2$); con la variante
$\Psi_G = \tfrac12\mathrm{tr}\big(G(I - R_d^\top R)\big)$ y $G$ diagonal con elementos distintos se
reducen a tres puntos aislados (ejercicio 4). En ningún caso desaparecen, y no es un
defecto de la elección de $\Psi$: es topología.

**Teorema (Bhat y Bernstein, 2000).** En $SO(3)\times\mathbb R^3$ (actitud y velocidad angular) no
existe ningún campo vectorial continuo con un equilibrio **globalmente** asintóticamente estable.

*Idea.* La cuenca de atracción de un equilibrio asintóticamente estable de un campo continuo es
contráctil (se puede deformar a un punto siguiendo el flujo). Si la estabilidad fuera global, la
cuenca sería todo el espacio de estados, y $SO(3)\times\mathbb R^3$ no es contráctil porque $SO(3)$
es compacta y sin borde. $\square$

La consecuencia práctica es que lo mejor que se puede conseguir con una realimentación continua es
**estabilidad casi global** (almost global): todas las condiciones iniciales convergen salvo un
conjunto de medida nula, formado por los puntos críticos espurios y sus variedades estables. El
ejercicio 4 hace el caso de $S^1$ (actitud plana), donde la obstrucción se ve con un argumento de
continuidad elemental.

**Dos formas de «saltarse» la obstrucción, y por qué no son gratis:**

- **Ángulos de Euler.** Un PD en $(\phi, \theta, \psi)$ se comporta como en $\mathbb R^3$, pero los
  ángulos no son coordenadas globales: la cinemática $\dot\eta = W(\eta)^{-1}\Omega$ es singular en
  $\theta = \pm\pi/2$ (gimbal lock), y un error de guiñada de $350°$ se corrige girando $350°$ en
  vez de $10°$.
- **Cuaterniones.** $q$ y $-q$ representan la misma rotación. Un controlador continuo en la esfera
  $S^3$ que estabiliza $q = +1$ hace inestable $q = -1$, así que desde una actitud casi correcta
  pero con $q\approx -1$ el vehículo da una vuelta completa innecesaria: es el **unwinding**
  (Bhat y Bernstein, 2000). Usar $\mathrm{sign}(q_w)$ lo evita, pero hace el control discontinuo y
  sensible al ruido cerca de $q_w = 0$.

El control geométrico trabaja directamente en $SO(3)$ con $\Psi$ y $e_R$: no tiene singularidades
de coordenadas ni dobles recubrimientos, y acepta el precio mínimo que impone la topología, un
conjunto de medida nula de condiciones iniciales malas. El notebook 09 compara las tres opciones.

## 1.5 Funciones de error en SE(3)

En $SE(3)$, con $X = (R, p)$ y $X_d = (R_d, p_d)$, se puede repetir la construcción con una función
de error del grupo completo, por ejemplo $\Psi(R,R_d) + \tfrac{k}{2}\|p - p_d\|^2$, cuyo gradiente
por la derecha es $(k\,R^\top(p - p_d),\ e_R)$ en el orden $(\rho, \theta)$ del curso (Bullo y Lewis,
2005, cap. 11). Lee et al. (2010) separan los dos errores y miden la posición en el mundo,

$$
e_x = x - x_d,\qquad e_v = v - \dot x_d,
$$

porque el cuadrotor está **subactuado**: solo empuja a lo largo de su eje $b_3 = Re_3$, así que la
posición se controla inclinando el vehículo. El error de traslación decide hacia dónde debe apuntar
$b_3$, y ese «hacia dónde» se convierte en una actitud deseada $R_d$ ([§3](03_cuadrotor.md)).

![Figura 1](../figuras/01_error_so3.svg)

*Figura 1. (a) $\Psi = 1 - \cos\alpha$ y $\|e_R\| = \sin\alpha$ frente al ángulo de error. El
vector de error satura en $90°$ y se anula de nuevo en $180°$, el punto crítico espurio. Las cotas
$\tfrac12\|e_R\|^2\le\Psi\le\|e_R\|^2/(2-\psi_1)$ se dibujan para $\psi_1 = 1{,}5$
(la superior solo vale mientras $\Psi\le\psi_1$, es decir, hasta $120°$). (b) Un campo
continuo en la circunferencia que lleva todos los ángulos a $0$ tiene que anularse en algún otro
punto: la versión en $S^1$ de la obstrucción.*

## Material relacionado

- **Código:** [`lielib/cuadrotor.py`](../../lielib/cuadrotor.py) (`psi`, `error_R`, `error_Omega`).
- **Tests:** `test_psi_y_eR_en_angulo_eje`, `test_eR_es_gradiente_de_psi`, `test_derivadas_de_errores`.
- **Notebook 09:** [§1 y §2](../../notebooks/09_control_geometrico_so3_se3.ipynb).
- **Ejercicios 1–4**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 0. Controlar en un grupo de Lie](00_control_en_grupos.md) · [Índice](../teoria.md) · [2. Control geométrico de actitud →](02_control_actitud.md)
