# 3. Seguimiento de un cuadrotor en SE(3)

[← 2. Control geométrico de actitud](02_control_actitud.md) · [Índice](../teoria.md) · [4. Distribuciones, Frobenius y Chow–Rashevskii →](04_distribuciones.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

## 3.1 Modelo (z hacia arriba)

Un cuadrotor es un sólido rígido de masa $m$ e inercia $J$ con cuatro rotores paralelos al eje
$b_3 = Re_3$ del cuerpo. Las cuatro velocidades de los rotores se traducen (con una matriz
invertible que no tratamos aquí) en un **empuje total** $f\in\mathbb R$ y un **momento**
$M\in\mathbb R^3$. Con el eje $z$ del mundo **hacia arriba**, como en la IMU de la Fase 3:

$$
\dot x = v,\qquad
m\,\dot v = f\,Re_3 - m g\,e_3,\qquad
\dot R = R\,\Omega^\wedge,\qquad
J\dot\Omega + \Omega\times J\Omega = M .
$$

El sistema tiene 6 grados de libertad y 4 entradas: es **subactuado**. La fuerza solo puede
apuntar según $b_3$; para moverse en horizontal hay que inclinarse.

> **Diferencias de signo con Lee, Leok y McClamroch (2010).** El artículo usa $z$ hacia abajo
> (convenio aeronáutico NED): la gravedad es $+mge_3$ y el empuje $-fRe_3$. En este curso:
>
> | | Lee et al. (2010), $z$ abajo | curso, $z$ arriba |
> |---|---|---|
> | traslación | $m\dot v = mge_3 - fRe_3$ | $m\dot v = fRe_3 - mge_3$ |
> | fuerza deseada | $-k_xe_x - k_ve_v - mge_3 + m\ddot x_d$ | $F_d = -k_xe_x - k_ve_v + mge_3 + m\ddot x_d$ |
> | empuje | $f = -(\ldots)\cdot Re_3$ | $f = F_d\cdot Re_3$ |
> | eje deseado | $b_{3d} = -(\ldots)/\|\ldots\|$ | $b_{3d} = F_d/\|F_d\|$ |
>
> La parte de actitud ($e_R$, $e_\Omega$, $M$) es idéntica en los dos convenios.

## 3.2 Del error de posición a la actitud deseada

Con $e_x = x - x_d$ y $e_v = v - \dot x_d$, la fuerza que querríamos aplicar si pudiéramos
apuntarla en cualquier dirección es la de un PD con compensación de gravedad y prealimentación:

$$
F_d = -k_x\,e_x - k_v\,e_v + m g\,e_3 + m\,\ddot x_d .
$$

El controlador tiene dos tareas:

1. **Elegir la actitud** para que $b_3$ apunte según $F_d$: $b_{3d} = F_d/\|F_d\|$. Falta un grado
   de libertad, el giro alrededor de $b_{3d}$ (la guiñada). Se fija con una dirección deseada
   $b_{1d}$ (por ejemplo, $(\cos\psi_d, \sin\psi_d, 0)$) proyectada en el plano perpendicular:

   $$
   b_{2d} = \frac{b_{3d}\times b_{1d}}{\|b_{3d}\times b_{1d}\|},\qquad
   R_d = \big[\,b_{2d}\times b_{3d},\ b_{2d},\ b_{3d}\,\big]\in SO(3).
   $$

   Solo hace falta que $F_d\neq 0$ (no se pide caída libre) y que $b_{1d}$ no sea paralelo a $b_{3d}$.
2. **Aplicar el empuje** proyectando $F_d$ sobre el eje *actual*: $f = F_d\cdot Re_3$.

El momento $M$ es el controlador de seguimiento de actitud del [§2.3](02_control_actitud.md#23-seguimiento)
con $R_d$, $\Omega_d$ y $\dot\Omega_d$ calculados a partir de $F_d$ y $b_{1d}$.

## 3.3 Velocidad angular deseada

$R_d$ depende del estado a través de $F_d$, así que $\Omega_d = (R_d^\top\dot R_d)^\vee$ y
$\dot\Omega_d$ requieren las derivadas primera y segunda de $F_d$. Se pueden calcular sin
diferenciar numéricamente, usando el modelo:

$$
\dot F_d = -k_x e_v - k_v\dot e_v + m\dddot x_d,\qquad
\dot e_v = \tfrac{f}{m}Re_3 - ge_3 - \ddot x_d,
$$

$$
\ddot F_d = -k_x\dot e_v - k_v\ddot e_v + m\ddddot x_d,\qquad
\ddot e_v = \tfrac{1}{m}\big(\dot f\,Re_3 + f\,R\,\Omega^\wedge e_3\big) - \dddot x_d,
$$

con $\dot f = \dot F_d\cdot Re_3 + F_d\cdot R\Omega^\wedge e_3$. Todo depende del estado medido
$(x, v, R, \Omega)$ y de la referencia hasta su cuarta derivada, **no de $M$**, de modo que no hay
lazo algebraico. Para un vector normalizado $n = u/r$, $r = \|u\|$ (ejercicio 8):

$$
\dot n = \frac{\dot u - n\,\dot r}{r},\quad \dot r = n\cdot\dot u,\qquad
\ddot n = \frac{\ddot u - 2\dot n\,\dot r - n\,\ddot r}{r},\quad \ddot r = \dot n\cdot\dot u + n\cdot\ddot u .
$$

Aplicando esto a $b_{3d}$ y a $b_{2d}$ se obtienen $\dot R_d$ y $\ddot R_d$, y de ahí

$$
\Omega_d^\wedge = R_d^\top\dot R_d,\qquad
\dot\Omega_d^\wedge = R_d^\top\ddot R_d - \big(\Omega_d^\wedge\big)^2,
$$

porque $\ddot R_d = R_d(\Omega_d^\wedge)^2 + R_d\dot\Omega_d^\wedge$. El test
`test_Omega_d_analitica_frente_a_diferencias` compara el resultado con la derivada numérica de
$R_d$ a lo largo del lazo cerrado.

## 3.4 Lazo cerrado y estabilidad

Si la actitud fuera perfecta ($R = R_d$), $fRe_3 = (F_d\cdot b_{3d})\,b_{3d} = F_d$ y la traslación
quedaría

$$
m\,\dot e_v = -k_x e_x - k_v e_v ,
$$

un PD lineal y exponencialmente estable. Con $R\neq R_d$ aparece un término de acoplamiento

$$
m\,\dot e_v = -k_x e_x - k_v e_v + X,\qquad
X = (F_d\cdot Re_3)\,Re_3 - F_d ,
$$

que se acota por $\|X\|\le\|F_d\|\,\|e_R\|$ cuando $\Psi < 1$ (ejercicio 7): el error de actitud
actúa como una perturbación del lazo de traslación que desaparece cuando la actitud converge. Lee,
Leok y McClamroch (2010) combinan las funciones de Lyapunov de los dos lazos, con términos cruzados
$c_1 e_x\cdot e_v$ y $c_2 e_R\cdot e_\Omega$, y demuestran:

- **estabilidad exponencial** del error de seguimiento si el error de actitud inicial es menor de
  $90°$ ($\Psi(0) < 1$) y la velocidad angular inicial está acotada;
- **atractividad exponencial casi global** si el error de actitud inicial es menor de $180°$
  ($\Psi(0) < 2$): primero converge la actitud (que no depende de la traslación) y, cuando entra en
  la región $\Psi < 1$, la traslación converge exponencialmente.

En la práctica el controlador recupera al vehículo desde actitudes casi invertidas, algo que con
ángulos de Euler pequeños no se puede ni plantear.

![Figura 3](../figuras/03_cuadrotor.svg)

*Figura 3. Seguimiento de una lemniscata con guiñada variable, partiendo del reposo en el origen
($m = 4{,}34$ kg, $J$ de Lee et al., 2010). (a) Trayectoria deseada y real, con el eje $b_3$ dibujado
cada segundo. (b) $\|e_x\|$ y $\Psi$ en escala logarítmica: los dos convergen exponencialmente.
(c) Recuperación desde una actitud inicial girada $170°$ (casi invertida) en vuelo estacionario.*

## 3.5 Observaciones

- La elección de $R_d$ es la versión geométrica de la propiedad de **planitud diferencial** del
  cuadrotor: posición y guiñada determinan todo el estado y las entradas.
- El empuje $f = F_d\cdot Re_3$ puede salir negativo si $F_d$ apunta hacia abajo respecto a $b_3$;
  un cuadrotor real lo satura a $f\ge 0$. El análisis anterior no incluye saturaciones.
- Si la masa del modelo no es la real, el término $mge_3$ deja un error estacionario en altura. El
  notebook 09 lo muestra y propone una acción integral como ejercicio.

## Material relacionado

- **Código:** [`lielib/cuadrotor.py`](../../lielib/cuadrotor.py) (`controlador`, `actitud_deseada`,
  `normalizar`, `simular`, referencias `helice`, `lemniscata`, `punto_fijo`).
- **Tests:** `test_normalizar_derivadas`, `test_Omega_d_analitica_frente_a_diferencias`,
  `test_cuadrotor_sigue_helice`, `test_cuadrotor_z_arriba_hover`.
- **Notebook 09:** [§3 y §4](../../notebooks/09_control_geometrico_so3_se3.ipynb).
- **Ejercicios 7 y 8**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 2. Control geométrico de actitud](02_control_actitud.md) · [Índice](../teoria.md) · [4. Distribuciones, Frobenius y Chow–Rashevskii →](04_distribuciones.md)
