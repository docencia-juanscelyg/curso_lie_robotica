# Fase 3 — Soluciones

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)

> **Convenciones:** las de la Fase 1 (Solà et al., 2018): $X\oplus\delta = X\,\mathrm{Exp}(\delta)$.
> $SE(2)$: $\tau = (\rho_x,\rho_y,\theta)$, $\mathrm{Ad}_{(R,t)} = \begin{bmatrix}R & -Et\\0&1\end{bmatrix}$,
> $\mathrm{ad}_{(\rho,\theta)} = \begin{bmatrix}\theta E & -E\rho\\0&0\end{bmatrix}$, con $E = [1]_\times$.
> $SE_2(3)$: $\tau = (\rho,\nu,\theta)$, $X = (R, v, p)$. Errores $\eta^L = \hat X^{-1}X = \mathrm{Exp}(\delta)$
> (ESKF) y $\eta^R = X\hat X^{-1} = \mathrm{Exp}(\xi)$ (RIEKF). Corchete de campos (Isidori):
> $[f,g] = \frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$.

Cada solución termina con un apartado **Verificación** que indica qué test de
[`tests/test_soluciones_fase3.py`](../tests/test_soluciones_fase3.py) la comprueba, simbólicamente
(SymPy) o numéricamente (NumPy). Los módulos de `lielib` usados (`ekf_se2`, `slam_se2`,
`pose_graph`, `imu`, `observadores`) tienen además sus propias pruebas en
[`tests/test_estimacion.py`](../tests/test_estimacion.py).

Tres identidades de la Fase 1 se usan una y otra vez:

$$
X\,\mathrm{Exp}(\tau)\,X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\tau),\qquad
\mathrm{Exp}(\tau + \varepsilon)\approx\mathrm{Exp}(\tau)\,\mathrm{Exp}(J_r(\tau)\varepsilon)\approx\mathrm{Exp}(J_l(\tau)\varepsilon)\,\mathrm{Exp}(\tau),\qquad
J_l(\tau) = \mathrm{Ad}_{\mathrm{Exp}(\tau)}J_r(\tau).
$$

---

## <a id="ej1"></a>Ejercicio 1 — Gaussiana concentrada a la derecha y a la izquierda

[← Ver el enunciado](ejercicios.md#ej1)

**a)** Insertando $\hat X^{-1}\hat X$,

$$
\hat X\,\mathrm{Exp}(\delta) = \big(\hat X\,\mathrm{Exp}(\delta)\,\hat X^{-1}\big)\hat X = \mathrm{Exp}(\mathrm{Ad}_{\hat X}\delta)\,\hat X .
$$

No hay ningún desarrollo: la igualdad es exacta para cualquier $\delta$, y por tanto
$\xi = \mathrm{Ad}_{\hat X}\delta$ (siempre que $\mathrm{Log}$ esté definido en $\eta^R$).

**b)** $\xi$ es una función lineal de $\delta$, así que es gaussiana con media nula y covarianza
$P_{\text{global}} = \mathrm{Ad}_{\hat X}P\,\mathrm{Ad}_{\hat X}^\top$, sin aproximación. La misma creencia se
puede guardar en cualquiera de los dos marcos.

**c)** En $SE(2)$, $\mathrm{Ad}_{\hat X} = \begin{bmatrix}R & -Et\\ 0 & 1\end{bmatrix}$, con
$-Et = (t_y, -t_x)$. Para $\delta = (0,0,\varepsilon)$,

$$
\xi = \varepsilon\,(t_y,\ -t_x,\ 1).
$$

$X = \mathrm{Exp}(\xi)\hat X$ aplica la perturbación **en el marco del mundo**: un giro alrededor del
origen. Un error de rumbo local es un giro alrededor del robot. Para escribirlo como un giro
alrededor del origen hay que añadir la traslación que devuelve el robot a su sitio,
$-\varepsilon Et$, perpendicular a $t$ y de módulo $\varepsilon\|t\|$. Es un brazo de palanca, y crece
con la distancia al origen. Por eso, en el RIEKF, la covarianza de posición de un robot lejos del
origen tiene una componente grande ligada al rumbo.

**Verificación:** `test_ej1_derecha_izquierda_exacta` (en $SE(2)$ y $SE_2(3)$, con errores
grandes) y `test_ej1_covarianza_global_y_brazo` (brazo $(t_y,-t_x)$ y Monte Carlo de la covarianza).

---

## <a id="ej2"></a>Ejercicio 2 — Jacobianos de observación en $SE(2)$

[← Ver el enunciado](ejercicios.md#ej2)

**a)** *Desarrollo directo.* $h(\hat X\,\mathrm{Exp}(\delta)) = \mathrm{Exp}(-\delta)\,\hat X^{-1}\cdot\ell = \mathrm{Exp}(-\delta)\cdot\hat y$.
A primer orden, $\mathrm{Exp}(-\delta)\approx I - \delta^\wedge$, que actúa sobre un punto como
$p\mapsto(I - \theta E)p - \rho$. Por tanto

$$
h\approx\hat y - \rho - \theta E\hat y\quad\Longrightarrow\quad H_E = \begin{bmatrix}-I_2 & -E\hat y\end{bmatrix}.
$$

*Regla de la cadena.* $h = \mathrm{act}(\mathrm{inv}(X), \ell)$. De la Fase 1,
$J^{X^{-1}}_X = -\mathrm{Ad}_X$ y $J^{Y\cdot p}_Y = \begin{bmatrix}R_Y & R_YEp\end{bmatrix}$. Con
$Y = \hat X^{-1}$ ($R_Y = \hat R^\top$),

$$
H_E = \begin{bmatrix}\hat R^\top & \hat R^\top E\ell\end{bmatrix}\,
\Big(-\begin{bmatrix}\hat R & -E\hat t\\ 0 & 1\end{bmatrix}\Big)
= -\begin{bmatrix}I & \hat R^\top E(\ell - \hat t)\end{bmatrix} = \begin{bmatrix}-I & -E\hat y\end{bmatrix},
$$

porque $E$ conmuta con las rotaciones del plano.

**b)** $h(t,\theta) = R(\theta)^\top(\ell - t)$. Como $R(\theta) = e^{\theta E}$,
$\frac{d}{d\theta}R^\top = -ER^\top$, y

$$
H_C = \begin{bmatrix}-R^\top & -ER^\top(\ell - t)\end{bmatrix} = \begin{bmatrix}-R^\top & -E\hat y\end{bmatrix}.
$$

**c)** $H_C\,\mathrm{diag}(R,1) = \begin{bmatrix}-R^\top R & -E\hat y\end{bmatrix} = H_E$. La matriz
$\mathrm{diag}(R, 1)$ es el cambio de variables a primer orden entre los dos errores: la parte de
posición de $\delta$ está en el marco del robot y la de $e = x - \hat x$ en el del mundo
([§2.4](teoria/02_ekf_se2.md#24-en-qué-se-diferencian)). Los dos jacobianos describen la misma
derivada en coordenadas distintas.

**Verificación:** `test_ej2_jacobianos_observacion` (diferencias finitas, `eskf_H`, `clasico_H` y
la relación del apartado c).

---

## <a id="ej3"></a>Ejercicio 3 — El NEES y la distribución $\chi^2$

[← Ver el enunciado](ejercicios.md#ej3)

**a)** Sea $P = LL^\top$ (Cholesky) y $w = L^{-1}e$. Entonces $w\sim\mathcal N(0, I)$ y
$\epsilon = e^\top L^{-\top}L^{-1}e = \|w\|^2 = \sum_iw_i^2$, suma de $n$ cuadrados de normales
estándar independientes: $\chi^2_n$. Cada $w_i^2$ tiene media 1 y varianza
$\mathbb E[w^4] - 1 = 3 - 1 = 2$, así que $\mathbb E[\epsilon] = n$ y $\mathrm{Var}[\epsilon] = 2n$.

**b)** La suma de $M$ variables $\chi^2_n$ independientes es $\chi^2_{Mn}$. Con $n = 3$:

| $M$ | $\chi^2_{3M}(0.025)/M$ | $\chi^2_{3M}(0.975)/M$ |
|---|---|---|
| 50 | 2.36 | 3.72 |
| 100 | 2.54 | 3.50 |

La banda se estrecha como $1/\sqrt M$: con más ejecuciones se detectan inconsistencias más pequeñas.

**c)** Si el filtro declara $P/2$, $\mathbb E[e^\top(P/2)^{-1}e] = 2\,\mathrm{tr}(P^{-1}P) = 2n$. Si la
covarianza es correcta pero $e = b + e_0$ con $e_0\sim\mathcal N(0,P)$,
$\mathbb E[\epsilon] = n + b^\top P^{-1}b$. La media del NEES no distingue los dos fallos: los dos la
suben. Las distribuciones sí difieren. En el primer caso $\epsilon/2\sim\chi^2_n$, con varianza
$8n$. En el segundo es una $\chi^2$ no central, con varianza $2n + 4b^\top P^{-1}b$. En la práctica
basta mirar además la media del error entre ejecuciones, que es nula en el primer caso y vale $b$
en el segundo.

**Verificación:** `test_ej3_nees_chi2` y `test_ej3_banda_varias_M`.

---

## <a id="ej4"></a>Ejercicio 4 — El reset de la covarianza

[← Ver el enunciado](ejercicios.md#ej4)

**a)** Escribimos $\delta = \hat\delta + \varepsilon$, con $\varepsilon\sim\mathcal N(0, P^+)$. Por la
definición de $J_r$,

$$
\mathrm{Exp}(-\hat\delta)\,\mathrm{Exp}(\hat\delta + \varepsilon)\approx\mathrm{Exp}(-\hat\delta)\,\mathrm{Exp}(\hat\delta)\,\mathrm{Exp}(J_r(\hat\delta)\varepsilon) = \mathrm{Exp}(J_r(\hat\delta)\varepsilon),
$$

así que $\delta^+\approx J_r(\hat\delta)(\delta - \hat\delta)$: media nula y covarianza
$J_r(\hat\delta)P^+J_r(\hat\delta)^\top$.

**b)** Para el RIEKF, $X = \mathrm{Exp}(\xi)\hat X = \mathrm{Exp}(\xi)\mathrm{Exp}(-\hat\xi)\hat X^+$, y el
nuevo error es $\eta^+ = \mathrm{Exp}(\xi)\mathrm{Exp}(-\hat\xi)$. Con $\xi = \hat\xi + \varepsilon$ y
$\mathrm{Exp}(\hat\xi + \varepsilon)\approx\mathrm{Exp}(J_l(\hat\xi)\varepsilon)\mathrm{Exp}(\hat\xi)$, queda
$\eta^+\approx\mathrm{Exp}(J_l(\hat\xi)\varepsilon)$ y $P\leftarrow J_l(\hat\xi)P^+J_l(\hat\xi)^\top$.

**c)** Con $J_r = I - \tfrac12\mathrm{ad}_{\hat\delta} + O(\|\hat\delta\|^2)$,

$$
J_rP^+J_r^\top = P^+ - \tfrac12\big(\mathrm{ad}_{\hat\delta}P^+ + P^+\mathrm{ad}_{\hat\delta}^\top\big) + O(\|\hat\delta\|^2\|P^+\|).
$$

La corrección del estado $\hat\delta$ es del orden del error, $O(\|P\|^{1/2})$, así que el término
nuevo es $O(\|P\|^{3/2})$: un orden más que la propia $P$. Con errores pequeños apenas cambia nada,
y por eso muchas implementaciones lo omiten. Pero no es un término aleatorio: **gira** la
covarianza en una dirección fijada por $\mathrm{ad}_{\hat\delta}$, paso tras paso. Si la covarianza
tiene una estructura que debe conservarse, por ejemplo un subespacio sin información, ese giro
sistemático puede romperla (ejercicio 10).

**Verificación:** `test_ej4_reset_derecha_e_izquierda` (apartados a–c) y
`test_ej4_reset_monte_carlo` (la covarianza de Monte Carlo de $\delta^+$ está mucho más cerca de
$J_rPJ_r^\top$ que de $P$).

---

## <a id="ej5"></a>Ejercicio 5 — Sistemas afines en el grupo

[← Ver el enunciado](ejercicios.md#ej5)

**a)** Para $f(X) = Xu^\wedge$, $f(I) = u^\wedge$ y

$$
f(X)Y + Xf(Y) - Xf(I)Y = Xu^\wedge Y + XYu^\wedge - Xu^\wedge Y = XYu^\wedge = f(XY).
$$

Para $f(X) = u^\wedge X$: $u^\wedge XY + Xu^\wedge Y - Xu^\wedge Y = u^\wedge XY$. La condición es lineal
en $f$, así que la suma de dos campos afines es afín.

**b)** Escribimos el campo como una matriz $5\times5$ y lo separamos en tres sumandos:

$$
f(X) = \underbrace{X\begin{bmatrix}\omega^\wedge & a & 0\\0&0&0\\0&0&0\end{bmatrix}}_{\text{izquierda}}
+ \underbrace{\begin{bmatrix}0 & g & 0\\0&0&0\\0&0&0\end{bmatrix}X}_{\text{derecha}}
+ \underbrace{(XN - NX)}_{\dot p = v},
$$

con $N$ la matriz con un único 1 en la fila 4, columna 5. El producto $XN$ copia la columna de $v$
en la de $p$ (y deja un 1 en $(4,5)$); $NX$ copia la última fila de $X$ en la cuarta (y deja el
mismo 1). Su diferencia es $(0, 0, v)$. Los dos primeros sumandos son afines por a). El tercero
también, porque $XN$ y $-NX$ son de la misma forma (con $N$ fuera del álgebra, pero el cálculo de
a) no lo usa). El término $\dot p = v$ es el que no es invariante por ningún lado: en él se mezclan
dos columnas del estado.

**c)**

| campo | $g^L(\eta) = f(\eta) - f(I)\eta$ | $g^R(\eta) = f(\eta) - \eta f(I)$ |
|---|---|---|
| $Xu^\wedge$ | $\eta u^\wedge - u^\wedge\eta$ | $0$ |
| $u^\wedge X$ | $0$ | $u^\wedge\eta - \eta u^\wedge$ |
| $Xu^\wedge + w^\wedge X$ | $\eta u^\wedge - u^\wedge\eta$ | $w^\wedge\eta - \eta w^\wedge$ |

Para la IMU, $f(I) = (\omega^\wedge, a + g, 0)$ y $\eta f(I) = (R_\eta\omega^\wedge,\ R_\eta(a + g),\ 0)$.
Restando de $f(\eta) = (R_\eta\omega^\wedge,\ R_\eta a + g,\ v_\eta)$ queda
$g^R(\eta) = (0,\ (I - R_\eta)g,\ v_\eta)$: las medidas $\omega$ y $a$ desaparecen.

**d)** Con $f(X) = X(t_x, 0, 0)^\wedge$, $f(I) = 0$ y la condición se reduce a
$f(XY) = f(X)Y + Xf(Y)$, es decir

$$
XY\,(t_{XY,x}\,e_1)^\wedge = X\,(t_{X,x}\,e_1)^\wedge\,Y + XY\,(t_{Y,x}\,e_1)^\wedge .
$$

En general no se cumple. Por ejemplo, con $Y$ un giro puro, $t_{XY} = t_X$ y el lado derecho tiene
un término $X(t_{X,x}e_1)^\wedge Y\ne XY(t_{X,x}e_1)^\wedge$. Lo especial es que la «entrada» depende
del estado: la velocidad no es una medida del cuerpo ni del mundo, sino una función de dónde está
el vehículo. Por eso dos copias del sistema con la misma entrada nominal reciben velocidades
distintas.

**Verificación:** `test_ej5_sistemas_afines` (los cuatro campos y el contraejemplo) y
`test_ej5_error_imu` ($g^R$ de la IMU).

---

## <a id="ej6"></a>Ejercicio 6 — ESKF y RIEKF son equivalentes en localización

[← Ver el enunciado](ejercicios.md#ej6)

**a)** Del ESKF, $P_\delta' = FP_\delta F^\top + J_r(u)QJ_r(u)^\top$, con
$F = \mathrm{Ad}_{\mathrm{Exp}(u)}^{-1}$. Como $\hat X_{k+1} = \hat X\,\mathrm{Exp}(u)$,
$\mathrm{Ad}_{\hat X_{k+1}}F = \mathrm{Ad}_{\hat X}$, y

$$
\mathrm{Ad}_{\hat X_{k+1}}P_\delta'\mathrm{Ad}_{\hat X_{k+1}}^\top
= \mathrm{Ad}_{\hat X}P_\delta\mathrm{Ad}_{\hat X}^\top + \big(\mathrm{Ad}_{\hat X_{k+1}}J_r(u)\big)Q\big(\cdots\big)^\top
= P_\xi + \hat GQ\hat G^\top = P_\xi',
$$

que es la predicción del RIEKF ($F = I$, $\hat G = \mathrm{Ad}_{\hat X_{k+1}}J_r(u)$).

**b)** $z_R = \ell - \hat R y - \hat t = -\hat R\,\big(y - \hat R^\top(\ell - \hat t)\big) = -\hat R\,z_E$. Para los
jacobianos,

$$
H_R\,\mathrm{Ad}_{\hat X} = \begin{bmatrix}I & E\ell\end{bmatrix}\begin{bmatrix}\hat R & -E\hat t\\0&1\end{bmatrix}
= \begin{bmatrix}\hat R & E(\ell - \hat t)\end{bmatrix} = \begin{bmatrix}\hat R & \hat RE\hat y\end{bmatrix} = -\hat R\,H_E .
$$

El modelo linealizado del ESKF, $z_E\approx H_E\delta + v$, multiplicado por $-\hat R$, es
$z_R\approx H_R\xi - \hat Rv$: **el mismo problema lineal** tras el cambio de variables invertible
$\xi = \mathrm{Ad}_{\hat X}\delta$, $z_R = -\hat Rz_E$ (y $N = \hat RR\hat R^\top$). El filtro de Kalman es
equivariante ante esos cambios. Explícitamente, $S_R = \hat RS_E\hat R^\top$ y

$$
K_R = P_\xi H_R^\top S_R^{-1} = -\mathrm{Ad}_{\hat X}K_E\hat R^\top
\quad\Longrightarrow\quad
\hat\xi = K_Rz_R = \mathrm{Ad}_{\hat X}K_Ez_E = \mathrm{Ad}_{\hat X}\hat\delta,
$$

y $P_\xi^+ = \mathrm{Ad}_{\hat X}P_\delta^+\mathrm{Ad}_{\hat X}^\top$. La inyección da la misma estimación,
por el ejercicio 1: $\mathrm{Exp}(\hat\xi)\hat X = \mathrm{Exp}(\mathrm{Ad}_{\hat X}\hat\delta)\hat X = \hat X\,\mathrm{Exp}(\hat\delta)$.

**c)** Primero, $J_l(\mathrm{Ad}_X\tau)\,\mathrm{Ad}_X = \mathrm{Ad}_XJ_l(\tau)$. Se ve conjugando
$\mathrm{Exp}(\tau + \varepsilon)\approx\mathrm{Exp}(J_l(\tau)\varepsilon)\mathrm{Exp}(\tau)$ por $X$. Con
$J_l(\tau) = \mathrm{Ad}_{\mathrm{Exp}\tau}J_r(\tau)$,

$$
J_l(\mathrm{Ad}_{\hat X}\hat\delta)\,\mathrm{Ad}_{\hat X} = \mathrm{Ad}_{\hat X}\mathrm{Ad}_{\mathrm{Exp}\hat\delta}J_r(\hat\delta) = \mathrm{Ad}_{\hat X^+}J_r(\hat\delta).
$$

Entonces, tras los dos resets,

$$
J_l(\hat\xi)P_\xi^+J_l(\hat\xi)^\top = \mathrm{Ad}_{\hat X^+}\,J_r(\hat\delta)P_\delta^+J_r(\hat\delta)^\top\,\mathrm{Ad}_{\hat X^+}^\top,
$$

que es la relación del apartado a) en el nuevo nominal. Por inducción, los dos filtros dan la
misma estimación y covarianzas equivalentes en todos los pasos. Sin reset, el ESKF guarda
$P_\delta^+$ y el RIEKF $\mathrm{Ad}_{\hat X}P_\delta^+\mathrm{Ad}_{\hat X}^\top$. Para seguir siendo equivalentes
haría falta $\mathrm{Ad}_{\hat X^+}$ en lugar de $\mathrm{Ad}_{\hat X}$, y la diferencia,
$\mathrm{Ad}_{\mathrm{Exp}\hat\delta}$, es de segundo orden: los filtros dejan de coincidir, aunque por poco.

**Verificación:** `test_ej6_equivalencia_eskf_riekf` (predicción, innovaciones, identidad de los
jacobianos y un ciclo completo). En [`test_estimacion.py`](../tests/test_estimacion.py),
`test_eskf_y_riekf_equivalentes_en_localizacion` lo comprueba en una trayectoria entera.

---

## <a id="ej7"></a>Ejercicio 7 — Dinámica del error en tiempo discreto

[← Ver el enunciado](ejercicios.md#ej7)

**a)** Como $\Phi$ es un homomorfismo, $\Phi(X)\Phi(\hat X)^{-1} = \Phi(X\hat X^{-1})$, y

$$
\eta^R_{k+1} = \Gamma\Phi(X)\Upsilon\,\Upsilon^{-1}\Phi(\hat X)^{-1}\Gamma^{-1} = \Gamma\,\Phi(\eta^R_k)\,\Gamma^{-1},\qquad
\eta^L_{k+1} = \Upsilon^{-1}\Phi(\hat X)^{-1}\Gamma^{-1}\Gamma\Phi(X)\Upsilon = \Upsilon^{-1}\,\Phi(\eta^L_k)\,\Upsilon .
$$

**b)** $s\mapsto\Phi(\mathrm{Exp}(s\xi))$ es un subgrupo uniparamétrico, porque $\Phi$ conserva
productos. Por tanto es $\mathrm{Exp}(s\zeta)$, con $\zeta = \frac{d}{ds}\big|_0\Phi(\mathrm{Exp}(s\xi)) = F\xi$.
En $s = 1$, $\Phi(\mathrm{Exp}\,\xi) = \mathrm{Exp}(F\xi)$. Además
$\Gamma\,\mathrm{Exp}(\zeta)\,\Gamma^{-1} = \mathrm{Exp}(\mathrm{Ad}_\Gamma\zeta)$. Juntando las dos,

$$
\xi^R_{k+1} = \mathrm{Ad}_{\Gamma_k}F_k\,\xi^R_k,\qquad \xi^L_{k+1} = \mathrm{Ad}_{\Upsilon_k^{-1}}F_k\,\xi^L_k .
$$

Ningún paso aproxima. Las fórmulas valen para errores grandes, con la única condición de que
$\mathrm{Log}$ esté definido.

**c)** Odometría: $\Gamma = I$, $\Phi = \mathrm{id}$ ($F = I$), $\Upsilon = \mathrm{Exp}(u)$. Entonces
$\xi^R_{k+1} = \xi^R_k$ y $\xi^L_{k+1} = \mathrm{Ad}_{\mathrm{Exp}(u)}^{-1}\xi^L_k$, que es la $F$ del ESKF.
El ESKF ya propagaba **exactamente** el error invariante por la izquierda; la linealización de la
predicción de §1.2 no aproximaba nada.

**Verificación:** `test_ej7_dinamica_discreta_exacta` (20 pasos de IMU en $SE_2(3)$ con errores de
tamaño 1, por los dos lados) y `test_ej7_odometria`.

---

## <a id="ej8"></a>Ejercicio 8 — La propiedad log-lineal

[← Ver el enunciado](ejercicios.md#ej8)

**a)** Para $g = g^R$, usando la propiedad afín de $f$,

$$
g(\eta\eta') = f(\eta\eta') - \eta\eta'f(I)
= f(\eta)\eta' + \eta f(\eta') - \eta f(I)\eta' - \eta\eta' f(I)
= \big(f(\eta) - \eta f(I)\big)\eta' + \eta\big(f(\eta') - \eta' f(I)\big),
$$

que es $g(\eta)\eta' + \eta g(\eta')$. Para $g^L$ el cálculo es simétrico.

**b)** Sean $a(t) = \Psi_t(\eta)\Psi_t(\eta')$ y $b(t) = \Psi_t(\eta\eta')$. Por la regla del
producto y por a),

$$
\dot a = g(\Psi_t\eta)\,\Psi_t\eta' + \Psi_t\eta\;g(\Psi_t\eta') = g(a),
$$

y también $\dot b = g(b)$. Además $a(0) = b(0) = \eta\eta'$. Por unicidad de soluciones de EDO,
$a = b$: $\Psi_t$ conserva productos. Como $g(I) = 0$, también $\Psi_t(I) = I$, y $\Psi_t$ es
invertible (es un flujo). Es un automorfismo.

**c)** Por el argumento del ejercicio 7b, $\Psi(\mathrm{Exp}\,\xi) = \mathrm{Exp}(M\xi)$, con $M$ la
diferencial de $\Psi$ en $I$. Para el flujo, $\Psi_{t+h} = \Psi_h\circ\Psi_t$ da
$M_{t+h} = M_hM_t$. Linealizando $g(\mathrm{Exp}\,\xi) = (A\xi)^\wedge + O(\|\xi\|^2)$,
$M_h = I + hA + o(h)$, de modo que $\dot M_t = AM_t$ y $M_t = e^{tA}$. Por tanto
$\eta_t = \mathrm{Exp}(e^{tA}\xi_0)$, y $\xi_t = e^{tA}\xi_0$ resuelve exactamente $\dot\xi = A\xi$.
Es el Teorema 2.

**d)** Para el uniciclo, $g^L(\eta) = \eta u^\wedge - u^\wedge\eta$. Con $\eta\approx I + \xi^\wedge$,
$g^L\approx[\xi^\wedge, u^\wedge] = (\mathrm{ad}_\xi u)^\wedge = -(\mathrm{ad}_u\xi)^\wedge$, así que
$A = -\mathrm{ad}_u$ y $M_t = e^{-t\,\mathrm{ad}_u} = \mathrm{Ad}_{\mathrm{Exp}(-tu)}$. Directamente: con
$u$ constante, $\hat X(t) = \hat X_0\mathrm{Exp}(tu)$ y $X(t) = X_0\mathrm{Exp}(tu)$, luego
$\eta^L(t) = \mathrm{Exp}(-tu)\,\eta_0\,\mathrm{Exp}(tu) = \mathrm{Exp}\big(\mathrm{Ad}_{\mathrm{Exp}(-tu)}\xi_0\big)$.

**e)** En el sistema del ejercicio 5d falla el paso a): sin la propiedad afín, $g$ no es una
derivación. Ni siquiera existe una $g$ autónoma, porque la velocidad depende de la coordenada $x$
de cada copia. El flujo del error no es un automorfismo y no conmuta con $\mathrm{Exp}$. En el test,
la linealización $M$ en $\xi = 0$, aplicada a un error de tamaño $0.5$, se desvía más de $0.05$ del
error propagado de verdad.

**Verificación:** `test_ej8_derivacion_y_automorfismo` (derivación, automorfismo integrando el
flujo con RK4 y $\Psi_t(\mathrm{Exp}\,\xi) = \mathrm{Exp}(e^{tA}\xi)$ con la $A^R$ de la IMU) y
`test_ej8_uniciclo_y_contraejemplo`.

---

## <a id="ej9"></a>Ejercicio 9 — RIEKF-SLAM: observación, observabilidad e inicialización

[← Ver el enunciado](ejercicios.md#ej9)

**a)** Con la misma $\tilde U$ para $X$ y $\hat X$,
$\eta^R_{k+1} = X\tilde U\tilde U^{-1}\hat X^{-1} = \eta^R_k$: $F = I$, como en el ejercicio 7 con
$\Gamma = I$, $\Phi = \mathrm{id}$.

**b)** Con $X = \eta\hat X$: $R = R_\eta\hat R$, $t = R_\eta\hat t + t_\eta$ y
$\ell_i = R_\eta\hat\ell_i + \ell_{\eta,i}$. Entonces $\ell_i - t = R_\eta(\hat\ell_i - \hat t) + \ell_{\eta,i} - t_\eta$ y

$$
\hat X\cdot y = \hat R\hat R^\top R_\eta^\top(\ell_i - t) + \hat t + \hat Rv
= \hat\ell_i + R_\eta^\top(\ell_{\eta,i} - t_\eta) + \hat Rv ,
$$

es decir, $z = R_\eta^\top(\ell_{\eta,i} - t_\eta) + \hat Rv$, sin aproximación. Con
$\mathrm{Exp}(\xi) = (\mathrm{Exp}\,\theta, V(\theta)\rho, V(\theta)\rho_1, \dots)$,
$z = R_\eta^\top V(\theta)(\rho_i - \rho) + \hat Rv$. A primer orden, $z\approx\rho_i - \rho + \hat Rv$:
$H_i = \begin{bmatrix}-I & 0 & \cdots & I & \cdots & 0\end{bmatrix}$, con la columna de $\theta$ nula.
Ni la estimación ni el rumbo aparecen.

**c)** $H_iu_A = -a + a = 0$ y $H_iu_B = 0$, porque la columna de $\theta$ es nula. Como $H_i$ es
constante, se cumple para toda estimación. $\mathrm{Exp}(u_A) = (I, a, a, \dots, a)$ traslada el robot
y todos los landmarks lo mismo. $\mathrm{Exp}(u_B) = (\mathrm{Exp}\,1, 0, \dots, 0)$ (porque
$V(\theta)\cdot0 = 0$) gira todo alrededor del origen del mundo. Son los movimientos rígidos del
conjunto que ninguna medida relativa puede ver.

**d)** El landmark real es $\ell = X\cdot(y - v) = R_\eta(\hat\ell - \hat Rv) + t_\eta$, con
$\hat\ell = \hat X\cdot y$. Escribiendo $\ell = R_\eta\hat\ell + \ell_\eta$, queda
$\ell_\eta = t_\eta - R_\eta\hat Rv$. En coordenadas, $V(\theta)\rho_\ell = V(\theta)\rho - R_\eta\hat Rv$
y, a primer orden, $\rho_\ell\approx\rho - \hat Rv$. La fila nueva de la covarianza se construye con
$G_x = \begin{bmatrix}I & 0 & \cdots & 0\end{bmatrix}$ y $G_v = -\hat R$. El error de rumbo no aparece,
porque el error del landmark se mide igual que el del robot, en el marco del mundo y con el mismo
giro.

**e)** Girar todo un ángulo $\alpha$ alrededor del origen lleva $t\mapsto R_\alpha t\approx t + \alpha Et$,
$\ell_i\mapsto\ell_i + \alpha E\ell_i$ y $\theta\mapsto\theta + \alpha$. La dirección es
$(Et, E\ell_1, \dots, E\ell_K, 1)$ y depende de la estimación. El EKF clásico evalúa $F$ y $H$ en
estimaciones distintas (antes y después de cada corrección). Cada jacobiano anula su propia
dirección, pero ninguna dirección es anulada por todos, así que el filtro recibe información
espuria sobre el rumbo global (Barrau y Bonnabel, 2015, §3.2).

**Verificación:** `test_ej9_riekf_slam_h_constante_y_no_observables` (la fórmula exacta de $z$, $H_i$
por diferencias finitas y $H_iu = 0$) y `test_ej9_inicializacion_landmark`.

---

## <a id="ej10"></a>Ejercicio 10 — Por qué el reset rompe la consistencia en SLAM

[← Ver el enunciado](ejercicios.md#ej10)

**a)** En la corrección, la forma de información del filtro de Kalman es
$P_+^{-1} = P^{-1} + H^\top N^{-1}H$. Para $u\in U$, $Hu = 0$, así que
$u^\top P_+^{-1}u = u^\top P^{-1}u$. En la predicción, $F = I$ y $P' = P + GQG^\top\succeq P$, luego
$P'^{-1}\preceq P^{-1}$ y $u^\top P'^{-1}u\le u^\top P^{-1}u$. Queda la inicialización de landmarks,
con $P_{\text{aum}} = \begin{bmatrix}P & PG_x^\top\\ G_xP & G_xPG_x^\top + W\end{bmatrix}$ y
$W = \hat RR\hat R^\top$. Por la fórmula de la inversa por bloques,

$$
P_{\text{aum}}^{-1} = \begin{bmatrix}P^{-1} + G_x^\top W^{-1}G_x & -G_x^\top W^{-1}\\ -W^{-1}G_x & W^{-1}\end{bmatrix},
$$

y para $\tilde u = (u, G_xu)$, que es la extensión natural de $u_A$ y de $u_B$,
$\tilde u^\top P_{\text{aum}}^{-1}\tilde u = u^\top P^{-1}u$. Por inducción,
$u^\top P_k^{-1}u\le u^\top P_0^{-1}u$: el filtro nunca gana información sobre la posición ni el
rumbo globales.

**b)** En $SE_{1+K}(2)$ la parte de rotación conmuta ($SO(2)$ es abeliano) y cada traslación se
comporta como en $SE(2)$:

$$
\mathrm{ad}_{\hat\xi}u = \big(\hat\theta E\rho_{u,0} - \theta_uE\hat\rho_0,\ \dots,\ \hat\theta E\rho_{u,K} - \theta_uE\hat\rho_K,\ 0\big),
$$

con $\hat\rho_0 = \hat\rho$. Para $u_A$ ($\rho_{u,j} = a$, $\theta_u = 0$),
$\mathrm{ad}_{\hat\xi}u_A = (\hat\theta Ea, \dots, \hat\theta Ea, 0)\in U$: un desplazamiento global
girado. Para $u_B$ ($\rho_{u,j} = 0$, $\theta_u = 1$),
$\mathrm{ad}_{\hat\xi}u_B = (-E\hat\rho, -E\hat\rho_1, \dots, -E\hat\rho_K, 0)$, que está en $U$ solo si
todas las $\hat\rho_j$ son iguales. Eso significaría que la corrección $\hat\xi = Kz$ movió el robot y
todos los landmarks lo mismo. En general no es así.

**c)** El reset hace $P\leftarrow JPJ^\top$, luego $P^{-1}\leftarrow J^{-\top}P^{-1}J^{-1}$ y

$$
u^\top P^{-1}u\ \longrightarrow\ (J^{-1}u)^\top P^{-1}(J^{-1}u),\qquad J^{-1}u\approx u - \tfrac12\mathrm{ad}_{\hat\xi}u .
$$

Para $u_B$, $J^{-1}u_B$ tiene una componente observable. Las direcciones observables acumulan mucha
información, y una parte pasa a la forma cuadrática de $u_B$. Cada reset la hace crecer un poco.
Tras cientos de correcciones el filtro cree conocer un rumbo global que nadie mide, y su desviación
estimada de rumbo cae por debajo del error real (figura 4). En el test (200 pasos, 8 landmarks), con reset la
información sobre el rumbo global acaba siendo unas 80 veces la inicial; sin reset, nunca crece.

**Verificación:** `test_ej10_corchete_sale_del_subespacio` (apartado b) y
`test_ej10_informacion_en_direccion_no_observable` (apartados a y c en una simulación).

---

## <a id="ej11"></a>Ejercicio 11 — Pose graph: jacobianos y libertad de gauge

[← Ver el enunciado](ejercicios.md#ej11)

**a)** Respecto a $X_j$: $Z^{-1}X_i^{-1}X_j\mathrm{Exp}(\delta) = \mathrm{Exp}(r)\mathrm{Exp}(\delta)$ y
$\mathrm{Log}(\mathrm{Exp}(r)\mathrm{Exp}(\delta))\approx r + J_r^{-1}(r)\delta$. Respecto a $X_i$:

$$
Z^{-1}\mathrm{Exp}(-\delta)X_i^{-1}X_j = \big(Z^{-1}\mathrm{Exp}(-\delta)Z\big)Z^{-1}X_i^{-1}X_j
= \mathrm{Exp}(-\mathrm{Ad}_Z^{-1}\delta)\,\mathrm{Exp}(r),
$$

y $\mathrm{Log}(\mathrm{Exp}(\varepsilon)\mathrm{Exp}(r))\approx r + J_l^{-1}(r)\varepsilon$, de donde
$\frac{\partial r}{\partial X_i} = -J_l^{-1}(r)\mathrm{Ad}_Z^{-1}$.

**b)** De $J_l = \mathrm{Ad}_{\mathrm{Exp}r}J_r$ sale $J_l^{-1} = J_r^{-1}\mathrm{Ad}_{\mathrm{Exp}(-r)}$, y
$\mathrm{Exp}(-r)Z^{-1} = X_j^{-1}X_iZZ^{-1} = X_j^{-1}X_i$, así que
$-J_l^{-1}(r)\mathrm{Ad}_{Z^{-1}} = -J_r^{-1}(r)\mathrm{Ad}_{X_j^{-1}X_i}$.

**c)** Multiplicar todas las variables por la izquierda por $\mathrm{Exp}(sw)$ no cambia ningún
$X_i^{-1}X_j$, ni por tanto ningún residuo. En el tangente local de cada variable,
$\mathrm{Exp}(sw)X_k = X_k\,\mathrm{Exp}(s\,\mathrm{Ad}_{X_k}^{-1}w)$. Derivando en $s = 0$, $Jv = 0$ con
$v = (\mathrm{Ad}_{X_k}^{-1}w)_k$, y también $Hv = J^\top\Omega Jv = 0$. El núcleo tiene la dimensión
del grupo (3 en $SE(2)$, 6 en $SE(3)$) si el grafo es conexo. Fijar una pose elimina esa libertad.

**d)** Con la pose 0 fija y solo factores de odometría, basta elegir
$X_{k+1} = X_kZ_{k,k+1}$ para anular todos los residuos: el coste es 0 y el óptimo es la propia
odometría. Sin cierres de lazo no hay nada que corregir. Con ellos, los residuos no pueden
anularse a la vez, y el óptimo reparte el error entre todos los factores según sus pesos.

**Verificación:** `test_ej11_jacobianos_dos_formas_y_gauge` (las dos formas y las diferencias
finitas, en $SE(2)$ y $SE_2(3)$, y el núcleo de $H$ de dimensión 3).

---

## <a id="ej12"></a>Ejercicio 12 — $SE_2(3)$: exponencial, adjunta y el paso de integración

[← Ver el enunciado](ejercicios.md#ej12)

**a)** Con $\tau^\wedge = \begin{bmatrix}\theta^\wedge & \nu & \rho\\0&0&0\\0&0&0\end{bmatrix}$, para $n\ge1$,

$$
(\tau^\wedge)^n = \begin{bmatrix}(\theta^\wedge)^n & (\theta^\wedge)^{n-1}\nu & (\theta^\wedge)^{n-1}\rho\\0&0&0\\0&0&0\end{bmatrix},
$$

y sumando la serie,
$\exp(\tau^\wedge) = \big(\mathrm{Exp}\,\theta,\ J_l(\theta)\nu,\ J_l(\theta)\rho\big)$, con
$J_l(\theta) = \sum_{k\ge0}\frac{(\theta^\wedge)^k}{(k+1)!}$, la $V$ de $SE(3)$. Cada traslación se
comporta exactamente como la de $SE(3)$.

**b)** Con $X^{-1} = (R^\top, -R^\top v, -R^\top p)$,

$$
X\tau^\wedge X^{-1} = \begin{bmatrix}R\theta^\wedge R^\top & R\nu - R\theta^\wedge R^\top v & R\rho - R\theta^\wedge R^\top p\\0&0&0\\0&0&0\end{bmatrix}.
$$

Como $R\theta^\wedge R^\top = (R\theta)^\wedge$ y $-(R\theta)\times v = v\times(R\theta) = v^\wedge R\theta$, el
nuevo tangente es $(R\rho + p^\wedge R\theta,\ R\nu + v^\wedge R\theta,\ R\theta)$:

$$
\mathrm{Ad}_X = \begin{bmatrix}R & 0 & p^\wedge R\\0 & R & v^\wedge R\\0&0&R\end{bmatrix}.
$$

**c)** Con $X_1X_2 = (R_1R_2,\ v_1 + R_1v_2,\ p_1 + R_1p_2)$,

$$
\Phi_s(X_1X_2) = \big(R_1R_2,\ v_1 + R_1v_2,\ p_1 + R_1p_2 + s(v_1 + R_1v_2)\big)
= \big(R_1, v_1, p_1 + sv_1\big)\big(R_2, v_2, p_2 + sv_2\big) .
$$

$\Phi_s\circ\Phi_t$ suma $tv$ y luego $sv$, y $v$ no cambia: es $\Phi_{s+t}$. Para la diferencial,
$\Phi_s(I + \tau^\wedge) = (I + \theta^\wedge, \nu, \rho + s\nu)$, así que
$F_s:\ \rho\leftarrow\rho + s\nu$. Por a), $\Phi_s(\mathrm{Exp}\,\tau) = (\mathrm{Exp}\,\theta, J_l\nu, J_l\rho + sJ_l\nu) = \mathrm{Exp}(F_s\tau)$,
exactamente, porque $J_l$ es lineal.

**d)** $\Gamma_s\Phi_s(\Gamma_t) = (I, gs, \tfrac12gs^2)\,(I, gt, \tfrac12gt^2 + gts) = (I, g(s+t), \tfrac12g(s+t)^2) = \Gamma_{s+t}$.
Para dos pasos,

$$
X_2 = \Gamma\,\Phi\big(\Gamma\Phi(X_0)\Upsilon_0\big)\Upsilon_1 = \Gamma\Phi(\Gamma)\,\Phi^2(X_0)\,\Phi(\Upsilon_0)\Upsilon_1
= \Gamma_{2\Delta t}\,\Phi_{2\Delta t}(X_0)\,\Phi_{\Delta t}(\Upsilon_0)\Upsilon_1 .
$$

Por inducción se obtiene la fórmula general de [§10.2](teoria/10_preintegracion.md#102-preintegración-en-se_23).

**Verificación:** `test_ej12_exp_y_ad_se23` y `test_ej12_phi_gamma_y_encadenado`.

---

## <a id="ej13"></a>Ejercicio 13 — Preintegración: covarianza y jacobiano del sesgo

[← Ver el enunciado](ejercicios.md#ej13)

**a)** Rotación: $\mathrm{Exp}((\omega + \eta_g)\Delta t)\approx\mathrm{Exp}(\omega\Delta t)\,\mathrm{Exp}(J_r(\omega\Delta t)\eta_g\Delta t)$.
Traslaciones: a primer orden,
$\hat\Upsilon\,\mathrm{Exp}(\tau)\approx(R_\Upsilon(I + \theta^\wedge),\ a\Delta t + R_\Upsilon\nu,\ \tfrac12a\Delta t^2 + R_\Upsilon\rho)$.
Igualando con $\Upsilon(\omega + \eta_g, a + \eta_a)$,

$$
\rho = \tfrac12\Delta t^2R_\Upsilon^\top\eta_a,\qquad \nu = \Delta t\,R_\Upsilon^\top\eta_a,\qquad \theta = \Delta t\,J_r(\omega\Delta t)\,\eta_g ,
$$

que son las filas de $B$.

**b)** Sustituyendo $\Delta X_k = \Delta\hat X_k\mathrm{Exp}(\delta_k)$ y $\Upsilon_k = \hat\Upsilon_k\mathrm{Exp}(B_k\eta_k)$
en $\Delta X_{k+1} = \Phi(\Delta X_k)\Upsilon_k$, y usando el ejercicio 12c,

$$
\Delta X_{k+1} = \Phi(\Delta\hat X_k)\,\mathrm{Exp}(F\delta_k)\,\hat\Upsilon_k\,\mathrm{Exp}(B_k\eta_k)
= \underbrace{\Phi(\Delta\hat X_k)\hat\Upsilon_k}_{\Delta\hat X_{k+1}}\ \mathrm{Exp}\big(\mathrm{Ad}_{\hat\Upsilon_k^{-1}}F\delta_k\big)\ \mathrm{Exp}(B_k\eta_k).
$$

Hasta aquí todo es exacto. La única aproximación es
$\mathrm{Exp}(a)\mathrm{Exp}(b)\approx\mathrm{Exp}(a + b)$, con un error del orden de $\|a\|\|b\|$ (BCH,
Fase 1). Como $b = B\eta$ es el ruido de una muestra, el error es pequeño.

**c)** Con un sesgo $\hat b + \delta b$, cada medida corregida es
$\tilde\omega - \hat b_g - \delta b_g$: entra como un «ruido» $\eta = -\delta b$, igual en todas las
muestras. Por linealidad a primer orden, $\delta_{k+1} = A_k\delta_k - B_k\delta b$, y con
$\delta_k = J_{b,k}\delta b$, $J_{b,k+1} = A_kJ_{b,k} - B_k$, con $J_{b,i} = 0$.

**d)** $\mathrm{Ad}_{\hat\Upsilon^{-1}}$ tiene la última fila de bloques igual a $(0, 0, R_\Upsilon^\top)$, y
$F$ no toca $\theta$. Las filas de $\theta$ de la recursión quedan

$$
J^\theta_{k+1} = R_{\Upsilon,k}^\top J^\theta_k - \begin{bmatrix}0 & \Delta t\,J_r(\omega_k\Delta t)\end{bmatrix}.
$$

El bloque del sesgo del acelerómetro sigue nulo, porque la rotación no depende de $a$. Desplegando
la recursión para el bloque del giróscopo,

$$
\frac{\partial\Delta R_{ij}}{\partial b_g} = -\sum_{k=i}^{j-1}\big(R_{\Upsilon,j-1}^\top\cdots R_{\Upsilon,k+1}^\top\big)\,J_r(\omega_k\Delta t)\,\Delta t
= -\sum_{k=i}^{j-1}\Delta R_{k+1,j}^\top\,J_r(\omega_k\Delta t)\,\Delta t ,
$$

con $\Delta R_{k+1,j} = R_{\Upsilon,k+1}\cdots R_{\Upsilon,j-1}$. Es la fórmula de Forster et al. (2017),
que aquí sale como un bloque de la recursión general.

**Verificación:** `test_ej13_matriz_B_y_A` ($B$ y $A$ por diferencias finitas) y
`test_ej13_bloque_rotacion_forster` (la fórmula cerrada y el jacobiano completo por diferencias
finitas).

---

## <a id="ej14"></a>Ejercicio 14 — Lyapunov del filtro complementario

[← Ver el enunciado](ejercicios.md#ej14)

**a)** Separamos $M = P_s(M) + P_a(M)$. La traza de una antisimétrica por una simétrica es nula, así
que $\mathrm{tr}(a^\wedge M) = \mathrm{tr}(a^\wedge b^\wedge)$ con $b^\wedge = P_a(M)$. Como
$a^\wedge b^\wedge = ba^\top - (a^\top b)I$, $\mathrm{tr}(a^\wedge b^\wedge) = a^\top b - 3a^\top b = -2a^\top b$.
La segunda identidad es la invariancia cíclica de la traza.

**b)** Con $\Omega_y - \hat b = \Omega + \tilde b$,
$\dot{\hat R}^\top = -(\Omega + \tilde b + k_P\omega)^\wedge\hat R^\top$, y

$$
\dot{\tilde R} = -(\Omega + \tilde b + k_P\omega)^\wedge\tilde R + \tilde R\,\Omega^\wedge .
$$

Entonces

$$
\tfrac{d}{dt}\tfrac12\mathrm{tr}(I - \tilde R) = -\tfrac12\mathrm{tr}(\dot{\tilde R})
= \tfrac12\mathrm{tr}(\Omega^\wedge\tilde R - \tilde R\Omega^\wedge) + \tfrac12\mathrm{tr}\big((\tilde b + k_P\omega)^\wedge\tilde R\big)
= 0 - (\tilde b + k_P\omega)^\top\omega .
$$

Para el sesgo, $\dot{\tilde b} = -\dot{\hat b} = k_I\omega$ y
$\frac{d}{dt}\frac{1}{2k_I}\|\tilde b\|^2 = \tilde b^\top\omega$. Sumando, $\dot V = -k_P\|\omega\|^2$.

**c)** $\omega = 0$ equivale a que $\tilde R$ sea simétrica. Las rotaciones simétricas son $I$ y los
giros de $\pi$, $\tilde R = 2nn^\top - I$. En estos últimos, el primer término de $V$ vale
$\tfrac12(3 - (-1)) = 2$, su máximo. Cualquier perturbación lo reduce, y como $V$ no puede crecer,
la trayectoria no vuelve: son inestables, y el conjunto de condiciones iniciales que converge a
ellos tiene medida nula. Por LaSalle, el resto converge a $\tilde R = I$; para que también
$\tilde b\to0$ hace falta una excitación suficiente. No puede ser global: en una variedad compacta
como $SO(3)$, ningún campo continuo tiene un equilibrio cuya cuenca sea toda la variedad.

**d)** Para dos vectores, $ab^\top - ba^\top = (b\times a)^\wedge$. Con $\hat R^\top v_0v_0^\top R = \hat vv^\top$,
$P_a(\hat vv^\top) = \tfrac12(\hat vv^\top - v\hat v^\top) = \tfrac12(v\times\hat v)^\wedge$, y por tanto
$2\,\mathrm{vex}(P_a(\hat R^\top v_0v_0^\top R)) = v\times\hat v$. Sumando con pesos,
$\omega = 2\,\mathrm{vex}(P_a(\hat R^\top MR))$. Con $M = \tfrac12I$,
$\omega = \mathrm{vex}(P_a(\hat R^\top R)) = \mathrm{vex}(P_a(\tilde R))$, la del filtro pasivo.

**Verificación:** `test_ej14_identidades` (SymPy para la traza y NumPy para el producto vectorial) y
`test_ej14_derivada_de_V` (derivada numérica de $V$ igual a $-k_P\|\omega\|^2$).

---

## <a id="ej15"></a>Ejercicio 15 — Puente: el uniciclo, no linealizable pero con error lineal

[← Ver el enunciado](ejercicios.md#ej15)

**a)** $\frac{\partial g_2}{\partial x} = 0$ y la única columna no nula de $\frac{\partial g_1}{\partial x}$ es la de
$\theta$, $(-\sin\theta, \cos\theta, 0)$. Por tanto

$$
[g_1, g_2] = -\frac{\partial g_1}{\partial x}g_2 = (\sin\theta,\ -\cos\theta,\ 0),\qquad
\det\begin{bmatrix}g_1 & g_2 & [g_1,g_2]\end{bmatrix} = \cos^2\theta + \sin^2\theta = 1 .
$$

La distribución $\mathrm{span}\{g_1, g_2\}$ no es involutiva, y la involutividad es necesaria para
la linealización exacta por realimentación estática (Isidori, 1995, caps. 4 y 5). En cambio, la
condición de rango sobre el álgebra de Lie generada se cumple en todo punto, y por
Chow–Rashevskii el sistema, sin deriva, es controlable (Fase 1, ejercicio 13).

**b)** Con $\dot X = Xu^\wedge$ y $\dot{\hat X} = \hat Xu^\wedge$,

$$
\tfrac{d}{dt}(\hat X^{-1}X) = -u^\wedge\hat X^{-1}X + \hat X^{-1}Xu^\wedge = \eta u^\wedge - u^\wedge\eta,\qquad
\tfrac{d}{dt}(X\hat X^{-1}) = Xu^\wedge\hat X^{-1} - X\hat X^{-1}\hat Xu^\wedge\hat X^{-1} = 0 .
$$

Por el ejercicio 8, $\dot\xi^L = -\mathrm{ad}_u\xi^L$ exactamente, también con $u(t)$ variable, y
$\xi^R$ es constante.

**c)** $\dot e = \big(v(\cos(\hat\theta + e_\theta) - \cos\hat\theta),\ v(\sin(\hat\theta + e_\theta) - \sin\hat\theta),\ 0\big)$
depende de $\hat\theta$: para el mismo error, dos estimaciones con distinto rumbo dan derivadas
distintas. La dinámica no es autónoma, y un EKF clásico tiene que linealizarla en cada estimación.

**d)** Con $\mathrm{ad}_{(\rho,\theta)} = \begin{bmatrix}\theta E & -E\rho\\0&0\end{bmatrix}$ y $u = (v, 0, \omega)$,

$$
-\mathrm{ad}_u = \begin{bmatrix}0 & \omega & 0\\ -\omega & 0 & v\\ 0&0&0\end{bmatrix}.
$$

El término $v$ en la posición $(2,3)$ da $\dot\xi_y = \dots + v\,\xi_\theta$: un error de rumbo genera
error lateral a velocidad $v$. Es la columna $\mathrm{ad}_{e_1}e_3 = (0, -1, 0)$ escalada por $-v$.
Los campos invariantes por la izquierda $Xe_1^\wedge$ y $Xe_3^\wedge$, escritos en $(x, y, \theta)$, son
exactamente $g_1$ y $g_2$. Con el corchete de Isidori, el corchete de dos campos invariantes por la
izquierda es el campo invariante del corchete de matrices:
$[g_1, g_2] = X[e_1^\wedge, e_3^\wedge] = X(\mathrm{ad}_{e_1}e_3)^\wedge$. Su parte de traslación, en el
mundo, es $R(\theta)(0,-1) = (\sin\theta, -\cos\theta)$. El mismo corchete aparece en los dos sitios.

**e)** La linealización exacta busca un cambio de coordenadas y una realimentación que hagan
**lineal y controlable** el sistema completo, con las entradas como único recurso. Los corchetes que
no están en la distribución de entrada son direcciones que no se pueden mandar directamente, y
ningún cambio de coordenadas estático los elimina. El estimador no pretende cambiar la dinámica:
compara dos copias del mismo sistema sometidas a la misma entrada. Para eso basta una simetría,
la invariancia por la izquierda (o, en general, la propiedad afín), y no hace falta involutividad.
El corchete $[g_1, g_2]$ sigue presente, como el acoplo $v$ de $-\mathrm{ad}_u$. Para el error es solo
un término lineal más, y la no involutividad, que impide la linealización exacta del control, no
se lo impide al error.

**Verificación:** `test_ej15_corchete_y_ad` (SymPy para el corchete y el determinante; NumPy para
$\mathrm{ad}$) y `test_ej15_error_coordenadas_no_autonomo` (en coordenadas, la derivada del error
depende de $\hat x$; en el grupo, $\dot\xi = -\mathrm{ad}_u\xi$ para cualquier $\hat X$).

---

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)
