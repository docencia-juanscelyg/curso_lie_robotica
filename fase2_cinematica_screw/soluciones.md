# Fase 2 — Soluciones

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)

> **Convenciones:** las de la Fase 1 (Solà et al., 2018; perturbación por la derecha). Twists y
> ejes de tornillo $\mathcal V = (v,\omega)$, $\mathcal S = (v,\omega)$; wrenches $\mathcal F = (f,m)$.
> $T = T_{sb}$, $E_i = \mathrm{Exp}(\mathcal S_i\theta_i)$. En el orden $(v,\omega)$,
> $\mathrm{Ad}_T = \begin{bmatrix}R & t^\wedge R\\ 0 & R\end{bmatrix}$ y
> $\mathrm{ad}_{(v,\omega)} = \begin{bmatrix}\omega^\wedge & v^\wedge\\ 0 & \omega^\wedge\end{bmatrix}$.
> Abreviaturas: $c_i = \cos\theta_i$, $s_i = \sin\theta_i$, $c_{12} = \cos(\theta_1+\theta_2)$,
> $s_{12} = \sin(\theta_1+\theta_2)$. Corchete de campos (Isidori):
> $[f,g] = \frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$.

Cada solución termina con un apartado **Verificación** que indica qué test de
[`tests/test_soluciones_fase2.py`](../tests/test_soluciones_fase2.py) la comprueba, simbólicamente
(SymPy) o numéricamente (NumPy). Las funciones de `lielib.poe` usadas en los tests tienen además sus
propias pruebas en [`tests/test_poe.py`](../tests/test_poe.py).

---

## <a id="ej1"></a>Ejercicio 1 — Twists de un movimiento de carrusel

[← Ver el enunciado](ejercicios.md#ej1)

Escribimos $T = (R, p)$ con $R = R_z(\omega t)$ y $p = (\rho\cos\omega t, \rho\sin\omega t, ct)$.
Entonces $\dot R = R\,(\omega\hat z)^\wedge = (\omega\hat z)^\wedge R$ (el eje $\hat z$ es fijo por
$R_z$) y $\dot p = (-\rho\omega\sin\omega t,\ \rho\omega\cos\omega t,\ c)$.

**a) Twists.** Multiplicando por bloques,

$$
T^{-1}\dot T = \begin{bmatrix}R^\top\dot R & R^\top\dot p\\ 0 & 0\end{bmatrix},\qquad
\dot TT^{-1} = \begin{bmatrix}\dot RR^\top & \dot p - \dot RR^\top p\\ 0 & 0\end{bmatrix}.
$$

- *Del cuerpo:* $\omega_b = \omega\hat z$ y $v_b = R_z(-\omega t)\,\dot p = (0, \rho\omega, c)$.
  La componente $x$ es $-\rho\omega\sin\omega t\cos\omega t + \rho\omega\cos\omega t\sin\omega t = 0$;
  la $y$, $\rho\omega(\sin^2 + \cos^2) = \rho\omega$. Por tanto
  $\mathcal V_b = (0,\ \rho\omega,\ c,\ 0,\ 0,\ \omega)$.
- *Espacial:* $\omega_s = \omega\hat z$ y $v_s = \dot p - \omega_s\times p$. Como
  $\omega\hat z\times p = (-\rho\omega\sin\omega t, \rho\omega\cos\omega t, 0)$, queda
  $v_s = (0, 0, c)$ y $\mathcal V_s = (0,\ 0,\ c,\ 0,\ 0,\ \omega)$.

**b) Relación por la adjunta.** $\mathrm{Ad}_T\mathcal V_b = (Rv_b + p\times R\omega_b,\ R\omega_b)$.
Aquí $R\omega_b = \omega\hat z$, $Rv_b = (-\rho\omega\sin\omega t, \rho\omega\cos\omega t, c)$ y
$p\times\omega\hat z = (\rho\omega\sin\omega t, -\rho\omega\cos\omega t, 0)$. La suma es $(0,0,c)$:
coincide con $v_s$.

**c) Integración.** $\dot T = \mathcal V_s^\wedge T$ es una EDO lineal con coeficiente constante,
cuya solución única es $T(t) = \exp(t\mathcal V_s^\wedge)T(0) = \mathrm{Exp}(t\mathcal V_s)T(0)$.
Lo mismo con $\dot T = T\mathcal V_b^\wedge$ da $T(t) = T(0)\mathrm{Exp}(t\mathcal V_b)$. Los dos
resultados son coherentes porque $T(0)\mathrm{Exp}(t\mathcal V_b)T(0)^{-1} = \mathrm{Exp}(t\,\mathrm{Ad}_{T(0)}\mathcal V_b)$
(Fase 1, ejercicio 7) y $\mathrm{Ad}_{T(0)}\mathcal V_b = \mathcal V_s$ (apartado b en $t=0$).

**d) Interpretación.** El campo de velocidades del sólido es $\dot x = v_s + \omega_s\times x$
([teoría §1.3](teoria/01_twists.md#13-el-twist-como-campo-de-velocidades)), así que $v_s$ es la
velocidad del punto del sólido (real o imaginario) que pasa en ese instante por el origen de
$\{s\}$. Ese punto está en el eje $z$ y solo sube: $v_s = (0,0,c)$. El movimiento es un tornillo de
eje $z$, velocidad angular $\omega$ y paso $h = \hat s\cdot v_s/\|\omega_s\| = c/\omega$ (metros por
radián). En cambio, $v_b = (0,\rho\omega,c)$ es la velocidad del origen de $\{b\}$ vista en sus
propios ejes: tangencial $\rho\omega$ más vertical $c$.

**Verificación:** `test_ej1_carrusel_twists_constantes`.

---

## <a id="ej2"></a>Ejercicio 2 — Ejes de tornillo y su lectura inversa

[← Ver el enunciado](ejercicios.md#ej2)

**a)** $-\hat s\times(q + \lambda\hat s) = -\hat s\times q - \lambda\,\hat s\times\hat s = -\hat s\times q$.
El eje depende de la recta, no del punto elegido en ella.

**b)** $\hat s\times q = (0,1,0)\times(1,0,2) = (2, 0, -1)$, así que
$\mathcal S = (-2,\ 0,\ 1,\ 0,\ 1,\ 0)$. Con $q' = q + \lambda\hat s = (1,\lambda,2)$ sale lo mismo.

**c)** $\omega = (0,0,2)$: el eje es $\hat s = \hat z$ y la velocidad angular $\dot\theta = \|\omega\| = 2$.
El paso es $h = \hat s\cdot v/\|\omega\| = 3/2$ y el punto más cercano al origen es

$$
q = \frac{\hat s\times v}{\|\omega\|} = \frac{(0,0,1)\times(1,2,3)}{2} = \frac{(-2, 1, 0)}{2} = (-1,\ 0.5,\ 0).
$$

Comprobación: $(-\hat s\times q + h\hat s)\,\dot\theta = \big((0.5, 1, 0) + (0, 0, 1.5)\big)\cdot2 = (1,2,3)$. ✓

**d)** Sea $\omega = \dot\theta\hat s$ con $\dot\theta = \|\omega\| > 0$, y sea $q_0$ un punto
cualquiera del eje, de modo que $v = \dot\theta(-\hat s\times q_0 + h\hat s)$. Con
$\hat s\times(\hat s\times q_0) = (\hat s\cdot q_0)\hat s - q_0$,

$$
\frac{\hat s\times v}{\|\omega\|} = -\hat s\times(\hat s\times q_0) = q_0 - (\hat s\cdot q_0)\,\hat s .
$$

Es $q_0$ menos un múltiplo de $\hat s$, luego está en el eje; y es perpendicular a $\hat s$. Los
puntos del eje son $q + \lambda\hat s$ con $\|q + \lambda\hat s\|^2 = \|q\|^2 + \lambda^2$, mínimo en
$\lambda = 0$. Por tanto $q$ es el pie de la perpendicular desde el origen.

**Verificación:** `test_ej2_ejes_de_tornillo`.

---

## <a id="ej3"></a>Ejercicio 3 — PoE de un brazo plano 2R

[← Ver el enunciado](ejercicios.md#ej3)

**a)** $M = \begin{bmatrix}I & (L_1+L_2, 0, 0)^\top\\0&1\end{bmatrix}$. Para una rotación de eje
$\hat z$ por $q$, $\mathcal S = (-\hat z\times q, \hat z)$:

$$
\mathcal S_1 = (0,0,0,\ 0,0,1),\qquad
\mathcal S_2 = (0,-L_1,0,\ 0,0,1),
$$

porque $\hat z\times(L_1,0,0) = (0,L_1,0)$.

**b)** Por el ejercicio 4, $\mathrm{Exp}(\mathcal S_2\theta_2) = \begin{bmatrix}R_2 & (I-R_2)q_2\\0&1\end{bmatrix}$
con $q_2 = (L_1,0,0)$ y $R_2 = R_z(\theta_2)$. La posición de la herramienta es

$$
p = R_1\big(R_2(L_1+L_2,0,0) + (I-R_2)(L_1,0,0)\big) = R_1\big((L_1,0,0) + R_2(L_2,0,0)\big)
= \big(L_1c_1 + L_2c_{12},\ L_1s_1 + L_2s_{12},\ 0\big),
$$

y la orientación $R_z(\theta_1+\theta_2)$: la trigonometría de siempre.

**c)** $M^{-1}$ es la traslación por $t = (-(L_1+L_2),0,0)$, y
$\mathrm{Ad}_{M^{-1}}(v,\omega) = (v + t\times\omega, \omega)$. Como $t\times\hat z = (0, L_1+L_2, 0)$,

$$
\mathcal B_1 = (0,\ L_1+L_2,\ 0,\ 0,0,1),\qquad \mathcal B_2 = (0,\ L_2,\ 0,\ 0,0,1).
$$

Son los mismos ejes vistos desde la herramienta: el eje 1 pasa por $(-(L_1+L_2),0,0)$ y el 2 por
$(-L_2,0,0)$ del marco $\{b\}$, y $-\hat z\times(-L,0,0) = (0, L, 0)$.

**Verificación:** `test_ej3_poe_2r`.

---

## <a id="ej4"></a>Ejercicio 4 — La exponencial de un tornillo

[← Ver el enunciado](ejercicios.md#ej4)

**a)** Con $\phi = \theta\hat s$, la serie es $V(\phi) = \sum_{k\ge0}\frac{(\phi^\wedge)^k}{(k+1)!}$. Entonces

$$
V(\phi)\,\phi^\wedge = \sum_{k\ge0}\frac{(\phi^\wedge)^{k+1}}{(k+1)!} = \exp(\phi^\wedge) - I = R - I .
$$

Y como $\phi^\wedge\hat s = \theta\,\hat s\times\hat s = 0$, en $V(\phi)\hat s$ solo sobrevive el término
$k = 0$: $V(\phi)\hat s = \hat s$.

**b)** $\mathrm{Exp}(\mathcal S\theta)$ tiene rotación $R$ y traslación $V(\phi)\rho$, con
$\rho = \theta(-\hat s\times q + h\hat s) = -\phi^\wedge q + h\theta\hat s$. Por (a),

$$
V(\phi)\rho = -(R - I)q + h\theta\,V(\phi)\hat s = (I-R)\,q + h\theta\,\hat s .
$$

No hemos usado $q\perp\hat s$. Además, $(I-R)(q + \lambda\hat s) = (I-R)q$ porque $R\hat s = \hat s$:
la fórmula vale con cualquier punto del eje.

**c)** $\mathrm{Ad}_{X_q}(h\hat s,\hat s) = (h\hat s + q\times\hat s,\ \hat s) = (-\hat s\times q + h\hat s,\ \hat s) = \mathcal S$.
Entonces $\mathrm{Exp}(\mathcal S\theta) = X_q\,\mathrm{Exp}(\theta(h\hat s,\hat s))\,X_q^{-1}$. El
tornillo centrado en el origen es $\begin{bmatrix}R & h\theta\hat s\\0&1\end{bmatrix}$ (por (a),
$V(\phi)h\theta\hat s = h\theta\hat s$), y

$$
\begin{bmatrix}I&q\\0&1\end{bmatrix}\begin{bmatrix}R&h\theta\hat s\\0&1\end{bmatrix}\begin{bmatrix}I&-q\\0&1\end{bmatrix}
= \begin{bmatrix}R & (I-R)q + h\theta\hat s\\0&1\end{bmatrix}.
$$

Es la lectura de «trasladar al eje, girar y avanzar, deshacer la traslación».

**d)** El punto $q$ va a $Rq + (I-R)q + h\theta\hat s = q + h\theta\hat s$: se desliza por el eje.
Un punto $x$ a distancia $r$ del eje describe una hélice de radio $r$ alrededor de él, que avanza
$2\pi h$ por vuelta (si $h = 0$, una circunferencia).

**Verificación:** `test_ej4_exponencial_de_un_tornillo`.

---

## <a id="ej5"></a>Ejercicio 5 — Teorema de Chasles en el plano y en el espacio

[← Ver el enunciado](ejercicios.md#ej5)

**a) Plano.** El punto fijo cumple $(I-R)c = t$. Como
$\det(I - R) = (1-\cos\varphi)^2 + \sin^2\varphi = 2(1-\cos\varphi)$, la matriz es invertible
exactamente cuando $\varphi\notin2\pi\mathbb{Z}$, y entonces $c$ es único. Sustituyendo $t = c - Rc$,
$Xp = Rp + t = R(p - c) + c$: es la rotación de ángulo $\varphi$ alrededor de $c$.

Para la fórmula, sea $E = [1]_\times$. En $SE(2)$, $t = V(\varphi)\rho$ con
$V(\varphi) = \frac{1}{\varphi}\big(\sin\varphi\,I + (1-\cos\varphi)E\big)$ (Fase 1, ejercicio 5).
Como $I - R = (1-\cos\varphi)I - \sin\varphi\,E$ y $E^2 = -I$,

$$
(I - R)\,\frac{E}{\varphi} = \frac{(1-\cos\varphi)E + \sin\varphi\,I}{\varphi} = V(\varphi)
\quad\Longrightarrow\quad
c = (I-R)^{-1}V(\varphi)\rho = \frac{1}{\varphi}\,E\rho .
$$

Si $\varphi = 0$ y $t\ne0$, no hay punto fijo: $X$ es una traslación pura, el «centro de rotación en
el infinito» en la dirección perpendicular a $\rho$ (el límite de $E\rho/\varphi$).

**b) Espacio.** Por Chasles (o por el ejercicio 4 aplicado a $\mathrm{Log}\,T$),
$t = (I-R)q + h\theta\hat s$ para un punto $q$ del eje. Como $R\hat s = \hat s$, también
$R^\top\hat s = \hat s$ y $\hat s^\top(I-R)q = (\hat s - R^\top\hat s)^\top q = 0$. Por tanto
$\hat s\cdot t = h\theta$. El avance es la proyección de la traslación sobre el eje, y el término
$(I-R)q$, que es lo único que depende de $q$, es perpendicular al eje.

**c)** $R = R_x(\pi/2)$: $\hat s = \hat x$, $\theta = \pi/2$. El avance es $h\theta = \hat x\cdot t = 1$,
luego $h = 2/\pi\approx0.637$. Para el eje buscamos $q = (0, q_y, q_z)$ con
$(I-R)q = t - h\theta\hat s = (0,2,0)$. Como $R_x(\pi/2)(0,q_y,q_z) = (0,-q_z,q_y)$,

$$
(q_y + q_z,\ q_z - q_y) = (2, 0)\quad\Longrightarrow\quad q = (0, 1, 1).
$$

El movimiento es un giro de $90°$ alrededor de la recta $\{(\lambda, 1, 1)\}$ con avance 1 a lo largo
de ella.

**Verificación:** `test_ej5_chasles_plano`, `test_ej5_chasles_espacio`.

---

## <a id="ej6"></a>Ejercicio 6 — Wrenches: cambio de marco, eje central y reciprocidad

[← Ver el enunciado](ejercicios.md#ej6)

**a)** La potencia no depende del marco: $\mathcal V_a^\top\mathcal F_a = \mathcal V_b^\top\mathcal F_b$
para todo twist. Con $\mathcal V_a = \mathrm{Ad}_{T_{ab}}\mathcal V_b$,
$\mathcal V_b^\top\mathrm{Ad}_{T_{ab}}^\top\mathcal F_a = \mathcal V_b^\top\mathcal F_b$ para todo
$\mathcal V_b$, luego $\mathcal F_b = \mathrm{Ad}_{T_{ab}}^\top\mathcal F_a$. Por bloques, y usando
$(t^\wedge)^\top = -t^\wedge$,

$$
\mathrm{Ad}_{T_{ab}}^\top = \begin{bmatrix}R^\top & 0\\ -R^\top t^\wedge & R^\top\end{bmatrix}
\quad\Longrightarrow\quad
f_b = R^\top f_a,\qquad m_b = R^\top\,(m_a - t\times f_a).
$$

Es lo esperado: $m_a - t\times f_a$ es el momento respecto al origen de $\{b\}$, y $R^\top$ lo pasa a
los ejes de $\{b\}$.

**b) Eje central.** Buscamos $p$ con $f\times m_p = 0$. Con
$f\times(p\times f) = p\,\|f\|^2 - f\,(f\cdot p)$,

$$
f\times m - p\,\|f\|^2 + f\,(f\cdot p) = 0
\quad\Longrightarrow\quad
p = \frac{f\times m}{\|f\|^2} + \lambda f,\qquad \lambda = \frac{f\cdot p}{\|f\|^2}.
$$

Recíprocamente, para cualquier $\lambda$ ese $p$ cumple $f\times m_p = 0$. Es la recta paralela a $f$
que pasa por $f\times m/\|f\|^2$. Sobre ella el wrench es una fuerza más un par paralelo: un
**tornillo de fuerzas** (teorema de Poinsot).

El paso no depende del punto, porque $m_p\cdot f = m\cdot f - (p\times f)\cdot f = m\cdot f$. Tampoco
del marco: por (a), $f_b\cdot m_b = (R^\top f)\cdot R^\top(m - t\times f) = f\cdot m - f\cdot(t\times f) = f\cdot m$
y $\|f_b\| = \|f\|$.

**c) Reciprocidad.** Con $\mathcal S = (-\hat s\times q, \hat s)$,

$$
\mathcal S^\top\mathcal F = -(\hat s\times q)\cdot f + \hat s\cdot m = \hat s\cdot(m - q\times f) = \hat s\cdot m_q :
$$

el par que nota la articulación es la componente sobre su eje del momento respecto a un punto del
eje.

- (i) Una fuerza $f$ cuya línea de acción pasa por un punto $p$ del eje tiene $m = p\times f$, luego
  $m_q = (p - q)\times f$ con $p - q\parallel\hat s$, y $\hat s\cdot m_q = 0$. Lo mismo vale si la
  línea es paralela al eje («lo corta en el infinito»).
- (ii) Un par puro $(0, m)$ con $m\perp\hat s$ da $\hat s\cdot m = 0$.

$\mathcal S^\top\mathcal F = 0$ es una ecuación lineal no trivial en $\mathbb{R}^6$: los wrenches
recíprocos forman un subespacio de dimensión 5.

**Verificación:** `test_ej6_wrenches`.

---

## <a id="ej7"></a>Ejercicio 7 — Robot SCARA: PoE y jacobiano espacial

[← Ver el enunciado](ejercicios.md#ej7)

**a)** $M = \begin{bmatrix}I & (L_1+L_2, 0, h_0)^\top\\0&1\end{bmatrix}$ y

$$
\mathcal S_1 = (0,0,0,\,0,0,1),\quad
\mathcal S_2 = (0,-L_1,0,\,0,0,1),\quad
\mathcal S_3 = (0,0,1,\,0,0,0),\quad
\mathcal S_4 = (0,-(L_1+L_2),0,\,0,0,1).
$$

**b)** $E_4$ gira alrededor de un eje vertical que pasa por la herramienta: no la mueve, solo la
orienta. $E_3$ sube $\theta_3$ y conmuta con los giros de eje $z$. $E_2$ y $E_1$ actúan como en el
ejercicio 3. Resultado:

$$
p = \big(L_1c_1 + L_2c_{12},\ L_1s_1 + L_2s_{12},\ h_0 + \theta_3\big),\qquad
R = R_z(\theta_1 + \theta_2 + \theta_4).
$$

**c)** $J_{s,i} = \mathrm{Ad}_{E_1\cdots E_{i-1}}\mathcal S_i$ es el eje $i$ desplazado por las
articulaciones anteriores (eje actual en $\{s\}$):

- $J_{s,1} = (0,0,0,\,0,0,1)$.
- $J_{s,2}$: eje vertical por $(L_1c_1, L_1s_1)$; $-\hat z\times(x,y,0) = (y, -x, 0)$, así que
  $J_{s,2} = (L_1s_1,\ -L_1c_1,\ 0,\ 0,0,1)$.
- $J_{s,3} = (0,0,1,\,0,0,0)$: los giros de eje $z$ no cambian una traslación vertical.
- $J_{s,4}$: eje vertical por $(x_2, y_2) = (L_1c_1 + L_2c_{12},\ L_1s_1 + L_2s_{12})$, la posición
  actual de la herramienta: $J_{s,4} = (y_2,\ -x_2,\ 0,\ 0,0,1)$.

**d)** $\mathcal V_s = (\dot p - \omega_s\times p,\ \omega_s)$ con
$\omega_s = (\dot\theta_1 + \dot\theta_2 + \dot\theta_4)\hat z$. La componente $x$ de $v_s$ es

$$
-L_1s_1\dot\theta_1 - L_2s_{12}(\dot\theta_1+\dot\theta_2) + (\dot\theta_1+\dot\theta_2+\dot\theta_4)\,y_2
= L_1s_1\,\dot\theta_2 + y_2\,\dot\theta_4 ,
$$

que es la fila $v_x$ de $J_s\dot\theta$. Las demás componentes salen igual: la $y$ da
$-L_1c_1\dot\theta_2 - x_2\dot\theta_4$ y la $z$, $\dot\theta_3$.

**Verificación:** `test_ej7_scara`.

---

## <a id="ej8"></a>Ejercicio 8 — De Denavit–Hartenberg a PoE

[← Ver el enunciado](ejercicios.md#ej8)

**a)** Sea $C_i = \mathrm{Trans}_z(d_i)\mathrm{Trans}_x(a_i)\mathrm{Rot}_x(\alpha_i)$, constante, y
$F_k = C_1\cdots C_k$ ($F_0 = I$). Con $\mathrm{Rot}_z(\theta) = \mathrm{Exp}(E_6\theta)$,
$E_6 = (0,0,0,0,0,1)$, demostramos por inducción que
$P_k := \prod_{i\le k}\mathrm{Rot}_z(\theta_i)C_i = E_1\cdots E_k\,F_k$, con
$E_i = \mathrm{Exp}(\mathrm{Ad}_{F_{i-1}}E_6\,\theta_i)$. Para $k = 0$ es trivial. Si vale para $k$,

$$
P_{k+1} = E_1\cdots E_k\,F_k\,\mathrm{Exp}(E_6\theta_{k+1})\,F_k^{-1}\,F_kC_{k+1}
= E_1\cdots E_k\,\mathrm{Exp}(\mathrm{Ad}_{F_k}E_6\,\theta_{k+1})\,F_{k+1},
$$

usando $X\mathrm{Exp}(\tau)X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\tau)$. Para $k = n$ es el PoE con
$\mathcal S_i = \mathrm{Ad}_{F_{i-1}}E_6$ y $M = F_n$. Si $F_{i-1} = (R, o_{i-1})$ y
$z_{i-1} = R\hat z$, entonces $\mathrm{Ad}_{F_{i-1}}E_6 = (o_{i-1}\times z_{i-1},\ z_{i-1}) = (-z_{i-1}\times o_{i-1},\ z_{i-1})$:
la articulación $i$ gira alrededor del eje $z$ del marco DH $\{i-1\}$ en la configuración de
referencia. Si la tabla lleva offsets $\theta_i^0$, se calculan $F_k$ con
$\mathrm{Rot}_z(\theta_i^0)C_i$ en lugar de $C_i$.

**b)** Con $(a,\alpha,d) = (0,\pi/2,d_1), (a_2,0,0), (a_3,0,0)$:

- $F_1 = (R_x(\pi/2),\ (0,0,d_1))$, $F_2 = (R_x(\pi/2),\ (a_2,0,d_1))$ y
  $M = F_3 = (R_x(\pi/2),\ (a_2+a_3,0,d_1))$.
- $z_0 = \hat z$, $o_0 = 0$: $\mathcal S_1 = (0,0,0,\,0,0,1)$.
- $z_1 = z_2 = R_x(\pi/2)\hat z = (0,-1,0)$. Con $o_1 = (0,0,d_1)$:
  $z_1\times o_1 = (-d_1, 0, 0)$ y $\mathcal S_2 = (d_1,0,0,\,0,-1,0)$.
- Con $o_2 = (a_2,0,d_1)$: $z_2\times o_2 = (-d_1, 0, a_2)$ y
  $\mathcal S_3 = (d_1,0,-a_2,\,0,-1,0)$.

Es un brazo antropomórfico: cintura vertical y hombro y codo horizontales, a altura $d_1$.

**c)** Basta comparar $\prod_i\mathrm{Exp}(\mathcal S_i\theta_i)M$ con la cadena DH. El test lo hace
simbólicamente para los ángulos y numéricamente para $(d_1, a_2, a_3)$.

**Verificación:** `test_ej8_dh_a_poe`.

---

## <a id="ej9"></a>Ejercicio 9 — Jacobianos del 2R: espacial, del cuerpo y singularidades

[← Ver el enunciado](ejercicios.md#ej9)

**a)** Espacial: $J_{s,1} = \mathcal S_1$ y $J_{s,2}$ es el eje 2 desplazado por $\theta_1$, que pasa
por $(L_1c_1, L_1s_1)$:

$$
J_s = \begin{bmatrix}0 & L_1s_1\\ 0 & -L_1c_1\\ 0&0\\ 0&0\\0&0\\1&1\end{bmatrix}.
$$

Del cuerpo: $J_{b,2} = \mathcal B_2 = (0,L_2,0,\,0,0,1)$ y $J_{b,1} = \mathrm{Ad}_{\mathrm{Exp}(\mathcal B_2\theta_2)^{-1}}\mathcal B_1$.
$\mathrm{Exp}(\mathcal B_2\theta_2)^{-1}$ gira $-\theta_2$ alrededor de $(-L_2, 0)$ del marco
$\{b\}$ y lleva el eje 1, que pasa por $(-(L_1+L_2), 0)$, a
$(-L_2,0) + R_z(-\theta_2)(-L_1,0) = (-L_2 - L_1c_2,\ L_1s_2)$. Con $-\hat z\times(x,y,0) = (y,-x,0)$:

$$
J_b = \begin{bmatrix}L_1s_2 & 0\\ L_1c_2 + L_2 & L_2\\ 0&0\\0&0\\0&0\\1&1\end{bmatrix}.
$$

**b)** $\mathrm{Ad}_T J_b = J_s$ se comprueba directamente con
$T = (R_z(\theta_1+\theta_2), p)$, o recordando que $J_{s,i}$ y $J_{b,i}$ son el mismo eje actual
expresado en dos marcos.

**c)** El bloque $\begin{bmatrix}L_1s_2 & 0\\ L_1c_2+L_2 & L_2\end{bmatrix}$ tiene determinante
$L_1L_2\sin\theta_2$: singular para $\theta_2\in\{0,\pi\}$, el brazo estirado o plegado.

**d)** La primera columna del bloque lineal de $J_s$ es nula siempre, porque $v_s$ es la velocidad
del punto del sólido que pasa por el **origen de la base**, y la articulación 1 gira justo
alrededor de ese punto. Ese bloque no es la velocidad de la herramienta. La velocidad de la
herramienta es $\dot p = v_s + \omega_s\times p$, es decir,
$J_v = J_{s,v} - p^\wedge J_{s,\omega} = R\,J_{b,v}$, y $\det J_v = \det J_{b,v} = L_1L_2s_2$ (una
rotación no cambia el determinante). La singularidad de una tarea se lee en el jacobiano de
**esa** tarea. El $J_s$ completo, con $\omega_z$, tiene rango 2 en toda configuración, igual que
$J_b$, porque $\mathrm{Ad}_T$ es invertible.

**e)** Por definición (Fase 1, §8.1), el jacobiano derecho de $\theta\mapsto T(\theta)$ tiene por
columna $i$ el límite de $\mathrm{Log}(T(\theta)^{-1}T(\theta + he_i))/h$, es decir,
$(T^{-1}\partial_iT)^\vee = J_{b,i}$. El izquierdo usa $\mathrm{Log}(T(\theta+he_i)T(\theta)^{-1})$
y da $(\partial_iT\,T^{-1})^\vee = J_{s,i}$. El test lo comprueba con diferencias finitas
(`numerical_jacobian` con $\ominus$ por la derecha y por la izquierda).

**Verificación:** `test_ej9_jacobianos_2r`.

---

## <a id="ej10"></a>Ejercicio 10 — Estática y elipses en el 2R

[← Ver el enunciado](ejercicios.md#ej10)

**a)** Una fuerza $f$ aplicada en la punta $p$, sin momento respecto a $p$, tiene en $\{s\}$
momento $p\times f$ respecto al origen: $\mathcal F_s = (f, p\times f)$. Entonces

$$
\tau_i = J_{s,i}^\top\mathcal F_s = v_i\cdot f + \omega_i\cdot(p\times f) = (v_i + \omega_i\times p)\cdot f ,
$$

y $v_i + \omega_i\times p$ es la velocidad de la punta producida por la articulación $i$: la columna
$i$ de $J_v$. Por tanto $\tau = J_v^\top f$, con

$$
J_v = \begin{bmatrix}-L_1s_1 - L_2s_{12} & -L_2s_{12}\\ L_1c_1 + L_2c_{12} & L_2c_{12}\end{bmatrix}.
$$

**b)** Con $\theta_2 = 0$, las dos columnas de $J_v$ son paralelas a $(-s_1, c_1)$. Entonces
$J_v^\top f = 0$ si y solo si $f\perp(-s_1,c_1)$, es decir, $f\parallel(c_1,s_1)$: fuerzas a lo
largo del brazo. Es la dualidad estática–cinemática: $\ker J_v^\top = (\mathrm{im}\,J_v)^\perp$. En
la dirección en la que el brazo no se puede mover, la estructura soporta la carga sin par motor.

**c)** Con $L_1 = L_2 = 1$ y $\theta = (0,\pi/2)$: $J_v = \begin{bmatrix}-1&-1\\1&0\end{bmatrix}$ y
$J_vJ_v^\top = \begin{bmatrix}2&-1\\-1&1\end{bmatrix}$, con autovalores $\frac{3\pm\sqrt5}{2} = \varphi^{\pm2}$.

- La elipse de velocidad $\{J_v\dot\theta : \|\dot\theta\|\le1\}$ tiene semiejes $\sigma_1 = \varphi\approx1.618$
  y $\sigma_2 = 1/\varphi\approx0.618$: aparece la **razón áurea**.
- La de fuerza $\{f : \|J_v^\top f\|\le1\}$ tiene semiejes $1/\sigma_i$: $0.618$ y $1.618$, en las
  mismas direcciones pero intercambiados.
- Volumen: $\mu = \sigma_1\sigma_2 = |\det J_v| = 1$.

**Verificación:** `test_ej10_estatica_y_elipses`.

---

## <a id="ej11"></a>Ejercicio 11 — La derivada del jacobiano y la aceleración

[← Ver el enunciado](ejercicios.md#ej11)

**a)** Sea $P = E_1\cdots E_{j-1}$, de modo que $J_{s,j}^\wedge = P\mathcal S_j^\wedge P^{-1}$. Si
$i\ge j$, $P$ no depende de $\theta_i$ y la derivada es nula. Si $i<j$, escribimos $P = AE_iB$ con
$A = E_1\cdots E_{i-1}$. Como $\partial_iE_i = \mathcal S_i^\wedge E_i$,

$$
\partial_iP = A\mathcal S_i^\wedge E_iB = (A\mathcal S_i^\wedge A^{-1})\,AE_iB = J_{s,i}^\wedge P,
\qquad \partial_iP^{-1} = -P^{-1}J_{s,i}^\wedge .
$$

Entonces
$\partial_iJ_{s,j}^\wedge = J_{s,i}^\wedge J_{s,j}^\wedge - J_{s,j}^\wedge J_{s,i}^\wedge = [J_{s,i}^\wedge, J_{s,j}^\wedge]$,
que en coordenadas es $\mathrm{ad}_{J_{s,i}}J_{s,j}$.

**b)** Derivando $\mathcal V_s = \sum_jJ_{s,j}\dot\theta_j$:

$$
\dot{\mathcal V}_s = \sum_jJ_{s,j}\ddot\theta_j + \sum_{i,j}\partial_iJ_{s,j}\,\dot\theta_i\dot\theta_j
= J_s\ddot\theta + \sum_{i<j}[J_{s,i}, J_{s,j}]\,\dot\theta_i\dot\theta_j .
$$

El término cuadrático en las velocidades (centrípeto y de Coriolis) es un corchete de Lie.

**c)** Con $\mathrm{ad}_{(v,\omega)}(v',\omega') = (\omega\times v' + v\times\omega',\ \omega\times\omega')$,

$$
[J_{s,1}, J_{s,2}] = \big(\hat z\times(L_1s_1, -L_1c_1, 0),\ 0\big) = (L_1c_1,\ L_1s_1,\ 0,\ 0,0,0).
$$

Por tanto $\dot v_s = (L_1s_1\ddot\theta_2 + L_1c_1\dot\theta_1\dot\theta_2,\ -L_1c_1\ddot\theta_2 + L_1s_1\dot\theta_1\dot\theta_2,\ 0)$
y $\dot\omega_s = (\ddot\theta_1+\ddot\theta_2)\hat z$. Derivando $\dot p = v_s + \omega_s\times p$,
$\ddot p = \dot v_s + \dot\omega_s\times p + \omega_s\times\dot p$. El test comprueba con SymPy que
coincide con la segunda derivada de $p = (L_1c_1 + L_2c_{12},\ L_1s_1 + L_2s_{12})$.

**Verificación:** `test_ej11_derivada_del_jacobiano`, `test_ej11_aceleracion_2r`.

---

## <a id="ej12"></a>Ejercicio 12 — Newton en el grupo y convergencia cuadrática

[← Ver el enunciado](ejercicios.md#ej12)

**a)** Perturbamos $T$ por la derecha: $T\oplus\delta = T\,\mathrm{Exp}(\delta)$. Entonces
$r(\delta) = \mathrm{Log}(\mathrm{Exp}(-\delta)\,T^{-1}T_d) = \mathrm{Log}(\mathrm{Exp}(-\delta)\mathrm{Exp}(r))$.
Por la versión izquierda de la propiedad de la [Fase 1, §8.2](../fase1_grupos_de_lie/teoria/08_jacobianos.md#82-los-jacobianos-derecho-e-izquierdo-de-exp),
$\mathrm{Exp}(\varepsilon)\mathrm{Exp}(r)\approx\mathrm{Exp}(r + J_l^{-1}(r)\varepsilon)$, así que
$r(\delta)\approx r - J_l^{-1}(r)\delta$ y $\partial r/\partial T = -J_l^{-1}(r)$, el bloque
$\partial(Y\ominus X)/\partial X$ de la Fase 1. La regla de la cadena con
$\partial T/\partial\theta = J_b$ (ejercicio 9e) da $\partial r/\partial\theta = -J_l^{-1}(r)J_b$.

**b)** $J_l(r) = \sum_k\frac{\mathrm{ad}_r^k}{(k+1)!}$ y $\mathrm{ad}_r r = [r,r] = 0$, así que solo
sobrevive $k = 0$: $J_l(r)\,r = r$, y también $J_l^{-1}(r)\,r = r$. La inversa es la serie
$\frac{\mathrm{ad}_r}{e^{\mathrm{ad}_r} - I} = I - \tfrac12\mathrm{ad}_r + \tfrac1{12}\mathrm{ad}_r^2 - \dots$
(números de Bernoulli), luego $J_l^{-1}(r) = I - \tfrac12\mathrm{ad}_r + O(\|r\|^2)$.

**c)** Sea $A = J_l^{-1}(r)$, invertible, y $J = J_b$ de rango 6, de modo que $JJ^\top$ es
invertible y $J^+ = J^\top(JJ^\top)^{-1}$. Entonces $AJ$ también tiene rango 6 y

$$
(AJ)^+ = J^\top A^\top\left(AJJ^\top A^\top\right)^{-1} = J^\top(JJ^\top)^{-1}A^{-1} = J^+A^{-1}.
$$

Con (b), el paso exacto es $(AJ)^+r = J^+J_l(r)\,r = J^+r$: **el de Lynch & Park, idéntico**, y en
cualquier iteración, no solo cerca de la solución. El método de Lynch & Park es, pues, Newton exacto
para $r(\theta) = 0$. Si $r$ es $C^2$ y $\partial r/\partial\theta$ es invertible en $\theta^*$
($n = 6$, fuera de singularidades), el teorema de convergencia de Newton garantiza la convergencia
cuadrática local, $\|\theta_{k+1} - \theta^*\|\le C\|\theta_k - \theta^*\|^2$.

**d)** Con $n<6$, $J$ tiene rango de columnas $n$ y $J^+ = (J^\top J)^{-1}J^\top$. La identidad de
(c) falla, porque ahora $(AJ)^+ = (J^\top A^\top AJ)^{-1}J^\top A^\top$. Los dos métodos resuelven
mínimos cuadrados con métricas distintas y tienen **puntos fijos distintos**:

- Lynch & Park se detiene donde $J_b^\top r = 0$.
- Gauss–Newton exacto se detiene donde $(\partial r/\partial\theta)^\top r = -J_b^\top J_l^{-\top}(r)\,r = 0$,
  que es exactamente el gradiente de $\tfrac12\|r\|^2$.

Si la pose objetivo no es alcanzable ($r^*\ne0$), solo el método exacto converge a un mínimo local
de $\|r\|$. En el test, con tres articulaciones del 6R, las dos soluciones difieren en unas
milésimas de radián; el residuo final es menor con el método exacto, y el gradiente de $\|r\|^2$
en el punto de Lynch & Park no es nulo.

**e)** Los cocientes $e_{k+1}/e_k^2$ se mantienen acotados en las últimas iteraciones del brazo 6R,
y $\partial r/\partial\theta$ coincide con las diferencias finitas.

**Verificación:** `test_ej12_jacobiano_del_residuo`, `test_ej12_pasos_identicos_con_rango_6`,
`test_ej12_puntos_fijos_distintos_con_n_menor_que_6`.

---

## <a id="ej13"></a>Ejercicio 13 — Puente: Maurer–Cartan como condición de integrabilidad

[← Ver el enunciado](ejercicios.md#ej13)

**a)** *Con el ejercicio 11:* si $i<j$, $\partial_iJ_{s,j} = [J_{s,i},J_{s,j}]$ y
$\partial_jJ_{s,i} = 0$. Si $i>j$, $\partial_iJ_{s,j} = 0$ y
$\partial_jJ_{s,i} = [J_{s,j},J_{s,i}] = -[J_{s,i},J_{s,j}]$. Si $i = j$, todo se anula. En los tres
casos la diferencia es $[J_{s,i},J_{s,j}]$.

*Directamente:* $\partial_iT = J_{s,i}^\wedge T$. Derivando respecto a $\theta_j$,

$$
\partial_j\partial_iT = \big(\partial_jJ_{s,i}^\wedge + J_{s,i}^\wedge J_{s,j}^\wedge\big)T .
$$

Igualando con $\partial_i\partial_jT$ y multiplicando por $T^{-1}$:
$\partial_iJ_{s,j}^\wedge - \partial_jJ_{s,i}^\wedge = J_{s,i}^\wedge J_{s,j}^\wedge - J_{s,j}^\wedge J_{s,i}^\wedge = [J_{s,i}^\wedge, J_{s,j}^\wedge]$.

**b)** Ahora $\partial_iT = T\,J_{b,i}^\wedge$, y
$\partial_j\partial_iT = T\big(J_{b,j}^\wedge J_{b,i}^\wedge + \partial_jJ_{b,i}^\wedge\big)$. Igualando,
$\partial_iJ_{b,j}^\wedge - \partial_jJ_{b,i}^\wedge = J_{b,j}^\wedge J_{b,i}^\wedge - J_{b,i}^\wedge J_{b,j}^\wedge = -[J_{b,i}^\wedge, J_{b,j}^\wedge]$.
El signo cambia porque el factor $T$ está a la izquierda en lugar de a la derecha.

Es el mismo fenómeno que en la [Fase 1, §12.2](../fase1_grupos_de_lie/teoria/12_puente_campos.md#122-campos-invariantes-por-la-izquierda).
Escribamos los campos coordenados, vistos sobre la imagen de $T$ (cuando $T$ es una inmersión), en
la base de campos invariantes por la izquierda $\tilde E_a(T) = TE_a^\wedge$: $\partial_i = \sum_aJ_{b,i}^a\tilde E_a$. Los campos coordenados
conmutan, $[\partial_i,\partial_j] = 0$. Desarrollando el corchete (convención de Isidori), con
$[\tilde E_a,\tilde E_b] = \widetilde{[E_a,E_b]}$:

$$
0 = \sum_b\big(\partial_iJ_{b,j}^b - \partial_jJ_{b,i}^b\big)\tilde E_b + \sum_{a,b}J_{b,i}^aJ_{b,j}^b\,\widetilde{[E_a,E_b]}
\quad\Longrightarrow\quad
\partial_iJ_{b,j} - \partial_jJ_{b,i} = -[J_{b,i},J_{b,j}].
$$

Con campos invariantes por la derecha ($E_a^\wedge T$, marco espacial), el corchete de campos tiene
el signo opuesto, y sale el $+$ de (a).

**c)** El argumento directo de (a) solo usa que $T$ es $C^2$ y que $\partial_iT\,T^{-1} = A_i^\wedge$:
cualquier familia que provenga de una aplicación $T(\theta)$ cumple

$$
\partial_iA_j - \partial_jA_i = [A_i, A_j]\qquad\text{(ecuación de Maurer–Cartan).}
$$

Es una condición necesaria de integrabilidad, como $\partial_iF_j = \partial_jF_i$ para que un campo
$F$ sea un gradiente. El recíproco local (si $A$ la cumple en un dominio simplemente conexo,
existe $T$) es el teorema de Frobenius aplicado al sistema $\partial_iT = A_i^\wedge T$.

*Contraejemplo:* $A_1 = (0,0,0,\,0,0,1)$ (girar alrededor de $z$) y $A_2 = (1,0,0,\,0,0,0)$
(avanzar en $x$), constantes. Maurer–Cartan exigiría $[A_1,A_2] = 0$, pero
$[A_1,A_2] = (\hat z\times\hat x, 0) = (0,1,0,\,0,0,0)\ne0$. No existe ninguna $T(\theta_1,\theta_2)$
cuyos «twists articulares» sean siempre esos dos.

**d)** En un manipulador, las columnas de $J_s$ son, por construcción, derivadas de la aplicación
$\theta\mapsto T(\theta)$. Cumplen Maurer–Cartan idénticamente, y los corchetes
$[J_{s,i},J_{s,j}]$ quedan «absorbidos» por la variación de las columnas, $\partial_iJ_{s,j}$. No
generan direcciones nuevas: la herramienta se mueve en la imagen de $T$, una subvariedad de
dimensión $\le n$. Es un sistema **holónomo**: las restricciones de velocidad se integran a
restricciones de posición.

El uniciclo de la Fase 1 tiene como campos de entrada los twists del cuerpo constantes
$g_1 = (1,0,0)$ (avanzar) y $g_2 = (0,0,1)$ (girar), en el orden $(\rho_x,\rho_y,\theta)$ de
$\mathfrak{se}(2)$. Su corchete es un desplazamiento lateral que no está en
$\mathrm{span}\{g_1,g_2\}$ (Fase 1, ejercicio 13). Ninguna reparametrización
$T(s_1,s_2)$ los tiene como derivadas parciales, y la distribución no es involutiva. El contraejemplo
de (c) es la versión en $SE(3)$ del mismo hecho.

- Frobenius: no existe una superficie integral; el robot no queda confinado a una subvariedad de
  dimensión 2.
- Chow–Rashevskii: con dos entradas alcanza un entorno de dimensión 3 de $SE(2)$.

El manipulador, con $n$ entradas, alcanza a lo sumo $n$ dimensiones; el uniciclo, con 2, alcanza 3.
La frontera entre holónomo y no holónomo es exactamente si se cumple o no la condición de
Maurer–Cartan/involutividad.

**Verificación:** `test_ej13_maurer_cartan_espacial_y_cuerpo`, `test_ej13_contraejemplo_no_integrable`.

---

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)
