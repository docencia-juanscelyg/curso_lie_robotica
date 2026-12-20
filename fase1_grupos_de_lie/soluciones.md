# Fase 1 — Soluciones

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)

> **Convenciones:** notación de Solà et al. (2018); perturbación por la derecha,
> $X\oplus\tau = X\,\mathrm{Exp}(\tau)$, $Y\ominus X = \mathrm{Log}(X^{-1}Y)$. Orden del vector
> tangente: $SE(2)$: $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$: $\tau = (\boldsymbol\rho,\boldsymbol\theta)$.
> Corchete de campos: $[f,g] = \frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$.
> Notación auxiliar: $E = [1]_\times = \begin{bmatrix}0&-1\\1&0\end{bmatrix}$, con $E^2 = -I$ y
> $ER = RE$ para todo $R\in SO(2)$.

Cada solución termina con un apartado **Verificación** que indica qué test de
[`tests/test_soluciones_fase1.py`](../tests/test_soluciones_fase1.py) la comprueba, simbólicamente
(SymPy) o numéricamente (NumPy). Los jacobianos se verifican además con diferencias finitas en
[`tests/test_grupos.py`](../tests/test_grupos.py).

---

## <a id="ej1"></a>Ejercicio 1 — Axiomas de grupo y estructura de variedad

[← Ver el enunciado](ejercicios.md#ej1)

**a) $SO(3)$ es un grupo.**

- *Clausura:* si $R_1, R_2\in SO(3)$, $(R_1R_2)^\top(R_1R_2) = R_2^\top(R_1^\top R_1)R_2 = R_2^\top R_2 = I$
  y $\det(R_1R_2) = \det R_1\det R_2 = 1$.
- *Identidad:* $I^\top I = I$, $\det I = 1$.
- *Inverso:* de $R^\top R = I$ se sigue que $R$ es invertible con $R^{-1} = R^\top$, y
  $R^\top\in SO(3)$ porque $(R^\top)^\top R^\top = RR^\top = I$ (una inversa por la izquierda de una
  matriz cuadrada lo es también por la derecha) y $\det R^\top = \det R = 1$.
- *Asociatividad:* la hereda del producto de matrices.

**b) $SE(3)$ es un grupo.** Multiplicando por bloques,

$$
\begin{bmatrix}R_1&t_1\\0&1\end{bmatrix}\begin{bmatrix}R_2&t_2\\0&1\end{bmatrix} = \begin{bmatrix}R_1R_2 & R_1t_2 + t_1\\0&1\end{bmatrix}.
$$

Como $R_1R_2\in SO(3)$ por (a) y $R_1t_2+t_1\in\mathbb{R}^3$, el producto está en $SE(3)$
(clausura). La identidad es $I_4$. Para la inversa buscamos $\begin{bmatrix}R'&t'\\0&1\end{bmatrix}$
con $RR' = I$ y $Rt' + t = 0$, es decir,

$$
X^{-1} = \begin{bmatrix}R^\top & -R^\top t\\0&1\end{bmatrix}\in SE(3).
$$

La asociatividad, de nuevo, la hereda del producto de matrices.

**c) $SO(3)$ es una variedad de dimensión 3.** $F(R) = R^\top R - I$ es simétrica, así que
$F:\mathbb{R}^{9}\to\mathrm{Sym}(3)\cong\mathbb{R}^6$. Su diferencial es

$$
DF(R)[H] = \frac{d}{d\varepsilon}\big((R+\varepsilon H)^\top(R+\varepsilon H) - I\big)\Big|_{\varepsilon=0} = H^\top R + R^\top H .
$$

Dado $S\in\mathrm{Sym}(3)$ cualquiera, tomamos $H = \frac12 RS$. Si $R^\top R = I$:
$H^\top R + R^\top H = \frac12 S^\top R^\top R + \frac12 R^\top RS = \frac12 S + \frac12 S = S$.
Luego $DF(R)$ es suprayectiva en cada punto de $F^{-1}(0) = O(3)$ y, por el teorema del valor
regular, $O(3)$ es una variedad de dimensión $9-6 = 3$. $SO(3)$ es la parte de $O(3)$ con
$\det = +1$; como $\det$ es continua y solo vale $\pm1$ en $O(3)$, $SO(3)$ es abierta en $O(3)$ y
tiene la misma dimensión, 3.

El producto es polinómico en las entradas y la inversa es la transposición, que es lineal: ambos son
suaves. Por tanto $SO(3)$ es un grupo de Lie. Como subproducto, el espacio tangente en la identidad
es $\ker DF(I) = \{H : H^\top + H = 0\}$, que es el resultado del ejercicio 2.

**d) No es conmutativo.** Con $R_x$ y $R_z$ giros de $90^\circ$ alrededor de $x$ y de $z$:
$R_xR_z\,e_1 = R_x e_2 = e_3$, mientras que $R_zR_x\,e_1 = R_z e_1 = e_2$. Luego $R_xR_z\ne R_zR_x$.

**Verificación:** `test_ej1_axiomas_y_no_conmutatividad` (numérica, rotaciones aleatorias y el
contraejemplo) y `test_ej1_diferencial_suprayectiva` (rango 6 de $DF(R)$ con SymPy).

---

## <a id="ej2"></a>Ejercicio 2 — $\mathfrak{so}(3)$ y el producto vectorial

[← Ver el enunciado](ejercicios.md#ej2)

**a)** Derivando $R(t)^\top R(t) = I$: $\dot R^\top R + R^\top\dot R = 0$. En $t=0$, $R = I$ y queda
$\dot R(0)^\top + \dot R(0) = 0$.

**b)** Si $A^\top = -A$, entonces $\exp(tA)^\top = \exp(tA^\top) = \exp(-tA) = \exp(tA)^{-1}$,
luego $\exp(tA)$ es ortogonal. Además $\det\exp(tA) = e^{t\operatorname{tr}A} = e^0 = 1$. Por tanto
$t\mapsto\exp(tA)$ es una curva en $SO(3)$ con velocidad $A$ en $t=0$, y toda antisimétrica es
tangente. Con (a), $T_ISO(3)$ es exactamente el espacio de las antisimétricas (de dimensión 3,
coherente con el ejercicio 1).

**c)** Para todo $v$:

$$
[\boldsymbol\omega_1^\wedge,\boldsymbol\omega_2^\wedge]v = \boldsymbol\omega_1\times(\boldsymbol\omega_2\times v) - \boldsymbol\omega_2\times(\boldsymbol\omega_1\times v).
$$

La identidad de Jacobi del producto vectorial,
$\mathbf a\times(\mathbf b\times\mathbf c) + \mathbf b\times(\mathbf c\times\mathbf a) + \mathbf c\times(\mathbf a\times\mathbf b) = 0$,
con $\mathbf a = \boldsymbol\omega_1$, $\mathbf b = \boldsymbol\omega_2$, $\mathbf c = v$, da

$$
\boldsymbol\omega_1\times(\boldsymbol\omega_2\times v) - \boldsymbol\omega_2\times(\boldsymbol\omega_1\times v)
= \boldsymbol\omega_1\times(\boldsymbol\omega_2\times v) + \boldsymbol\omega_2\times(v\times\boldsymbol\omega_1)
= -v\times(\boldsymbol\omega_1\times\boldsymbol\omega_2) = (\boldsymbol\omega_1\times\boldsymbol\omega_2)\times v .
$$

Como vale para todo $v$, $[\boldsymbol\omega_1^\wedge,\boldsymbol\omega_2^\wedge] = (\boldsymbol\omega_1\times\boldsymbol\omega_2)^\wedge$.

**d)** Por definición $\mathrm{ad}_{\boldsymbol\omega_1}\boldsymbol\omega_2 = [\boldsymbol\omega_1^\wedge,\boldsymbol\omega_2^\wedge]^\vee = \boldsymbol\omega_1\times\boldsymbol\omega_2 = \boldsymbol\omega_1^\wedge\boldsymbol\omega_2$,
luego $\mathrm{ad}_{\boldsymbol\omega} = \boldsymbol\omega^\wedge$. El álgebra
$(\mathfrak{so}(3), [\cdot,\cdot])$ es isomorfa a $(\mathbb{R}^3, \times)$.

**Verificación:** `test_ej2_corchete_es_producto_vectorial` (simbólica, SymPy).

---

## <a id="ej3"></a>Ejercicio 3 — $SO(2)$ y los ángulos

[← Ver el enunciado](ejercicios.md#ej3)

**a)** Las columnas de $R$ son ortonormales. La primera es unitaria, así que es
$(\cos\theta,\sin\theta)$ para algún $\theta$. La segunda es unitaria y ortogonal a la primera:
$\pm(-\sin\theta,\cos\theta)$. Con el signo $-$, $\det R = -1$; luego $R = R(\theta)$.

**b)** Como $E^2 = -I$, las potencias son $E^{2m} = (-1)^mI$ y $E^{2m+1} = (-1)^mE$:

$$
\exp(\theta E) = \sum_m\frac{(-1)^m\theta^{2m}}{(2m)!}I + \sum_m\frac{(-1)^m\theta^{2m+1}}{(2m+1)!}E = \cos\theta\,I + \sin\theta\,E = R(\theta).
$$

**c)** $R(\alpha)R(\beta) = \exp(\alpha E)\exp(\beta E) = \exp((\alpha+\beta)E) = R(\alpha+\beta)$,
porque $\alpha E$ y $\beta E$ conmutan. Luego el grupo es abeliano. Entonces:

- $R\,\mathrm{Exp}(\theta)R^{-1} = \mathrm{Exp}(\theta)$, así que $\mathrm{Ad}_R = 1$.
- $\mathrm{Exp}(\theta+\delta) = \mathrm{Exp}(\theta)\mathrm{Exp}(\delta)$ exactamente, así que
  $J_r = J_l = 1$.

**d)** $\theta_2\ominus\theta_1 = \mathrm{Log}(R(\theta_1)^\top R(\theta_2)) = \mathrm{Log}(R(\theta_2-\theta_1)) = \mathrm{wrap}(\theta_2-\theta_1)$,
la diferencia reducida a $(-\pi,\pi]$. Para promediar, se elige un punto de referencia y se promedian
las diferencias en el tangente: con $\theta_1 = 179^\circ$, $\theta_2\ominus\theta_1 = \mathrm{wrap}(-358^\circ) = 2^\circ$,
y la media es $\theta_1\oplus\frac12(2^\circ) = 180^\circ$. La media aritmética ($0^\circ$) falla
porque trata el ángulo como un número real; en el tangente la resta respeta la periodicidad.

**Verificación:** `test_ej3_so2`.

---

## <a id="ej4"></a>Ejercicio 4 — Fórmula de Rodrigues

[← Ver el enunciado](ejercicios.md#ej4)

**a)** Para todo $v$: $\mathbf u^\wedge\mathbf u^\wedge v = \mathbf u\times(\mathbf u\times v) = \mathbf u(\mathbf u^\top v) - v(\mathbf u^\top\mathbf u) = (\mathbf u\mathbf u^\top - I)v$.
Entonces $(\mathbf u^\wedge)^3 = \mathbf u^\wedge(\mathbf u\mathbf u^\top - I) = -\mathbf u^\wedge$,
porque $\mathbf u^\wedge\mathbf u = \mathbf u\times\mathbf u = 0$. Multiplicando por $\theta^3$:
$(\boldsymbol\theta^\wedge)^3 = -\theta^2\boldsymbol\theta^\wedge$.

**b)** Por inducción, para $k\ge0$,
$(\boldsymbol\theta^\wedge)^{2k+1} = (-1)^k\theta^{2k}\boldsymbol\theta^\wedge$ y
$(\boldsymbol\theta^\wedge)^{2k+2} = (-1)^k\theta^{2k}(\boldsymbol\theta^\wedge)^2$. Separando la
serie en potencias impares y pares:

$$
\exp(\boldsymbol\theta^\wedge) = I + \underbrace{\Big(\sum_{k\ge0}\frac{(-1)^k\theta^{2k}}{(2k+1)!}\Big)}_{\sin\theta/\theta}\boldsymbol\theta^\wedge + \underbrace{\Big(\sum_{k\ge0}\frac{(-1)^k\theta^{2k}}{(2k+2)!}\Big)}_{(1-\cos\theta)/\theta^2}(\boldsymbol\theta^\wedge)^2 .
$$

Las dos series se reconocen multiplicando por $\theta$ y por $\theta^2$: son
$\sin\theta = \sum(-1)^k\theta^{2k+1}/(2k+1)!$ y $1-\cos\theta = \sum(-1)^k\theta^{2k+2}/(2k+2)!$.
En términos del eje: $\mathrm{Exp}(\theta\mathbf u) = I + \sin\theta\,\mathbf u^\wedge + (1-\cos\theta)(\mathbf u^\wedge)^2$.

**c)** $\mathbf u^\wedge\mathbf u = 0$, así que $\mathrm{Exp}(\boldsymbol\theta)\mathbf u = \mathbf u$:
el eje de giro queda fijo. $\mathrm{Exp}(\theta\mathbf u)$ es el giro de ángulo $\theta$ alrededor de
$\mathbf u$.

**d)** $\operatorname{tr}\mathbf u^\wedge = 0$ y $\operatorname{tr}(\mathbf u^\wedge)^2 = \operatorname{tr}(\mathbf u\mathbf u^\top) - 3 = -2$,
así que $\operatorname{tr}R = 3 - 2(1-\cos\theta) = 1 + 2\cos\theta$. Como $(\mathbf u^\wedge)^2$ es
simétrica y $\mathbf u^\wedge$ antisimétrica, $R - R^\top = 2\sin\theta\,\mathbf u^\wedge$. Luego

$$
\cos\theta = \tfrac12(\operatorname{tr}R - 1),\qquad \sin\theta\,\mathbf u = \tfrac12(R-R^\top)^\vee,\qquad
\mathrm{Log}(R) = \frac{\theta}{2\sin\theta}(R-R^\top)^\vee .
$$

- Si $\theta\to0$, el cociente $\theta/\sin\theta\to1$ pero se evalúa con cancelación; se usa su
  serie de Taylor (o, como en `lielib`, $1/\mathrm{sinc}\,\theta$).
- Si $\theta\to\pi$, $\sin\theta\to0$ y $R - R^\top\to0$: el eje no se puede recuperar de la parte
  antisimétrica. Se obtiene de la simétrica,
  $\frac12(R+R^\top) - \cos\theta\,I = (1-\cos\theta)\mathbf u\mathbf u^\top$, tomando la columna de
  mayor norma, y el signo de $\mathbf u$ se fija con la parte antisimétrica (en $\theta=\pi$ exacto
  ambos signos son válidos: $\pi\mathbf u$ y $-\pi\mathbf u$ dan el mismo giro). Calcular $\theta$ con
  $\mathrm{atan2}(\sin\theta,\cos\theta)$ en lugar de $\arccos$ evita además la pérdida de
  precisión de $\arccos$ cerca de $\pm1$.

**Verificación:** `test_ej4_rodrigues` (simbólica: $(\mathbf u^\wedge)^3 = -\mathbf u^\wedge$ con
$\|\mathbf u\|=1$ y coincidencia de las series de coeficientes) y `test_ej4_log_traza`.

---

## <a id="ej5"></a>Ejercicio 5 — Exp y Log en $SE(2)$

[← Ver el enunciado](ejercicios.md#ej5)

**a)** Por inducción, para $k\ge1$,

$$
(\tau^\wedge)^k = \begin{bmatrix}(\theta E)^k & (\theta E)^{k-1}\rho\\0&0\end{bmatrix}.
$$

(Para $k=1$ es la definición; si vale para $k$, multiplicando por $\tau^\wedge$ a la derecha el bloque
superior derecho es $(\theta E)^k\rho$.) Sumando la serie de la exponencial:

$$
\exp(\tau^\wedge) = \begin{bmatrix}\exp(\theta E) & \sum_{k\ge1}\frac{(\theta E)^{k-1}}{k!}\rho\\0&1\end{bmatrix}
= \begin{bmatrix}R(\theta) & V(\theta)\rho\\0&1\end{bmatrix},\qquad V(\theta) = \sum_{j\ge0}\frac{(\theta E)^j}{(j+1)!}.
$$

**b)** *Por la serie.* Con $E^{2m} = (-1)^mI$ y $E^{2m+1} = (-1)^mE$:

$$
V = \sum_m\frac{(-1)^m\theta^{2m}}{(2m+1)!}I + \sum_m\frac{(-1)^m\theta^{2m+1}}{(2m+2)!}E = \frac{\sin\theta}{\theta}I + \frac{1-\cos\theta}{\theta}E .
$$

*Por la integral.* $\int_0^1 R(s\theta)\,ds = \int_0^1(\cos s\theta\,I + \sin s\theta\,E)\,ds = \frac{\sin\theta}{\theta}I + \frac{1-\cos\theta}{\theta}E$.
Ambas coinciden porque $\int_0^1\frac{(s\theta E)^j}{j!}ds = \frac{(\theta E)^j}{(j+1)!}$.

*Interpretación.* Moviéndose con velocidad constante $\tau$ durante $s\in[0,1]$, la orientación en el
instante $s$ es $R(s\theta)$ y la velocidad lineal en el mundo es $R(s\theta)\rho$. El desplazamiento
total es $\int_0^1 R(s\theta)\rho\,ds = V(\theta)\rho$: la cuerda del arco recorrido.

**c)** Con $a = \frac{\sin\theta}\theta$ y $b = \frac{1-\cos\theta}\theta$,
$V = \begin{bmatrix}a&-b\\b&a\end{bmatrix}$, $\det V = a^2+b^2$ y
$V^{-1} = \frac1{a^2+b^2}\begin{bmatrix}a&b\\-b&a\end{bmatrix}$. Simplificando,
$a^2+b^2 = \frac{2(1-\cos\theta)}{\theta^2}$, y

$$
V(\theta)^{-1} = \frac\theta2\begin{bmatrix}\cot\frac\theta2 & 1\\-1&\cot\frac\theta2\end{bmatrix}.
$$

$V$ es invertible salvo si $\cos\theta = 1$ con $\theta\ne0$, es decir, $\theta = 2\pi k$, $k\ne0$;
nunca en el dominio principal $(-\pi,\pi]$ (en $\theta = 0$, $V = I$ por continuidad). El
logaritmo es

$$
\mathrm{Log}\begin{bmatrix}R&t\\0&1\end{bmatrix} = \begin{bmatrix}V(\theta)^{-1}t\\\theta\end{bmatrix},\qquad\theta = \mathrm{atan2}(R_{21},R_{11}).
$$

**d)** Para $(1,1,\pi/2)$: $\theta = \pi/2$, $\cot\frac\pi4 = 1$ y
$V^{-1} = \frac\pi4\begin{bmatrix}1&1\\-1&1\end{bmatrix}$, así que
$\rho = \frac\pi4(2, 0) = (\pi/2, 0)$ y $\mathrm{Log} = (\pi/2, 0, \pi/2)$.

Interpretación: avanzando $\pi/2$ metros hacia delante (sin componente lateral) mientras se gira
$\pi/2$ radianes de forma uniforme, el robot recorre un cuarto de circunferencia de radio 1
(longitud $\pi/2$) y llega a $(1,1)$ mirando hacia $+y$. Las coordenadas $(1,1,\pi/2)$ y el vector
tangente $(\pi/2, 0, \pi/2)$ describen la misma pose, pero son cosas distintas.

**Verificación:** `test_ej5_V_integral_y_serie`, `test_ej5_V_inversa` (simbólicas) y
`test_ej5_log_ejemplo` (numérica).

---

## <a id="ej6"></a>Ejercicio 6 — La adjunta

[← Ver el enunciado](ejercicios.md#ej6)

**a)** Con $X = \begin{bmatrix}R&t\\0&1\end{bmatrix}$ y $\tau^\wedge = \begin{bmatrix}\theta E&\rho\\0&0\end{bmatrix}$:

$$
X\tau^\wedge X^{-1} = \begin{bmatrix}R\theta E & R\rho\\0&0\end{bmatrix}\begin{bmatrix}R^\top & -R^\top t\\0&1\end{bmatrix}
= \begin{bmatrix}\theta\,RER^\top & -\theta RER^\top t + R\rho\\0&0\end{bmatrix}.
$$

En el plano $RER^\top = E$, así que la parte de rotación es $\theta$ y la de traslación
$R\rho - \theta Et$. Por tanto

$$
\mathrm{Ad}_X\begin{bmatrix}\rho\\\theta\end{bmatrix} = \begin{bmatrix}R\rho - Et\,\theta\\\theta\end{bmatrix}
\quad\Longrightarrow\quad
\mathrm{Ad}_X = \begin{bmatrix}R & -Et\\0&1\end{bmatrix} = \begin{bmatrix}R & \begin{smallmatrix}t_y\\-t_x\end{smallmatrix}\\0&1\end{bmatrix}.
$$

**b)** Para todo $v$:
$R\boldsymbol\omega^\wedge R^\top v = R(\boldsymbol\omega\times R^\top v) = (R\boldsymbol\omega)\times(RR^\top v) = (R\boldsymbol\omega)\times v$,
usando que una rotación conserva el producto vectorial: $R(\mathbf a\times\mathbf b) = (R\mathbf a)\times(R\mathbf b)$
(cierto porque $R$ es ortogonal con $\det R = 1$).

**c)** Como en (a),

$$
X\tau^\wedge X^{-1} = \begin{bmatrix}R\boldsymbol\theta^\wedge R^\top & -R\boldsymbol\theta^\wedge R^\top t + R\boldsymbol\rho\\0&0\end{bmatrix}
= \begin{bmatrix}(R\boldsymbol\theta)^\wedge & R\boldsymbol\rho - (R\boldsymbol\theta)\times t\\0&0\end{bmatrix}.
$$

Como $-(R\boldsymbol\theta)\times t = t\times R\boldsymbol\theta = t^\wedge R\boldsymbol\theta$, y
$X\mathrm{Exp}(\tau)X^{-1} = \exp(X\tau^\wedge X^{-1})$:

$$
\mathrm{Ad}_X\begin{bmatrix}\boldsymbol\rho\\\boldsymbol\theta\end{bmatrix} = \begin{bmatrix}R\boldsymbol\rho + t^\wedge R\boldsymbol\theta\\R\boldsymbol\theta\end{bmatrix},
\qquad
\mathrm{Ad}_X = \begin{bmatrix}R & t^\wedge R\\0&R\end{bmatrix}.
$$

**d)** Con $XY = (R_XR_Y,\ R_Xt_Y + t_X)$:

$$
\mathrm{Ad}_X\mathrm{Ad}_Y = \begin{bmatrix}R_XR_Y & -R_XEt_Y - Et_X\\0&1\end{bmatrix} = \begin{bmatrix}R_XR_Y & -E(R_Xt_Y + t_X)\\0&1\end{bmatrix} = \mathrm{Ad}_{XY},
$$

usando $R_XE = ER_X$.

**Verificación:** `test_ej6_adjunta_se2_simbolica` (SymPy), `test_ej6_adjunta_se3` y
`test_ej6_homomorfismo` (numéricas).

---

## <a id="ej7"></a>Ejercicio 7 — Perturbación local frente a global

[← Ver el enunciado](ejercicios.md#ej7)

**a)** Insertando $X^{-1}X$ y usando $X\exp(A)X^{-1} = \exp(XAX^{-1})$ (que sale de la serie,
porque $(XAX^{-1})^k = XA^kX^{-1}$):

$$
X\,\mathrm{Exp}(\tau) = \big(X\,\mathrm{Exp}(\tau)X^{-1}\big)X = \exp(X\tau^\wedge X^{-1})\,X = \mathrm{Exp}(\mathrm{Ad}_X\tau)\,X .
$$

**b)** $X = (1,1,\pi/2)$: $R = R(\pi/2)$, $t = (1,1)$ y
$\mathrm{Ad}_X = \begin{bmatrix}0&-1&1\\1&0&-1\\0&0&1\end{bmatrix}$.

- (i) $\mathrm{Ad}_X(0{,}1,0,0) = (0, 0{,}1, 0)$. El robot mira hacia $+y$, así que avanzar en su
  marco equivale a trasladarse $0{,}1$ en $+y$ en el marco del mundo.
- (ii) $\mathrm{Ad}_X(0,0,\delta) = (\delta, -\delta, \delta)$. Un giro global
  $\mathrm{Exp}(\tau_g)X$ gira **alrededor del origen del mundo**, lo que movería al robot. Para
  equivaler a girar sobre sí mismo hay que añadir una traslación que lo devuelva a su sitio; a primer
  orden, la de un punto en $(1,1)$ girando $-\delta$ alrededor del origen: $(\delta, -\delta)$.

**c)** Si $X = \bar X\,\mathrm{Exp}(\tau) = \mathrm{Exp}(\mathrm{Ad}_{\bar X}\tau)\bar X$, la
perturbación global es $\tau_g = \mathrm{Ad}_{\bar X}\tau$, lineal en $\tau$, y

$$
\Sigma_g = \mathrm{Ad}_{\bar X}\,\Sigma\,\mathrm{Ad}_{\bar X}^\top .
$$

**Verificación:** `test_ej7_local_global`.

---

## <a id="ej8"></a>Ejercicio 8 — Jacobianos de los bloques elementales en $SE(2)$

[← Ver el enunciado](ejercicios.md#ej8)

La técnica es siempre la misma: perturbar por la derecha, reescribir el resultado como
$f(X)\,\mathrm{Exp}(\text{algo})$ y leer el coeficiente de la perturbación.

**a) Inversa.**
$(X\mathrm{Exp}(\tau))^{-1} = \mathrm{Exp}(-\tau)X^{-1} = X^{-1}\big(X\mathrm{Exp}(-\tau)X^{-1}\big) = X^{-1}\mathrm{Exp}(-\mathrm{Ad}_X\tau)$,
luego

$$
\frac{DX^{-1}}{DX} = -\mathrm{Ad}_X = \begin{bmatrix}-R & Et\\0&-1\end{bmatrix} = \begin{bmatrix}-R & \begin{smallmatrix}-t_y\\t_x\end{smallmatrix}\\0&-1\end{bmatrix}.
$$

**b) Composición.**
$X\mathrm{Exp}(\tau)Y = XY\big(Y^{-1}\mathrm{Exp}(\tau)Y\big) = XY\,\mathrm{Exp}(\mathrm{Ad}_{Y^{-1}}\tau)$,
luego $\frac{D(XY)}{DX} = \mathrm{Ad}_{Y^{-1}} = \mathrm{Ad}_Y^{-1}$. Respecto a $Y$,
$XY\mathrm{Exp}(\tau)$ ya está en la forma buscada: $\frac{D(XY)}{DY} = I$. Con
$Y^{-1} = (R_Y^\top, -R_Y^\top t_Y)$ y la fórmula del ejercicio 6:

$$
\mathrm{Ad}_Y^{-1} = \begin{bmatrix}R_Y^\top & ER_Y^\top t_Y\\0&1\end{bmatrix}.
$$

**c) Acción.** Con $\mathrm{Exp}(\tau) = I + \tau^\wedge + O(\tau^2)$:

$$
(X\mathrm{Exp}(\tau))\cdot p = R(I+\theta E)p + R\rho + t + O(\tau^2) = Rp + t + R\rho + \theta\,REp + O(\tau^2).
$$

El codominio es $\mathbb{R}^2$ (⊖ es la resta), así que
$\frac{Df}{DX} = \begin{bmatrix}R & REp\end{bmatrix}$ (columnas $\rho_x,\rho_y$ y $\theta$) y,
como $f$ es afín en $p$, $\frac{Df}{Dp} = R$.

**d) Regla de la cadena.** $h = g(Y,p)$ con $Y = X^{-1}$ y $g$ la acción. Con (a) y (c):

$$
\frac{Dh}{DX} = \frac{Dg}{DY}\frac{DY}{DX} = \begin{bmatrix}R^\top & R^\top Ep\end{bmatrix}\begin{bmatrix}-R & Et\\0&-1\end{bmatrix}
= \begin{bmatrix}-I & R^\top Et - R^\top Ep\end{bmatrix} = \begin{bmatrix}-I & -R^\top E(p - t)\end{bmatrix},
$$

y $\frac{Dh}{Dp} = R^\top$. Comprobación directa: $h = R^\top(p-t)$; perturbando,
$(I-\theta E)R^\top(p - t - R\rho) \approx R^\top(p-t) - \rho - \theta ER^\top(p-t)$, que coincide
(porque $ER^\top = R^\top E$). Este es el jacobiano del modelo de observación de landmarks del
notebook 04.

**Verificación:** `test_ej8_jacobianos_explicitos` (fórmulas explícitas frente a diferencias
finitas), además de `test_jac_inverse`, `test_jac_compose` y `test_jac_act` en `test_grupos.py`.

---

## <a id="ej9"></a>Ejercicio 9 — Propagación de covarianza por $X\oplus\tau$

[← Ver el enunciado](ejercicios.md#ej9)

**a)** Por la definición de $J_r$ (teoría, [§8.2](teoria/08_jacobianos.md#82-los-jacobianos-derecho-e-izquierdo-de-exp)):

$$
Y = X\,\mathrm{Exp}(\bar\tau + \delta) \approx X\,\mathrm{Exp}(\bar\tau)\,\mathrm{Exp}(J_r(\bar\tau)\delta) = \bar Y\oplus J_r(\bar\tau)\delta .
$$

La perturbación $\epsilon_Y = J_r(\bar\tau)\delta$ es lineal en una gaussiana, luego gaussiana con
media 0 y covarianza $J_r\Sigma_\tau J_r^\top$.

**b)** Ahora $Y = \bar X\,\mathrm{Exp}(\epsilon)\,\mathrm{Exp}(\bar\tau+\delta)$. Usando
$\mathrm{Exp}(\epsilon)\mathrm{Exp}(\bar\tau) = \mathrm{Exp}(\bar\tau)\mathrm{Exp}(\mathrm{Ad}_{\mathrm{Exp}(\bar\tau)}^{-1}\epsilon)$
(ejercicio 7 aplicado a $\mathrm{Exp}(-\bar\tau)$) y quedándonos a primer orden en $(\epsilon,\delta)$:

$$
Y \approx \bar X\,\mathrm{Exp}(\bar\tau)\,\mathrm{Exp}\big(\mathrm{Ad}_{\mathrm{Exp}(\bar\tau)}^{-1}\epsilon + J_r(\bar\tau)\delta\big).
$$

Con $\epsilon$ y $\delta$ independientes, las covarianzas se suman:

$$
\Sigma_Y = \mathrm{Ad}_{\mathrm{Exp}(\bar\tau)}^{-1}\Sigma_X\mathrm{Ad}_{\mathrm{Exp}(\bar\tau)}^{-\top} + J_r(\bar\tau)\,\Sigma_\tau\,J_r(\bar\tau)^\top .
$$

Los dos factores son los jacobianos de $X\oplus\tau$ respecto a $X$ y a $\tau$ (tabla del [§8.3](teoria/08_jacobianos.md#83-jacobianos-de-los-bloques-elementales)).

**c)** Si $\bar\tau = 0$, $\mathrm{Ad}_I = I$ y la incertidumbre de $X$ se copia sin cambios. Si
$\bar\tau$ es pequeño, $J_r(\bar\tau) = I - \frac12\mathrm{ad}_{\bar\tau} + O(\bar\tau^2)\approx I$ y
el ruido del incremento se suma casi tal cual. Lo que hace crecer y deformar la incertidumbre a lo
largo de una trayectoria es el primer término: $\mathrm{Ad}^{-1}$ mezcla el error de orientación con
el de posición (en $SE(2)$, su columna de traslación es $\propto\bar\tau$), y esa mezcla, acumulada,
produce la «banana».

**Verificación:** `test_ej9_propagacion_montecarlo` (Monte Carlo con $10^5$ muestras frente a la
fórmula de primer orden).

---

## <a id="ej10"></a>Ejercicio 10 — Por qué falla la gaussiana en $(x, y, \theta)$

[← Ver el enunciado](ejercicios.md#ej10)

**a)** La posición es $(L\cos\theta, L\sin\theta)$. Con $\theta\sim\mathcal N(0,\sigma^2)$,
$\mathbb E[\cos\theta] = e^{-\sigma^2/2}$, $\mathbb E[\sin\theta] = 0$,
$\mathbb E[\cos^2\theta] = \frac12(1+e^{-2\sigma^2})$ y $\mathbb E[\sin^2\theta] = \frac12(1-e^{-2\sigma^2})$.
Por tanto

$$
\mu = (L e^{-\sigma^2/2},\ 0),\qquad
\mathrm{Var}(x) = \tfrac{L^2}2(1-e^{-\sigma^2})^2,\qquad
\mathrm{Var}(y) = \tfrac{L^2}2(1-e^{-2\sigma^2}),\qquad
\mathrm{Cov}(x,y) = 0
$$

(la covarianza es nula por simetría impar). La media está a distancia $Le^{-\sigma^2/2} < L$ del
origen, pero **todas** las posiciones posibles están exactamente a distancia $L$: la media es
imposible. La distribución real vive en una curva (un arco de circunferencia), y la gaussiana
ajustada por momentos es una elipse que cubre una región sin probabilidad.

**b)** Con $\theta_k = \sum_{j\le k}n_j$ (paseo aleatorio del rumbo),

$$
x_N = d\sum_{k=1}^N\cos\theta_k,\qquad y_N = d\sum_{k=1}^N\sin\theta_k .
$$

$(x_N, y_N)$ es una función no lineal (senos y cosenos) de una gaussiana: no es gaussiana. El error
lateral crece como la suma de los errores de rumbo previos, y el error longitudinal se acorta con
$\cos\theta_k\le1$: la nube se dobla hacia atrás formando un arco.

**c)** En $SE(2)$, cada paso es $X_{k+1} = X_k\,\mathrm{Exp}(u_k)$. Por BCH, el producto de muchos
$\mathrm{Exp}$ con incrementos pequeños es $\mathrm{Exp}$ de una suma más correcciones de orden
superior, así que el error **en el tangente** es aproximadamente una suma de gaussianas, es decir,
casi gaussiano. Después, $\mathrm{Exp}$ lleva esa gaussiana al plano: las direcciones del tangente que
combinan rotación y avance se convierten en arcos (ejercicio 5b). La curvatura de la banana la pone
$\mathrm{Exp}$, no la distribución (Long et al., 2012, muestran que es gaussiana en coordenadas
exponenciales).

**d)** Una prueba de consistencia: ajustar ambos modelos a las muestras de Monte Carlo y calcular la
distancia de Mahalanobis al cuadrado de cada muestra, $d^2 = e^\top\Sigma^{-1}e$, con
$e = (x,y,\theta) - \mu$ en el modelo cartesiano y $e = X\ominus\bar X = \mathrm{Log}(\bar X^{-1}X)$
en el modelo de Lie. Si el modelo es correcto, $d^2\sim\chi^2_3$:
el porcentaje de muestras dentro del cuantil del 95 % debe ser cercano al 95 %, y el histograma de
$d^2$ debe seguir la densidad $\chi^2_3$. También se puede comparar visualmente el contorno de nivel
$3\sigma$ de cada modelo sobre la nube. El notebook 02 lo hace.

**Verificación:** `test_ej10_media_imposible` (Monte Carlo de la parte a).

---

## <a id="ej11"></a>Ejercicio 11 — Jacobiano derecho de $SO(3)$

[← Ver el enunciado](ejercicios.md#ej11)

**a)** Sea $Y(s) = \mathrm{Exp}(-s\tau)\,\mathrm{Exp}(s(\tau+\varepsilon\delta))$, con $Y(0) = I$.
Derivando (las dos exponenciales son de la forma $\exp(sA)$, con derivada $A\exp(sA)$):

$$
\dot Y = \mathrm{Exp}(-s\tau)\big(-\tau^\wedge + (\tau+\varepsilon\delta)^\wedge\big)\mathrm{Exp}(s(\tau+\varepsilon\delta))
= \varepsilon\,\mathrm{Exp}(-s\tau)\,\delta^\wedge\,\mathrm{Exp}(s\tau)\;Y(s)
= \varepsilon\,\big(\mathrm{Ad}_{\mathrm{Exp}(-s\tau)}\delta\big)^\wedge\,Y(s).
$$

(En el segundo paso se insertó $\mathrm{Exp}(s\tau)\mathrm{Exp}(-s\tau) = I$.) A primer orden en
$\varepsilon$, $Y(s) = I + \varepsilon\int_0^s(\mathrm{Ad}_{\mathrm{Exp}(-\sigma\tau)}\delta)^\wedge d\sigma + O(\varepsilon^2)$.
En $s = 1$:

$$
\mathrm{Exp}(\tau)^{-1}\mathrm{Exp}(\tau+\varepsilon\delta) = \mathrm{Exp}\Big(\varepsilon\int_0^1\mathrm{Ad}_{\mathrm{Exp}(-\sigma\tau)}d\sigma\;\delta\Big) + O(\varepsilon^2),
$$

que es la definición de $J_r(\tau)\delta$. Luego $J_r(\tau) = \int_0^1\mathrm{Ad}_{\mathrm{Exp}(-s\tau)}ds$.

**b)** En $SO(3)$, $\mathrm{Ad}_R = R$. Con $\boldsymbol\theta = \theta\mathbf u$ y Rodrigues:

$$
J_r = \int_0^1\big(I - \sin(s\theta)\,\mathbf u^\wedge + (1-\cos s\theta)(\mathbf u^\wedge)^2\big)ds
= I - \frac{1-\cos\theta}\theta\,\mathbf u^\wedge + \Big(1 - \frac{\sin\theta}\theta\Big)(\mathbf u^\wedge)^2 .
$$

Escribiendo $\mathbf u^\wedge = \boldsymbol\theta^\wedge/\theta$:
$J_r(\boldsymbol\theta) = I - \frac{1-\cos\theta}{\theta^2}\boldsymbol\theta^\wedge + \frac{\theta-\sin\theta}{\theta^3}(\boldsymbol\theta^\wedge)^2$.

**c)** $J_l$ se define con $\mathrm{Exp}(\tau+\delta)\approx\mathrm{Exp}(J_l\delta)\mathrm{Exp}(\tau)$.
Invirtiendo la definición de $J_r$ aplicada en $-\tau$:

$$
\mathrm{Exp}(\tau+\delta) = \mathrm{Exp}(-\tau-\delta)^{-1}\approx\big(\mathrm{Exp}(-\tau)\mathrm{Exp}(-J_r(-\tau)\delta)\big)^{-1} = \mathrm{Exp}(J_r(-\tau)\delta)\,\mathrm{Exp}(\tau),
$$

luego $J_l(\tau) = J_r(-\tau)$. En $SO(3)$, cambiar $\boldsymbol\theta$ por $-\boldsymbol\theta$
cambia el signo del término en $\boldsymbol\theta^\wedge$ y deja igual el de $(\boldsymbol\theta^\wedge)^2$;
como $\boldsymbol\theta^\wedge$ es antisimétrica y $(\boldsymbol\theta^\wedge)^2$ simétrica, eso es
transponer: $J_l = J_r^\top$.

**d)** Sea $W = \boldsymbol\theta^\wedge$, $\alpha = \frac{1-\cos\theta}{\theta^2}$,
$\beta = \frac{\theta-\sin\theta}{\theta^3}$, y busquemos $J_r^{-1} = I + \frac12W + \gamma W^2$.
Con $W^3 = -\theta^2W$ y $W^4 = -\theta^2W^2$:

$$
(I - \alpha W + \beta W^2)(I + \tfrac12W + \gamma W^2) = I + \big(\tfrac12 - \alpha - \theta^2(\tfrac\beta2 - \alpha\gamma)\big)W + \big(\gamma + \beta - \tfrac\alpha2 - \theta^2\beta\gamma\big)W^2 .
$$

El coeficiente de $W^2$ se anula si $\gamma(1-\theta^2\beta) = \frac\alpha2 - \beta$. Como
$1 - \theta^2\beta = \frac{\sin\theta}\theta$:

$$
\gamma = \frac\theta{\sin\theta}\Big(\frac{1-\cos\theta}{2\theta^2} - \frac{\theta-\sin\theta}{\theta^3}\Big)
= \frac1{\theta^2} - \frac{1+\cos\theta}{2\theta\sin\theta}.
$$

Con este $\gamma$, el coeficiente de $W$ también se anula: $(1-\cos\theta)\gamma = \frac{1-\cos\theta}{\theta^2} - \frac{\sin\theta}{2\theta}$,
y sustituyendo queda $\frac12 - \frac{\theta - \sin\theta}{2\theta} - \frac{\sin\theta}{2\theta} = 0$.
En $\theta\to0$, $\gamma\to\frac1{12}$ (serie en `lielib.utils.jr_inv_coeff`).

**Verificación:** `test_ej11_Jr_integral` (SymPy: la integral coincide con la forma cerrada),
`test_ej11_Jr_inversa` (SymPy) y los tests de diferencias finitas `test_Jr_diferencias_finitas`.

---

## <a id="ej12"></a>Ejercicio 12 — Fórmula de Baker–Campbell–Hausdorff

[← Ver el enunciado](ejercicios.md#ej12)

**a)** Con $\exp(A) = I + A + \frac12A^2 + O(3)$:

$$
\exp(A)\exp(B) = I + (A+B) + \tfrac12A^2 + AB + \tfrac12B^2 + O(3) =: I + Z.
$$

Con $\log(I+Z) = Z - \frac12Z^2 + O(Z^3)$ y $Z^2 = (A+B)^2 + O(3) = A^2 + AB + BA + B^2 + O(3)$:

$$
\log(\exp A\exp B) = A + B + \tfrac12A^2 + AB + \tfrac12B^2 - \tfrac12(A^2+AB+BA+B^2) + O(3) = A + B + \tfrac12(AB-BA) + O(3).
$$

Aplicando $\vee$: $\mathrm{Log}(\mathrm{Exp}(a)\mathrm{Exp}(b)) = a + b + \frac12\mathrm{ad}_ab + O(3)$.

**b)**
- *$SO(3)$:* con $a = \varepsilon e_x$, $b = \varepsilon e_y$, $\frac12[a,b] = \frac{\varepsilon^2}2e_z$.
  Girar alrededor de $x$ y luego de $y$ equivale, a segundo orden, al giro suma más un giro
  residual alrededor de $z$. Por eso los ángulos de Euler pequeños «casi» conmutan pero no del todo.
- *$SE(2)$:* con $a = \varepsilon E_1$ (avanzar) y $b = \varepsilon E_3$ (girar),
  $[E_1,E_3] = -E_2$ (ejercicio 13), y el término $-\frac{\varepsilon^2}2E_2$ es un desplazamiento
  **lateral**: avanzar y luego girar no deja al robot en el mismo sitio que girar y luego avanzar.

**c)** Aplicando (a) dos veces: $\mathrm{Exp}(\varepsilon a)\mathrm{Exp}(\varepsilon b) = \mathrm{Exp}(\varepsilon(a+b) + \frac{\varepsilon^2}2[a,b] + O(\varepsilon^3))$
y $\mathrm{Exp}(-\varepsilon a)\mathrm{Exp}(-\varepsilon b) = \mathrm{Exp}(-\varepsilon(a+b) + \frac{\varepsilon^2}2[a,b] + O(\varepsilon^3))$.
Componiendo ambos con (a) otra vez, los términos de primer orden se cancelan y el corchete entre
ellos es $O(\varepsilon^3)$:

$$
\mathrm{Exp}(\varepsilon a)\mathrm{Exp}(\varepsilon b)\mathrm{Exp}(-\varepsilon a)\mathrm{Exp}(-\varepsilon b) = \mathrm{Exp}(\varepsilon^2[a,b] + O(\varepsilon^3)).
$$

**d)** Para $\varepsilon\in\{10^{-1}, 10^{-1.5}, \dots, 10^{-3}\}$ y $a, b$ fijos, se calcula el
error $e_k(\varepsilon) = \|\mathrm{Log}(\mathrm{Exp}(\varepsilon a)\mathrm{Exp}(\varepsilon b)) - \mathrm{BCH}_k(\varepsilon a,\varepsilon b)\|$
con $\mathrm{BCH}_1 = a+b$, $\mathrm{BCH}_2 = \mathrm{BCH}_1 + \frac12[a,b]$ y
$\mathrm{BCH}_3 = \mathrm{BCH}_2 + \frac1{12}([a,[a,b]]+[b,[b,a]])$. La pendiente de
$\log e_k$ frente a $\log\varepsilon$ debe ser $k+1$: 2, 3 y 4.

**Verificación:** `test_ej12_bch_ordenes` (pendientes ajustadas por mínimos cuadrados en $SO(3)$ y
$SE(2)$) y `test_ej12_conmutador_de_grupo`.

---

## <a id="ej13"></a>Ejercicio 13 — Puente: los corchetes del uniciclo

[← Ver el enunciado](ejercicios.md#ej13)

**a)** $g_1 = (\cos\theta, \sin\theta, 0)$, $g_2 = (0,0,1)$. Sus jacobianos:
$\frac{\partial g_1}{\partial q} = \begin{bmatrix}0&0&-\sin\theta\\0&0&\cos\theta\\0&0&0\end{bmatrix}$,
$\frac{\partial g_2}{\partial q} = 0$. Entonces

$$
g_3 := [g_1,g_2] = \frac{\partial g_2}{\partial q}g_1 - \frac{\partial g_1}{\partial q}g_2 = -\begin{bmatrix}-\sin\theta\\\cos\theta\\0\end{bmatrix} = \begin{bmatrix}\sin\theta\\-\cos\theta\\0\end{bmatrix}.
$$

Con $\frac{\partial g_3}{\partial q} = \begin{bmatrix}0&0&\cos\theta\\0&0&\sin\theta\\0&0&0\end{bmatrix}$:

- $[g_1, g_3] = \frac{\partial g_3}{\partial q}g_1 - \frac{\partial g_1}{\partial q}g_3 = 0 - 0 = 0$
  (ambas tienen componente $\theta$ nula).
- $[g_2, g_3] = \frac{\partial g_3}{\partial q}g_2 - 0 = (\cos\theta, \sin\theta, 0) = g_1$.

**b)** Con $E_1 = (1,0,0)^\wedge$, $E_2 = (0,1,0)^\wedge$, $E_3 = (0,0,1)^\wedge$ y
$\mathrm{ad}_\tau$ de $\mathfrak{se}(2)$ (teoría, [§4.4](teoria/04_tangente_algebra.md#44-el-corchete-de-lie-de-matrices)):

- $[E_1,E_3] = (\mathrm{ad}_{e_1}e_3)^\wedge$, con $\mathrm{ad}_{e_1} = \begin{bmatrix}0&0&0\\0&0&-1\\0&0&0\end{bmatrix}$:
  $\mathrm{ad}_{e_1}e_3 = (0,-1,0)$, así que $[E_1,E_3] = -E_2$.
- $[E_1, -E_2] = -(\mathrm{ad}_{e_1}e_2)^\wedge = 0$: las traslaciones conmutan.
- $[E_3, -E_2] = -(\mathrm{ad}_{e_3}e_2)^\wedge$, con $\mathrm{ad}_{e_3} = \begin{bmatrix}0&-1&0\\1&0&0\\0&0&0\end{bmatrix}$:
  $\mathrm{ad}_{e_3}e_2 = (-1,0,0)$, así que $[E_3,-E_2] = E_1$.

**c)** El campo invariante por la izquierda de $A = (a_x,a_y,a_\theta)^\wedge$ es $\tilde A(X) = XA$;
en coordenadas $(x,y,\theta)$ su parte de traslación es $R(\theta)(a_x,a_y)$ y su parte de rotación
$a_\theta$. Así:

| Elemento de $\mathfrak{se}(2)$ | Campo invariante por la izquierda | Campo de (a) |
|---|---|---|
| $E_1$ | $(\cos\theta,\sin\theta,0)$ | $g_1$ |
| $E_3$ | $(0,0,1)$ | $g_2$ |
| $[E_1,E_3] = -E_2$ | $-R(\theta)(0,1) = (\sin\theta,-\cos\theta,0)$ | $[g_1,g_2]$ |
| $[E_1,[E_1,E_3]] = 0$ | $0$ | $[g_1,[g_1,g_2]]$ |
| $[E_3,[E_1,E_3]] = E_1$ | $(\cos\theta,\sin\theta,0)$ | $[g_2,[g_1,g_2]]$ |

Es la proposición del [§12.2](teoria/12_puente_campos.md#122-campos-invariantes-por-la-izquierda) en un caso concreto: $[\tilde A,\tilde B] = \widetilde{[A,B]}$ con la
convención de Isidori. El álgebra de Lie generada por $g_1, g_2$ es de dimensión 3, cerrada
($\{g_1,g_2,g_3\}$ con $[g_1,g_2]=g_3$, $[g_1,g_3]=0$, $[g_2,g_3]=g_1$) e isomorfa a $\mathfrak{se}(2)$.

**d)** $\det[g_1\ g_2\ g_3] = \det\begin{bmatrix}\cos\theta&0&\sin\theta\\\sin\theta&0&-\cos\theta\\0&1&0\end{bmatrix} = 1\ne0$
en todo punto. Por Chow–Rashevskii, el sistema sin deriva es (localmente y, por ser $SE(2)$ conexo,
globalmente) controlable. La distribución $\mathrm{span}\{g_1,g_2\}$ no es involutiva porque
$[g_1,g_2]\notin\mathrm{span}\{g_1,g_2\}$; por Frobenius no es integrable, es decir, la restricción
$\dot x\sin\theta - \dot y\cos\theta = 0$ (no deslizar lateralmente) es no holónoma.

**e)** Para $\dot q = f(q) + \sum_j g_j(q)u_j$, la linealización exacta por realimentación estática
del estado exige que las distribuciones
$G_i = \mathrm{span}\{\mathrm{ad}_f^kg_j : 0\le k\le i,\ j = 1,2\}$ tengan rango constante, sean
involutivas para $i\le n-2$ y alcancen rango $n$ (Isidori, 1995, cap. 5). En el uniciclo $f = 0$, así que
$\mathrm{ad}_fg_j = 0$ y $G_i = \mathrm{span}\{g_1,g_2\}$ para todo $i$: rango 2 < 3 y, además, no
involutiva. **No es linealizable por realimentación estática.** Lo mismo se ve linealizando en un
equilibrio: $\dot q = [g_1(q_0)\ g_2(q_0)]u$ tiene una dirección (la lateral) no alcanzable.

Contraste con la tesis: allí los corchetes relevantes son $\mathrm{ad}_f^kg$, **con la deriva**, y la
involutividad es una condición que se *necesita*. Aquí los corchetes relevantes son $[g_i,g_j]$,
**entre entradas**, y la *falta* de involutividad es lo que da la controlabilidad. Es el mismo
objeto, el corchete, usado con dos fines opuestos. (Por eso el uniciclo se trata con
realimentación dinámica, usando $(x,y)$ como salidas planas, o con controladores variantes en el
tiempo; Fase 4.)

**f)** Maniobra durante un tiempo $t$ en cada fase: avanzar ($v=1$), girar ($\omega=1$),
retroceder ($v=-1$), girar al revés ($\omega=-1$). Es
$\phi^{g_2}_{-t}\circ\phi^{g_1}_{-t}\circ\phi^{g_2}_t\circ\phi^{g_1}_t$, que deja al robot
desplazado $t^2[g_1,g_2] + O(t^3)$: un paso lateral de tamaño $t^2$ con la orientación final igual
a la inicial. En el grupo, es el conmutador
$\mathrm{Exp}(tE_1)\mathrm{Exp}(tE_3)\mathrm{Exp}(-tE_1)\mathrm{Exp}(-tE_3) = \mathrm{Exp}(t^2[E_1,E_3] + O(t^3))$
del ejercicio 12c.

**Verificación:** `test_ej13_corchetes_uniciclo` (SymPy: corchetes y rango),
`test_ej13_campos_invariantes` (SymPy: campo invariante de cada conmutador) y
`test_ej13_aparcamiento` (numérica: desplazamiento $/t^2\to[g_1,g_2]$).

---

## <a id="ej14"></a>Ejercicio 14 — $J_r$ como serie de la adjunta

[← Ver el enunciado](ejercicios.md#ej14)

**a)** Sea $M(s) = \mathrm{Ad}_{\mathrm{Exp}(s\tau)}$. Como $\mathrm{Ad}$ es un homomorfismo,
$M(s+h) = M(s)M(h)$, y

$$
\frac{dM}{ds} = M(s)\frac{dM}{dh}\Big|_{h=0},\qquad
\frac{dM}{dh}\Big|_{0}b = \frac{d}{dh}\big(\mathrm{Exp}(h\tau)\,b^\wedge\,\mathrm{Exp}(-h\tau)\big)^\vee\Big|_0 = (\tau^\wedge b^\wedge - b^\wedge\tau^\wedge)^\vee = \mathrm{ad}_\tau b .
$$

La EDO lineal $\dot M = M\,\mathrm{ad}_\tau$, $M(0) = I$, tiene solución $M(s) = \exp(s\,\mathrm{ad}_\tau)$.

**b)** Con el ejercicio 11a,

$$
J_r(\tau) = \int_0^1\exp(-s\,\mathrm{ad}_\tau)\,ds = \sum_{k\ge0}\frac{(-\mathrm{ad}_\tau)^k}{k!}\int_0^1s^kds = \sum_{k\ge0}\frac{(-\mathrm{ad}_\tau)^k}{(k+1)!}.
$$

Con $J_l(\tau) = J_r(-\tau)$, $J_l(\tau) = \sum_k\frac{(\mathrm{ad}_\tau)^k}{(k+1)!}$.

**c)** En $SE(2)$, $\mathrm{ad}_\tau = \begin{bmatrix}\theta E & -E\rho\\0&0\end{bmatrix}$, con la
misma estructura por bloques que un elemento de $\mathfrak{se}(2)$. Como en el ejercicio 5a,
$(-\mathrm{ad}_\tau)^k = \begin{bmatrix}(-\theta E)^k & (-\theta E)^{k-1}E\rho\\0&0\end{bmatrix}$
para $k\ge1$. Sumando:

- Bloque superior izquierdo: $\sum_k\frac{(-\theta E)^k}{(k+1)!} = V(-\theta) = aI - bE = \begin{bmatrix}a&b\\-b&a\end{bmatrix}$,
  con $a = \frac{\sin\theta}\theta$, $b = \frac{1-\cos\theta}\theta$.
- Bloque superior derecho: $\sum_{j\ge0}\frac{(-\theta)^jE^{j+1}}{(j+2)!}\rho$. Los términos pares,
  $j = 2m$, dan $\sum_m\frac{(-1)^m\theta^{2m}}{(2m+2)!}E\rho = c_2E\rho$. Los impares, $j = 2m+1$,
  con $(-\theta)^{2m+1}E^{2m+2} = (-1)^m\theta^{2m+1}I$, dan
  $\sum_m\frac{(-1)^m\theta^{2m+1}}{(2m+3)!}\rho = \theta c_3\rho$.

Con $E\rho = (-\rho_y,\rho_x)$, la tercera columna es
$c_2E\rho + \theta c_3\rho = (\theta c_3\rho_x - c_2\rho_y,\ c_2\rho_x + \theta c_3\rho_y)$, que es
el resultado del enunciado (y la implementación de `lielib.se2.Jr`).

**d)** Por las definiciones,
$\mathrm{Exp}(\tau)\mathrm{Exp}(J_r\delta)\approx\mathrm{Exp}(\tau+\delta)\approx\mathrm{Exp}(J_l\delta)\mathrm{Exp}(\tau)$,
y por el ejercicio 7, $\mathrm{Exp}(\tau)\mathrm{Exp}(J_r\delta) = \mathrm{Exp}(\mathrm{Ad}_{\mathrm{Exp}(\tau)}J_r\delta)\mathrm{Exp}(\tau)$.
Igualando, $J_l = \mathrm{Ad}_{\mathrm{Exp}(\tau)}J_r$. También se ve con las series:
$\exp(\mathrm{ad}_\tau)\sum_k\frac{(-\mathrm{ad}_\tau)^k}{(k+1)!} = \int_0^1\exp((1-s)\mathrm{ad}_\tau)ds = \int_0^1\exp(u\,\mathrm{ad}_\tau)du = J_l$.

Ejemplo numérico, $\tau = (1, 2, 0{,}5)$: los tests comparan $J_l$ de la fórmula cerrada con
$\mathrm{Ad}_{\mathrm{Exp}(\tau)}J_r$ y con la serie truncada a 40 términos; las diferencias son del
orden de $10^{-16}$.

**Verificación:** `test_ej14_serie_simbolica_se2` (SymPy: la integral
$\int_0^1\mathrm{Ad}_{\mathrm{Exp}(-s\tau)}ds$ coincide con la forma cerrada) y
`test_Jr_Jl_identidades` en `test_grupos.py`.

---

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)
