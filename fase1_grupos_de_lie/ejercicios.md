# Fase 1 — Ejercicios

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)

> **Convenciones:** notación de Solà et al. (2018); perturbación por la derecha,
> $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$:
> $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$: $\tau = (\boldsymbol\rho, \boldsymbol\theta)$.
> Corchete de campos: $[f,g] = \frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$.
> $[1]_\times = \begin{bmatrix}0&-1\\1&0\end{bmatrix}$.

Dificultad: ★ directo · ★★ requiere varios pasos · ★★★ requiere una idea o una deducción larga.

Las soluciones están en [soluciones.md](soluciones.md). Las comprobaciones con SymPy y NumPy de
cada solución están en [`tests/test_soluciones_fase1.py`](../tests/test_soluciones_fase1.py).
Intenta cada ejercicio antes de mirarlas.

| # | Tema | Dificultad | Solución |
|---|------|------------|----------|
| [1](#ej1) | Axiomas de grupo de $SO(3)$ y $SE(3)$; $SO(3)$ como variedad | ★ | [ver](soluciones.md#ej1) |
| [2](#ej2) | $\mathfrak{so}(3)$ y el producto vectorial | ★ | [ver](soluciones.md#ej2) |
| [3](#ej3) | $SO(2)$ y los ángulos | ★ | [ver](soluciones.md#ej3) |
| [4](#ej4) | Fórmula de Rodrigues | ★★ | [ver](soluciones.md#ej4) |
| [5](#ej5) | Exp y Log en $SE(2)$; la matriz $V(\theta)$ | ★★ | [ver](soluciones.md#ej5) |
| [6](#ej6) | La adjunta en $SE(2)$ y $SE(3)$ | ★★ | [ver](soluciones.md#ej6) |
| [7](#ej7) | Perturbación local frente a global | ★★ | [ver](soluciones.md#ej7) |
| [8](#ej8) | Jacobianos de la inversa, la composición y la acción en $SE(2)$ | ★★ | [ver](soluciones.md#ej8) |
| [9](#ej9) | Propagación de covarianza por $X\oplus\tau$ | ★★ | [ver](soluciones.md#ej9) |
| [10](#ej10) | Por qué falla la gaussiana en $(x,y,\theta)$ | ★★ | [ver](soluciones.md#ej10) |
| [11](#ej11) | Jacobiano derecho de $SO(3)$ | ★★★ | [ver](soluciones.md#ej11) |
| [12](#ej12) | Fórmula BCH | ★★★ | [ver](soluciones.md#ej12) |
| [13](#ej13) | Puente: corchetes del uniciclo y $\mathfrak{se}(2)$ | ★★★ | [ver](soluciones.md#ej13) |
| [14](#ej14) | $J_r$ como serie de la adjunta; $J_r$ de $SE(2)$ | ★★★ | [ver](soluciones.md#ej14) |

---

### <a id="ej1"></a>Ejercicio 1 ★ — Axiomas de grupo y estructura de variedad

[Ver la solución →](soluciones.md#ej1)

a) Demuestra que $SO(3) = \{R\in\mathbb{R}^{3\times3} : R^\top R = I,\ \det R = 1\}$ es un grupo con
el producto de matrices.

b) Demuestra que $SE(3) = \left\{\begin{bmatrix}R & t\\0&1\end{bmatrix} : R\in SO(3),\ t\in\mathbb{R}^3\right\}$
es un grupo con el producto de matrices. Da explícitamente la composición y la inversa.

c) Sea $F:\mathbb{R}^{3\times3}\to\mathrm{Sym}(3)$, $F(R) = R^\top R - I$, donde $\mathrm{Sym}(3)$
son las matrices simétricas. Demuestra que $DF(R)$ es suprayectiva en todo $R$ con $F(R)=0$ y
deduce que $SO(3)$ es una variedad de dimensión 3. ¿Por qué el producto y la inversa son suaves?

d) ¿Es $SO(3)$ conmutativo? Da un contraejemplo con dos giros de $90^\circ$.

---

### <a id="ej2"></a>Ejercicio 2 ★ — $\mathfrak{so}(3)$ y el producto vectorial

[Ver la solución →](soluciones.md#ej2)

a) Sea $R(t)$ una curva suave en $SO(3)$ con $R(0) = I$. Demuestra que $\dot R(0)$ es antisimétrica.

b) Recíprocamente, demuestra que para toda $A$ antisimétrica, $\exp(tA)\in SO(3)$. Concluye que
$T_I SO(3) = \mathfrak{so}(3) = \{A : A^\top = -A\}$.

c) Demuestra que $[\boldsymbol\omega_1^\wedge, \boldsymbol\omega_2^\wedge] = (\boldsymbol\omega_1\times\boldsymbol\omega_2)^\wedge$.
*Pista:* aplica ambos lados a un vector $v$ y usa la identidad de Jacobi del producto vectorial.

d) Deduce que $\mathrm{ad}_{\boldsymbol\omega} = \boldsymbol\omega^\wedge$ en $SO(3)$.

---

### <a id="ej3"></a>Ejercicio 3 ★ — $SO(2)$ y los ángulos

[Ver la solución →](soluciones.md#ej3)

a) Demuestra que todo $R\in SO(2)$ es de la forma $R(\theta) = \begin{bmatrix}\cos\theta & -\sin\theta\\ \sin\theta & \cos\theta\end{bmatrix}$.

b) Calcula $\mathrm{Exp}(\theta) = \exp(\theta[1]_\times)$ sumando la serie y usando $[1]_\times^2 = -I$.

c) Demuestra que $SO(2)$ es abeliano y deduce que $\mathrm{Ad}_R = 1$ y $J_r = J_l = 1$.

d) Escribe $\theta_2\ominus\theta_1$ en términos de ángulos y explica cómo resuelve el problema de
promediar $179^\circ$ y $-179^\circ$ del [§1 de la teoría](teoria/01_motivacion.md).

---

### <a id="ej4"></a>Ejercicio 4 ★★ — Fórmula de Rodrigues

[Ver la solución →](soluciones.md#ej4)

Sea $\boldsymbol\theta = \theta\mathbf u$ con $\|\mathbf u\| = 1$.

a) Demuestra que $(\mathbf u^\wedge)^2 = \mathbf u\mathbf u^\top - I$ y que
$(\boldsymbol\theta^\wedge)^3 = -\theta^2\boldsymbol\theta^\wedge$.

b) Usa (a) para agrupar la serie de $\exp(\boldsymbol\theta^\wedge)$ y obtener
$$
\mathrm{Exp}(\boldsymbol\theta) = I + \frac{\sin\theta}{\theta}\boldsymbol\theta^\wedge + \frac{1-\cos\theta}{\theta^2}(\boldsymbol\theta^\wedge)^2 .
$$

c) Comprueba que $\mathrm{Exp}(\boldsymbol\theta)\mathbf u = \mathbf u$ e interpreta el resultado.

d) Demuestra que $\operatorname{tr}\mathrm{Exp}(\boldsymbol\theta) = 1 + 2\cos\theta$ y
$\mathrm{Exp}(\boldsymbol\theta) - \mathrm{Exp}(\boldsymbol\theta)^\top = 2\sin\theta\,\mathbf u^\wedge$.
Deduce una fórmula para $\mathrm{Log}$ y explica qué falla cuando $\theta\to0$ y cuando $\theta\to\pi$.

---

### <a id="ej5"></a>Ejercicio 5 ★★ — Exp y Log en $SE(2)$

[Ver la solución →](soluciones.md#ej5)

Sea $\tau = (\rho, \theta)$, $\rho\in\mathbb{R}^2$, y
$\tau^\wedge = \begin{bmatrix}\theta[1]_\times & \rho\\ 0&0\end{bmatrix}$.

a) Calcula $(\tau^\wedge)^k$ para $k\ge1$ y deduce que
$\mathrm{Exp}(\tau) = \begin{bmatrix} R(\theta) & V(\theta)\rho\\0&1\end{bmatrix}$ con
$V(\theta) = \sum_{j\ge0}\frac{(\theta[1]_\times)^j}{(j+1)!}$.

b) Demuestra que $V(\theta) = \frac{\sin\theta}{\theta}I + \frac{1-\cos\theta}{\theta}[1]_\times$ de
dos formas: sumando la serie y calculando $\int_0^1 R(s\theta)\,ds$. Interpreta la integral.

c) Calcula $V(\theta)^{-1}$ en forma cerrada y escribe $\mathrm{Log}$ de $SE(2)$. ¿Para qué valores
de $\theta$ es invertible $V$?

d) Calcula $\mathrm{Log}$ de la pose $(x, y, \theta) = (1, 1, \pi/2)$ e interpreta el resultado
como un movimiento del robot.

---

### <a id="ej6"></a>Ejercicio 6 ★★ — La adjunta

[Ver la solución →](soluciones.md#ej6)

a) En $SE(2)$, calcula $X\tau^\wedge X^{-1}$ y deduce
$\mathrm{Ad}_X = \begin{bmatrix} R & -[1]_\times t\\0&1\end{bmatrix}$.

b) Demuestra que $R\,\boldsymbol\omega^\wedge R^\top = (R\boldsymbol\omega)^\wedge$ para
$R\in SO(3)$.

c) En $SE(3)$, deduce $\mathrm{Ad}_X = \begin{bmatrix} R & t^\wedge R\\0&R\end{bmatrix}$ a partir de
$X\,\mathrm{Exp}(\tau)X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\tau)$.

d) Comprueba que $\mathrm{Ad}_{XY} = \mathrm{Ad}_X\mathrm{Ad}_Y$ en $SE(2)$.

---

### <a id="ej7"></a>Ejercicio 7 ★★ — Perturbación local frente a global

[Ver la solución →](soluciones.md#ej7)

a) Demuestra que $X\oplus\tau = \mathrm{Exp}(\mathrm{Ad}_X\tau)\,X$, es decir, que la perturbación
local $\tau$ equivale a la perturbación global $\mathrm{Ad}_X\tau$.

b) En $SE(2)$, con $X$ la pose $(1, 1, \pi/2)$, calcula la perturbación global equivalente a:
(i) avanzar $0{,}1$ en el marco del robot, $\tau = (0{,}1, 0, 0)$;
(ii) girar $\delta$ sobre sí mismo, $\tau = (0, 0, \delta)$. Interpreta ambos resultados.

c) Si $X = \bar X\oplus\tau$ con $\tau\sim\mathcal N(0,\Sigma)$, ¿cuál es la covarianza de la
misma incertidumbre expresada en el marco global?

---

### <a id="ej8"></a>Ejercicio 8 ★★ — Jacobianos de los bloques elementales en $SE(2)$

[Ver la solución →](soluciones.md#ej8)

Con la definición de jacobiano derecho
$J = \lim_{\tau\to0}\frac{f(X\oplus\tau)\ominus f(X)}{\tau}$, deduce:

a) $\frac{D X^{-1}}{DX} = -\mathrm{Ad}_X$. Escribe la matriz explícita en $SE(2)$.

b) $\frac{D(XY)}{DX} = \mathrm{Ad}_Y^{-1}$ y $\frac{D(XY)}{DY} = I$. Escribe
$\mathrm{Ad}_Y^{-1}$ explícitamente en función de $R_Y$ y $t_Y$.

c) Para la acción $f(X, p) = X\cdot p = Rp + t$, con $p\in\mathbb{R}^2$:
$\frac{Df}{DX} = \begin{bmatrix}R & R[1]_\times p\end{bmatrix}$ y $\frac{Df}{Dp} = R$.

d) Usa la regla de la cadena para calcular el jacobiano de $h(X, p) = X^{-1}\cdot p$ (la expresión
de un landmark del mundo en el marco del robot) respecto a $X$ y a $p$.

---

### <a id="ej9"></a>Ejercicio 9 ★★ — Propagación de covarianza por $X\oplus\tau$

[Ver la solución →](soluciones.md#ej9)

a) Sea $X$ fijo y $\tau = \bar\tau + \delta$ con $\delta\sim\mathcal N(0,\Sigma_\tau)$. Demuestra
que, a primer orden, $Y = X\oplus\tau$ es una gaussiana concentrada alrededor de
$\bar Y = X\oplus\bar\tau$ con covarianza (en el tangente local de $\bar Y$)
$\Sigma_Y = J_r(\bar\tau)\,\Sigma_\tau\,J_r(\bar\tau)^\top$.

b) Si además $X = \bar X\oplus\epsilon$ con $\epsilon\sim\mathcal N(0,\Sigma_X)$ independiente de
$\delta$, demuestra que
$\Sigma_Y = \mathrm{Ad}_{\mathrm{Exp}(\bar\tau)}^{-1}\Sigma_X\mathrm{Ad}_{\mathrm{Exp}(\bar\tau)}^{-\top} + J_r(\bar\tau)\Sigma_\tau J_r(\bar\tau)^\top$.

c) ¿Qué ocurre con el primer término si el robot no se mueve ($\bar\tau = 0$)? ¿Y con el segundo si
$\bar\tau$ es pequeño?

---

### <a id="ej10"></a>Ejercicio 10 ★★ — Por qué falla la gaussiana en $(x, y, \theta)$

[Ver la solución →](soluciones.md#ej10)

a) Un robot en el origen gira un ángulo aleatorio $\theta\sim\mathcal N(0,\sigma^2)$ y avanza una
distancia exacta $L$. Calcula la media y la covarianza de su posición $(x, y)$. ¿Es la media una
posición posible?

b) Ahora el robot avanza $N$ pasos de longitud $d$ con un error de rumbo independiente
$n_k\sim\mathcal N(0,\sigma^2)$ en cada paso. Escribe la posición final y razona por qué su
distribución no es gaussiana en $(x, y)$.

c) Explica por qué una gaussiana en el tangente de $SE(2)$, $X = \bar X\oplus\tau$, sí reproduce
bien esa distribución. ¿Qué papel juega $\mathrm{Exp}$?

d) Propón una prueba numérica para decidir cuál de los dos modelos ajusta mejor un conjunto de
muestras de Monte Carlo (la implementarás en el notebook 02).

---

### <a id="ej11"></a>Ejercicio 11 ★★★ — Jacobiano derecho de $SO(3)$

[Ver la solución →](soluciones.md#ej11)

a) Demuestra que, en cualquier grupo de Lie,
$$
J_r(\tau) = \int_0^1 \mathrm{Ad}_{\mathrm{Exp}(-s\tau)}\,ds .
$$
*Pista:* estudia $Y(s) = \mathrm{Exp}(-s\tau)\,\mathrm{Exp}(s(\tau+\varepsilon\delta))$ y deriva
respecto a $s$.

b) Aplícalo a $SO(3)$ para obtener
$J_r(\boldsymbol\theta) = I - \frac{1-\cos\theta}{\theta^2}\boldsymbol\theta^\wedge + \frac{\theta-\sin\theta}{\theta^3}(\boldsymbol\theta^\wedge)^2$.

c) Demuestra que en cualquier grupo $J_l(\tau) = J_r(-\tau)$, y que en $SO(3)$, además,
$J_l = J_r^\top$.

d) Comprueba que
$J_r^{-1}(\boldsymbol\theta) = I + \frac12\boldsymbol\theta^\wedge + \left(\frac1{\theta^2} - \frac{1+\cos\theta}{2\theta\sin\theta}\right)(\boldsymbol\theta^\wedge)^2$.

---

### <a id="ej12"></a>Ejercicio 12 ★★★ — Fórmula de Baker–Campbell–Hausdorff

[Ver la solución →](soluciones.md#ej12)

a) Con $A = a^\wedge$ y $B = b^\wedge$ pequeños, desarrolla $\log(\exp(A)\exp(B))$ hasta segundo
orden y demuestra que
$\mathrm{Log}(\mathrm{Exp}(a)\mathrm{Exp}(b)) = a + b + \frac12\,\mathrm{ad}_a b + O(3)$.

b) Interpreta el término $\frac12[a,b]$ en $SO(3)$ (dos giros pequeños alrededor de $x$ y de $y$) y
en $SE(2)$ (avanzar y girar).

c) Demuestra que el conmutador de grupo cumple
$\mathrm{Exp}(\varepsilon a)\mathrm{Exp}(\varepsilon b)\mathrm{Exp}(-\varepsilon a)\mathrm{Exp}(-\varepsilon b) = \mathrm{Exp}(\varepsilon^2\,\mathrm{ad}_a b + O(\varepsilon^3))$.

d) El término de tercer orden es $\frac1{12}([a,[a,b]] + [b,[b,a]])$. Diseña una prueba numérica
que muestre que el error de la aproximación de orden $k$ decrece como $\varepsilon^{k+1}$.

---

### <a id="ej13"></a>Ejercicio 13 ★★★ — Puente: los corchetes del uniciclo

[Ver la solución →](soluciones.md#ej13)

El uniciclo es $\dot x = v\cos\theta$, $\dot y = v\sin\theta$, $\dot\theta = \omega$, es decir,
$\dot q = g_1(q)v + g_2(q)\omega$ con $q = (x,y,\theta)$.

a) Calcula $[g_1, g_2]$, $[g_1,[g_1,g_2]]$ y $[g_2,[g_1,g_2]]$ con la convención de Isidori.

b) Escribe el uniciclo como $\dot X = X(vE_1 + \omega E_3)$ en $SE(2)$ y calcula los conmutadores
$[E_1,E_3]$, $[E_1,[E_1,E_3]]$ y $[E_3,[E_1,E_3]]$ en $\mathfrak{se}(2)$.

c) Demuestra que los campos de (a) son exactamente los campos invariantes por la izquierda
asociados a los conmutadores de (b). ¿Qué álgebra de Lie generan $g_1$ y $g_2$?

d) Concluye sobre la controlabilidad (Chow–Rashevskii) y sobre la involutividad de
$\mathrm{span}\{g_1, g_2\}$.

e) Relación con la linealización exacta: ¿se puede linealizar el uniciclo por realimentación
estática del estado? Razónalo con las distribuciones $\mathrm{span}\{\mathrm{ad}_f^k g_j\}$.

f) Describe una maniobra de «aparcamiento en paralelo» que produzca un desplazamiento lateral de
orden $t^2$ y relaciónala con el conmutador de flujos.

---

### <a id="ej14"></a>Ejercicio 14 ★★★ — $J_r$ como serie de la adjunta

[Ver la solución →](soluciones.md#ej14)

a) Demuestra que $\mathrm{Ad}_{\mathrm{Exp}(\tau)} = \exp(\mathrm{ad}_\tau)$.
*Pista:* deriva $s\mapsto\mathrm{Ad}_{\mathrm{Exp}(s\tau)}$.

b) Combínalo con el ejercicio 11 para demostrar que
$J_r(\tau) = \sum_{k\ge0}\frac{(-\mathrm{ad}_\tau)^k}{(k+1)!}$ y
$J_l(\tau) = \sum_{k\ge0}\frac{(\mathrm{ad}_\tau)^k}{(k+1)!}$.

c) Calcula $\mathrm{ad}_\tau$ en $SE(2)$ y suma la serie para obtener
$$
J_r(\tau) = \begin{bmatrix} \frac{\sin\theta}{\theta} & \frac{1-\cos\theta}{\theta} & \theta c_3\rho_x - c_2\rho_y \\ -\frac{1-\cos\theta}{\theta} & \frac{\sin\theta}{\theta} & c_2\rho_x + \theta c_3\rho_y \\ 0&0&1\end{bmatrix},
\qquad c_2 = \frac{1-\cos\theta}{\theta^2},\ c_3 = \frac{\theta-\sin\theta}{\theta^3}.
$$

d) Demuestra que $J_l(\tau) = \mathrm{Ad}_{\mathrm{Exp}(\tau)}J_r(\tau)$ y úsalo para comprobar tu
resultado en un ejemplo numérico.

---

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)
