# Fase 4 — Soluciones

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)

> **Convenciones:** las de la Fase 1 (Solà et al., 2018): $X\oplus\tau = X\,\mathrm{Exp}(\tau)$.
> $SE(2)$: $\tau = (\rho_x,\rho_y,\theta)$, $\mathrm{ad}_{(\rho,\theta)} = \begin{bmatrix}\theta E & -E\rho\\0&0\end{bmatrix}$,
> $E = [1]_\times$. Velocidades en el cuerpo. Eje $z$ del mundo hacia arriba. Errores en $SO(3)$:
> $\Psi = \tfrac12\mathrm{tr}(I - R_d^\top R)$, $e_R = \tfrac12(R_d^\top R - R^\top R_d)^\vee$,
> $e_\Omega = \Omega - R^\top R_d\Omega_d$. Uniciclo: $E = X^{-1}X_d$. Corchete de campos (Isidori):
> $[f,g] = \frac{\partial g}{\partial q}f - \frac{\partial f}{\partial q}g$.

Cada solución termina con un apartado **Verificación** que indica qué test de
[`tests/test_soluciones_fase4.py`](../tests/test_soluciones_fase4.py) la comprueba, simbólicamente
(SymPy) o numéricamente (NumPy). Los módulos de `lielib` usados (`cuadrotor`, `noholonomos`,
`uniciclo`) tienen además sus propias pruebas en [`tests/test_control.py`](../tests/test_control.py).

Dos identidades de $\mathfrak{so}(3)$ se usan varias veces: para $a, b\in\mathbb R^3$ y
$A\in\mathbb R^{3\times3}$,

$$
\mathrm{tr}(a^\wedge b^\wedge) = -2\,a\cdot b,\qquad
\big(x^\wedge A + A^\top x^\wedge\big)^\vee = \big(\mathrm{tr}(A)\,I - A\big)\,x .
$$

---

## <a id="ej1"></a>Ejercicio 1 — El vector de error $e_R$ como gradiente

[← Ver el enunciado](ejercicios.md#ej1)

**a)** Escribimos $M = S + a^\wedge$ con $S = \tfrac12(M + M^\top)$ simétrica y
$a = \tfrac12(M - M^\top)^\vee$. La traza de una simétrica por una antisimétrica es nula
($\mathrm{tr}(S\sigma^\wedge) = \mathrm{tr}((S\sigma^\wedge)^\top) = -\mathrm{tr}(\sigma^\wedge S) = -\mathrm{tr}(S\sigma^\wedge)$).
Entonces

$$
-\tfrac12\mathrm{tr}(M\sigma^\wedge) = -\tfrac12\mathrm{tr}(a^\wedge\sigma^\wedge) = a\cdot\sigma
= \tfrac12\big((M - M^\top)^\vee\big)\cdot\sigma .
$$

**b)** Con $\mathrm{Exp}(\sigma) = I + \sigma^\wedge + O(\|\sigma\|^2)$,

$$
\Psi(R\,\mathrm{Exp}(\sigma), R_d) = \Psi(R, R_d) - \tfrac12\mathrm{tr}(R_d^\top R\,\sigma^\wedge) + O(\|\sigma\|^2),
$$

y el apartado a) con $M = R_d^\top R$ da el término lineal $e_R\cdot\sigma$.

**c)** Rodrigues: $\mathrm{Exp}(\alpha n) = I + \sin\alpha\,n^\wedge + (1-\cos\alpha)(n^\wedge)^2$, con
$\mathrm{tr}(n^\wedge) = 0$ y $\mathrm{tr}((n^\wedge)^2) = -2$. Por tanto
$\mathrm{tr}(R_d^\top R) = 3 - 2(1 - \cos\alpha) = 1 + 2\cos\alpha$ y $\Psi = 1 - \cos\alpha$. La parte
antisimétrica de $\mathrm{Exp}(\alpha n)$ es $\sin\alpha\,n^\wedge$ (el término $(n^\wedge)^2$ es
simétrico), así que $e_R = \sin\alpha\,n$.

**d)** $\mathrm{Log}(R_d^\top R) = \alpha n$ y $e_R = \sin\alpha\,n$: tienen la misma dirección y
coinciden a primer orden en $\alpha$. Cualitativamente difieren para errores grandes: $\alpha n$
crece hasta $\pi$ (y es discontinuo allí, porque $\mathrm{Log}$ salta de $\pi n$ a $-\pi n$),
mientras que $e_R$ es suave en todo $SO(3)$, satura en $\alpha = \pi/2$ y se anula en $\alpha = \pi$.
La suavidad global es lo que permite usarlo en una ley continua; el precio es el cero en $\pi$.

**Verificación:** `test_ej1_traza_y_gradiente` (identidad de la traza con matrices aleatorias,
gradiente por diferencias finitas y forma ángulo-eje).

---

## <a id="ej2"></a>Ejercicio 2 — Derivadas de las funciones de error

[← Ver el enunciado](ejercicios.md#ej2)

**a)** $\dot{\tilde R} = \dot R_d^\top R + R_d^\top\dot R = -\Omega_d^\wedge R_d^\top R + R_d^\top R\,\Omega^\wedge$.
Usando $\Omega_d^\wedge\tilde R = \tilde R\,(\tilde R^\top\Omega_d)^\wedge$ (la adjunta de $SO(3)$),

$$
\dot{\tilde R} = \tilde R\,\big(\Omega - \tilde R^\top\Omega_d\big)^\wedge = \tilde R\,e_\Omega^\wedge,
\qquad \tilde R^\top\Omega_d = R^\top R_d\Omega_d .
$$

$e_\Omega$ es la velocidad angular del error relativo, expresada en el marco del cuerpo: la velocidad
deseada se lleva al marco actual con $R^\top R_d$ antes de restarla.

**b)** El apartado a) dice que $\tilde R$ se mueve con velocidad local $e_\Omega$. Como $\Psi$ solo depende de
$\tilde R$ y su gradiente por la derecha es $e_R$ (ejercicio 1), $\dot\Psi = e_R\cdot e_\Omega$.

**c)** $2e_R = (\tilde R - \tilde R^\top)^\vee$. Derivando con a):
$2\dot e_R = (\tilde Re_\Omega^\wedge + e_\Omega^\wedge\tilde R^\top)^\vee$, porque
$(\tilde Re_\Omega^\wedge)^\top = -e_\Omega^\wedge\tilde R^\top$. Con la segunda identidad de la
cabecera, tomando $A = \tilde R^\top$ y $x = e_\Omega$ (y $A^\top = \tilde R$):

$$
2\dot e_R = \big(\mathrm{tr}(\tilde R^\top)I - \tilde R^\top\big)e_\Omega
\quad\Longrightarrow\quad
\dot e_R = C(\tilde R)\,e_\Omega .
$$

**d)** Con $\tilde R^\top = \cos\alpha\,I + (1-\cos\alpha)nn^\top - \sin\alpha\,n^\wedge$ y
$\mathrm{tr}(\tilde R^\top) = 1 + 2\cos\alpha$,

$$
C = \tfrac12\Big((1+\cos\alpha)I - (1-\cos\alpha)nn^\top + \sin\alpha\,n^\wedge\Big).
$$

- En la dirección $n$: $Cn = \cos\alpha\,n$.
- En el plano perpendicular a $n$, $C$ actúa como $\tfrac12\big((1+\cos\alpha)I + \sin\alpha\,n^\wedge\big)$,
  un giro por un escalado de módulo $\tfrac12\sqrt{(1+\cos\alpha)^2 + \sin^2\alpha} = \cos(\alpha/2)$.

Los valores singulares son $|\cos\alpha|$, $\cos(\alpha/2)$ y $\cos(\alpha/2)$, todos $\le 1$.
$C$ es singular en $\alpha = \pi/2$: ahí $e_R = n$ es máximo y una velocidad a lo largo de $n$ no
cambia $e_R$ a primer orden (el error «satura»). En $\alpha = \pi$, $C = -nn^\top$.

**Verificación:** `test_ej2_derivadas_y_C` (derivadas por diferencias finitas, identidad de la
cabecera y valores singulares).

---

## <a id="ej3"></a>Ejercicio 3 — Cotas de $\Psi$ en función de $e_R$

[← Ver el enunciado](ejercicios.md#ej3)

**a)** $\|e_R\|^2 = \sin^2\alpha = (1-\cos\alpha)(1+\cos\alpha) = \Psi(2-\Psi)$.

**b)** Como $0\le\Psi\le 2$, $2-\Psi\le 2$ y $\tfrac12\|e_R\|^2 = \tfrac12\Psi(2-\Psi)\le\Psi$. Si
$\Psi\le\psi_1<2$, entonces $2-\Psi\ge 2-\psi_1>0$ y
$\Psi = \|e_R\|^2/(2-\Psi)\le\|e_R\|^2/(2-\psi_1)$.

**c)** En $\Psi = 2$ ($\alpha = \pi$) se tiene $e_R = 0$ con $\Psi > 0$: ninguna cota del tipo
$\Psi\le c\|e_R\|^2$ puede valer allí. Es el mismo punto crítico espurio del §1.4.

**Verificación:** `test_ej3_identidad_y_cotas` (identidad y cotas en matrices aleatorias).

---

## <a id="ej4"></a>Ejercicio 4 — La obstrucción en $S^1$ y los puntos críticos de $\Psi_G$

[← Ver el enunciado](ejercicios.md#ej4)

**a)** Si $0$ es asintóticamente estable, existe $\varepsilon>0$ con $F(\alpha)<0$ en $(0,\varepsilon)$
y $F(\alpha)>0$ en $(-\varepsilon, 0)$ (si no, habría puntos cercanos que no se acercan a $0$). Por
periodicidad, $F(2\pi - \varepsilon/2) = F(-\varepsilon/2) > 0$ y $F(\varepsilon/2)<0$. En el
intervalo $[\varepsilon/2, 2\pi-\varepsilon/2]$, que no contiene a $0$ (módulo $2\pi$), $F$ cambia de
signo, y por Bolzano se anula en un $\alpha^*\neq 0$. Ese equilibrio no converge a $0$: la
estabilidad no es global. Es la versión unidimensional del teorema de Bhat y Bernstein (2000).

**b)** Por el ejercicio 1 con $M = GR$ (y $G$ simétrica), el gradiente por la derecha es
$\tfrac12(GR - R^\top G)^\vee$. Se anula si y solo si $S = GR$ es simétrica. Entonces
$S^2 = S S^\top = GRR^\top G = G^2$. $S$ es simétrica y conmuta con $S^2 = G^2$, cuyos valores
propios $g_i^2$ son distintos, luego $S$ es diagonal; como $S^2 = G^2$, $S = \mathrm{diag}(\pm g_i)$ y
$R = G^{-1}S = \mathrm{diag}(\pm1, \pm1, \pm1)$. Con $\det R = 1$ quedan las cuatro matrices del
enunciado.

**c)** Con $G = I$, $e_R = 0$ si y solo si $R$ es simétrica: $R = I$ o $R$ es un giro de $\pi$
alrededor de cualquier eje. Es una superficie de dimensión 2 (los ejes $\pm n$ identificados, el plano
proyectivo $\mathbb{RP}^2$), no tres puntos aislados. Sigue siendo un conjunto de equilibrios
inestables de medida nula, pero es más grande y degenerado; por eso Lee et al. (2010) permiten un
$G$ general.

**Verificación:** `test_ej4_puntos_criticos` (los cuatro ceros con $G$ distinto; con $G = I$, cualquier
giro de $\pi$ es crítico; una búsqueda con muchos puntos iniciales no encuentra más ceros).

---

## <a id="ej5"></a>Ejercicio 5 — Regulación de actitud: Lyapunov y LaSalle

[← Ver el enunciado](ejercicios.md#ej5)

**a)** $\dot V = k_R\,e_R\cdot\Omega + \Omega^\top J\dot\Omega = k_R e_R\cdot\Omega + \Omega\cdot(M - \Omega\times J\Omega)$.
Como $\Omega\cdot(\Omega\times J\Omega) = 0$, sustituyendo $M$: $\dot V = -k_\Omega\|\Omega\|^2$.

**b)** $V$ es acotada inferiormente y no crece; el espacio de estados alcanzado es compacto
($SO(3)$ por una bola de $\Omega$). LaSalle: las trayectorias convergen al mayor invariante dentro de
$\{\Omega = 0\}$. Si $\Omega\equiv 0$, entonces $\dot\Omega = 0$, así que $J^{-1}M = -k_RJ^{-1}e_R = 0$ y
$e_R = 0$. Los candidatos son $R = R_d$ y los giros de $\pi$ respecto a $R_d$.

**c)** En un equilibrio espurio, $V = 2k_R$. Tomemos un punto cercano $R_d\,\mathrm{Exp}((\pi-\varepsilon)n)$
con $\Omega = 0$: $V = k_R(1 + \cos\varepsilon) < 2k_R$. Como $V$ no crece, la trayectoria que sale de
ahí no puede volver a ningún punto con $V = 2k_R$, en particular al equilibrio. Hay puntos iniciales
arbitrariamente cerca que no se quedan cerca: no es estable.

**d)** Desde $179°$ converge a $R_d$ (tarda en «despegar» porque $\|e_R\| = \sin 179°$ es pequeño).
Desde $R(0) = \mathrm{diag}(1,-1,-1)$ exacto, $e_R = 0$ exactamente y el sistema se queda quieto:
es un equilibrio. Pero si $R(0)$ se calcula como $\mathrm{Exp}(\pi e_1)$, el redondeo deja
$e_R\approx 10^{-16}$ y la inestabilidad lo amplifica: al cabo de unos segundos el vehículo se aleja del
equilibrio espurio. No contradice la estabilidad casi global: el conjunto de condiciones iniciales que no
convergen tiene medida nula, y cualquier perturbación, por pequeña que sea, saca al sistema de él.

**Verificación:** `test_ej5_lyapunov_y_equilibrio_espurio` ($\dot V$ en estados aleatorios, convergencia
desde $179°$, permanencia exacta en $\mathrm{diag}(1,-1,-1)$ y salida desde $\mathrm{Exp}(\pi e_1)$).

---

## <a id="ej6"></a>Ejercicio 6 — Seguimiento de actitud: el lazo cerrado

[← Ver el enunciado](ejercicios.md#ej6)

**a)** Derivando $e_\Omega = \Omega - R^\top R_d\Omega_d$ con
$\tfrac{d}{dt}(R^\top R_d) = -\Omega^\wedge R^\top R_d + R^\top R_d\Omega_d^\wedge$ y
$\Omega_d^\wedge\Omega_d = 0$:

$$
\dot e_\Omega = \dot\Omega + \Omega^\wedge R^\top R_d\Omega_d - R^\top R_d\dot\Omega_d .
$$

Multiplicando por $J$ y usando $J\dot\Omega = M - \Omega\times J\Omega$, los términos de prealimentación de
$M$ cancelan exactamente los demás: $J\dot e_\Omega = -k_Re_R - k_\Omega e_\Omega$.

**b)** $\dot V_0 = e_\Omega\cdot J\dot e_\Omega + k_R\dot\Psi = e_\Omega\cdot(-k_Re_R - k_\Omega e_\Omega) + k_Re_R\cdot e_\Omega = -k_\Omega\|e_\Omega\|^2$
($J$ simétrica). Con la condición inicial,
$V_0(0)\le\tfrac12\lambda_{\max}(J)\|e_\Omega(0)\|^2 + k_R\Psi(0) < 2k_R$. Como $V_0$ no crece,
$k_R\Psi(t)\le V_0(t)\le V_0(0) < 2k_R$.

**c)** Cerca del origen, $e_R\approx\vartheta$ (el vector de error de ángulo pequeño) y $C\approx I$:
$j\ddot\vartheta + k_\Omega\dot\vartheta + k_R\vartheta = 0$ en cada eje. Polos
$s = \big(-k_\Omega\pm\sqrt{k_\Omega^2 - 4jk_R}\big)/(2j)$; con $k_\Omega = 2\sqrt{jk_R}$ son un polo doble
en $-\sqrt{k_R/j}$: amortiguamiento crítico ($\zeta = 1$).

**Verificación:** `test_ej6_lazo_cerrado_y_polos` (identidad del lazo cerrado con diferencias finitas,
$\dot V_0$, y polos de la linealización comparados con los del jacobiano numérico).

---

## <a id="ej7"></a>Ejercicio 7 — Cuadrotor: error de traslación y error de masa

[← Ver el enunciado](ejercicios.md#ej7)

**a)** $m\dot e_v = fRe_3 - mge_3 - m\ddot x_d$ y $f = F_d\cdot Re_3$. Sumando y restando $F_d$:
$m\dot e_v = F_d - mge_3 - m\ddot x_d + X = -k_xe_x - k_ve_v + X$.

**b)** $X = \|F_d\|\big((b_{3d}\cdot b_3)b_3 - b_{3d}\big)$ con $b_3 = Re_3$. El vector
$(b_{3d}\cdot b_3)b_3 - b_{3d}$ es menos la componente de $b_{3d}$ perpendicular a $b_3$, de módulo
$\sin\beta$. El ángulo entre $b_3 = Re_3$ y $b_{3d} = R_de_3$ es el ángulo entre $e_3$ y
$R_d^\top Re_3$, que no supera el ángulo total $\alpha$ de $R_d^\top R$. Si $\Psi<1$, $\alpha<\pi/2$
y, como el seno crece en $[0, \pi/2]$, $\sin\beta\le\sin\alpha = \|e_R\|$.

**c)** En vuelo estacionario $e_x = e_v = 0$ y $\ddot x_d = 0$, así que $F_d = mge_3$,
$b_{3d} = e_3$, $b_{2d} = e_3\times b_{1d}/\|\cdot\| = (-\sin\psi_d, \cos\psi_d, 0)$ y
$b_{2d}\times b_{3d} = (\cos\psi_d, \sin\psi_d, 0)$: $R_d = R_z(\psi_d)$. Si $R = R_d$,
$f = F_d\cdot e_3 = mg$.

**d)** El controlador calcula $F_d = -k_xe_x - k_ve_v + \hat mge_3$. En el equilibrio ($v = 0$,
$R = R_d = R_z(\psi)$), la traslación exige $f = mg$, con $f = F_d\cdot e_3 = -k_xe_z + \hat mg$. Luego

$$
e_z = \frac{(\hat m - m)\,g}{k_x} .
$$

Si $\hat m < m$, $e_z < 0$: el vehículo queda por debajo de la referencia, porque el controlador
compensa menos peso del real. Un término integral en $e_x$ elimina este error.

**Verificación:** `test_ej7_traslacion_y_error_de_masa` (identidad de a), cota de b) con actitudes
aleatorias, vuelo estacionario y simulación con $\hat m = 0{,}9\,m$).

---

## <a id="ej8"></a>Ejercicio 8 — Cuadrotor: derivadas de $R_d$

[← Ver el enunciado](ejercicios.md#ej8)

**a)** $r^2 = u\cdot u$, luego $r\dot r = u\cdot\dot u$ y $\dot r = n\cdot\dot u$. De $u = rn$:
$\dot u = \dot rn + r\dot n$, así que $\dot n = (\dot u - n\dot r)/r$. Derivando otra vez $\dot u = \dot rn + r\dot n$:
$\ddot u = \ddot rn + 2\dot r\dot n + r\ddot n$, y $\ddot n = (\ddot u - 2\dot n\dot r - n\ddot r)/r$, con
$\ddot r$ de derivar $\dot r = n\cdot\dot u$: $\ddot r = \dot n\cdot\dot u + n\cdot\ddot u$. Finalmente,
$n\cdot n = 1$ implica $n\cdot\dot n = 0$.

**b)** Derivando $\dot R_d = R_d\Omega_d^\wedge$:
$\ddot R_d = \dot R_d\Omega_d^\wedge + R_d\dot\Omega_d^\wedge = R_d(\Omega_d^\wedge)^2 + R_d\dot\Omega_d^\wedge$.
Multiplicando por $R_d^\top$: $\dot\Omega_d^\wedge = R_d^\top\ddot R_d - (\Omega_d^\wedge)^2$. En la
práctica se toma la parte antisimétrica del lado derecho antes de aplicar $\vee$, para filtrar errores
de redondeo.

**c)** $\dot\Omega_d$ necesita $\ddot R_d$, luego $\ddot b_{3d}$, luego $\ddot F_d$, que contiene
$m\ddddot x_d$. Necesita también $\ddot e_v$, que depende de $\dot f$ y de $\dot R e_3 = R\Omega^\wedge e_3$: del
estado medido. El momento $M$ aparecería en $\dddot e_v$ (a través de $\dot\Omega$), que no se usa. Así
el cálculo no tiene lazo algebraico.

**Verificación:** `test_ej8_derivadas_normalizadas_y_Omega_d` ($n\cdot\dot n = 0$, $\dot n$, $\ddot n$ y
$\dot\Omega_d$ con diferencias finitas; la segunda derivada de $R_d$ a lo largo de una referencia
analítica).

---

## <a id="ej9"></a>Ejercicio 9 — Frobenius y el integrador de Brockett

[← Ver el enunciado](ejercicios.md#ej9)

**a)** $[g_1, g_2] = \frac{\partial g_2}{\partial q}g_1 - \frac{\partial g_1}{\partial q}g_2 = (0,0,1) - (0,0,1) = 0$:
la distribución es involutiva. Con $h = z - xy$, $dh = (-y, -x, 1)$, y
$dh(g_1) = -y + y = 0$, $dh(g_2) = -x + x = 0$. Las superficies integrales son $z - xy = c$.

**b)** $\frac{\partial g_2}{\partial q}g_1 = (0, 0, 1)$ y $\frac{\partial g_1}{\partial q}g_2 = (0, 0, -1)$,
así que $[g_1, g_2] = (0, 0, 2)$. Con $\dot x = u_1$, $\dot y = u_2$, $\dot z = xu_2 - yu_1 = x\dot y - y\dot x$.
En un ciclo $\gamma$ antihorario, por el teorema de Green,
$\Delta z = \oint_\gamma(x\,dy - y\,dx) = \iint 2\,dA = 2A$.

**c)** Con $x = z_2$, $y = z_1$ y $z = 2z_3 - z_1z_2$:

$$
\dot z = 2z_2u_1 - u_1z_2 - z_1u_2 = z_2u_1 - z_1u_2 = x\dot y - y\dot x .
$$

Las entradas del integrador de Brockett son $(\dot x, \dot y) = (u_2, u_1)$: basta intercambiarlas. Así,
toda forma encadenada de dimensión 3 (y el uniciclo, por el ejercicio 11) es el integrador de Brockett en
otras coordenadas.

**Verificación:** `test_ej9_frobenius_y_brockett` (SymPy para los corchetes y el cambio de coordenadas;
integral numérica de $\Delta z$ en un círculo).

---

## <a id="ej10"></a>Ejercicio 10 — Filtraciones y vectores de crecimiento

[← Ver el enunciado](ejercicios.md#ej10)

**a)** Con $g_1 = (\cos\theta, \sin\theta, \tan\phi/l, 0)$ y $g_2 = e_4$:

- $[g_1, g_2] = -\frac{\partial g_1}{\partial q}g_2 = -\partial_\phi g_1 = \big(0, 0, -\tfrac{1}{l\cos^2\phi}, 0\big)$;
- $[g_1, [g_1, g_2]] = \frac{\partial [g_1,g_2]}{\partial q}g_1 - \frac{\partial g_1}{\partial q}[g_1,g_2]$.
  El primer término es nulo: $[g_1,g_2]$ solo depende de $\phi$ y $g_1$ no tiene componente en $\phi$.
  El segundo: $\frac{\partial g_1}{\partial\theta} = (-\sin\theta, \cos\theta, 0, 0)$ multiplicado por
  la componente $\theta$ de $[g_1,g_2]$, $-1/(l\cos^2\phi)$. Resultado:
  $\tfrac{1}{l\cos^2\phi}(-\sin\theta, \cos\theta, 0, 0)$.

El determinante de las cuatro columnas es $1/(l^2\cos^4\phi)\ne 0$: crecimiento $(2, 3, 4)$ y grado 3.

**b)** $g_1 = (1, 0, z_2, \ldots, z_{n-1})$ y $g_2 = e_2$. Para $k = 1$:
$[g_1, g_2] = -\frac{\partial g_1}{\partial z}e_2 = -\partial_{z_2}g_1 = -e_3$. Si
$\mathrm{ad}_{g_1}^kg_2 = (-1)^ke_{k+2}$ (constante), entonces
$\mathrm{ad}_{g_1}^{k+1}g_2 = -\frac{\partial g_1}{\partial z}(-1)^ke_{k+2} = (-1)^{k+1}\partial_{z_{k+2}}g_1 = (-1)^{k+1}e_{k+3}$,
porque $z_{k+2}$ aparece solo en la componente $k+3$ de $g_1$. Cada nivel añade un vector de la base
canónica: $r_k = k+1$ hasta $r_{n-1} = n$.

**c)** $g_2$ y todos los $\mathrm{ad}_{g_1}^kg_2$ son **campos constantes**, y el corchete de dos campos
constantes es nulo. Solo sobreviven los corchetes con una única $g_2$ y muchas $g_1$. Para moverse en
$e_{k+2}$ hay que hacer $k$ conmutaciones con $u_1$: un desplazamiento $\varepsilon$ en esa dirección cuesta
maniobras de amplitud $\varepsilon^{1/(k+1)}$.

**Verificación:** `test_ej10_crecimiento_coche_y_encadenada` (SymPy: corchetes y determinante del coche;
$\mathrm{ad}_{g_1}^kg_2$ y corchetes nulos en la forma encadenada para $n = 4, \ldots, 7$).

---

## <a id="ej11"></a>Ejercicio 11 — Transformación a forma encadenada

[← Ver el enunciado](ejercicios.md#ej11)

**a)** Con $\dot x = v\cos\theta$, $\dot y = v\sin\theta$, $\dot\theta = \omega$:

- $\dot z_1 = \omega = u_1$;
- $\dot z_2 = \dot x\cos\theta + \dot y\sin\theta + (-x\sin\theta + y\cos\theta)\omega = v - z_3\omega = u_2$;
- $\dot z_3 = \dot x\sin\theta - \dot y\cos\theta + (x\cos\theta + y\sin\theta)\omega = 0 + z_2\omega = z_2u_1$.

**b)** $X^{-1} = \begin{bmatrix}R^\top & -R^\top p\\ 0&1\end{bmatrix}$ y
$R^\top p = (x\cos\theta + y\sin\theta,\ -x\sin\theta + y\cos\theta) = (z_2, -z_3)$. Es la posición del
robot en los ejes del propio robot: $z_2$ es la componente longitudinal, que se manda directamente con
$v$, y $-z_3$ la lateral, que solo cambia combinando avance y giro. La coordenada «lenta» de la cadena es
justamente la dirección del corchete $[g_1, g_2]$.

**c)** Con $z = (x, \tan\phi/(l\cos^3\theta), \tan\theta, y)$:

- $\dot z_1 = v\cos\theta =: u_1$;
- $\dot z_3 = \sec^2\theta\,\dot\theta = \sec^2\theta\,v\tan\phi/l = z_2\,v\cos\theta = z_2u_1$;
- $\dot z_4 = v\sin\theta = \tan\theta\,v\cos\theta = z_3u_1$;
- $u_2 = \dot z_2 = \dfrac{w}{l\cos^2\phi\cos^3\theta} + \dfrac{3v\sin\theta\tan^2\phi}{l^2\cos^4\theta}$.

La transformación deja de ser válida en $\theta = \pm\pi/2$ (el coche perpendicular al eje $x$, donde
$z_3 = \tan\theta$ explota) y en $\phi = \pm\pi/2$.

**Verificación:** `test_ej11_formas_encadenadas` (SymPy: las dos transformaciones y la expresión de
$u_2$; interpretación con $X^{-1}$ de `lielib.se2`).

---

## <a id="ej12"></a>Ejercicio 12 — Base de Philip Hall y fórmula de Witt

[← Ver el enunciado](ejercicios.md#ej12)

**a)** Longitud 1: $g_1 < g_2$. Longitud 2: $[g_1, g_2]$ ($g_1<g_2$, $g_2$ generador). Longitud 3:
$[A, [g_1,g_2]]$ con $A < [g_1, g_2]$ y $g_1\le A$: $A = g_1$ o $g_2$. Longitud 4: con $B$ de longitud 3,
$B = [C, D]$ con $C\le A$: $[g_1,[g_1,[g_1,g_2]]]$ ($C = g_1\le g_1$), $[g_2,[g_1,[g_1,g_2]]]$
($g_1\le g_2$), $[g_2,[g_2,[g_1,g_2]]]$ ($g_2\le g_2$); se excluye $[g_1,[g_2,[g_1,g_2]]]$ porque
$C = g_2 > g_1 = A$. Con $A$ y $B$ de longitud 2 no hay pares, porque solo hay un elemento. Total: 2, 1, 2, 3.

**b)** Jacobi con $a = g_1$, $b = g_2$, $c = [g_1,g_2]$:
$[g_1,[g_2,c]] + [g_2,[c,g_1]] + [c,[g_1,g_2]] = 0$. El último término es $[c,c] = 0$ y
$[c, g_1] = -[g_1, c]$, así que $[g_1,[g_2,c]] = [g_2,[g_1,c]]$.

**c)** $m = 2$: $d(1) = 2$, $d(2) = (4-2)/2 = 1$, $d(3) = (8-2)/3 = 2$, $d(4) = (16-4)/4 = 3$,
$d(5) = (32-2)/5 = 6$, $d(6) = (64 - 8 - 4 + 2)/6 = 9$. $m = 3$: $3$, $3$, $8$, $18$.

**d)** $g_1$, $g_2$, $[g_1,g_2] = (\sin\theta, -\cos\theta, 0)$, $[g_1,[g_1,g_2]] = 0$ y
$[g_2,[g_1,g_2]] = (\cos\theta, \sin\theta, 0) = g_1$. En $\mathfrak{se}(2)$:
$[E_1, -E_2] = 0$ y $[E_3, -E_2] = E_1$. Los corchetes se cierran sobre un álgebra de dimensión 3: el
uniciclo «no usa» la libertad del álgebra libre.

**Verificación:** `test_ej12_hall_witt_y_uniciclo` (base y conteos frente a `lielib.noholonomos`, Jacobi
simbólico con los campos del coche, y corchetes del uniciclo).

---

## <a id="ej13"></a>Ejercicio 13 — Brockett y la linealización en un equilibrio

[← Ver el enunciado](ejercicios.md#ej13)

**a)** $F(q, u) = (v\cos\theta, v\sin\theta, \omega)$. Para $|\theta|<\pi/2$, $F = (0, \varepsilon, 0)$
exige $v\cos\theta = 0$, luego $v = 0$, luego $v\sin\theta = 0\neq\varepsilon$. La imagen de un entorno de
$(0, 0)$ no contiene ningún $(0,\varepsilon,0)$ con $\varepsilon\ne 0$: no cubre un entorno de $0$.

**b)** Si los $g_i(q_0)$ son independientes, por continuidad lo son cerca de $q_0$, y existe un vector
$w\ne 0$ (por ejemplo, ortogonal a $\mathrm{span}\{g_i(q_0)\}$) con $w\notin\mathrm{span}\{g_i(q)\}$ para
$q$ cerca de $q_0$; más aún, la proyección de $\varepsilon w$ sobre el complemento de
$\mathrm{span}\{g_i(q)\}$ no se anula para $\varepsilon\neq 0$ pequeño. Como $F(q, u) = \sum g_i(q)u_i$
está siempre en ese span, $\varepsilon w$ no está en la imagen.

**c)** En $(q_0, 0)$: $A = 0$ y $B = [g_1(q_0)\ g_2(q_0)]$, rango 2: no controlable. Con
$u = (v_0, 0)$ y la trayectoria $X_d(t) = \mathrm{Exp}(t(v_0, 0, 0))$, en $\mathfrak{se}(2)$ la
linealización es $\dot\xi = -\mathrm{ad}_{(v_0,0,0)}\xi - w$, con
$-\mathrm{ad}_{(v_0,0,0)} = \begin{bmatrix}0&0&0\\0&0&v_0\\0&0&0\end{bmatrix}$: el error de rumbo
alimenta el lateral, y $[B\ AB]$ ya tiene rango 3.

**d)** Chow–Rashevskii garantiza que se puede llegar a cualquier punto con entradas adecuadas (en lazo
abierto, o con leyes variantes en el tiempo), no que exista una realimentación suave e invariante que
haga al punto asintóticamente estable. Controlabilidad y estabilizabilidad suave son cosas distintas
para sistemas no lineales: el integrador de Brockett es el ejemplo canónico.

**Verificación:** `test_ej13_brockett_y_linealizaciones` (imagen de $F$ muestreada cerca de $q_0$, rangos
de controlabilidad en el equilibrio y a lo largo de una recta).

---

## <a id="ej14"></a>Ejercicio 14 — Dinámica del error del uniciclo y Lyapunov de Kanayama

[← Ver el enunciado](ejercicios.md#ej14)

**a)** $\frac{d}{dt}X^{-1} = -X^{-1}\dot XX^{-1} = -u^\wedge X^{-1}$. Entonces
$\dot E = -u^\wedge X^{-1}X_d + X^{-1}X_du_d^\wedge = -u^\wedge E + Eu_d^\wedge$.

**b)** Con $E = \begin{bmatrix}R_e & p_e\\0&1\end{bmatrix}$, $u^\wedge = \begin{bmatrix}\omega E & (v,0)\\0&0\end{bmatrix}$
y $u_d^\wedge$ análogo:

- bloque de rotación: $\dot R_e = -\omega ER_e + R_e\omega_dE = (\omega_d - \omega)ER_e$, luego
  $\dot\theta_e = \omega_d - \omega$;
- traslación: $\dot p_e = -\omega Ep_e - (v, 0) + R_e(v_d, 0)$. Con $Ep_e = (-y_e, x_e)$:
  $\dot x_e = \omega y_e - v + v_d\cos\theta_e$ y $\dot y_e = -\omega x_e + v_d\sin\theta_e$.

**c)** $\dot V = x_e\dot x_e + y_e\dot y_e + \sin\theta_e\,\dot\theta_e/k_y$. Los términos con $\omega$ en
$x_e\dot x_e + y_e\dot y_e$ se cancelan ($\omega x_ey_e - \omega x_ey_e$), y queda

$$
\dot V = x_e(v_d\cos\theta_e - v) + v_dy_e\sin\theta_e + \frac{\sin\theta_e}{k_y}(\omega_d - \omega).
$$

Con la ley, $v_d\cos\theta_e - v = -k_xx_e$ y $\omega_d - \omega = -v_d(k_yy_e + k_\theta\sin\theta_e)$:
el término $v_dy_e\sin\theta_e$ se cancela con $-v_dy_e\sin\theta_e$ y queda
$\dot V = -k_xx_e^2 - v_dk_\theta\sin^2\theta_e/k_y$.

**d)** $(1 - \cos\theta_e)/k_y\le V(t)\le V(0) < 2/k_y$ implica $\cos\theta_e(t) > -1$, es decir,
$\theta_e(t)\ne\pm\pi$. Como $\theta_e$ es continua y empieza en $(-\pi, \pi)$, no puede salir de ese
intervalo.

**Verificación:** `test_ej14_error_y_lyapunov` (derivada de $E$ por diferencias finitas, ecuaciones en
coordenadas, $\dot V$ con estados aleatorios y una simulación con $V(0)$ cerca de $2/k_y$).

---

## <a id="ej15"></a>Ejercicio 15 — Puente: el corchete dentro de la matriz de controlabilidad

[← Ver el enunciado](ejercicios.md#ej15)

**a)** $E = I + \xi^\wedge + O(\|\xi\|^2)$ y $u^\wedge = u_d^\wedge + w^\wedge$ en $\dot E = -u^\wedge E + Eu_d^\wedge$:

$$
\dot\xi^\wedge = -u_d^\wedge - w^\wedge - u_d^\wedge\xi^\wedge - w^\wedge\xi^\wedge + u_d^\wedge + \xi^\wedge u_d^\wedge + O(\|\xi\|^2)
= -w^\wedge - [u_d^\wedge, \xi^\wedge] + O(\|\xi\|^2, \|\xi\|\|w\|),
$$

es decir, $\dot\xi = -\mathrm{ad}_{u_d}\xi - w$ (y $\dot E\approx\dot\xi^\wedge$ a ese orden).

**b)** Con $\mathrm{ad}_{(\rho,\theta)} = \begin{bmatrix}\theta E & -E\rho\\0&0\end{bmatrix}$ y
$u_d = (v_d, 0, \omega_d)$: $-E\rho = (0, -v_d)$, así que

$$
A = -\mathrm{ad}_{u_d} = \begin{bmatrix}0 & \omega_d & 0\\ -\omega_d & 0 & v_d\\ 0&0&0\end{bmatrix},\qquad
B = -[e_1\ e_3] .
$$

$AB = -[Ae_1\ Ae_3] = -[(0, -\omega_d, 0)\ (0, v_d, 0)] = [(0, \omega_d, 0)\ (0, -v_d, 0)]$. La
segunda componente, la dirección lateral, aparece si y solo si $(v_d, \omega_d)\ne 0$; en ese caso
$[B\ AB]$ ya tiene rango 3. Si $u_d = 0$, $A = 0$ y el rango es 2.

**c)** La columna de $\delta\omega$ en $B$ es $-e_3$, y $A(-e_3) = \mathrm{ad}_{u_d}e_3 = [u_d, e_3] = v_d[e_1, e_3] + \omega_d[e_3, e_3] = v_d[e_1, e_3] = -v_de_2$.
Es el corchete de $\mathfrak{se}(2)$ que, con los campos invariantes por la izquierda, corresponde a
$[g_1, g_2] = -\tilde E_2$ (Fase 1, §12). La linealización a lo largo de una trayectoria que se
mueve **contiene** el corchete escalado por $v_d$; en un equilibrio ese término desaparece.

**d)** En una recta, $\delta v = k_xx_e$ y $\delta\omega = v_d(k_yy_e + k_\theta\theta_e)$. El bloque
$(y_e, \theta_e)$: $\dot y_e = v_d\theta_e$, $\dot\theta_e = -v_dk_yy_e - v_dk_\theta\theta_e$, con polinomio
$s^2 + v_dk_\theta s + v_d^2k_y$. Las raíces escalan con $v_d$: si $v_d\to 0$ tienden a $0$ y la
corrección lateral desaparece, de acuerdo con el ejercicio 13.

**e)** En la Fase 3, $\dot\xi = -\mathrm{ad}_u\xi$ es la dinámica (exacta) del error de estimación y
se pide **observabilidad** de $(-\mathrm{ad}_u, H)$: las medidas deben ver la dirección lateral, a la que
el rumbo se acopla a través de $\mathrm{ad}_u$. Aquí se pide **controlabilidad** de
$(-\mathrm{ad}_{u_d}, B)$: las entradas deben llegar a la dirección lateral, y lo hacen a través del
mismo acoplamiento. Es la dualidad observador–controlador: la matriz de dinámica es la misma, viene del
grupo, y en los dos casos es la referencia en movimiento ($u$ o $u_d\ne 0$) la que activa el corchete.

**Verificación:** `test_ej15_puente_controlabilidad` (A frente al jacobiano de la dinámica exacta, rangos
para varios $u_d$, columna $AB$ frente a `se2.ad`, polinomio característico del lazo cerrado lineal).

---

[← Ejercicios](ejercicios.md) · [Índice de la fase](teoria.md)
