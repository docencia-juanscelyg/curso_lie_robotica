# Fase 4 — Ejercicios

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)

> **Convenciones:** las de la Fase 1 (Solà et al., 2018): $X\oplus\tau = X\,\mathrm{Exp}(\tau)$.
> Tangente de $SE(2)$: $\tau = (\rho_x, \rho_y, \theta)$. Velocidades en el cuerpo:
> $\dot R = R\Omega^\wedge$, $\dot X = Xu^\wedge$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$,
> gravedad $-mge_3$). Errores en $SO(3)$: $\Psi = \tfrac12\mathrm{tr}(I - R_d^\top R)$,
> $e_R = \tfrac12(R_d^\top R - R^\top R_d)^\vee$, $e_\Omega = \Omega - R^\top R_d\Omega_d$.
> Uniciclo: $E = X^{-1}X_d$, con coordenadas $(x_e, y_e, \theta_e)$. Corchete de campos (Isidori):
> $[f,g] = \frac{\partial g}{\partial q}f - \frac{\partial f}{\partial q}g$.

Dificultad: ★ directo · ★★ requiere varios pasos · ★★★ requiere una idea o una deducción larga.

Las soluciones están en [soluciones.md](soluciones.md). Las comprobaciones con SymPy y NumPy de
cada solución están en [`tests/test_soluciones_fase4.py`](../tests/test_soluciones_fase4.py).
Varios ejercicios usan resultados de fases anteriores; se indica cuáles en cada enunciado.

| # | Tema | Teoría | Dificultad | Solución |
|---|------|--------|------------|----------|
| [1](#ej1) | El vector de error $e_R$ como gradiente | [§1.2](teoria/01_funciones_error.md#12-el-vector-de-error-e_r) | ★ | [ver](soluciones.md#ej1) |
| [2](#ej2) | Derivadas de las funciones de error | [§1.3](teoria/01_funciones_error.md#13-error-de-velocidad-y-derivadas) | ★★ | [ver](soluciones.md#ej2) |
| [3](#ej3) | Cotas de $\Psi$ en función de $e_R$ | [§1.2](teoria/01_funciones_error.md#12-el-vector-de-error-e_r) | ★ | [ver](soluciones.md#ej3) |
| [4](#ej4) | La obstrucción en $S^1$ y los puntos críticos de $\Psi_G$ | [§1.4](teoria/01_funciones_error.md#14-la-obstrucción-topológica) | ★★ | [ver](soluciones.md#ej4) |
| [5](#ej5) | Regulación de actitud: Lyapunov y LaSalle | [§2.2](teoria/02_control_actitud.md#22-regulación-un-pd-en-el-grupo) | ★★ | [ver](soluciones.md#ej5) |
| [6](#ej6) | Seguimiento de actitud: el lazo cerrado | [§2.3](teoria/02_control_actitud.md#23-seguimiento) | ★★ | [ver](soluciones.md#ej6) |
| [7](#ej7) | Cuadrotor: error de traslación y error de masa | [§3.2](teoria/03_cuadrotor.md#32-del-error-de-posición-a-la-actitud-deseada), [§3.4](teoria/03_cuadrotor.md#34-lazo-cerrado-y-estabilidad) | ★★ | [ver](soluciones.md#ej7) |
| [8](#ej8) | Cuadrotor: derivadas de $R_d$ | [§3.3](teoria/03_cuadrotor.md#33-velocidad-angular-deseada) | ★★ | [ver](soluciones.md#ej8) |
| [9](#ej9) | Frobenius y el integrador de Brockett | [§4](teoria/04_distribuciones.md) | ★★ | [ver](soluciones.md#ej9) |
| [10](#ej10) | Filtraciones y vectores de crecimiento | [§5.1](teoria/05_controlabilidad_noholonomos.md#51-la-filtración-de-una-distribución), [§5.3](teoria/05_controlabilidad_noholonomos.md#53-cuatro-ejemplos) | ★★ | [ver](soluciones.md#ej10) |
| [11](#ej11) | Transformación a forma encadenada | [§5.4](teoria/05_controlabilidad_noholonomos.md#54-transformación-a-forma-encadenada) | ★★ | [ver](soluciones.md#ej11) |
| [12](#ej12) | Base de Philip Hall y fórmula de Witt | [§5.2](teoria/05_controlabilidad_noholonomos.md#52-base-de-philip-hall) | ★ | [ver](soluciones.md#ej12) |
| [13](#ej13) | Brockett y la linealización en un equilibrio | [§6.2–6.3](teoria/06_uniciclo_se2.md#62-linealizar-en-un-equilibrio-no-funciona) | ★★ | [ver](soluciones.md#ej13) |
| [14](#ej14) | Dinámica del error del uniciclo y Lyapunov de Kanayama | [§7.2–7.3](teoria/07_seguimiento_uniciclo.md#72-el-error-en-el-grupo) | ★★ | [ver](soluciones.md#ej14) |
| [15](#ej15) | Puente: el corchete dentro de la matriz de controlabilidad | [§7.4–7.5](teoria/07_seguimiento_uniciclo.md#74-lectura-en-el-álgebra-la-linealización-a-lo-largo-de-la-referencia) | ★★★ | [ver](soluciones.md#ej15) |

---

### <a id="ej1"></a>Ejercicio 1 ★ — El vector de error $e_R$ como gradiente

[Ver la solución →](soluciones.md#ej1)

a) Demuestra que, para cualquier matriz $M\in\mathbb R^{3\times3}$ y $\sigma\in\mathbb R^3$,
   $-\tfrac12\,\mathrm{tr}(M\sigma^\wedge) = \tfrac12\big((M - M^\top)^\vee\big)\cdot\sigma$.
   *Pista:* separa $M$ en parte simétrica y antisimétrica.

b) Concluye que $\Psi(R\,\mathrm{Exp}(\sigma), R_d) = \Psi(R, R_d) + e_R\cdot\sigma + O(\|\sigma\|^2)$.

c) Con $R_d^\top R = \mathrm{Exp}(\alpha n)$, usa la fórmula de Rodrigues para demostrar que
   $\Psi = 1 - \cos\alpha$ y $e_R = \sin\alpha\,n$.

d) ¿Qué relación hay entre $e_R$ y $R\ominus R_d = \mathrm{Log}(R_d^\top R)$? ¿Cuándo coinciden a primer
   orden y cuándo se diferencian cualitativamente?

---

### <a id="ej2"></a>Ejercicio 2 ★★ — Derivadas de las funciones de error

[Ver la solución →](soluciones.md#ej2)

Sean $\dot R = R\Omega^\wedge$ y $\dot R_d = R_d\Omega_d^\wedge$, y $\tilde R = R_d^\top R$.

a) Demuestra que $\dot{\tilde R} = \tilde R\,e_\Omega^\wedge$. Interpreta $e_\Omega$.

b) Deduce $\dot\Psi = e_R\cdot e_\Omega$ a partir del ejercicio 1.

c) Demuestra que $\dot e_R = C(\tilde R)\,e_\Omega$ con
   $C(\tilde R) = \tfrac12\big(\mathrm{tr}(\tilde R^\top)I - \tilde R^\top\big)$.
   *Pista:* $(AB - B^\top A^\top)^\vee$ con $B$ antisimétrica; usa
   $(x^\wedge A + A^\top x^\wedge)^\vee = (\mathrm{tr}(A)I - A)\,x$.

d) Con $\tilde R = \mathrm{Exp}(\alpha n)$, calcula los valores singulares de $C$ y demuestra
   que $\|C\|\le 1$. ¿Para qué ángulo es $C$ singular y qué significa?

---

### <a id="ej3"></a>Ejercicio 3 ★ — Cotas de $\Psi$ en función de $e_R$

[Ver la solución →](soluciones.md#ej3)

a) Demuestra la identidad exacta $\|e_R\|^2 = \Psi(2 - \Psi)$.

b) Deduce que $\tfrac12\|e_R\|^2\le\Psi$ siempre y que $\Psi\le\|e_R\|^2/(2 - \psi_1)$ si
   $\Psi\le\psi_1 < 2$.

c) ¿Por qué no existe una cota superior de $\Psi$ en función de $\|e_R\|^2$ válida en todo $SO(3)$?

---

### <a id="ej4"></a>Ejercicio 4 ★★ — La obstrucción en $S^1$ y los puntos críticos de $\Psi_G$

[Ver la solución →](soluciones.md#ej4)

a) Sea $\dot\alpha = F(\alpha)$ un campo continuo en la circunferencia $S^1$ ($F$ continua y
   $2\pi$-periódica) con un equilibrio asintóticamente estable en $\alpha = 0$. Demuestra que $F$ se
   anula en algún otro punto, así que la estabilidad no puede ser global. *Pista:* signo de $F$ a cada
   lado de 0 y teorema de Bolzano.

b) Para $\Psi_G(R) = \tfrac12\mathrm{tr}\big(G(I - R)\big)$ con $R_d = I$ y $G = \mathrm{diag}(g_1, g_2, g_3)$,
   $g_i > 0$ distintos, demuestra que el gradiente por la derecha es
   $\tfrac12(GR - R^\top G)^\vee$ y que sus ceros son exactamente
   $I$, $\mathrm{diag}(1,-1,-1)$, $\mathrm{diag}(-1,1,-1)$ y $\mathrm{diag}(-1,-1,1)$.

c) Con $G = I$, ¿cuál es el conjunto de puntos críticos? ¿Por qué decimos que es «más grande»?

---

### <a id="ej5"></a>Ejercicio 5 ★★ — Regulación de actitud: Lyapunov y LaSalle

[Ver la solución →](soluciones.md#ej5)

Con $\dot R = R\Omega^\wedge$, $J\dot\Omega + \Omega\times J\Omega = M$ y $M = -k_Re_R - k_\Omega\Omega$
($\Omega_d = 0$):

a) Demuestra que $V = k_R\Psi + \tfrac12\Omega^\top J\Omega$ cumple $\dot V = -k_\Omega\|\Omega\|^2$.

b) Aplica el principio de invariancia de LaSalle para identificar los conjuntos a los que pueden
   converger las trayectorias.

c) Demuestra que los equilibrios con $\Psi = 2$ no son estables. *Pista:* compara $V$ en el
   equilibrio y en un punto cercano con $\Omega = 0$.

d) Simula desde $179°$ y desde $180°$ exactos con $\Omega(0) = 0$. ¿Qué pasa en cada caso y por qué
   el segundo no contradice la estabilidad casi global?

---

### <a id="ej6"></a>Ejercicio 6 ★★ — Seguimiento de actitud: el lazo cerrado

[Ver la solución →](soluciones.md#ej6)

a) Con el momento de Lee, Leok y McClamroch (2010) del [§2.3](teoria/02_control_actitud.md#23-seguimiento),
   demuestra que $J\dot e_\Omega = -k_Re_R - k_\Omega e_\Omega$.

b) Con $V_0 = \tfrac12 e_\Omega\cdot Je_\Omega + k_R\Psi$, demuestra que $\dot V_0 = -k_\Omega\|e_\Omega\|^2$
   y que, si $\tfrac12\lambda_{\max}(J)\|e_\Omega(0)\|^2 < k_R(2 - \Psi(0))$, entonces $\Psi(t) < 2$
   para todo $t$.

c) Linealiza el lazo cerrado alrededor de $e_R = e_\Omega = 0$ con $J = jI$ y da los polos en función
   de $k_R$, $k_\Omega$ y $j$. ¿Qué amortiguamiento da $k_\Omega = 2\sqrt{jk_R}$?

---

### <a id="ej7"></a>Ejercicio 7 ★★ — Cuadrotor: error de traslación y error de masa

[Ver la solución →](soluciones.md#ej7)

Con el modelo y el controlador del [§3](teoria/03_cuadrotor.md) ($z$ hacia arriba):

a) Demuestra que $m\dot e_v = -k_xe_x - k_ve_v + X$ con $X = (F_d\cdot Re_3)Re_3 - F_d$.

b) Demuestra que $\|X\| = \|F_d\|\sin\beta$, donde $\beta$ es el ángulo entre $Re_3$ y $b_{3d}$, y que
   $\|X\|\le\|F_d\|\,\|e_R\|$ si $\Psi(R, R_d) < 1$. *Pista:* $\beta$ no puede superar el ángulo de
   $R_d^\top R$.

c) En vuelo estacionario, demuestra que $f = mg$ y $R_d = R_z(\psi_d)$.

d) Si el controlador usa una masa estimada $\hat m$ y la real es $m$, calcula el error de altura en
   régimen permanente. ¿Qué signo tiene si $\hat m < m$?

---

### <a id="ej8"></a>Ejercicio 8 ★★ — Cuadrotor: derivadas de $R_d$

[Ver la solución →](soluciones.md#ej8)

a) Para $n = u/\|u\|$, deduce las expresiones de $\dot n$ y $\ddot n$ del [§3.3](teoria/03_cuadrotor.md#33-velocidad-angular-deseada).
   Demuestra que $n\cdot\dot n = 0$.

b) Demuestra que si $\dot R_d = R_d\Omega_d^\wedge$, entonces
   $\ddot R_d = R_d\big((\Omega_d^\wedge)^2 + \dot\Omega_d^\wedge\big)$, y deduce la fórmula de
   $\dot\Omega_d$.

c) ¿Por qué el cálculo de $\dot\Omega_d$ necesita la cuarta derivada de $x_d$ pero no el momento $M$?

---

### <a id="ej9"></a>Ejercicio 9 ★★ — Frobenius y el integrador de Brockett

[Ver la solución →](soluciones.md#ej9)

a) Para $g_1 = (1, 0, y)$ y $g_2 = (0, 1, x)$ en $\mathbb R^3$, demuestra que la distribución es
   involutiva y encuentra una función $h$ con $dh(g_1) = dh(g_2) = 0$.

b) Para el integrador de Brockett, $g_1 = (1, 0, -y)$, $g_2 = (0, 1, x)$, calcula $[g_1, g_2]$ y
   demuestra que un ciclo cerrado en $(x, y)$ que encierra un área $A$ (recorrido en sentido
   antihorario) cambia $z$ en $2A$.

c) Demuestra que la forma encadenada de dimensión 3, $\dot z_1 = u_1$, $\dot z_2 = u_2$,
   $\dot z_3 = z_2u_1$, se lleva al integrador de Brockett con el cambio
   $x = z_2$, $y = z_1$, $z = 2z_3 - z_1z_2$ (y un cambio de entradas que debes dar).

---

### <a id="ej10"></a>Ejercicio 10 ★★ — Filtraciones y vectores de crecimiento

[Ver la solución →](soluciones.md#ej10)

a) Calcula a mano el vector de crecimiento del coche $(x, y, \theta, \phi)$ del
   [§5.3](teoria/05_controlabilidad_noholonomos.md#53-cuatro-ejemplos) y el determinante de
   $[g_1, g_2, [g_1,g_2], [g_1,[g_1,g_2]]]$.

b) Para la forma encadenada de dimensión $n$, demuestra por inducción que
   $\mathrm{ad}_{g_1}^k g_2 = (-1)^k e_{k+2}$ para $k = 1, \ldots, n-2$, y concluye que el crecimiento
   es $(2, 3, \ldots, n)$.

c) ¿Por qué en la forma encadenada los corchetes que contienen $g_2$ dos veces, como
   $[g_2, [g_1, g_2]]$, son nulos? ¿Qué dice eso sobre lo que «cuesta» cada dirección?

---

### <a id="ej11"></a>Ejercicio 11 ★★ — Transformación a forma encadenada

[Ver la solución →](soluciones.md#ej11)

a) Verifica que el cambio del [§5.4](teoria/05_controlabilidad_noholonomos.md#54-transformación-a-forma-encadenada)
   lleva el uniciclo a forma encadenada, con $u_1 = \omega$ y $u_2 = v - z_3\omega$.

b) Interpreta $(z_2, z_3)$ en términos de $X^{-1}$ (Fase 1, §3). ¿Por qué tiene sentido que la
   coordenada «lenta» $z_3$ sea la posición lateral vista desde el robot?

c) Verifica la transformación del coche a forma encadenada de dimensión 4 y da $u_2$ en función de
   $(v, w)$ y del estado. ¿Dónde deja de ser válida?

---

### <a id="ej12"></a>Ejercicio 12 ★ — Base de Philip Hall y fórmula de Witt

[Ver la solución →](soluciones.md#ej12)

a) Construye la base de Philip Hall de dos generadores hasta longitud 4 con las reglas del
   [§5.2](teoria/05_controlabilidad_noholonomos.md#52-base-de-philip-hall).

b) Demuestra con la identidad de Jacobi que $[g_1,[g_2,[g_1,g_2]]] = [g_2,[g_1,[g_1,g_2]]]$.

c) Comprueba la fórmula de Witt para $m = 2$, $L = 1,\ldots,6$ y para $m = 3$, $L = 1, \ldots, 4$.

d) Para el uniciclo, evalúa todos los elementos de la base hasta longitud 3. ¿Cuáles son nulos y
   cuáles coinciden con otros? Relaciónalo con los corchetes de $\mathfrak{se}(2)$.

---

### <a id="ej13"></a>Ejercicio 13 ★★ — Brockett y la linealización en un equilibrio

[Ver la solución →](soluciones.md#ej13)

a) Demuestra que la condición de Brockett falla para el uniciclo en $q_0 = 0$.

b) Generaliza: si $\dot q = \sum_{i=1}^m g_i(q)u_i$ con $m < n$ y los $g_i(q_0)$ linealmente
   independientes, la condición falla en $q_0$.

c) Linealiza el uniciclo en $(q_0, u = 0)$ y demuestra que no es controlable. Linealízalo en
   $(q_0, u = (v_0, 0))$ con $v_0\ne 0$ en el sistema de coordenadas de $SE(2)$ y explica qué
   cambia (anticipo del ejercicio 15).

d) El integrador de Brockett tiene el mismo problema. ¿Por qué no contradice esto el teorema de
   Chow–Rashevskii?

---

### <a id="ej14"></a>Ejercicio 14 ★★ — Dinámica del error del uniciclo y Lyapunov de Kanayama

[Ver la solución →](soluciones.md#ej14)

a) Con $\dot X = Xu^\wedge$, $\dot X_d = X_du_d^\wedge$ y $E = X^{-1}X_d$, demuestra
   $\dot E = -u^\wedge E + Eu_d^\wedge$.

b) Escribe $E$ en coordenadas $(x_e, y_e, \theta_e)$ y obtén las ecuaciones del [§7.2](teoria/07_seguimiento_uniciclo.md#72-el-error-en-el-grupo).

c) Con la ley de Kanayama, demuestra que
   $\dot V = -k_xx_e^2 - v_dk_\theta\sin^2\theta_e/k_y$.

d) Demuestra que, si $V(0) < 2/k_y$, $|\theta_e(t)| < \pi$ para todo $t$.

---

### <a id="ej15"></a>Ejercicio 15 ★★★ — Puente: el corchete dentro de la matriz de controlabilidad

[Ver la solución →](soluciones.md#ej15)

Este ejercicio retoma el ejercicio 15 de la Fase 3.

a) Con $E = \mathrm{Exp}(\xi)$ y $u = u_d + w$, deduce $\dot\xi = -\mathrm{ad}_{u_d}\xi - w + O(\|\xi\|^2, \|\xi\|\|w\|)$.

b) Escribe $A = -\mathrm{ad}_{u_d}$ y $B$ para $u_d = (v_d, 0, \omega_d)$ y demuestra que
   $[B\ AB\ A^2B]$ tiene rango 3 si y solo si $(v_d, \omega_d)\ne 0$.

c) Demuestra que la columna $AB$ correspondiente a $\delta\omega$ es $\mathrm{ad}_{u_d}e_3$, y que vale
   $v_d[e_1, e_3]$. Relaciónalo con el corchete $[g_1, g_2]$ de los campos del uniciclo.

d) Linealiza la ley de Kanayama en una recta ($\omega_d = 0$) y demuestra que el polinomio
   característico del bloque lateral es $s^2 + v_dk_\theta s + v_d^2k_y$. ¿Qué ocurre si $v_d\to 0$?

e) En la Fase 3, el error de estimación entre dos copias del uniciclo con la misma entrada cumplía
   $\dot\xi = -\mathrm{ad}_u\xi$ exactamente. Compara: ¿qué papel juega $-\mathrm{ad}$ en cada caso,
   qué se pide (observabilidad o controlabilidad) y de dónde sale cada propiedad?

---

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)
