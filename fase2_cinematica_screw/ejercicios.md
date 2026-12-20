# Fase 2 — Ejercicios

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)

> **Convenciones:** las de la Fase 1 (Solà et al., 2018; perturbación por la derecha). Twists y
> ejes de tornillo en el orden $\mathcal V = (v, \omega)$, $\mathcal S = (v,\omega)$ (traslación
> primero, como $\tau = (\rho,\theta)$ de $SE(3)$); wrenches $\mathcal F = (f, m)$. Lynch & Park
> usan $(\omega, v)$ y $(m, f)$. $\{s\}$ es el marco espacial, $\{b\}$ el de la herramienta y
> $T = T_{sb}$. $E_i = \mathrm{Exp}(\mathcal S_i\theta_i)$. Corchete de campos (Isidori):
> $[f,g] = \frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$.

Dificultad: ★ directo · ★★ requiere varios pasos · ★★★ requiere una idea o una deducción larga.

Las soluciones están en [soluciones.md](soluciones.md). Las comprobaciones con SymPy y NumPy de
cada solución están en [`tests/test_soluciones_fase2.py`](../tests/test_soluciones_fase2.py).
Varios ejercicios usan resultados de la Fase 1; se indica cuáles en cada enunciado.

| # | Tema | Teoría | Dificultad | Solución |
|---|------|--------|------------|----------|
| [1](#ej1) | Twists de un movimiento de carrusel | [§1](teoria/01_twists.md) | ★ | [ver](soluciones.md#ej1) |
| [2](#ej2) | Ejes de tornillo y su lectura inversa | [§2](teoria/02_tornillos.md) | ★ | [ver](soluciones.md#ej2) |
| [3](#ej3) | PoE de un brazo plano 2R | [§4](teoria/04_poe.md) | ★ | [ver](soluciones.md#ej3) |
| [4](#ej4) | La exponencial de un tornillo | [§2](teoria/02_tornillos.md) | ★★ | [ver](soluciones.md#ej4) |
| [5](#ej5) | Teorema de Chasles en el plano y en el espacio | [§2](teoria/02_tornillos.md) | ★★ | [ver](soluciones.md#ej5) |
| [6](#ej6) | Wrenches: cambio de marco, eje central y reciprocidad | [§3](teoria/03_wrenches.md) | ★★ | [ver](soluciones.md#ej6) |
| [7](#ej7) | Robot SCARA: PoE y jacobiano espacial | [§4](teoria/04_poe.md), [§6](teoria/06_jacobianos.md) | ★★ | [ver](soluciones.md#ej7) |
| [8](#ej8) | De Denavit–Hartenberg a PoE | [§5](teoria/05_dh.md) | ★★ | [ver](soluciones.md#ej8) |
| [9](#ej9) | Jacobianos del 2R: espacial, del cuerpo y singularidades | [§6](teoria/06_jacobianos.md) | ★★ | [ver](soluciones.md#ej9) |
| [10](#ej10) | Estática y elipses en el 2R | [§7](teoria/07_estatica_singularidades.md) | ★★ | [ver](soluciones.md#ej10) |
| [11](#ej11) | La derivada del jacobiano y la aceleración | [§6.5](teoria/06_jacobianos.md#65-la-segunda-derivada-es-un-corchete-de-lie) | ★★★ | [ver](soluciones.md#ej11) |
| [12](#ej12) | Newton en el grupo y convergencia cuadrática | [§8](teoria/08_ik_newton.md) | ★★★ | [ver](soluciones.md#ej12) |
| [13](#ej13) | Puente: Maurer–Cartan como condición de integrabilidad | [§6](teoria/06_jacobianos.md), [Fase 1 §12](../fase1_grupos_de_lie/teoria/12_puente_campos.md) | ★★★ | [ver](soluciones.md#ej13) |

---

### <a id="ej1"></a>Ejercicio 1 ★ — Twists de un movimiento de carrusel

[Ver la solución →](soluciones.md#ej1)

Un sólido se mueve según

$$
T(t) = \begin{bmatrix} R_z(\omega t) & (\rho\cos\omega t,\ \rho\sin\omega t,\ c\,t)^\top\\ 0 & 1\end{bmatrix},
$$

con $\omega, \rho, c$ constantes: gira alrededor del eje $z$ a radio $\rho$ mientras sube con
velocidad $c$.

a) Calcula el twist del cuerpo $\mathcal V_b = (T^{-1}\dot T)^\vee$ y el espacial
$\mathcal V_s = (\dot TT^{-1})^\vee$.

b) Comprueba que $\mathcal V_s = \mathrm{Ad}_T\mathcal V_b$.

c) Los dos twists resultan constantes. Deduce que $T(t) = \mathrm{Exp}(t\mathcal V_s)\,T(0) = T(0)\,\mathrm{Exp}(t\mathcal V_b)$.

d) Interpreta $v_s$: ¿qué punto del sólido se mueve con esa velocidad? Da el eje y el paso del
movimiento helicoidal.

---

### <a id="ej2"></a>Ejercicio 2 ★ — Ejes de tornillo y su lectura inversa

[Ver la solución →](soluciones.md#ej2)

a) Demuestra que $\mathcal S = (-\hat s\times q + h\hat s, \hat s)$ no cambia si se sustituye $q$
por otro punto del mismo eje, $q + \lambda\hat s$.

b) Escribe el eje de una articulación de rotación de dirección $\hat s = (0,1,0)$ que pasa por
$q = (1, 0, 2)$.

c) Un sólido tiene el twist $\mathcal V = (1, 2, 3,\ 0, 0, 2)$. Calcula la dirección del eje, la
velocidad angular, el paso y el punto del eje más cercano al origen.

d) Demuestra que, para $\omega\neq0$, el punto $q = \hat s\times v/\|\omega\|$ está en el eje y es
el más cercano al origen.

---

### <a id="ej3"></a>Ejercicio 3 ★ — PoE de un brazo plano 2R

[Ver la solución →](soluciones.md#ej3)

Un brazo plano tiene dos articulaciones de rotación de eje $z$, en $(0,0,0)$ y $(L_1, 0, 0)$ en la
configuración de referencia, y la herramienta en $(L_1+L_2, 0, 0)$, con sus ejes paralelos a los
del mundo.

a) Escribe $M$, $\mathcal S_1$ y $\mathcal S_2$.

b) Calcula $T(\theta) = \mathrm{Exp}(\mathcal S_1\theta_1)\mathrm{Exp}(\mathcal S_2\theta_2)M$ y
comprueba que la posición de la herramienta es la de la trigonometría habitual.

c) Calcula los ejes en el marco de la herramienta, $\mathcal B_i = \mathrm{Ad}_{M^{-1}}\mathcal S_i$,
e interprétalos geométricamente.

---

### <a id="ej4"></a>Ejercicio 4 ★★ — La exponencial de un tornillo

[Ver la solución →](soluciones.md#ej4)

Sea $\mathcal S = (-\hat s\times q + h\hat s, \hat s)$ con $\|\hat s\| = 1$, y
$R = \mathrm{Exp}(\hat s\theta)$.

a) A partir de la serie de $V$ ([Fase 1, §5.3](../fase1_grupos_de_lie/teoria/05_exp_log.md#53-formas-cerradas)),
demuestra que $V(\hat s\theta)\,\theta\,\hat s^\wedge = R - I$ y que $V(\hat s\theta)\,\hat s = \hat s$.

b) Deduce que
$\mathrm{Exp}(\mathcal S\theta) = \begin{bmatrix} R & (I-R)\,q + h\theta\,\hat s\\ 0 & 1\end{bmatrix}$
para **cualquier** punto $q$ del eje (no hace falta que $q\perp\hat s$).

c) Llega a la misma fórmula por otro camino: comprueba que
$\mathcal S = \mathrm{Ad}_{X_q}(h\hat s, \hat s)$ con $X_q = \begin{bmatrix}I & q\\0&1\end{bmatrix}$
y usa $X\,\mathrm{Exp}(\tau)\,X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\tau)$ ([Fase 1, ejercicio 7](../fase1_grupos_de_lie/ejercicios.md)).

d) ¿Qué trayectoria describe el punto $q$? ¿Y un punto a distancia $r$ del eje?

---

### <a id="ej5"></a>Ejercicio 5 ★★ — Teorema de Chasles en el plano y en el espacio

[Ver la solución →](soluciones.md#ej5)

a) **Plano.** Sea $X = (R(\varphi), t)\in SE(2)$ con $\varphi\notin 2\pi\mathbb{Z}$. Demuestra que
existe un único punto fijo $c$ ($Rc + t = c$), que $X$ es la rotación de ángulo $\varphi$ alrededor
de $c$ y que $c = \frac{1}{\varphi}[1]_\times\rho$, donde $(\rho, \varphi) = \mathrm{Log}(X)$.
¿Qué ocurre si $\varphi = 0$?

b) **Espacio.** Sea $T = (R, t)\in SE(3)$ con ángulo de rotación $\theta\in(0,\pi)$ y eje
$\hat s$. Demuestra que el avance a lo largo del eje del tornillo es $h\theta = \hat s\cdot t$ y,
por tanto, que no depende de qué punto del eje se tome como referencia.

c) Para $T$ con $R = R_x(\pi/2)$ y $t = (1, 2, 0)$, calcula el eje, el paso y el ángulo del
movimiento helicoidal.

---

### <a id="ej6"></a>Ejercicio 6 ★★ — Wrenches: cambio de marco, eje central y reciprocidad

[Ver la solución →](soluciones.md#ej6)

a) Deduce $\mathcal F_b = \mathrm{Ad}_{T_{ab}}^\top\mathcal F_a$ de la invariancia de la potencia y
escribe $f_b$ y $m_b$ explícitamente.

b) **Eje central.** Para un wrench con $f\neq0$, el momento respecto a un punto $p$ es
$m_p = m - p\times f$. Demuestra que los puntos donde $m_p\parallel f$ forman la recta
$p = \frac{f\times m}{\|f\|^2} + \lambda f$, y que el **paso del wrench**
$h = \frac{f\cdot m}{\|f\|^2}$ es el mismo en todos los marcos.

c) **Reciprocidad.** Una articulación de rotación de eje $\mathcal S$ transmite sin par motor todo
wrench con $\mathcal S^\top\mathcal F = 0$. Comprueba que lo son: (i) una fuerza cuya línea de
acción corta el eje; (ii) un par puro perpendicular al eje. ¿Qué dimensión tiene el subespacio de
wrenches recíprocos a $\mathcal S$?

---

### <a id="ej7"></a>Ejercicio 7 ★★ — Robot SCARA: PoE y jacobiano espacial

[Ver la solución →](soluciones.md#ej7)

Un SCARA tiene cuatro articulaciones: rotación de eje $z$ por el origen; rotación de eje $z$ por
$(L_1, 0, 0)$; prismática a lo largo de $z$; rotación de eje $z$ por $(L_1+L_2, 0, 0)$. En la
configuración de referencia la herramienta está en $(L_1+L_2, 0, h_0)$ con los ejes del mundo.

a) Escribe $M$ y los cuatro ejes $\mathcal S_i$.

b) Calcula $T(\theta)$ con el PoE: posición de la herramienta y ángulo de guiñada.

c) Calcula las columnas del jacobiano espacial con
$J_{s,i} = \mathrm{Ad}_{E_1\cdots E_{i-1}}\mathcal S_i$ e interprétalas como los ejes actuales.

d) Comprueba que $\mathcal V_s = J_s\dot\theta$ derivando $T(\theta(t))$.

---

### <a id="ej8"></a>Ejercicio 8 ★★ — De Denavit–Hartenberg a PoE

[Ver la solución →](soluciones.md#ej8)

a) Demuestra que la cadena DH
$T = \mathrm{Rot}_z(\theta_1)C_1\cdots\mathrm{Rot}_z(\theta_n)C_n$ es el PoE con
$\mathcal S_i = \mathrm{Ad}_{F_{i-1}}E_6$, $F_{i-1} = C_1\cdots C_{i-1}$, $M = F_n$, y que
$\mathcal S_i = (-z_{i-1}\times o_{i-1}, z_{i-1})$.

b) Aplica el resultado al brazo RRR con tabla DH $(a, \alpha, d)$: $(0, \pi/2, d_1)$,
$(a_2, 0, 0)$, $(a_3, 0, 0)$. Escribe $M$ y los tres ejes.

c) Comprueba simbólicamente que el PoE y la cadena DH dan la misma $T(\theta)$.

---

### <a id="ej9"></a>Ejercicio 9 ★★ — Jacobianos del 2R: espacial, del cuerpo y singularidades

[Ver la solución →](soluciones.md#ej9)

Con el brazo del ejercicio 3:

a) Calcula $J_s(\theta)$ y $J_b(\theta)$ ($6\times2$).

b) Comprueba que $J_s = \mathrm{Ad}_T J_b$.

c) El bloque lineal plano de $J_b$ (filas $v_x, v_y$) es una matriz $2\times2$. Calcula su
determinante y las configuraciones singulares.

d) El bloque lineal plano de $J_s$ tiene determinante nulo **en todas las configuraciones**.
¿Por qué no contradice esto el apartado (c)? (Pista: [teoría §1.1](teoria/01_twists.md#11-twist-del-cuerpo-y-twist-espacial).)

e) Comprueba que $J_b$ es el jacobiano derecho de $\theta\mapsto T(\theta)$ en el sentido de la
[Fase 1, §8.1](../fase1_grupos_de_lie/teoria/08_jacobianos.md#81-jacobiano-derecho-de-una-función), y $J_s$ el izquierdo.

---

### <a id="ej10"></a>Ejercicio 10 ★★ — Estática y elipses en el 2R

[Ver la solución →](soluciones.md#ej10)

Con el brazo del ejercicio 3, la herramienta ejerce sobre el entorno una fuerza $f$ en el plano,
sin momento en la punta.

a) Escribe el wrench en $\{s\}$ y calcula $\tau = J_s^\top\mathcal F_s$. Comprueba que coincide con
$J_v^\top f$, donde $J_v$ es el jacobiano de la posición de la herramienta.

b) Con el brazo estirado ($\theta_2 = 0$), halla las fuerzas que el brazo soporta con par nulo.
Interprétalo.

c) Con $L_1 = L_2 = 1$ y $\theta = (0, \pi/2)$, calcula los semiejes de las elipses de velocidad y
de fuerza. ¿Qué número aparece?

---

### <a id="ej11"></a>Ejercicio 11 ★★★ — La derivada del jacobiano y la aceleración

[Ver la solución →](soluciones.md#ej11)

a) Demuestra que $\frac{\partial J_{s,j}}{\partial\theta_i} = [J_{s,i}, J_{s,j}] = \mathrm{ad}_{J_{s,i}}J_{s,j}$
si $i<j$, y $0$ si $i\ge j$.

b) Deduce
$\dot{\mathcal V}_s = J_s\ddot\theta + \sum_{i<j}[J_{s,i}, J_{s,j}]\,\dot\theta_i\dot\theta_j$.

c) Para el 2R, calcula $[J_{s,1}, J_{s,2}]$ y, con $\ddot p = \dot\omega_s\times p + \omega_s\times\dot p + \dot v_s$,
la aceleración de la herramienta. Compárala con la segunda derivada de la trigonometría.

---

### <a id="ej12"></a>Ejercicio 12 ★★★ — Newton en el grupo y convergencia cuadrática

[Ver la solución →](soluciones.md#ej12)

Sea $r(\theta) = T_d\ominus T(\theta) = \mathrm{Log}(T(\theta)^{-1}T_d)$.

a) Con la tabla de bloques elementales de la [Fase 1, §8.3](../fase1_grupos_de_lie/teoria/08_jacobianos.md#83-jacobianos-de-los-bloques-elementales) y la regla de la cadena, demuestra que
$\frac{\partial r}{\partial\theta} = -J_l^{-1}(r)\,J_b(\theta)$.

b) Demuestra que $J_l(r)\,r = r$ y que $J_l^{-1}(r) = I - \tfrac12\mathrm{ad}_r + O(\|r\|^2)$.

c) Demuestra que, si $J_b$ tiene rango completo de filas, el paso de Newton exacto
$\left(J_l^{-1}(r)J_b\right)^{+}r$ es **idéntico** al de Lynch & Park, $J_b^{+}r$. Concluye que
este converge localmente de forma cuadrática.

d) Con $n<6$ los pasos ya no coinciden. Explica por qué y compruébalo numéricamente con tres
articulaciones del brazo 6R y una pose objetivo cualquiera.

e) Comprueba numéricamente (a) con diferencias finitas y la convergencia cuadrática con los
cocientes $e_{k+1}/e_k^2$.

---

### <a id="ej13"></a>Ejercicio 13 ★★★ — Puente: Maurer–Cartan como condición de integrabilidad

[Ver la solución →](soluciones.md#ej13)

Este ejercicio conecta la cinemática con la involutividad y el teorema de Frobenius.

a) Demuestra que, para todo $i, j$,
$\frac{\partial J_{s,j}}{\partial\theta_i} - \frac{\partial J_{s,i}}{\partial\theta_j} = [J_{s,i}, J_{s,j}]$.
(Usa el ejercicio 11, o deriva directamente $\partial_iT = J_{s,i}^\wedge T$ e iguala las derivadas
cruzadas.)

b) Demuestra la versión del cuerpo:
$\frac{\partial J_{b,j}}{\partial\theta_i} - \frac{\partial J_{b,i}}{\partial\theta_j} = -[J_{b,i}, J_{b,j}]$.
¿Por qué cambia el signo? Relaciónalo con los campos invariantes por la izquierda y por la derecha
de la [Fase 1, §12.2](../fase1_grupos_de_lie/teoria/12_puente_campos.md#122-campos-invariantes-por-la-izquierda).

c) **Integrabilidad.** Sea $A(\theta)\in\mathbb{R}^{6\times n}$ una familia cualquiera de «twists»
que dependen de $\theta$. Demuestra que, si existe $T(\theta)$ con
$\partial_iT\,T^{-1} = A_i(\theta)^\wedge$, entonces $A$ cumple la ecuación de (a), llamada de
**Maurer–Cartan**. (El recíproco local es el teorema de Frobenius.)

d) Contrasta con el uniciclo de la Fase 1 ([ejercicio 13](../fase1_grupos_de_lie/ejercicios.md)): allí los campos de entrada no cumplen
una condición de este tipo, porque su corchete se sale de la distribución. ¿Qué tiene que ver eso
con la diferencia entre un manipulador (holónomo) y un robot móvil no holónomo?

---

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)
