# Fase 3 — Ejercicios

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)

> **Convenciones:** las de la Fase 1 (Solà et al., 2018): $X\oplus\delta = X\,\mathrm{Exp}(\delta)$.
> Tangente de $SE(2)$: $\tau = (\rho_x, \rho_y, \theta)$; de $SE_2(3)$: $\tau = (\rho, \nu, \theta)$
> (posición, velocidad, rotación), con $X = (R, v, p)$. Errores: $\eta^L = \hat X^{-1}X = \mathrm{Exp}(\delta)$
> (ESKF) y $\eta^R = X\hat X^{-1} = \mathrm{Exp}(\xi)$ (RIEKF). $E = [1]_\times = \begin{bmatrix}0&-1\\1&0\end{bmatrix}$.
> Corchete de campos (Isidori): $[f,g] = \frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$.

Dificultad: ★ directo · ★★ requiere varios pasos · ★★★ requiere una idea o una deducción larga.

Las soluciones están en [soluciones.md](soluciones.md). Las comprobaciones con SymPy y NumPy de
cada solución están en [`tests/test_soluciones_fase3.py`](../tests/test_soluciones_fase3.py).
Varios ejercicios usan resultados de las Fases 1 y 2; se indica cuáles en cada enunciado.

| # | Tema | Teoría | Dificultad | Solución |
|---|------|--------|------------|----------|
| [1](#ej1) | Gaussiana concentrada a la derecha y a la izquierda | [§0](teoria/00_estimar_en_grupos.md), [§1](teoria/01_eskf.md) | ★ | [ver](soluciones.md#ej1) |
| [2](#ej2) | Jacobianos de observación en $SE(2)$ | [§2](teoria/02_ekf_se2.md) | ★ | [ver](soluciones.md#ej2) |
| [3](#ej3) | El NEES y la distribución $\chi^2$ | [§6](teoria/06_consistencia_nees.md) | ★ | [ver](soluciones.md#ej3) |
| [4](#ej4) | El reset de la covarianza | [§1.4](teoria/01_eskf.md#14-inyección-y-reset) | ★★ | [ver](soluciones.md#ej4) |
| [5](#ej5) | Sistemas afines en el grupo | [§3.1](teoria/03_sistemas_afines.md#31-definición), [§9.3](teoria/09_se23.md#93-la-cinemática-inercial-es-afín-en-el-grupo) | ★★ | [ver](soluciones.md#ej5) |
| [6](#ej6) | ESKF y RIEKF son equivalentes en localización | [§2.5](teoria/02_ekf_se2.md#25-un-anticipo-el-riekf-aquí-no-aporta-nada), [§4](teoria/04_iekf.md) | ★★ | [ver](soluciones.md#ej6) |
| [7](#ej7) | Dinámica del error en tiempo discreto | [§3.4](teoria/03_sistemas_afines.md#34-versión-en-tiempo-discreto) | ★★ | [ver](soluciones.md#ej7) |
| [8](#ej8) | La propiedad log-lineal | [§3.3](teoria/03_sistemas_afines.md#33-teorema-2-la-propiedad-log-lineal) | ★★★ | [ver](soluciones.md#ej8) |
| [9](#ej9) | RIEKF-SLAM: observación, observabilidad e inicialización | [§4.4](teoria/04_iekf.md#44-slam-el-grupo-se_1k2) | ★★ | [ver](soluciones.md#ej9) |
| [10](#ej10) | Por qué el reset rompe la consistencia en SLAM | [§4.5](teoria/04_iekf.md#45-el-reset-puede-romper-la-consistencia) | ★★★ | [ver](soluciones.md#ej10) |
| [11](#ej11) | Pose graph: jacobianos y libertad de gauge | [§7](teoria/07_minimos_cuadrados.md), [§8](teoria/08_pose_graphs.md) | ★★ | [ver](soluciones.md#ej11) |
| [12](#ej12) | $SE_2(3)$: exponencial, adjunta y el paso de integración | [§9](teoria/09_se23.md), [§10.2](teoria/10_preintegracion.md#102-preintegración-en-se_23) | ★★ | [ver](soluciones.md#ej12) |
| [13](#ej13) | Preintegración: covarianza y jacobiano del sesgo | [§10.3–10.4](teoria/10_preintegracion.md#103-propagación-de-la-incertidumbre) | ★★★ | [ver](soluciones.md#ej13) |
| [14](#ej14) | Lyapunov del filtro complementario | [§11](teoria/11_observadores_so3.md) | ★★★ | [ver](soluciones.md#ej14) |
| [15](#ej15) | Puente: el uniciclo, no linealizable pero con error lineal | [§5](teoria/05_puente_linealizacion_exacta.md) | ★★★ | [ver](soluciones.md#ej15) |

---

### <a id="ej1"></a>Ejercicio 1 ★ — Gaussiana concentrada a la derecha y a la izquierda

[Ver la solución →](soluciones.md#ej1)

Sea $\hat X$ una estimación y $X$ el estado real, escrito de dos formas:
$X = \hat X\,\mathrm{Exp}(\delta) = \mathrm{Exp}(\xi)\,\hat X$.

a) Demuestra que $\xi = \mathrm{Ad}_{\hat X}\,\delta$ **exactamente**, para cualquier tamaño de
   $\delta$ (usa la Fase 1, ejercicio 7).

b) Si $\delta\sim\mathcal N(0, P)$, ¿cuál es la distribución de $\xi$? Deduce
   $P_{\text{global}} = \mathrm{Ad}_{\hat X}P\,\mathrm{Ad}_{\hat X}^\top$.

c) En $SE(2)$, con $\hat X = (R, t)$, escribe $\mathrm{Ad}_{\hat X}$ y calcula $\xi$ para un error
   **solo de rumbo**, $\delta = (0, 0, \varepsilon)$. Interpreta el resultado: ¿por qué un error de
   rumbo local aparece en el marco del mundo como un error de posición proporcional a $\|t\|$?

---

### <a id="ej2"></a>Ejercicio 2 ★ — Jacobianos de observación en $SE(2)$

[Ver la solución →](soluciones.md#ej2)

Un robot en $X = (R, t)$ mide un landmark conocido $\ell$ en su marco: $h(X) = X^{-1}\cdot\ell = R^\top(\ell - t)$.

a) Con $X = \hat X\,\mathrm{Exp}(\delta)$, demuestra que
   $\frac{\partial h}{\partial\delta} = \begin{bmatrix}-I_2 & -E\hat y\end{bmatrix}$, con
   $\hat y = h(\hat X)$. Hazlo de dos formas: desarrollando $\mathrm{Exp}(-\delta)\cdot\hat y$ a primer
   orden, y con la regla de la cadena y los bloques de la Fase 1 (inversa y acción).

b) En coordenadas $x = (t, \theta)$ (EKF clásico), calcula $\frac{\partial h}{\partial x}$.

c) Comprueba que $\frac{\partial h}{\partial x}\,\mathrm{diag}(R, 1) = \frac{\partial h}{\partial\delta}$.
   ¿Qué cambio de variables expresa $\mathrm{diag}(R, 1)$?

---

### <a id="ej3"></a>Ejercicio 3 ★ — El NEES y la distribución $\chi^2$

[Ver la solución →](soluciones.md#ej3)

a) Si $e\sim\mathcal N(0, P)$ en $\mathbb R^n$, demuestra que $\epsilon = e^\top P^{-1}e\sim\chi^2_n$,
   con $\mathbb E[\epsilon] = n$ y $\mathrm{Var}[\epsilon] = 2n$.

b) Con $M$ ejecuciones independientes, $M\bar\epsilon\sim\chi^2_{Mn}$. Calcula la banda bilateral del
   95 % para $\bar\epsilon$ con $n = 3$ y $M = 50$, y con $M = 100$.

c) Un filtro declara $P/2$ cuando la covarianza real del error es $P$. ¿Cuánto vale
   $\mathbb E[\epsilon]$? ¿Y si la covarianza es correcta pero el error tiene un sesgo $b$?
   ¿Puede el NEES distinguir los dos fallos?

---

### <a id="ej4"></a>Ejercicio 4 ★★ — El reset de la covarianza

[Ver la solución →](soluciones.md#ej4)

Tras la corrección del ESKF, el error del estado real respecto al nominal **antiguo** es
$\delta\sim\mathcal N(\hat\delta, P^+)$, y el nominal pasa a ser $\hat X^+ = \hat X\,\mathrm{Exp}(\hat\delta)$.

a) Demuestra que el nuevo error $\delta^+ = \mathrm{Log}\big(\mathrm{Exp}(-\hat\delta)\,\mathrm{Exp}(\delta)\big)$
   cumple $\delta^+\approx J_r(\hat\delta)(\delta - \hat\delta)$ y deduce el reset
   $P\leftarrow J_r(\hat\delta)P^+J_r(\hat\delta)^\top$.

b) Repite el razonamiento para el RIEKF, con $\hat X^+ = \mathrm{Exp}(\hat\xi)\,\hat X$: obtén
   $P\leftarrow J_l(\hat\xi)P^+J_l(\hat\xi)^\top$.

c) Usa $J_r(\tau) = I - \tfrac12\mathrm{ad}_\tau + O(\|\tau\|^2)$ para justificar que el reset es una
   corrección de segundo orden. ¿Por qué tiene sentido omitirlo y por qué podría no ser inocuo?

---

### <a id="ej5"></a>Ejercicio 5 ★★ — Sistemas afines en el grupo

[Ver la solución →](soluciones.md#ej5)

Un campo $f$ en un grupo matricial es **afín** si $f(XY) = f(X)Y + Xf(Y) - Xf(I)Y$.

a) Demuestra que $f(X) = Xu^\wedge$ (invariante por la izquierda), $f(X) = u^\wedge X$ (invariante
   por la derecha) y su suma $f(X) = Xu^\wedge + w^\wedge X$ son afines.

b) Demuestra que la cinemática inercial en $SE_2(3)$, $f(R, v, p) = (R\omega^\wedge,\ Ra + g,\ v)$,
   es afín. ¿Qué término no es ni invariante por la izquierda ni por la derecha?

c) Calcula $g^L(\eta) = f(\eta) - f(I)\eta$ y $g^R(\eta) = f(\eta) - \eta f(I)$ para los campos de
   a) y b). Comprueba que en la IMU $g^R(\eta) = \big(0,\ (I - R_\eta)g,\ v_\eta\big)$.

d) Contraejemplo: en $SE(2)$, un vehículo cuya velocidad de avance es igual a su coordenada $x$,
   $f(X) = X\,(t_x, 0, 0)^\wedge$. Comprueba que **no** es afín. ¿Qué tiene de especial?

---

### <a id="ej6"></a>Ejercicio 6 ★★ — ESKF y RIEKF son equivalentes en localización

[Ver la solución →](soluciones.md#ej6)

Localización en $SE(2)$ con odometría $X_{k+1} = X_k\,\mathrm{Exp}(u_k + w_k)$ y landmarks
conocidos, $y = X^{-1}\cdot\ell + v$. El ESKF usa $\delta$ con covarianza $P_\delta$ y el RIEKF usa
$\xi$ con $P_\xi$ (las ecuaciones de [§4.3](teoria/04_iekf.md#43-el-algoritmo-riekf)).

a) Supón $P_\xi = \mathrm{Ad}_{\hat X}P_\delta\mathrm{Ad}_{\hat X}^\top$. Demuestra que tras la
   predicción sigue valiendo con $\hat X_{k+1}$.

b) Demuestra que las innovaciones cumplen $z_R = -\hat R\,z_E$, con $z_E = y - \hat X^{-1}\cdot\ell$ y
   $z_R = \ell - \hat X\cdot y$, y que $H_R\,\mathrm{Ad}_{\hat X} = -\hat R\,H_E$. Deduce que
   $\hat\xi = \mathrm{Ad}_{\hat X}\hat\delta$ y que los dos filtros llegan a la **misma** estimación.

c) Demuestra que $J_l(\mathrm{Ad}_{\hat X}\hat\delta)\,\mathrm{Ad}_{\hat X} = \mathrm{Ad}_{\hat X^+}J_r(\hat\delta)$
   y concluye que, **si los dos aplican el reset**, la equivalencia se mantiene en todos los pasos.
   ¿Qué pasa si ninguno lo aplica?

---

### <a id="ej7"></a>Ejercicio 7 ★★ — Dinámica del error en tiempo discreto

[Ver la solución →](soluciones.md#ej7)

Sea $X_{k+1} = \Gamma_k\,\Phi_k(X_k)\,\Upsilon_k$, con $\Gamma_k$, $\Upsilon_k$ conocidos y $\Phi_k$ un
automorfismo del grupo, y la misma recursión para $\hat X$.

a) Demuestra que $\eta^R_{k+1} = \Gamma_k\Phi_k(\eta^R_k)\Gamma_k^{-1}$ y
   $\eta^L_{k+1} = \Upsilon_k^{-1}\Phi_k(\eta^L_k)\Upsilon_k$.

b) Sea $F_k$ la diferencial de $\Phi_k$ en la identidad. Demuestra que
   $\Phi_k(\mathrm{Exp}(\xi)) = \mathrm{Exp}(F_k\xi)$ y deduce
   $\xi^R_{k+1} = \mathrm{Ad}_{\Gamma_k}F_k\,\xi^R_k$ y $\xi^L_{k+1} = \mathrm{Ad}_{\Upsilon_k^{-1}}F_k\,\xi^L_k$,
   **exactas**.

c) Particulariza a la odometría y compara con la $F$ del ESKF de [§1.2](teoria/01_eskf.md#12-predicción).

---

### <a id="ej8"></a>Ejercicio 8 ★★★ — La propiedad log-lineal

[Ver la solución →](soluciones.md#ej8)

Sea $f$ afín y $g = g^R$ (o $g^L$) la dinámica de su error.

a) Demuestra que $g$ es una **derivación**: $g(\eta\eta') = g(\eta)\eta' + \eta g(\eta')$.

b) Sea $\Psi_t$ el flujo de $\dot\eta = g(\eta)$. Demuestra que $\Psi_t$ es un automorfismo del grupo.
   (Pista: compara las curvas $\Psi_t(\eta\eta')$ y $\Psi_t(\eta)\Psi_t(\eta')$.)

c) Demuestra que un automorfismo continuo $\Psi$ cumple $\Psi(\mathrm{Exp}(\xi)) = \mathrm{Exp}(M\xi)$, con
   $M$ lineal. Deduce el Teorema 2 de [§3.3](teoria/03_sistemas_afines.md#33-teorema-2-la-propiedad-log-lineal).

d) Para el uniciclo con $u$ constante, obtén explícitamente $\xi^L(t) = \mathrm{Ad}_{\mathrm{Exp}(-tu)}\xi^L(0)$.

e) Para el sistema no afín del ejercicio 5d, explica por qué falla el argumento y comprueba
   numéricamente que la propagación del error ya no es lineal en el tangente.

---

### <a id="ej9"></a>Ejercicio 9 ★★ — RIEKF-SLAM: observación, observabilidad e inicialización

[Ver la solución →](soluciones.md#ej9)

En $SE_{1+K}(2)$, $X = (R, t, \ell_1, \dots, \ell_K)$, $\xi = (\rho, \rho_1, \dots, \rho_K, \theta)$ y
$X = \mathrm{Exp}(\xi)\hat X$.

a) Demuestra que el movimiento $X_{k+1} = X_k\tilde U_k$ da $F = I$ para $\xi$.

b) Con $y_i = R^\top(\ell_i - t) + v$ y $z = \hat X\cdot y - \hat\ell_i$, demuestra que
   $z = R_\eta^\top(\ell_{\eta,i} - t_\eta) + \hat Rv$ **exactamente**, con
   $\eta = \mathrm{Exp}(\xi) = (R_\eta, t_\eta, \ell_{\eta,1}, \dots)$, y deduce
   $H_i = \begin{bmatrix}-I & 0 & \cdots & I & \cdots & 0\end{bmatrix}$.

c) Comprueba que $u_A = (a, a, \dots, a, 0)$ y $u_B = (0, \dots, 0, 1)$ cumplen $H_iu = 0$ para todo
   $i$ y toda estimación. ¿Qué movimientos del conjunto robot + mapa representan?

d) Un landmark nuevo se inicializa con $\hat\ell = \hat X\cdot y$. Demuestra que su error es
   $\rho_\ell\approx\rho - \hat Rv$, independiente del error de rumbo.

e) En el EKF clásico, con estado $(t, \ell_1, \dots, \theta)$, escribe la dirección no observable
   que corresponde a girar todo un ángulo $\alpha$ alrededor del origen. ¿De qué depende?

---

### <a id="ej10"></a>Ejercicio 10 ★★★ — Por qué el reset rompe la consistencia en SLAM

[Ver la solución →](soluciones.md#ej10)

Sea $U = \mathrm{span}\{u_A, u_B\}$ el subespacio no observable del ejercicio 9.

a) Sin reset, demuestra que $u^\top P_k^{-1}u\le u^\top P_0^{-1}u$ para todo $u\in U$: el filtro
   **nunca gana información** en las direcciones no observables. (Pista: forma de información,
   $P^{-1}\leftarrow P^{-1} + H^\top N^{-1}H$ en la corrección.)

b) En $SE_{1+K}(2)$, calcula $\mathrm{ad}_{\hat\xi}u_A$ y $\mathrm{ad}_{\hat\xi}u_B$. Demuestra que el
   primero está en $U$ y el segundo, en general, no.

c) Con $J_l(\hat\xi) = I + \tfrac12\mathrm{ad}_{\hat\xi} + \dots$, explica qué hace el reset con
   $u^\top P^{-1}u$ y por qué el RIEKF con reset acaba con un rumbo global optimista.

---

### <a id="ej11"></a>Ejercicio 11 ★★ — Pose graph: jacobianos y libertad de gauge

[Ver la solución →](soluciones.md#ej11)

Sea $r = \mathrm{Log}(Z^{-1}X_i^{-1}X_j)$.

a) Con la tabla de bloques de la Fase 1, demuestra que $\frac{\partial r}{\partial X_j} = J_r^{-1}(r)$ y
   $\frac{\partial r}{\partial X_i} = -J_l^{-1}(r)\,\mathrm{Ad}_{Z}^{-1}$.

b) Demuestra que $\frac{\partial r}{\partial X_i} = -J_r^{-1}(r)\,\mathrm{Ad}_{X_j^{-1}X_i}$.

c) Demuestra que, si todos los factores son relativos, el vector
   $\big(\mathrm{Ad}_{X_0}^{-1}w, \dots, \mathrm{Ad}_{X_{N-1}}^{-1}w\big)$ está en el núcleo de
   $J$ y de $H = J^\top\Omega J$ para todo $w$. ¿Qué dimensión tiene el núcleo?

d) Sin cierres de lazo (una cadena de odometría), ¿cuál es el óptimo y cuánto vale el coste?

---

### <a id="ej12"></a>Ejercicio 12 ★★ — $SE_2(3)$: exponencial, adjunta y el paso de integración

[Ver la solución →](soluciones.md#ej12)

a) A partir de la serie de $\exp(\tau^\wedge)$ y de la estructura por bloques de $\tau^\wedge$,
   demuestra $\mathrm{Exp}(\tau) = (\mathrm{Exp}\,\theta,\ J_l(\theta)\nu,\ J_l(\theta)\rho)$ (usa la
   $V$ de $SE(3)$ de la Fase 1).

b) A partir de $X\mathrm{Exp}(\tau)X^{-1} = \mathrm{Exp}(\mathrm{Ad}_X\tau)$, deduce $\mathrm{Ad}_X$ en
   el orden $(\rho, \nu, \theta)$.

c) Demuestra que $\Phi_s(R, v, p) = (R, v, p + sv)$ es un automorfismo, que
   $\Phi_s\circ\Phi_t = \Phi_{s+t}$, que su diferencial es $F_s$ ($\rho\leftarrow\rho + s\nu$) y que
   $\Phi_s(\mathrm{Exp}\,\tau) = \mathrm{Exp}(F_s\tau)$ exactamente.

d) Demuestra $\Gamma_s\,\Phi_s(\Gamma_t) = \Gamma_{s+t}$ y deduce, para dos pasos,
   $X_2 = \Gamma_{2\Delta t}\,\Phi_{2\Delta t}(X_0)\,\Phi_{\Delta t}(\Upsilon_0)\Upsilon_1$.

---

### <a id="ej13"></a>Ejercicio 13 ★★★ — Preintegración: covarianza y jacobiano del sesgo

[Ver la solución →](soluciones.md#ej13)

a) Escribe la medida ruidosa como $\Upsilon(\omega + \eta_g, a + \eta_a) = \hat\Upsilon\,\mathrm{Exp}(B\eta)$ y
   deduce la matriz $B$ de [§10.3](teoria/10_preintegracion.md#103-propagación-de-la-incertidumbre).

b) Deduce $\delta_{k+1} = A_k\delta_k + B_k\eta_k$ con $A_k = \mathrm{Ad}_{\hat\Upsilon_k^{-1}}F$. ¿Qué
   parte es exacta y cuál es de primer orden?

c) Demuestra la recursión del jacobiano del sesgo $J_{b,k+1} = A_kJ_{b,k} - B_k$.

d) Desarrolla el bloque de rotación respecto al sesgo del giróscopo y comprueba que reproduce la
   fórmula de Forster et al. (2017),
   $\frac{\partial\Delta R_{ij}}{\partial b_g} = -\sum_{k=i}^{j-1}\Delta R_{k+1,j}^\top J_r(\omega_k\Delta t)\Delta t$.

---

### <a id="ej14"></a>Ejercicio 14 ★★★ — Lyapunov del filtro complementario

[Ver la solución →](soluciones.md#ej14)

Filtro pasivo: $\dot{\hat R} = \hat R(\Omega_y - \hat b + k_P\omega)^\wedge$, $\dot{\hat b} = -k_I\omega$,
$\omega = \mathrm{vex}(P_a(\tilde R))$, $\tilde R = \hat R^\top R$, con $\Omega_y = \Omega + b$ y $\dot R = R\Omega^\wedge$.

a) Demuestra $\mathrm{tr}(a^\wedge M) = -2a^\top\mathrm{vex}(P_a(M))$ y $\mathrm{tr}(M\Omega^\wedge - \Omega^\wedge M) = 0$.

b) Calcula $\dot{\tilde R}$ y demuestra que
   $V = \tfrac12\mathrm{tr}(I - \tilde R) + \frac{1}{2k_I}\|\tilde b\|^2$ cumple $\dot V = -k_P\|\omega\|^2$.

c) Encuentra todos los equilibrios con $\omega = 0$ y explica por qué la convergencia es casi global
   y no global.

d) Demuestra $v\times\hat v = 2\,\mathrm{vex}\big(P_a(\hat R^\top v_0v_0^\top R)\big)$, con $v = R^\top v_0$ y
   $\hat v = \hat R^\top v_0$, y deduce que el filtro explícito con $M = \tfrac12I$ es el pasivo.

---

### <a id="ej15"></a>Ejercicio 15 ★★★ — Puente: el uniciclo, no linealizable pero con error lineal

[Ver la solución →](soluciones.md#ej15)

El uniciclo $\dot x = v\cos\theta$, $\dot y = v\sin\theta$, $\dot\theta = \omega$, con
$g_1 = (\cos\theta, \sin\theta, 0)$ y $g_2 = (0, 0, 1)$.

a) Calcula $[g_1, g_2]$ y demuestra que $\{g_1, g_2, [g_1, g_2]\}$ tiene rango 3 en todo punto.
   Concluye (Isidori, 1995, caps. 4 y 5, y Fase 1, ejercicio 13) que el sistema no es linealizable por
   realimentación estática y que es controlable.

b) En $SE(2)$, $\dot X = Xu^\wedge$ con $u = (v, 0, \omega)$. Para dos copias $X$, $\hat X$ con la misma
   entrada, demuestra que $\dot\xi^L = -\mathrm{ad}_u\xi^L$ y $\dot\xi^R = 0$, **exactamente**.

c) En coordenadas, el error $e = x - \hat x$ cumple $\dot e = f(\hat x + e) - f(\hat x)$. Demuestra
   que esta dinámica no es autónoma.

d) Escribe $-\mathrm{ad}_u$ y localiza el término que acopla el error de rumbo con el error lateral.
   Relaciónalo con $[g_1, g_2]$: demuestra que $\mathrm{ad}_{e_1}e_3$, llevado al marco del mundo, es
   $[g_1, g_2]$.

e) Discute: ¿por qué la no involutividad impide la linealización exacta del control, pero no impide
   que el error de estimación sea lineal?

---

[Índice de la fase](teoria.md) · [Soluciones →](soluciones.md)
