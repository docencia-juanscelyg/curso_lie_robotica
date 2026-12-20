# 3. Sistemas afines en el grupo y errores invariantes

[← 2. EKF en SE(2) con landmarks](02_ekf_se2.md) · [Índice](../teoria.md) · [4. El Invariant EKF →](04_iekf.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

Esta sección contiene la idea central de la fase. Seguimos a Barrau y Bonnabel (2017, §2;
2018), con las demostraciones reescritas en la notación del curso.

## 3.1 Definición

Sea un sistema en un grupo de Lie matricial, $\dot X = f_u(X)$, con $u$ una entrada conocida. Se
dice **afín en el grupo** (group-affine) si, para todo $X, Y$,

$$
f_u(XY) = f_u(X)\,Y + X\,f_u(Y) - X\,f_u(I)\,Y .
$$

Es una «regla de Leibniz con corrección». Tres familias importantes la cumplen (ejercicio 5):

| sistema | $f_u(X)$ | ejemplo |
|---|---|---|
| invariante por la izquierda | $X\,u^\wedge$ | uniciclo, odometría: velocidad medida en el cuerpo |
| invariante por la derecha | $u^\wedge X$ | velocidad medida en el mundo |
| inercial en $SE_2(3)$ | $\big(R\,\omega^\wedge,\ R\,a + g,\ v\big)$ | IMU con gravedad ([§9](09_se23.md)) |

El tercer ejemplo es el importante en la práctica. La gravedad, constante en el mundo, y el término
$\dot p = v$, que no es ni lo uno ni lo otro, rompen la invariancia por ambos lados, pero el sistema
sigue siendo afín.

## 3.2 Teorema 1: la dinámica del error es autónoma

Sea $\hat X$ una estimación que evoluciona con la **misma** dinámica, $\dot{\hat X} = f_u(\hat X)$ (la
fase de predicción de un filtro). Definimos los errores invariantes

$$
\eta^L = \hat X^{-1}X \quad\text{(por la izquierda)},\qquad
\eta^R = X\hat X^{-1} \quad\text{(por la derecha)}.
$$

> **Teorema 1** (Barrau y Bonnabel, 2017, Th. 1). Si $f_u$ es afín en el grupo, entonces
> $\dot\eta^L = g^L_u(\eta^L)$ y $\dot\eta^R = g^R_u(\eta^R)$, con
> $$g^L_u(\eta) = f_u(\eta) - f_u(I)\,\eta,\qquad g^R_u(\eta) = f_u(\eta) - \eta\,f_u(I).$$
> Ninguna depende de $X$ ni de $\hat X$: el error evoluciona de forma **autónoma**.

*Demostración para $\eta^R$.* Derivando $X = \eta\hat X$:
$f_u(\eta\hat X) = \dot\eta\hat X + \eta f_u(\hat X)$. Por la propiedad afín,
$f_u(\eta\hat X) = f_u(\eta)\hat X + \eta f_u(\hat X) - \eta f_u(I)\hat X$. Igualando y
multiplicando por $\hat X^{-1}$ a la derecha, $\dot\eta = f_u(\eta) - \eta f_u(I)$. ∎

*Ejemplos.*

- Sistema invariante por la izquierda, $f_u(X) = Xu^\wedge$: $g^R(\eta) = \eta u^\wedge - \eta u^\wedge = 0$.
  El error por la derecha **no cambia** en la predicción.
- Ese mismo sistema da $g^L(\eta) = \eta u^\wedge - u^\wedge\eta$: el error por la izquierda gira con
  la entrada.
- En la IMU, $g^R(\eta) = \big(0,\ (I - R_\eta)g,\ v_\eta\big)$: depende de la gravedad, pero no de las
  medidas ni de la estimación.

## 3.3 Teorema 2: la propiedad log-lineal

Linealizamos la dinámica del error: $g_u(\mathrm{Exp}(\xi)) = (A_u\xi)^\wedge + O(\|\xi\|^2)$, lo que
define una matriz $A_u$ que no depende de la estimación.

> **Teorema 2** (Barrau y Bonnabel, 2017, Th. 2). Sea $\xi_t$ la solución de la EDO **lineal**
> $\dot\xi = A_u\,\xi$. Si $\eta_0 = \mathrm{Exp}(\xi_0)$, entonces $\eta_t = \mathrm{Exp}(\xi_t)$
> para todo $t$, **exactamente**, sea cual sea el tamaño de $\xi_0$.

*Idea de la demostración* (ejercicio 8). Sea $\Psi_t$ el flujo de la ecuación del error,
$\eta_t = \Psi_t(\eta_0)$. La propiedad afín implica que $\Psi_t$ es un **automorfismo** del grupo:
$\Psi_t(\eta\eta') = \Psi_t(\eta)\Psi_t(\eta')$ (las dos curvas cumplen la misma EDO con la misma
condición inicial). Todo automorfismo continuo conmuta con la exponencial:
$\Psi_t(\mathrm{Exp}(\xi)) = \mathrm{Exp}(M_t\xi)$, con $M_t$ su diferencial en la identidad, que es
lineal. Derivando en $t$, $M_t$ cumple $\dot M_t = A_uM_t$. ∎

El teorema dice que la no linealidad del error está **toda** en $\mathrm{Exp}$: en el tangente, la
propagación es lineal sin aproximación. Un EKF linealiza la propagación y comete un error que crece
con la incertidumbre; un filtro que use el error invariante solo comete errores en la corrección.

## 3.4 Versión en tiempo discreto

Las implementaciones trabajan en tiempo discreto. Supongamos

$$
X_{k+1} = \Gamma_k\,\Phi_k(X_k)\,\Upsilon_k,
$$

con $\Gamma_k$ y $\Upsilon_k$ elementos del grupo conocidos y $\Phi_k$ un automorfismo. Es la
forma que tienen la odometría ($\Gamma = I$, $\Phi = \mathrm{id}$, $\Upsilon = \mathrm{Exp}(u)$) y la
integración de la IMU ([§10](10_preintegracion.md)). Entonces, con la misma recursión para $\hat X$,

$$
\eta^R_{k+1} = \Gamma_k\,\Phi_k(\eta^R_k)\,\Gamma_k^{-1},\qquad
\eta^L_{k+1} = \Upsilon_k^{-1}\,\Phi_k(\eta^L_k)\,\Upsilon_k .
$$

Las dos son composiciones de automorfismos, y por el argumento anterior son lineales en el
tangente, **exactas**:

$$
\xi^R_{k+1} = \mathrm{Ad}_{\Gamma_k}F_k\,\xi^R_k,\qquad \xi^L_{k+1} = \mathrm{Ad}_{\Upsilon_k^{-1}}F_k\,\xi^L_k,
$$

donde $F_k$ es la acción de $\Phi_k$ en el tangente (ejercicio 7). Con odometría,
$\xi^R_{k+1} = \xi^R_k$ y $\xi^L_{k+1} = \mathrm{Ad}_{\mathrm{Exp}(-u)}\xi^L_k$. Esta última es la $F$ del
ESKF de [§1.2](01_eskf.md#12-predicción): el error a la derecha del ESKF **es** el error invariante
por la izquierda $\eta^L = \hat X^{-1}X$. El ESKF en un grupo con dinámica afín ya es un IEKF en la
propagación; lo que lo distingue es si la corrección también respeta la invariancia.

## 3.5 ¿Qué falta?

Los teoremas tratan la propagación sin ruido. Con ruido de proceso, $\xi$ recibe un término
$G_kw_k$ (§1.2) y la covarianza crece; la propagación sigue siendo lineal en $\xi$. La corrección
sí introduce linealización, y su calidad depende de cómo encaje la observación con el error
elegido. De eso trata [§4](04_iekf.md).

![Figura 3](../figuras/03_log_lineal.svg)

*Figura 3. Propiedad log-lineal para la odometría del uniciclo. Una nube de errores iniciales
grandes (azul) se propaga exactamente con la dinámica no lineal (puntos) y con la EDO lineal en el
tangente seguida de $\mathrm{Exp}$ (cruces): coinciden. La propagación de una gaussiana en
$(x, y, \theta)$ con el jacobiano del EKF clásico (elipse naranja) no sigue la nube.*

## Material relacionado

- **Código:** `lielib.imu.Phi`, `F_Phi`, `Gamma`; `lielib.ekf_se2.riekf_predecir`.
- **Tests:** `test_phi_es_automorfismo_y_lineal_en_el_tangente`,
  `test_riekf_jacobianos_independientes_del_estado`.
- **Notebook 05**, sección 2.
- **Ejercicios 5, 7 y 8**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 2. EKF en SE(2) con landmarks](02_ekf_se2.md) · [Índice](../teoria.md) · [4. El Invariant EKF →](04_iekf.md)
