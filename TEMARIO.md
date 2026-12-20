# Temario

**Curso:** Álgebra y Grupos de Lie aplicados a la Localización y Control de Robots
**Nivel:** posgrado (máster / doctorado)
**Duración total estimada:** 14 semanas, unas 134 horas de trabajo del estudiante (≈ 5,5 ECTS),
de las cuales 30 sesiones de 2 horas son presenciales (60 h).

## Requisitos previos

- Álgebra lineal: autovalores, matrices ortogonales, exponencial de matrices.
- Cálculo en varias variables y ecuaciones diferenciales ordinarias.
- Probabilidad básica: gaussianas multivariantes y filtro de Kalman lineal.
- Python con NumPy.
- Recomendable, no imprescindible: nociones de control no lineal (derivada de Lie, linealización
  exacta). El curso las repasa donde las necesita.

## Resumen de duración

| Fase | Semanas | Sesiones (2 h) | Trabajo autónomo | Total |
|------|---------|----------------|------------------|-------|
| 1. Grupos de Lie «para ingenieros» | 4 | 9 | 20 h | 38 h |
| 2. Cinemática y screw theory | 2 | 4 | 12 h | 20 h |
| 3. Localización | 5 | 10 | 30 h | 50 h |
| 4. Control geométrico | 3 | 7 | 12 h | 26 h |
| **Total** | **14** | **30** | **74 h** | **134 h** |

Convenciones comunes a todas las fases: ver [README.md](README.md#convenciones-obligatorias-en-todo-el-curso).

---

## Fase 1 — Grupos de Lie «para ingenieros» (4 semanas)

**Objetivo:** manejar los grupos matriciales de la robótica como herramienta de cálculo y
distinguir el álgebra de Lie de un grupo del álgebra de Lie de campos vectoriales.

**Orden del vector tangente:** $SE(2)$: $\tau = (\rho_x, \rho_y, \theta)$;
$SE(3)$: $\tau = (\rho, \theta)$.

| Sesión | Contenido |
|--------|-----------|
| 1.1 | Motivación: por qué $(x, y, \theta)$ no es un espacio vectorial. Definición de grupo, variedad (manifold) y grupo de Lie. Acción de grupo (group action). |
| 1.2 | Grupos matriciales $SO(2)$, $SO(3)$, $SE(2)$, $SE(3)$. Espacio tangente en la identidad y álgebra de Lie. Operadores hat/vee. Corchete de matrices. |
| 1.3 | Mapas $\exp/\log$ y $\mathrm{Exp}/\mathrm{Log}$. Fórmula de Rodrigues. Matriz $V$ de $SE(2)$ y $SE(3)$. Singularidades del logaritmo ($\theta \to 0$, $\theta \to \pi$). |
| 1.4 | Operadores $\oplus/\ominus$ por la derecha y por la izquierda. Adjunta $\mathrm{Ad}_X$ y adjunta del álgebra $\mathrm{ad}_\tau$. Relación entre perturbación local y global. |
| 1.5 | Derivadas en el grupo: jacobianos derecho e izquierdo de una función. $J_r$, $J_l$ de $\mathrm{Exp}$. Regla de la cadena (chain rule). |
| 1.6 | Jacobianos de los bloques elementales: inversa, composición, acción sobre un punto, $\oplus$, $\ominus$. Verificación por diferencias finitas. |
| 1.7 | Fórmula de Baker–Campbell–Hausdorff (BCH) y su lectura geométrica. Integración discreta en la variedad. |
| 1.8 | Incertidumbre en el espacio tangente: gaussianas concentradas (concentrated Gaussians), propagación de covarianza a primer orden, «distribución banana». |
| 1.9 | **Puente:** corchete de matrices frente a corchete de campos vectoriales. Campos invariantes por la izquierda. El uniciclo como sistema en $SE(2)$. |

**Material:** [teoria.md](fase1_grupos_de_lie/teoria.md),
[ejercicios.md](fase1_grupos_de_lie/ejercicios.md) (12–15 ejercicios ★/★★/★★★),
[soluciones.md](fase1_grupos_de_lie/soluciones.md) (verificadas con NumPy/SymPy).

**Código:**
- `lielib/so2.py`, `se2.py`, `so3.py`, `se3.py`, `utils.py`, con sus tests.
- Notebook 01 — SE(2) desde cero: hat/vee, Exp/Log, adjunta, jacobianos, contraste con `manif`/`jaxlie`.
- Notebook 02 — Propagación de incertidumbre: Monte Carlo de odometría ruidosa, gaussiana en
  $(x,y,\theta)$ frente a gaussiana en el álgebra.

**Lecturas:** Solà et al. (2018), secciones II–III y apéndices de $SO(2)$, $SO(3)$, $SE(2)$,
$SE(3)$; Barfoot (2024), cap. 7–8; Long et al. (2012).

**Evaluación sugerida:** ejercicios ★★ y ★★★ entregados + notebook 01 con tests en verde.

---

## Fase 2 — Cinemática y screw theory (2 semanas)

**Objetivo:** reinterpretar la cinemática de manipuladores con la maquinaria de la Fase 1.

**Orden del vector tangente:** $SE(3)$: $\tau = (\rho, \theta) \equiv (v, \omega)$. Conversión
explícita al orden $(\omega, v)$ de Lynch & Park y de Murray, Li & Sastry.

| Sesión | Contenido |
|--------|-----------|
| 2.1 | Twists como elementos de $\mathfrak{se}(3)$. Ejes de tornillo (screw axes), paso (pitch) y magnitud. Teorema de Chasles. Twist espacial y twist del cuerpo (spatial / body twist). |
| 2.2 | Wrenches como elementos del dual $\mathfrak{se}^*(3)$. Potencia como emparejamiento twist–wrench. Transformación de wrenches con $\mathrm{Ad}_X^{\top}$. |
| 2.3 | Producto de exponenciales (PoE) en el marco espacial y en el del cuerpo. Comparación con Denavit–Hartenberg. |
| 2.4 | Jacobiano espacial y jacobiano del cuerpo; relación $J_s = \mathrm{Ad}_{T_{sb}} J_b$. Relación con $J_r$, $J_l$ de la Fase 1; la derivada del jacobiano como corchete de Lie. Estática, singularidades y manipulabilidad. Cinemática inversa por Newton en $SE(3)$. |

**Material:** [teoria.md](fase2_cinematica_screw/teoria.md),
[ejercicios.md](fase2_cinematica_screw/ejercicios.md) (13 ejercicios ★/★★/★★★),
[soluciones.md](fase2_cinematica_screw/soluciones.md) (verificadas con NumPy/SymPy).

**Código:**
- `lielib/poe.py`: ejes de tornillo, PoE, Denavit–Hartenberg, jacobianos y su derivada, wrenches,
  manipulabilidad y cinemática inversa; tests en `tests/test_poe.py`.
- [Notebook 03](notebooks/03_cinematica_poe.ipynb) — Cinemática por producto de exponenciales: brazo
  6R y brazo plano 3R, PoE espacial y del cuerpo frente a DH, jacobianos espacial y del cuerpo
  (diferencias finitas, $J_s = \mathrm{Ad}_{T_{sb}} J_b$, `modern_robotics`, autodiff con `jaxlie`),
  derivada del jacobiano como corchete, singularidades de muñeca, codo y hombro, estática,
  elipsoides de manipulabilidad y cinemática inversa por Newton.

**Lecturas:** Lynch & Park (2017), cap. 3–5, §6.2 y ap. C; Murray, Li & Sastry (1994), cap. 2–3;
Brockett (1984).

---

## Fase 3 — Localización (5 semanas)

**Objetivo:** construir estimadores en el grupo y entender por qué funcionan mejor que sus versiones
en coordenadas.

**Orden del vector tangente:** $SE(2)$: $(\rho_x, \rho_y, \theta)$; $SE(3)$: $(\rho, \theta)$;
$SE_2(3)$: $(\rho, \nu, \theta)$.

| Sesión | Contenido |
|--------|-----------|
| 3.1 | Error-state EKF (ESKF): estado nominal y estado de error. EKF en la variedad con $\oplus/\ominus$. |
| 3.2 | EKF en $SE(2)$ con landmarks: modelos de movimiento y de observación, jacobianos con la regla de la cadena. |
| 3.3 | Invariant EKF (IEKF): errores invariantes por la izquierda y por la derecha, sistemas afines en el grupo (group-affine), dinámica del error autónoma y propiedad log-lineal. |
| 3.4 | IEKF frente a EKF: consistencia, observabilidad y NEES. Comparación con la linealización exacta por realimentación: qué se linealiza y en qué sentido es «exacto». |
| 3.5 | Mínimos cuadrados en variedades: Gauss-Newton y Levenberg–Marquardt en el grupo, retracciones. |
| 3.6 | Pose graphs y factor graphs: residuos, jacobianos, estructura dispersa. |
| 3.7 | El grupo $SE_2(3)$ de poses extendidas: cinemática inercial como sistema afín en el grupo. |
| 3.8 | Preintegración de IMU en la variedad (on-manifold preintegration): medidas preintegradas, covarianza y corrección del sesgo (bias) a primer orden. |
| 3.9 | Observadores no lineales en $SO(3)$: filtro complementario explícito y pasivo, análisis de Lyapunov. |
| 3.10 | Taller: integración de los notebooks 04–08 y discusión de resultados. |

**Material:** [teoria.md](fase3_localizacion/teoria.md), [ejercicios.md](fase3_localizacion/ejercicios.md),
[soluciones.md](fase3_localizacion/soluciones.md) (verificadas con NumPy/SymPy).

**Código:**
- `lielib/se23.py` (grupo $SE_2(3)$, $\tau = (\rho, \nu, \theta)$), con sus tests.
- `lielib/ekf_se2.py` (EKF clásico, ESKF y RIEKF de localización), `lielib/slam_se2.py` (EKF-SLAM
  con los tres errores; el RIEKF en $SE_{1+K}(2)$), `lielib/pose_graph.py` (Gauss–Newton y
  Levenberg–Marquardt en el grupo, dispersos), `lielib/imu.py` (integración y preintegración en
  $SE_2(3)$) y `lielib/observadores.py` (filtro complementario), con sus tests en
  `tests/test_estimacion.py`.
- Notebook 04 — EKF en $SE(2)$ con landmarks y comparación con un EKF clásico.
- Notebook 05 — Invariant EKF: propiedad log-lineal y equivalencia con el ESKF en localización;
  como con landmarks conocidos los dos filtros coinciden, la comparación con NEES se hace en
  **SLAM**, donde el error invariante sí cambia el resultado.
- Notebook 06 — Pose graph en $SE(2)$ con Gauss-Newton escrito a mano (validación opcional con GTSAM).
- Notebook 07 — Preintegración de IMU en $SE_2(3)$: IMU simulada, medidas preintegradas,
  propagación de la covarianza y corrección del sesgo a primer orden, comparadas con la
  integración directa.
- Notebook 08 — Filtro complementario de actitud en $SO(3)$ con IMU simulada.

**Lecturas:** Solà (2017); Barrau & Bonnabel (2015, 2017, 2018); Barfoot (2024), cap. 9–10;
Forster et al. (2017); Brossard et al. (2022); Mahony, Hamel & Pflimlin (2008);
Dellaert & Kaess (2017); Bar-Shalom, Li & Kirubarajan (2001), §5.4.

---

## Fase 4 — Control geométrico (3 semanas)

**Objetivo:** diseñar controladores que respeten la geometría del grupo y cerrar el círculo con el
álgebra de Lie de campos vectoriales.

**Orden del vector tangente:** $SE(2)$: $(\rho_x, \rho_y, \theta)$; $SE(3)$: $(\rho, \theta)$.

| Sesión | Contenido |
|--------|-----------|
| 4.1 | Funciones de error (configuration error functions) en $SO(3)$ y $SE(3)$: propiedades y por qué no existe un controlador continuo globalmente estable en $SO(3)$. |
| 4.2 | Control geométrico de actitud: error de actitud $e_R$, error de velocidad angular $e_\Omega$, estabilidad casi global (almost global). |
| 4.3 | Control de seguimiento de un cuadrotor en $SE(3)$ (Lee, Leok & McClamroch, 2010). |
| 4.4 | Repaso de la Fase 1, §12: distribuciones, Frobenius, accesibilidad y Chow–Rashevskii. Sistemas sin deriva (driftless). |
| 4.5 | Controlabilidad de sistemas no holónomos con corchetes de Lie: uniciclo, coche con remolque, forma encadenada (chained form). Base de Philip Hall. |
| 4.6 | El uniciclo como sistema invariante por la izquierda en $SE(2)$: corchetes de campos frente a corchetes en $\mathfrak{se}(2)$. Límites de la linealización (Brockett). |
| 4.7 | Control de seguimiento del uniciclo con error en $SE(2)$. Cierre del curso. |

**Material:** [teoria.md](fase4_control_geometrico/teoria.md), [ejercicios.md](fase4_control_geometrico/ejercicios.md),
[soluciones.md](fase4_control_geometrico/soluciones.md) (verificadas con NumPy/SymPy).

**Convenios propios de la fase:** eje $z$ del mundo **hacia arriba** en el cuadrotor (empuje
$+fRe_3$, gravedad $-mge_3$; Lee et al. usan $z$ hacia abajo y la teoría señala las diferencias de
signo); corchete de campos de Isidori; error del uniciclo $E = X^{-1}X_d$.

**Código:**
- `lielib/cuadrotor.py` (funciones de error en $SO(3)$, control de actitud, controlador de
  seguimiento de Lee et al. con $\Omega_d$ y $\dot\Omega_d$ analíticas, simulación RKMK4),
  `lielib/noholonomos.py` (corchetes con SymPy, base de Philip Hall, filtraciones y modelos) y
  `lielib/uniciclo.py` (error en $SE(2)$, ley de Kanayama y su linealización), con sus tests en
  `tests/test_control.py`.
- Notebook 09 — Control geométrico en $SO(3)/SE(3)$: estabilidad casi global, comparación con PD en
  ángulos de Euler (singularidad y vuelta larga) y en cuaterniones (unwinding), y el controlador de
  Lee et al. sobre un cuadrotor simulado.
- Notebook 10 — Uniciclo en $SE(2)$: controlabilidad con corchetes en SymPy (filtraciones, base de
  Philip Hall, forma encadenada, Brockett) y seguimiento con la ley de Kanayama, leída en el álgebra
  como $\dot\xi = -\mathrm{ad}_{u_d}\xi - w$.

**Lecturas:** Lee, Leok & McClamroch (2010); Bhat & Bernstein (2000); Bullo & Lewis (2005),
cap. 5, 7–8 y 11; Murray, Li & Sastry (1994), cap. 7–8; Murray & Sastry (1993); Brockett (1983);
Kanayama et al. (1990); Lynch & Park (2017), §13.3; Isidori (1995), cap. 1–2.

---

## Dependencias entre notebooks y `lielib`

| Notebook | Módulos de `lielib` | Validación externa |
|----------|---------------------|--------------------|
| 01 | `se2`, `so2`, `utils` | `manif`, `jaxlie` |
| 02 | `se2`, `utils` | — (Monte Carlo) |
| 03 | `poe`, `se3`, `so3`, `utils` | `modern_robotics`, `jaxlie` |
| 04 | `ekf_se2`, `se2`, `utils` | — |
| 05 | `ekf_se2`, `slam_se2`, `se2`, `utils` | — |
| 06 | `pose_graph`, `se2`, `utils` | GTSAM (opcional) |
| 07 | `imu`, `se23`, `so3`, `utils` | `manif` |
| 08 | `observadores`, `imu`, `so3`, `utils` | — |
| 09 | `cuadrotor`, `so3`, `utils` | — (diferencias finitas) |
| 10 | `noholonomos`, `uniciclo`, `se2`, `utils` + SymPy | — |
