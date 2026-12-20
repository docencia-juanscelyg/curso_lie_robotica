# 5. Puente: error log-lineal frente a linealización exacta

[← 4. El Invariant EKF](04_iekf.md) · [Índice](../teoria.md) · [6. Consistencia y NEES →](06_consistencia_nees.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

Esta sección conecta el IEKF con la **linealización exacta por realimentación** (exact feedback
linearization) de la teoría de control no lineal (Isidori, 1995, cap. 4–5). Las dos producen una
dinámica lineal «sin aproximación», pero linealizan objetos distintos con herramientas distintas.

## 5.1 Recordatorio: linealización exacta

Para $\dot x = f(x) + \sum_j g_j(x)u_j$ se buscan un difeomorfismo $z = T(x)$ y una realimentación
$u = \alpha(x) + \beta(x)v$ tales que $\dot z = Az + Bv$ en un abierto. Para una sola entrada, la
condición necesaria y suficiente (Isidori, 1995, §4.2) es que

1. $\{g, \mathrm{ad}_fg, \dots, \mathrm{ad}_f^{n-1}g\}$ tenga rango $n$, y
2. la distribución $\mathrm{span}\{g, \dots, \mathrm{ad}_f^{n-2}g\}$ sea **involutiva**.

En varias entradas, la condición análoga usa las distribuciones
$\Delta_i = \mathrm{span}\{\mathrm{ad}_f^kg_j : k < i\}$, que deben ser involutivas y de rango
constante. Los corchetes son los de campos vectoriales, con la convención de Isidori.

## 5.2 Qué linealiza el IEKF

El IEKF no toca el sistema: linealiza la **dinámica del error** entre dos trayectorias que reciben
la misma entrada. Las piezas se corresponden así:

| | linealización exacta | error invariante (IEKF) |
|---|---|---|
| objeto | el sistema $\dot x = f + gu$ | el error $\eta = X\hat X^{-1}$ (o $\hat X^{-1}X$) |
| cambio de coordenadas | difeomorfismo $T$ a construir (EDP) | $\xi = \mathrm{Log}(\eta)$, dado por el grupo |
| realimentación | necesaria: cancela no linealidades | ninguna: la entrada se cancela al comparar $X$ con $\hat X$ |
| condición | involutividad de $\Delta_i$ | $f_u$ afín en el grupo |
| resultado | $\dot z = Az + Bv$ | $\dot\xi = A_u\xi$ (Teorema 2) |
| validez | un abierto donde $T$ es difeomorfismo | donde $\mathrm{Log}$ es inyectivo (ángulos $<\pi$) |
| qué queda no lineal | nada en $z$ (sí las salidas y las restricciones) | la corrección del filtro |

## 5.3 «Afín en el grupo» generaliza «afín»

En el grupo $(\mathbb{R}^n, +)$ la condición de §3.1 se lee $f(x + y) = f(x) + f(y) - f(0)$, cuyas
soluciones continuas son exactamente los campos **afines**, $f(x) = Ax + b$. Para ellos, el error
$x - \hat x$ cumple $\dot e = Ae$: es el motivo por el que el filtro de Kalman es exacto en sistemas
lineales. Los sistemas afines en el grupo son la generalización a grupos no conmutativos, y el
Teorema 2 es la generalización de «el error de un sistema lineal es lineal».

Otra forma de verlo: el campo del error $g^R$ cumple $g(\eta\eta') = g(\eta)\eta' + \eta g(\eta')$.
Es una **derivación** del grupo, el generador de un flujo de automorfismos, igual que en
$\mathbb{R}^n$ un campo lineal $Ax$ genera los automorfismos $e^{At}$.

## 5.4 El uniciclo: no linealizable por realimentación estática, pero con error lineal

El uniciclo $\dot x = v\cos\theta$, $\dot y = v\sin\theta$, $\dot\theta = \omega$ tiene campos de
entrada $g_1 = (\cos\theta, \sin\theta, 0)$ y $g_2 = (0,0,1)$, sin deriva. Su corchete
$[g_1, g_2] = (\sin\theta, -\cos\theta, 0)$ no está en $\mathrm{span}\{g_1, g_2\}$
([Fase 1, ejercicio 13](../../fase1_grupos_de_lie/ejercicios.md)): la distribución de entrada no es
involutiva y el sistema **no es linealizable por realimentación estática** (sí lo es con una
extensión dinámica, por ser diferencialmente plano).

En el grupo, en cambio, el uniciclo es $\dot X = X u^\wedge$ con $u = (v, 0, \omega)$: invariante por
la izquierda y, por tanto, afín. Para el error por la izquierda,
$\dot\xi = -\mathrm{ad}_u\xi$ **exactamente**, y para el de la derecha $\dot\xi = 0$ (ejercicio 15).
La misma no involutividad que impide la linealización exacta es la que, por Chow–Rashevskii, hace al
uniciclo controlable: los corchetes que «estorban» al control son los que dan acceso a toda la
variedad. Al estimador no le estorban, porque no intenta cancelar nada: compara dos copias del
mismo sistema.

## 5.5 Resumen

- **Linealización exacta:** *transformar el sistema* en uno lineal, con realimentación, cuando la
  geometría de sus campos (involutividad) lo permite.
- **Error invariante:** *elegir bien la variable de error* para que la diferencia entre dos
  trayectorias del sistema evolucione linealmente, cuando la dinámica respeta la estructura de grupo
  (afinidad).

En la Fase 4 aparecerá un tercer pariente: las funciones de error en $SO(3)$ y $SE(3)$ del control
geométrico, que también se eligen para que la dinámica del error tenga buenas propiedades globales.

![Figura 5](../figuras/05_puente.svg)

*Figura 5. Las dos linealizaciones. Arriba: la linealización exacta transforma el sistema con
$z = T(x)$ y $u = \alpha + \beta v$. Abajo: el error invariante compara dos copias del sistema y
pasa al tangente con $\mathrm{Log}$; la entrada se cancela sin realimentación.*

## Material relacionado

- **Fase 1:** [puente entre campos vectoriales y grupos](../../fase1_grupos_de_lie/teoria/12_puente_campos.md).
- **Notebook 05**, sección 2; **notebook 10** (Fase 4), controlabilidad del uniciclo.
- **Ejercicio 15**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 4. El Invariant EKF](04_iekf.md) · [Índice](../teoria.md) · [6. Consistencia y NEES →](06_consistencia_nees.md)
