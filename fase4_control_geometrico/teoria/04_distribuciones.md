# 4. Distribuciones, Frobenius y Chow–Rashevskii

[← 3. Seguimiento de un cuadrotor en SE(3)](03_cuadrotor.md) · [Índice](../teoria.md) · [5. Controlabilidad de sistemas no holónomos →](05_controlabilidad_noholonomos.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

Esta sección repasa, con la notación del curso, las herramientas de control no lineal que se usan
en la linealización exacta (Isidori, 1995, cap. 1–2). Parte de lo que ya vimos en el
[§12 de la Fase 1](../../fase1_grupos_de_lie/teoria/12_puente_campos.md) y lo amplía hacia la
controlabilidad.

## 4.1 Sistemas sin deriva

Un **sistema afín sin deriva** (driftless) es

$$
\dot q = \sum_{i=1}^m g_i(q)\,u_i,\qquad q\in Q,\ \dim Q = n,\ m < n .
$$

No hay término $f(q)$: si las entradas valen cero, el sistema no se mueve. Es el modelo de los
robots con ruedas a velocidad baja (cinemáticos), donde la condición de rodadura sin
deslizamiento impone $n - m$ restricciones lineales en las velocidades,
$A(q)\,\dot q = 0$, y los $g_i$ son una base del núcleo de $A(q)$.

Si las $u_i$ son las entradas, el robot solo puede moverse instantáneamente en las direcciones de

$$
\Delta(q) = \mathrm{span}\{g_1(q), \ldots, g_m(q)\}\subset T_qQ,
$$

la **distribución** generada por los campos de control.

## 4.2 Integrabilidad: Frobenius

Las restricciones $A(q)\dot q = 0$ son **holónomas** si provienen de restricciones de posición
$h(q) = 0$ derivadas en el tiempo; en ese caso el robot queda confinado a la subvariedad
$\{h = c\}$ y en realidad tiene menos grados de libertad. Son **no holónomas** si no se pueden
integrar así.

Una distribución de rango constante $k$ es **involutiva** si es cerrada por corchetes:
$f, g\in\Delta\Rightarrow[f,g]\in\Delta$.

**Teorema de Frobenius.** Una distribución de rango constante es integrable (por cada punto pasa
una subvariedad de dimensión $k$ cuyo tangente es $\Delta$) si y solo si es involutiva.

La implicación «integrable $\Rightarrow$ involutiva» es la fácil: si todos los $g_i$ son tangentes
a una subvariedad, sus flujos la dejan invariante y también el conmutador de flujos, que es el
corchete. La otra dirección es la que construye las coordenadas (Isidori, 1995, cap. 1).

Por tanto las restricciones son no holónomas **exactamente cuando $\Delta$ no es involutiva**. En el
uniciclo, $[g_1, g_2]\notin\Delta$ (Fase 1, §12.3), así que la restricción de no derrapar no se
integra.

## 4.3 Accesibilidad y controlabilidad

Para sistemas con deriva $\dot q = f(q) + \sum g_iu_i$, la **condición de rango del álgebra de
Lie** (LARC) dice que el álgebra de Lie generada por $\{f, g_1, \ldots, g_m\}$ tiene dimensión $n$
en $q$. Implica **accesibilidad local** (el conjunto alcanzable tiene interior no vacío), pero no
controlabilidad: la deriva puede impedir volver atrás. La linealización exacta usa otra familia de
distribuciones, las de $\mathrm{ad}_f^k g$, donde la deriva es protagonista.

Para sistemas **sin deriva** la situación es mucho mejor, porque siempre se puede invertir el
movimiento cambiando el signo de las entradas.

**Teorema de Chow–Rashevskii.** Sea $Q$ conexa y $g_1,\ldots,g_m$ campos suaves. Si el álgebra
de Lie generada por los $g_i$ tiene dimensión $n$ en todo punto,

$$
\dim\ \mathrm{Lie}\{g_1, \ldots, g_m\}(q) = n\quad\forall q\in Q,
$$

entonces el sistema sin deriva es **controlable**: cualquier par de configuraciones se puede unir
con entradas constantes a trozos. Además, es **localmente controlable en tiempo pequeño** (small-time
locally controllable): desde cualquier $q$ se alcanza un entorno de $q$ en tiempo arbitrariamente
pequeño (Murray, Li y Sastry, 1994, cap. 7).

La idea de la demostración es el conmutador de flujos: seguir $g_i$, $g_j$, $-g_i$, $-g_j$ durante
un tiempo $t$ produce un desplazamiento $t^2[g_i, g_j] + O(t^3)$. Corchetes de orden $k$ se generan
con concatenaciones de longitud mayor y dan desplazamientos de orden $t^k$. Si los corchetes llenan
$T_qQ$, combinando estos movimientos se llega a cualquier dirección.

## 4.4 Distribución involutiva frente a no involutiva

Dos ejemplos en $\mathbb R^3$ con dos campos, ambos de rango 2:

- $g_1 = (1, 0, y)$, $g_2 = (0, 1, x)$: $[g_1, g_2] = (0, 0, 0)$ y la distribución es involutiva.
  Es el núcleo de $dz - y\,dx - x\,dy = d(z - xy)$: el sistema queda en las superficies
  $z - xy = c$.
- $g_1 = (1, 0, -y)$, $g_2 = (0, 1, x)$ (el **integrador de Brockett**, o sistema de Heisenberg):
  $[g_1, g_2] = (0, 0, 2)$ y la distribución no es involutiva. La tercera coordenada cambia con el
  **área barrida** por $(x, y)$: $\dot z = x\dot y - y\dot x$. Mover $(x, y)$ en un ciclo cerrado
  devuelve $(x, y)$ al inicio pero cambia $z$ en el doble del área encerrada.

El segundo ejemplo es la forma local canónica de todo sistema con vector de crecimiento $(2, 3)$,
incluido el uniciclo (ejercicio 9).

![Figura 4](../figuras/04_frobenius.svg)

*Figura 4. (a) Distribución involutiva: los planos $\Delta(q)$ son tangentes a la familia de
superficies $z - xy = c$, y una trayectoria que empieza en una de ellas no la abandona. (b)
Integrador de Brockett: un ciclo en $(x, y)$ sube $z$ en el doble del área encerrada.*

## Material relacionado

- **Código:** [`lielib/noholonomos.py`](../../lielib/noholonomos.py) (`corchete`, `es_involutiva`,
  `heisenberg`).
- **Tests:** `test_corchete_convenio_isidori`, `test_distribucion_involutiva`.
- **Notebook 10:** [§1](../../notebooks/10_uniciclo_controlabilidad.ipynb).
- **Ejercicio 9**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 3. Seguimiento de un cuadrotor en SE(3)](03_cuadrotor.md) · [Índice](../teoria.md) · [5. Controlabilidad de sistemas no holónomos →](05_controlabilidad_noholonomos.md)
