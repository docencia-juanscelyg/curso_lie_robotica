# 4. Producto de exponenciales

[← 3. Wrenches: fuerzas y momentos](03_wrenches.md) · [Índice](../teoria.md) · [5. Comparación con Denavit–Hartenberg →](05_dh.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

## 4.1 Datos de partida

Para describir la cinemática directa (forward kinematics) de una cadena serie de $n$ articulaciones
con el **producto de exponenciales** (product of exponentials, PoE) basta con:

1. la **configuración de referencia** $M = T_{sb}(0)\in SE(3)$: la pose de la herramienta cuando
   todas las variables articulares valen cero;
2. el **eje de tornillo de cada articulación**, $\mathcal S_i$, expresado en $\{s\}$ en esa
   configuración de referencia. Para una articulación de rotación es
   $\mathcal S_i = (-\hat s_i\times q_i, \hat s_i)$ con $q_i$ cualquier punto del eje; para una
   prismática, $(\hat v_i, 0)$.

No hace falta definir un marco por eslabón. Esa es la diferencia práctica con Denavit–Hartenberg
([§5](05_dh.md)).

## 4.2 Una sola articulación

Si solo se mueve la última articulación, el eslabón final gira (o se desliza) alrededor de un eje
fijo en el espacio. Es un movimiento helicoidal expresado en el marco global, así que actúa por la
**izquierda** ([Fase 1, §6](../../fase1_grupos_de_lie/teoria/06_oplus_ominus.md)):

$$
T(0,\dots,0,\theta_n) = \mathrm{Exp}(\mathcal S_n\theta_n)\,M .
$$

## 4.3 La cadena completa: forma espacial

Movemos las articulaciones de la última a la primera. Tras girar $\theta_n$, la pose es
$\mathrm{Exp}(\mathcal S_n\theta_n)M$. Al girar ahora $\theta_{n-1}$, el eje $n-1$ sigue en su
posición de referencia, porque solo lo mueven las articulaciones anteriores a él, que siguen a cero.
Todo lo que hay después de él, incluida la articulación $n$ ya girada, se mueve rígidamente con
$\mathrm{Exp}(\mathcal S_{n-1}\theta_{n-1})$. Repitiendo el argumento hasta la base:

$$
\boxed{\ T(\theta) = \mathrm{Exp}(\mathcal S_1\theta_1)\,\mathrm{Exp}(\mathcal S_2\theta_2)\cdots\mathrm{Exp}(\mathcal S_n\theta_n)\,M\ }
$$

(Brockett, 1984; Lynch & Park, 2017, §4.1; Murray, Li & Sastry, 1994, §3.2). El orden de los
factores importa, porque $SE(3)$ no es conmutativo, pero el resultado no depende del orden en que
imaginamos mover las articulaciones. El argumento anterior es solo una forma de llegar a la fórmula.

![Figura 4](../figuras/04_poe.svg)

*Figura 4. Brazo plano 3R. De izquierda a derecha: configuración de referencia $M$; giro de la
articulación 3, $\mathrm{Exp}(\mathcal S_3\theta_3)M$; giro de la 2; giro de la 1. En cada paso se
mueve rígidamente todo lo que hay después del eje que gira, y los ejes anteriores siguen en su
posición de referencia.*

## 4.4 Forma del cuerpo

Llevando $M$ al principio con la propiedad de la adjunta,
$\mathrm{Exp}(\mathcal S\theta)\,M = M\,\mathrm{Exp}(\mathrm{Ad}_{M^{-1}}\mathcal S\,\theta)$,
factor a factor:

$$
T(\theta) = M\,\mathrm{Exp}(\mathcal B_1\theta_1)\cdots\mathrm{Exp}(\mathcal B_n\theta_n),
\qquad
\mathcal B_i = \mathrm{Ad}_{M^{-1}}\mathcal S_i .
$$

$\mathcal B_i$ es el eje de la articulación $i$ expresado en el marco de la herramienta en la
configuración de referencia. Las dos formas son la misma función: la espacial usa ejes globales,
que se componen por la izquierda; la del cuerpo usa ejes locales, que se componen por la derecha.

## 4.5 Ejemplo: brazo plano 3R

Eslabones de longitudes $L_1, L_2, L_3$ a lo largo del eje $x$ en la referencia, todos los ejes
paralelos a $z$ y la articulación $i$ en $x_i = L_1 + \dots + L_{i-1}$. Con $\hat s = e_z$ y
$q_i = (x_i, 0, 0)$, $-\hat s\times q_i = (0, -x_i, 0)$, y

$$
\mathcal S_i = (0, -x_i, 0,\ 0, 0, 1), \qquad
M = \begin{bmatrix} I & (L_1+L_2+L_3,\, 0,\, 0)^\top\\ 0 & 1\end{bmatrix}.
$$

El producto reproduce la trigonometría habitual,
$x = \sum_i L_i\cos(\theta_1+\dots+\theta_i)$, y lo mismo para $y$
(`test_planar_3r_coincide_con_trigonometria`). En el notebook 03 se usa además un brazo 6R
antropomórfico con muñeca esférica, cuya tabla está en `lielib.poe.DH_6R`.

## Material relacionado

- **Ejercicios 3 y 7**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** `lielib.poe.fk_space`, `fk_body`, `body_screws`, `planar_3r`.
- **Tests:** `test_poe_espacial_igual_a_poe_del_cuerpo`, `test_poe_con_expm`.
- **Notebook 03**, sección 3: [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 3. Wrenches: fuerzas y momentos](03_wrenches.md) · [Índice](../teoria.md) · [5. Comparación con Denavit–Hartenberg →](05_dh.md)
