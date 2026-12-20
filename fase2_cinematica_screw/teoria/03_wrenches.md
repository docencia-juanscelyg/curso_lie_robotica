# 3. Wrenches: fuerzas y momentos

[← 2. Tornillos: ejes helicoidales y teorema de Chasles](02_tornillos.md) · [Índice](../teoria.md) · [4. Producto de exponenciales →](04_poe.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

## 3.1 Definición

Una fuerza $f$ aplicada en un punto $r$ ejerce, respecto al origen de un marco $\{a\}$, el momento
$m_a = r\times f$. Fuerza y momento juntos forman el **wrench** (torsor de esfuerzos)

$$
\mathcal F_a = \begin{bmatrix} f_a\\ m_a\end{bmatrix}\in\mathbb{R}^6 ,
$$

que también describe un par puro ($f = 0$) o cualquier sistema de fuerzas reducido a un punto.
El orden (fuerza, momento) es el dual del orden (lineal, angular) de los twists.

## 3.2 Potencia: el wrench es un covector

La potencia que un wrench comunica a un sólido que se mueve con twist $\mathcal V_a$, ambos
expresados en el mismo marco, es

$$
P = \mathcal V_a^\top\mathcal F_a = v_a\cdot f_a + \omega_a\cdot m_a .
$$

Comprobación con una fuerza puntual: $\mathcal V_a$ hace que el punto de aplicación $r$ se mueva con
velocidad $\omega_a\times r + v_a$ ([§1.3](01_twists.md#13-el-twist-como-campo-de-velocidades)), y
$f\cdot(\omega_a\times r + v_a) = v_a\cdot f + \omega_a\cdot(r\times f)$.

Esta es la razón estructural de la distinción entre twists y wrenches: un twist es un elemento del
álgebra $\mathfrak{se}(3)$, mientras que un wrench es una forma lineal sobre ella, un elemento del
**espacio dual** $\mathfrak{se}^*(3)$. Sumar un twist y un wrench no tiene sentido, aunque ambos
sean vectores de $\mathbb{R}^6$.

## 3.3 Cambio de marco

La potencia no depende del marco elegido para calcularla. Si
$\mathcal V_a = \mathrm{Ad}_{T_{ab}}\mathcal V_b$, entonces
$\mathcal V_b^\top\mathcal F_b = \mathcal V_a^\top\mathcal F_a = \mathcal V_b^\top\mathrm{Ad}_{T_{ab}}^\top\mathcal F_a$
para todo $\mathcal V_b$, luego

$$
\boxed{\ \mathcal F_b = \mathrm{Ad}_{T_{ab}}^\top\,\mathcal F_a\ }
\qquad\Longleftrightarrow\qquad
f_b = R_{ab}^\top f_a, \quad m_b = R_{ab}^\top\,(m_a - t_{ab}\times f_a).
$$

La fórmula explícita es la regla del **brazo de palanca**: el momento respecto al origen de
$\{b\}$ es el momento respecto al de $\{a\}$ menos $t_{ab}\times f$, todo girado a los ejes de
$\{b\}$. Los twists cambian de marco con $\mathrm{Ad}$; los wrenches, con la traspuesta, y en el
sentido contrario. En la teoría general de grupos de Lie esta acción sobre el dual se llama
**representación coadjunta** (coadjoint representation), $\mathrm{Ad}^*_X = \mathrm{Ad}_{X^{-1}}^\top$.

![Figura 3](../figuras/03_wrenches.svg)

*Figura 3. La misma fuerza $f$, aplicada en el punto $r$, vista desde dos marcos. La fuerza no
cambia (salvo por la rotación de ejes), pero el momento depende del brazo de palanca respecto a
cada origen. La potencia $\mathcal V^\top\mathcal F$ es la misma en los dos marcos.*

## 3.4 Tornillos recíprocos

Un wrench $\mathcal F$ y un twist $\mathcal V$ son **recíprocos** (reciprocal screws) si
$\mathcal V^\top\mathcal F = 0$: el wrench no realiza trabajo sobre ese movimiento. Es el lenguaje
natural de las restricciones. Una articulación de rotación ideal permite el twist $\mathcal S$ y
transmite cualquier wrench recíproco a él: las reacciones de los cojinetes no trabajan. Lo que el
motor debe aportar es exactamente la componente que sí trabaja, $\tau = \mathcal S^\top\mathcal F$.
Este es el germen de la relación estática $\tau = J^\top\mathcal F$ del
[§7](07_estatica_singularidades.md) (Murray, Li & Sastry, 1994, §2.5).

## Material relacionado

- **Ejercicios 6 y 10**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Código:** `lielib.poe.wrench_transform`.
- **Tests:** `test_potencia_invariante`, `test_wrench_brazo_de_palanca`.
- **Notebook 03**, sección 6: [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 2. Tornillos: ejes helicoidales y teorema de Chasles](02_tornillos.md) · [Índice](../teoria.md) · [4. Producto de exponenciales →](04_poe.md)
