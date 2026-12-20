# 12. Puente: el álgebra de Lie de campos vectoriales

[← 11. Cinemática e integración en el grupo](11_cinematica.md) · [Índice](../teoria.md) · [13. Formulario →](13_formulario.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

## 12.1 Recordatorio: corchetes de campos

Para campos vectoriales $f, g$ en $\mathbb{R}^n$ (o en una variedad), con la convención de Isidori,

$$
[f,g](x) = \frac{\partial g}{\partial x}(x)\,f(x) - \frac{\partial f}{\partial x}(x)\,g(x),
\qquad \mathrm{ad}_f g = [f,g].
$$

Su significado geométrico es el **conmutador de flujos**: si $\phi^f_t$ es el flujo de $f$,

$$
\phi^{g}_{-t}\circ\phi^{f}_{-t}\circ\phi^{g}_{t}\circ\phi^{f}_{t}(x) = x + t^2[f,g](x) + O(t^3),
$$

es decir, seguir $f$, luego $g$, luego $-f$ y luego $-g$ durante un tiempo $t$ deja un
desplazamiento neto de segundo orden en la dirección del corchete. Es el análogo exacto del
conmutador de grupo del [§9](09_bch.md).

## 12.2 Campos invariantes por la izquierda

En un grupo matricial, cada $A\in\mathfrak m$ define un campo vectorial en el grupo:

$$
\tilde A(X) = X A .
$$

Se llama **invariante por la izquierda** porque la traslación $X\mapsto YX$ lo transporta en sí
mismo: $Y\tilde A(X) = \tilde A(YX)$. Su flujo es $\phi_t(X) = X\exp(tA)$, que es justamente
«moverse con velocidad local constante $A$» ([§5.1](05_exp_log.md#51-de-dónde-sale-la-exponencial)).

**Proposición.** Con la convención de Isidori,
$[\tilde A, \tilde B] = \widetilde{[A,B]}$, donde $[A,B] = AB - BA$.

*Demostración.* Tratamos $X$ como coordenadas en el espacio de matrices. La diferencial de
$\tilde B$ en la dirección $H$ es $D\tilde B(X)[H] = HB$. Entonces

$$
[\tilde A, \tilde B](X) = D\tilde B(X)[\tilde A(X)] - D\tilde A(X)[\tilde B(X)] = XAB - XBA = X[A,B]. \qquad\blacksquare
$$

Para campos invariantes por la derecha, $\hat A(X) = AX$, el mismo cálculo da
$[\hat A,\hat B] = -\widehat{[A,B]}$: **el signo depende de la convención de corchete y del lado de
la invarianza**, y conviene comprobarlo siempre (`tests/test_soluciones_fase1.py`).

**Conclusión.** El álgebra de Lie $\mathfrak m$ de un grupo «es» el álgebra de sus campos
invariantes por la izquierda, y $\mathrm{ad}_A B = [A,B]$ del [§4.4](04_tangente_algebra.md#44-el-corchete-de-lie-de-matrices) es el $\mathrm{ad}_f g$ de la
tesis restringido a esos campos.

## 12.3 El uniciclo como sistema en $SE(2)$

El uniciclo, $\dot x = v\cos\theta$, $\dot y = v\sin\theta$, $\dot\theta = \omega$, se escribe en el
grupo como

$$
\dot X = X\,(v\,E_1 + \omega\,E_3), \qquad E_1 = (1,0,0)^\wedge,\ E_3 = (0,0,1)^\wedge,
$$

un **sistema sin deriva** (driftless) cuyos campos de entrada son invariantes por la izquierda. En
coordenadas $(x, y, \theta)$:

$$
g_1 = \tilde E_1 = \begin{bmatrix}\cos\theta\\ \sin\theta\\ 0\end{bmatrix}, \qquad
g_2 = \tilde E_3 = \begin{bmatrix} 0\\ 0\\ 1\end{bmatrix},
\qquad
[g_1, g_2] = \begin{bmatrix}\sin\theta\\ -\cos\theta\\ 0\end{bmatrix}.
$$

En $\mathfrak{se}(2)$: $[E_1, E_3] = -E_2$, el generador de la **traslación lateral**, y su campo
invariante por la izquierda, $-\tilde E_2 = (\sin\theta, -\cos\theta, 0)$, coincide con el corchete
calculado en coordenadas (ejercicio 13). Consecuencias:

- $\{g_1, g_2, [g_1,g_2]\}$ tiene rango 3 en todo punto, así que por el teorema de
  **Chow–Rashevskii** el uniciclo es controlable, aunque no pueda moverse lateralmente.
- La distribución $\mathrm{span}\{g_1, g_2\}$ no es involutiva: la restricción no holónoma no se
  puede integrar (Frobenius).
- Con la mirada de la linealización exacta: un sistema sin deriva tiene $\mathrm{ad}_f g = 0$
  porque $f = 0$, así que las distribuciones de la linealización por realimentación estática se
  quedan en rango 2 < 3. **El uniciclo es controlable pero no linealizable por realimentación
  estática.** La controlabilidad viene de los corchetes entre campos de entrada, no de los
  corchetes con la deriva. Lo retomamos en la Fase 4 y en el notebook 10.

![Figura 12](../figuras/12_puente.svg)

*Figura 12. (a) Los campos de entrada del uniciclo en una pose y su corchete, la dirección lateral que no se puede mandar directamente. (b) La secuencia de flujos $g_1, g_2, -g_1, -g_2$ durante $t = 0{,}6$ produce un desplazamiento neto próximo a $t^2[g_1, g_2]$. Es el mismo movimiento que en la [figura 9](09_bch.md) (a), porque los campos son invariantes por la izquierda.*

## 12.4 Comparación

| | Campos vectoriales (control no lineal) | Grupo de Lie matricial (estimación) |
|---|---|---|
| Objetos | campos $f(x)$ en $\mathbb{R}^n$ o una variedad | matrices $A\in\mathfrak m$ |
| Corchete | $\frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$ | $AB - BA$ |
| Dimensión | infinita (todos los campos) | finita ($n$ = DoF) |
| Flujo | $\phi^f_t(x)$, solución de la EDO | $X\exp(tA)$ |
| Uso típico | involutividad, accesibilidad, linealización exacta | Exp/Log, jacobianos, covarianzas |
| Conexión | campos invariantes por la izquierda ⟷ elementos de $\mathfrak m$ | |

## Material relacionado

- **Ejercicio 13**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 11. Cinemática e integración en el grupo](11_cinematica.md) · [Índice](../teoria.md) · [13. Formulario →](13_formulario.md)
