# 9. Formulario

[← 8. Cierre del curso: las dos álgebras de Lie](08_cierre.md) · [Índice](../teoria.md) · [10. Lecturas →](10_lecturas.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

**Errores en $SO(3)$** ($R_d^\top R = \mathrm{Exp}(\alpha n)$)

| | fórmula | propiedades |
|---|---|---|
| función de error | $\Psi = \tfrac12\mathrm{tr}(I - R_d^\top R) = 1 - \cos\alpha$ | $0\le\Psi\le 2$ |
| vector de error | $e_R = \tfrac12(R_d^\top R - R^\top R_d)^\vee = \sin\alpha\,n$ | gradiente de $\Psi$ por la derecha |
| identidad | $\|e_R\|^2 = \Psi(2 - \Psi)$ | $\tfrac12\|e_R\|^2\le\Psi\le\|e_R\|^2/(2-\psi_1)$ si $\Psi\le\psi_1<2$ |
| error de velocidad | $e_\Omega = \Omega - R^\top R_d\Omega_d$ | $\tfrac{d}{dt}(R_d^\top R) = R_d^\top R\,e_\Omega^\wedge$ |
| derivadas | $\dot\Psi = e_R\cdot e_\Omega$, $\dot e_R = C\,e_\Omega$ | $C = \tfrac12(\mathrm{tr}(R^\top R_d)I - R^\top R_d)$, $\|C\|\le 1$ |

**Control de actitud**

| | ley | lazo cerrado / Lyapunov |
|---|---|---|
| regulación | $M = -k_Re_R - k_\Omega\Omega$ | $V = k_R\Psi + \tfrac12\Omega^\top J\Omega$, $\dot V = -k_\Omega\|\Omega\|^2$ |
| seguimiento | $M = -k_Re_R - k_\Omega e_\Omega + \Omega\times J\Omega - J(\Omega^\wedge R^\top R_d\Omega_d - R^\top R_d\dot\Omega_d)$ | $J\dot e_\Omega = -k_Re_R - k_\Omega e_\Omega$ |

**Cuadrotor ($z$ hacia arriba)**

| | |
|---|---|
| modelo | $m\dot v = fRe_3 - mge_3$, $\dot R = R\Omega^\wedge$, $J\dot\Omega + \Omega\times J\Omega = M$ |
| fuerza deseada | $F_d = -k_xe_x - k_ve_v + mge_3 + m\ddot x_d$ |
| empuje | $f = F_d\cdot Re_3$ |
| actitud deseada | $b_{3d} = F_d/\|F_d\|$, $b_{2d} = b_{3d}\times b_{1d}/\|\cdot\|$, $R_d = [b_{2d}\times b_{3d},\ b_{2d},\ b_{3d}]$ |
| velocidad deseada | $\Omega_d^\wedge = R_d^\top\dot R_d$, $\dot\Omega_d^\wedge = R_d^\top\ddot R_d - (\Omega_d^\wedge)^2$ |
| vector unitario | $\dot n = (\dot u - n\dot r)/r$, $\ddot n = (\ddot u - 2\dot n\dot r - n\ddot r)/r$, $\dot r = n\cdot\dot u$, $\ddot r = \dot n\cdot\dot u + n\cdot\ddot u$ |

**Sistemas sin deriva**

| | |
|---|---|
| corchete (Isidori) | $[f, g] = \frac{\partial g}{\partial q}f - \frac{\partial f}{\partial q}g$ |
| filtración | $\Delta_1 = \mathrm{span}\{g_i\}$, $\Delta_{k+1} = \Delta_k + [\Delta_1, \Delta_k]$ |
| crecimiento / grado | $r_k = \dim\Delta_k(q)$; grado $=\min\{k : r_k = n\}$ |
| Chow–Rashevskii | $\dim\mathrm{Lie}\{g_i\}(q) = n\ \forall q$ $\Rightarrow$ controlable |
| Frobenius | rango constante: integrable $\Leftrightarrow$ involutiva |
| Witt | $d_m(L) = \tfrac1L\sum_{d\mid L}\mu(d)m^{L/d}$; $d_2 = 2, 1, 2, 3, 6, 9$ |
| Brockett | estabilizable (continua, invariante) $\Rightarrow$ $F(q, u)$ cubre un entorno de 0 |

**Ejemplos**

| sistema | campos | crecimiento |
|---|---|---|
| uniciclo $(x, y, \theta)$ | $(\cos\theta, \sin\theta, 0)$, $(0, 0, 1)$ | $(2, 3)$ |
| Brockett/Heisenberg | $(1, 0, -y)$, $(0, 1, x)$ | $(2, 3)$ |
| coche $(x, y, \theta, \phi)$ | $(\cos\theta, \sin\theta, \tan\phi/l, 0)$, $e_4$ | $(2, 3, 4)$ |
| coche + remolque | $(\cos\theta_0, \sin\theta_0, 0, \tan\phi/l, \sin(\theta_0-\theta_1)/d)$, $e_3$ | $(2, 3, 4, 5)$ |
| encadenada $n$ | $(1, 0, z_2, \ldots, z_{n-1})$, $e_2$ | $(2, 3, \ldots, n)$ |

**Uniciclo en $SE(2)$**

| | |
|---|---|
| modelo | $\dot X = X(vE_1 + \omega E_3)$ |
| corchetes en $\mathfrak{se}(2)$ | $[E_1, E_2] = 0$, $[E_1, E_3] = -E_2$, $[E_2, E_3] = E_1$ |
| forma encadenada | $z = (\theta,\ x\cos\theta + y\sin\theta,\ x\sin\theta - y\cos\theta)$, $u_1 = \omega$, $u_2 = v - z_3\omega$ |
| error | $E = X^{-1}X_d$, $\dot E = -u^\wedge E + Eu_d^\wedge$ |
| Kanayama | $v = v_d\cos\theta_e + k_xx_e$, $\omega = \omega_d + v_d(k_yy_e + k_\theta\sin\theta_e)$ |
| Lyapunov | $V = \tfrac12(x_e^2 + y_e^2) + (1 - \cos\theta_e)/k_y$, $\dot V = -k_xx_e^2 - v_dk_\theta\sin^2\theta_e/k_y$ |
| linealización | $\dot\xi = -\mathrm{ad}_{u_d}\xi - w$; controlable $\Leftrightarrow (v_d, \omega_d)\ne 0$ |

![Figura 9](../figuras/09_formulario.svg)

*Figura 9. Mapa de las operaciones de la fase: del error de posición a la actitud deseada y al
momento (cuadrotor), y del error en $SE(2)$ a las entradas (uniciclo).*

---

[← 8. Cierre del curso: las dos álgebras de Lie](08_cierre.md) · [Índice](../teoria.md) · [10. Lecturas →](10_lecturas.md)
