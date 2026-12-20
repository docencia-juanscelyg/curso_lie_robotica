# 12. Formulario

[← 11. Observadores no lineales en SO(3)](11_observadores_so3.md) · [Índice](../teoria.md) · [13. Lecturas →](13_lecturas.md)

> **Fase 3 · Localización.** Perturbación por la derecha por defecto, $X = \hat X\oplus\delta = \hat X\,\mathrm{Exp}(\delta)$; el RIEKF usa la izquierda, $X = \mathrm{Exp}(\xi)\,\hat X$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$; $SE_2(3)$ $(\rho, \nu, \theta)$. [Convenciones completas](../teoria.md#convenciones).

**Errores y gaussianas concentradas**

| | definición | relación |
|---|---|---|
| a la derecha (ESKF, $\eta^L$) | $X = \hat X\,\mathrm{Exp}(\delta)$, $\delta = X\ominus\hat X$ | $\xi = \mathrm{Ad}_{\hat X}\delta$ (exacto) |
| a la izquierda (RIEKF, $\eta^R$) | $X = \mathrm{Exp}(\xi)\,\hat X$, $\xi = \mathrm{Log}(X\hat X^{-1})$ | $P_\xi = \mathrm{Ad}_{\hat X}P_\delta\mathrm{Ad}_{\hat X}^\top$ |

**ESKF**

| paso | ecuaciones |
|---|---|
| predicción | $\hat X\leftarrow f(\hat X, u)$, $P\leftarrow FPF^\top + GQG^\top$; odometría: $F = \mathrm{Ad}_{\mathrm{Exp}(u)}^{-1}$, $G = J_r(u)$ |
| corrección | $K = PH^\top(HPH^\top + R)^{-1}$, $\hat\delta = K(y\ominus h(\hat X))$, Joseph |
| inyección y reset | $\hat X\leftarrow\hat X\oplus\hat\delta$, $P\leftarrow J_r(\hat\delta)PJ_r(\hat\delta)^\top$ |

**RIEKF** (observación $y = X^{-1}b + v$)

| paso | ecuaciones |
|---|---|
| predicción (odometría) | $F = I$, $\hat G = \mathrm{Ad}_{\hat X_{k+1}}J_r(u)$ |
| corrección | $z = b - \hat X y$, $H\xi = (\xi^\wedge b)_{1:n}$; en $SE(2)$, $H = [I_2,\ [1]_\times b]$; $N = \hat RR\hat R^\top$ |
| inyección | $\hat X\leftarrow\mathrm{Exp}(K z)\,\hat X$ (reset $J_l(\hat\xi)$: inocuo en localización, perjudicial en SLAM) |
| SLAM en $SE_{1+K}(2)$ | $H_i = [-I_2, 0, \dots, I_2, \dots, 0]$; nuevo landmark: $\rho_\ell = \rho - \hat Rv$ |

**Sistemas afines en el grupo**

| | |
|---|---|
| definición | $f_u(XY) = f_u(X)Y + Xf_u(Y) - Xf_u(I)Y$ |
| errores | $\dot\eta^R = f_u(\eta) - \eta f_u(I)$, $\dot\eta^L = f_u(\eta) - f_u(I)\eta$ (autónomos) |
| log-lineal | $\dot\xi = A_u\xi$ $\Rightarrow$ $\eta_t = \mathrm{Exp}(\xi_t)$ exactamente |
| discreto, $X' = \Gamma\Phi(X)\Upsilon$ | $\xi^{R\prime} = \mathrm{Ad}_\Gamma F\xi^R$, $\xi^{L\prime} = \mathrm{Ad}_{\Upsilon^{-1}}F\xi^L$ |

**Consistencia**

$\epsilon = e^\top P^{-1}e\sim\chi^2_n$; banda del 95 % para la media de $M$ ejecuciones:
$[\chi^2_{Mn}(0.025),\ \chi^2_{Mn}(0.975)]/M$.

**Pose graph**

| | |
|---|---|
| residuo | $r_{ij} = \mathrm{Log}(Z_{ij}^{-1}X_i^{-1}X_j)$ |
| jacobianos | $\partial r/\partial X_j = J_r^{-1}(r)$, $\partial r/\partial X_i = -J_r^{-1}(r)\mathrm{Ad}_{X_j^{-1}X_i}$ |
| Gauss–Newton | $\big(\sum J^\top\Omega J\big)\delta = -\sum J^\top\Omega r$, $X\leftarrow X\oplus\delta$ |
| Levenberg–Marquardt | $(H + \lambda\,\mathrm{diag}H)\delta = -b$ |

**$SE_2(3)$**, $\tau = (\rho, \nu, \theta)$

| | |
|---|---|
| Exp | $(\mathrm{Exp}\,\theta,\ J_l(\theta)\nu,\ J_l(\theta)\rho)$ |
| Ad | $\begin{bmatrix}R&0&p^\wedge R\\0&R&v^\wedge R\\0&0&R\end{bmatrix}$ |
| $J_l$ | $\begin{bmatrix}J_l&0&Q(\rho,\theta)\\0&J_l&Q(\nu,\theta)\\0&0&J_l\end{bmatrix}$, $J_r(\tau) = J_l(-\tau)$ |
| integración | $X_{k+1} = \Gamma_{\Delta t}\Phi_{\Delta t}(X_k)\Upsilon_k$ |

**Preintegración**

| | |
|---|---|
| medida | $\Delta X_{k+1} = \Phi(\Delta X_k)\Upsilon_k$; $X_j = \Gamma_{\Delta t_{ij}}\Phi_{\Delta t_{ij}}(X_i)\Delta X_{ij}$ |
| covarianza | $P\leftarrow APA^\top + B\Sigma_\eta B^\top$, $A = \mathrm{Ad}_{\Upsilon^{-1}}F$ |
| sesgo | $J_b\leftarrow AJ_b - B$; $\Delta X(\hat b + \delta b)\approx\Delta X\,\mathrm{Exp}(J_b\delta b)$ |

**Filtro complementario** ($\tilde R = \hat R^\top R_y$)

$\dot{\hat R} = \hat R(\Omega_y - \hat b + k_P\omega)^\wedge$, $\dot{\hat b} = -k_I\omega$;
pasivo: $\omega = \mathrm{vex}(P_a\tilde R)$; explícito: $\omega = \sum k_iv_i\times\hat v_i$;
$V = \tfrac12\mathrm{tr}(I-\tilde R) + \|\tilde b\|^2/(2k_I)$, $\dot V = -k_P\|\omega\|^2$.

![Figura 12](../figuras/12_mapa.svg)

*Figura 12. Mapa de los objetos de la fase y sus relaciones.*

## Material relacionado

- **Código:** `lielib.ekf_se2`, `slam_se2`, `pose_graph`, `se23`, `imu`, `observadores`.
- **Notebooks 04–08.**

---

[← 11. Observadores no lineales en SO(3)](11_observadores_so3.md) · [Índice](../teoria.md) · [13. Lecturas →](13_lecturas.md)
