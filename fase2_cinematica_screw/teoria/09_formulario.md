# 9. Formulario

[← 8. Cinemática inversa: Newton en el grupo](08_ik_newton.md) · [Índice](../teoria.md) · [10. Lecturas →](10_lecturas.md)

> **Fase 2 · Cinemática y screw theory.** Twists $\mathcal V = (v, \omega)$ y ejes de tornillo $\mathcal S = (v, \omega)$, traslación primero, como $\tau = (\rho, \theta)$ de $SE(3)$; wrenches $\mathcal F = (f, m)$. Lynch & Park usan $(\omega, v)$ y $(m, f)$. [Convenciones completas](../teoria.md#convenciones).

Orden del curso: $\mathcal V = (v, \omega)$, $\mathcal S = (v, \omega)$, $\mathcal F = (f, m)$.
Para Lynch & Park, multiplicar vectores y jacobianos por $P = \begin{bmatrix}0 & I\\ I & 0\end{bmatrix}$
y conjugar las matrices $6\times6$: $P A P$.

| | Marco espacial $\{s\}$ | Marco del cuerpo $\{b\}$ | Relación |
|---|---|---|---|
| Twist | $\mathcal V_s^\wedge = \dot TT^{-1}$ | $\mathcal V_b^\wedge = T^{-1}\dot T$ | $\mathcal V_s = \mathrm{Ad}_T\mathcal V_b$ |
| Velocidad de un punto del sólido | $\dot p = \omega_s\times p + v_s$ | $R^\top\dot p = \omega_b\times{}^{b}p + v_b$ | — |
| Eje de rotación | $(-\hat s\times q + h\hat s,\ \hat s)$ | $\mathcal B = \mathrm{Ad}_{M^{-1}}\mathcal S$ | — |
| Eje prismático | $(\hat v, 0)$ | $\mathcal B = \mathrm{Ad}_{M^{-1}}\mathcal S$ | — |
| PoE | $\mathrm{Exp}(\mathcal S_1\theta_1)\cdots\mathrm{Exp}(\mathcal S_n\theta_n)M$ | $M\,\mathrm{Exp}(\mathcal B_1\theta_1)\cdots\mathrm{Exp}(\mathcal B_n\theta_n)$ | iguales |
| Jacobiano, columna $i$ | $\mathrm{Ad}_{E_1\cdots E_{i-1}}\mathcal S_i$ | $\mathrm{Ad}_{(E'_{i+1}\cdots E'_n)^{-1}}\mathcal B_i$ | $J_s = \mathrm{Ad}_TJ_b$ |
| Jacobiano (Fase 1) | izquierdo de $\theta\mapsto T(\theta)$ | derecho de $\theta\mapsto T(\theta)$ | — |
| Wrench | $\mathcal F_s$ | $\mathcal F_b = \mathrm{Ad}_T^\top\mathcal F_s$ | potencia $\mathcal V^\top\mathcal F$ invariante |
| Estática | $\tau = J_s^\top\mathcal F_s$ | $\tau = J_b^\top\mathcal F_b$ | iguales |

con $E_i = \mathrm{Exp}(\mathcal S_i\theta_i)$ y $E'_i = \mathrm{Exp}(\mathcal B_i\theta_i)$.

Otras fórmulas:

- Exponencial de un tornillo con $\|\hat s\| = 1$:
  $\mathrm{Exp}(\mathcal S\theta) = \begin{bmatrix}\mathrm{Exp}(\hat s\theta) & (I-\mathrm{Exp}(\hat s\theta))q + h\theta\hat s\\ 0 & 1\end{bmatrix}$.
- Del twist al eje: $\hat s = \omega/\|\omega\|$, $h = \hat s\cdot v/\|\omega\|$,
  $q = \hat s\times v/\|\omega\|$.
- Cambio de marco de un wrench: $f_b = R^\top f_a$, $m_b = R^\top(m_a - t\times f_a)$.
- Derivada del jacobiano: $\partial J_{s,j}/\partial\theta_i = [J_{s,i}, J_{s,j}]$ si $i<j$.
- Newton: $\theta\leftarrow\theta + J_b^{+}\,\mathrm{Log}(T(\theta)^{-1}T_d)$.
- Manipulabilidad: semiejes $\sqrt{\lambda_i(JJ^\top)}$; $\mu_3 = \sqrt{\det JJ^\top}$.

![Figura 9](../figuras/09_mapa.svg)

*Figura 9. Los dos marcos y cómo se pasa de uno a otro: la adjunta para los objetos del álgebra
(twists, ejes, columnas del jacobiano) y su traspuesta, en sentido contrario, para los del dual
(wrenches).*

## Material relacionado

- **Código:** [`lielib/poe.py`](../../lielib/poe.py).
- **Notebook 03:** [03_cinematica_poe.ipynb](../../notebooks/03_cinematica_poe.ipynb).

---

[← 8. Cinemática inversa: Newton en el grupo](08_ik_newton.md) · [Índice](../teoria.md) · [10. Lecturas →](10_lecturas.md)
