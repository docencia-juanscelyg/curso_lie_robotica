# 11. Cinemática e integración en el grupo

[← 10. Incertidumbre en el espacio tangente](10_incertidumbre.md) · [Índice](../teoria.md) · [12. Puente: el álgebra de Lie de campos vectoriales →](12_puente_campos.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

La ecuación cinemática de un sólido rígido es una EDO en el grupo:

$$
\dot X = X\, v^\wedge(t),
$$

con $v$ la velocidad local (twist del cuerpo en $SE(3)$, $(v, 0, \omega)$ para el uniciclo en
$SE(2)$). Si $v$ es constante en $[t_k, t_k+\Delta t]$ la integración es **exacta**:

$$
X_{k+1} = X_k \oplus (v_k\,\Delta t).
$$

Para el uniciclo con $v, \omega$ constantes, la pose sigue exactamente un arco de circunferencia, y
esta fórmula lo reproduce sin error de discretización. El método de Euler en coordenadas,
$x_{k+1} = x_k + v\cos\theta_k\,\Delta t$, no.

![Figura 11](../figuras/11_integracion.svg)

*Figura 11. Ocho pasos de $\Delta t = 0{,}6$ s con $v = \omega = 1$. La integración en el grupo cae exactamente sobre la circunferencia; Euler en coordenadas se sale de ella.*

## Material relacionado

- **Ejercicio 5**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).
- **Notebook 01**: [01_se2_desde_cero.ipynb](../../notebooks/01_se2_desde_cero.ipynb).

---

[← 10. Incertidumbre en el espacio tangente](10_incertidumbre.md) · [Índice](../teoria.md) · [12. Puente: el álgebra de Lie de campos vectoriales →](12_puente_campos.md)
