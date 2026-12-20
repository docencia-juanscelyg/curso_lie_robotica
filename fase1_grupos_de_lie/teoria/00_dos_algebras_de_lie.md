# 0. Dos álgebras de Lie

[Índice](../teoria.md) · [1. Motivación: el estado del robot no vive en ℝⁿ →](01_motivacion.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

Quien viene del control no lineal conoce el corchete de Lie (Lie bracket) de dos campos vectoriales
$f, g$ en $\mathbb{R}^n$, la derivada de Lie (Lie derivative) $L_f h = \frac{\partial h}{\partial x} f$
y el operador $\mathrm{ad}_f g = [f,g]$. Con ellos se construyen las distribuciones
$\Delta = \mathrm{span}\{g, \mathrm{ad}_f g, \dots\}$, cuya involutividad (involutivity) decide si
un sistema es linealizable de forma exacta, y el álgebra de accesibilidad, cuyo rango decide la
controlabilidad (Chow–Rashevskii).

Quien viene de la estimación en robótica conoce otra cosa con el mismo nombre: el álgebra de Lie
$\mathfrak{so}(3)$ de vectores de rotación, los mapas $\mathrm{Exp}/\mathrm{Log}$ y los jacobianos
$J_r$, $J_l$.

**Son la misma estructura vista desde dos sitios.** En esta fase construimos la segunda con detalle
y en el [§12](12_puente_campos.md) demostramos la conexión: el álgebra de Lie de un grupo matricial es el álgebra de sus
campos vectoriales invariantes por la izquierda (left-invariant vector fields), y el corchete de
matrices $[A,B] = AB - BA$ es el corchete de campos de Isidori restringido a esos campos.

![Figura 0](../figuras/00_dos_algebras.svg)

*Figura 0. Las dos álgebras de Lie del curso y el puente que las une ([§12](12_puente_campos.md)).*

## Material relacionado

- **Ejercicio 13**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[Índice](../teoria.md) · [1. Motivación: el estado del robot no vive en ℝⁿ →](01_motivacion.md)
