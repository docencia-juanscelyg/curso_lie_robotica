# 9. La fórmula de Baker–Campbell–Hausdorff

[← 8. Derivadas en el grupo: jacobianos](08_jacobianos.md) · [Índice](../teoria.md) · [10. Incertidumbre en el espacio tangente →](10_incertidumbre.md)

> **Fase 1 · Grupos de Lie «para ingenieros».** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Orden del vector tangente: $SE(2)$, $\tau = (\rho_x, \rho_y, \theta)$; $SE(3)$, $\tau = (\boldsymbol\rho, \boldsymbol\theta)$. [Convenciones completas](../teoria.md#convenciones).

¿Cuánto vale $\mathrm{Log}(\mathrm{Exp}(a)\,\mathrm{Exp}(b))$? Si el grupo fuera abeliano, $a + b$.
En general (ejercicio 12):

$$
\mathrm{Log}(\mathrm{Exp}(a)\mathrm{Exp}(b)) = a + b + \tfrac12[a,b] + \tfrac1{12}\big([a,[a,b]] + [b,[b,a]]\big) + \cdots,
$$

donde $[a,b] = \mathrm{ad}_a b$. Lecturas:

- El primer término de corrección es el corchete: **la no conmutatividad aparece a segundo orden**.
  Componer dos giros pequeños de tamaño $\varepsilon$ en ejes distintos es, a primer orden, sumar,
  y el error es $O(\varepsilon^2)$.
- Si uno de los dos es pequeño, la serie se puede sumar exactamente en ese argumento y aparecen los
  jacobianos: $\mathrm{Log}(\mathrm{Exp}(\tau)\mathrm{Exp}(\delta)) = \tau + J_r^{-1}(\tau)\delta + O(\delta^2)$.
  Esta es la forma que se usa en los estimadores.
- El conmutador de grupo
  $\mathrm{Exp}(\varepsilon a)\mathrm{Exp}(\varepsilon b)\mathrm{Exp}(-\varepsilon a)\mathrm{Exp}(-\varepsilon b) = \mathrm{Exp}(\varepsilon^2[a,b] + O(\varepsilon^3))$
  es el análogo exacto del conmutador de flujos del [§12](12_puente_campos.md). Es el mecanismo del aparcamiento en
  paralelo.

![Figura 9](../figuras/09_bch.svg)

*Figura 9. (a) Avanzar, girar, retroceder y deshacer el giro deja un desplazamiento lateral de orden $\varepsilon^2$ en la dirección $[E_1, E_3] = -E_2$. (b) Error de truncar la serie BCH en $SO(3)$ para $a$ y $b$ aleatorios escalados por $\varepsilon$: cada término añadido sube un orden la pendiente.*

## Material relacionado

- **Ejercicio 12**: [enunciados](../ejercicios.md) · [soluciones](../soluciones.md).

---

[← 8. Derivadas en el grupo: jacobianos](08_jacobianos.md) · [Índice](../teoria.md) · [10. Incertidumbre en el espacio tangente →](10_incertidumbre.md)
