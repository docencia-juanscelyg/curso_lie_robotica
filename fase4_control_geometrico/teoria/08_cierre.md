# 8. Cierre del curso: las dos álgebras de Lie

[← 7. Seguimiento del uniciclo con error en SE(2)](07_seguimiento_uniciclo.md) · [Índice](../teoria.md) · [9. Formulario →](09_formulario.md)

> **Fase 4 · Control geométrico.** Perturbación por la derecha, $X\oplus\tau = X\,\mathrm{Exp}(\tau)$. Tangente: $SE(2)$ $(\rho_x, \rho_y, \theta)$; $SE(3)$ $(\rho, \theta)$. Eje $z$ del mundo hacia arriba (empuje $+fRe_3$, gravedad $-mge_3$). Corchete de Isidori, $[f,g] = \tfrac{\partial g}{\partial q}f - \tfrac{\partial f}{\partial q}g$. [Convenciones completas](../teoria.md#convenciones).

El curso empezó distinguiendo dos usos de la palabra «Lie» ([Fase 1, §0](../../fase1_grupos_de_lie/teoria/00_dos_algebras_de_lie.md)):
el álgebra de **campos vectoriales**, de dimensión infinita, que se usa en control no lineal, y el
**álgebra de un grupo matricial**, de dimensión finita, donde viven las poses, las velocidades y
las incertidumbres. Este apartado recoge cómo se han ido encontrando.

## 8.1 El recorrido

| fase | grupo matricial | campos vectoriales | punto de contacto |
|---|---|---|---|
| 1 | $\mathrm{Exp}$/$\mathrm{Log}$, $\oplus$/$\ominus$, $\mathrm{Ad}$, $J_r$, $J_l$ | corchete de Isidori, conmutador de flujos | $[\tilde A, \tilde B] = \widetilde{[A,B]}$ para campos invariantes por la izquierda |
| 2 | twists, PoE, jacobianos espacial y del cuerpo | — | $J_s = \mathrm{Ad}_T J_b$; Maurer–Cartan como integrabilidad |
| 3 | ESKF, IEKF, preintegración, observadores | linealización exacta | error invariante log-lineal frente a linealización exacta |
| 4 | errores $\Psi$, $e_R$, $X^{-1}X_d$ | filtraciones, Chow–Rashevskii, Brockett | uniciclo: $-\mathrm{ad}_{u_d}$ y $[e_1, e_3]$ |

## 8.2 Tres lecciones

1. **Elegir bien dónde vive el error simplifica todo.** En estimación, un error invariante hace
   que la dinámica del error sea autónoma (Fase 3); en control, un error en el grupo hace que el
   lazo cerrado sea independiente de la pose absoluta y evita singularidades de coordenadas
   (Fase 4). En ambos casos la matriz que gobierna el error linealizado es una adjunta.
2. **Los corchetes son la información de segundo orden que la linealización pierde.** La
   linealización en un equilibrio del uniciclo no ve $[g_1, g_2]$; la linealización a lo largo de
   una trayectoria lo recupera dentro de $\mathrm{ad}_{u_d}$. En SLAM ocurre lo contrario
   con la observabilidad: el EKF linealizado en la estimación cree observables direcciones que no
   lo son y se vuelve inconsistente, y el IEKF lo evita usando la estructura del grupo (Fase 3).
3. **La topología fija límites que ningún diseño supera.** No hay control continuo global en
   $SO(3)$, ni estabilización suave invariante de una postura del uniciclo. Conocer estas
   obstrucciones evita buscar lo imposible y orienta hacia lo alcanzable: estabilidad casi global,
   control variante en el tiempo, seguimiento.

## 8.3 Por dónde seguir

Temas que quedan fuera y que se apoyan directamente en lo visto:

- **Planificación no holónoma**: guiado con senoides en forma encadenada (Murray y Sastry, 1993),
  planitud diferencial, geometría sub-riemanniana.
- **Estabilización de posturas**: realimentación variante en el tiempo y discontinua para el
  uniciclo y el coche.
- **Control híbrido en $SO(3)$**: superar la estabilidad casi global con conmutación entre varias
  funciones de error.
- **Observador + controlador en el grupo**: combinar el IEKF de la Fase 3 con el controlador de la
  Fase 4 y estudiar el principio de separación con errores invariantes.
- **Optimización y MPC en variedades**: el Gauss–Newton de la Fase 3 aplicado a problemas de
  control óptimo con el estado en $SE(3)$ o $SE_2(3)$.

![Figura 8](../figuras/08_cierre.svg)

*Figura 8. Las dos álgebras de Lie del curso y los puentes entre ellas: campos invariantes por la
izquierda (Fase 1), integrabilidad de jacobianos (Fase 2), errores invariantes frente a
linealización exacta (Fase 3) y controlabilidad del uniciclo (Fase 4).*

---

[← 7. Seguimiento del uniciclo con error en SE(2)](07_seguimiento_uniciclo.md) · [Índice](../teoria.md) · [9. Formulario →](09_formulario.md)
