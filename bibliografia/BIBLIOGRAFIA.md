# Bibliografía

Referencias del curso con sus datos verificados (diciembre de 2026), el enlace oficial y, cuando
existe, el enlace a una versión de acceso abierto puesta a disposición por los autores o por la
editorial. **Este repositorio no contiene ningún PDF**: solo enlaces.

Las claves entre corchetes son las de [`referencias.bib`](referencias.bib).

## Resumen: qué leer en cada fase

| Fase | Lectura principal | Complementaria |
|------|-------------------|----------------|
| 1 | Solà et al. 2018 (sec. II–III + apéndices) · Barfoot 2024 (cap. 7–8) | Long et al. 2012 · Barfoot & Furgale 2014 · Chirikjian 2009 |
| 2 | Lynch & Park 2017 (cap. 3–5, §6.2, ap. C) · Murray, Li & Sastry 1994 (cap. 2–3) | MLS apéndice A · Brockett 1984 · Lynch & Park 2017 (cap. 8) |
| 3 | Solà 2017 · Barrau & Bonnabel 2017 · Barrau & Bonnabel 2015 · Forster et al. 2017 · Mahony et al. 2008 · Dellaert & Kaess 2017 · Bar-Shalom et al. 2001 (§5.4) | Barrau & Bonnabel 2018 · Brossard et al. 2022 · Barfoot 2024 (cap. 9–10) · Absil et al. 2008 (cap. 4) · Madsen et al. 2004 · Lupton & Sukkarieh 2012 · Chirikjian 2012 |
| 4 | Lee, Leok & McClamroch 2010 · Murray, Li & Sastry 1994 (cap. 7–8) · Kanayama et al. 1990 · Brockett 1983 | Bhat & Bernstein 2000 · Bullo & Lewis 2005 (cap. 5, 7–8, 11) · Murray & Sastry 1993 · Lynch & Park 2017 (§13.3) · Isidori 1995 (cap. 1–2) |

## Correcciones respecto a la lista inicial

- **Barfoot, 2.ª edición (2024): la numeración de capítulos cambió.** La 2.ª edición añadió un
  capítulo de inferencia variacional (cap. 6), así que todo lo posterior se desplaza uno. Los
  grupos de Lie matriciales son el **cap. 8** (en la 1.ª edición, cap. 7) y los problemas de
  estimación de pose y de pose-y-puntos son los **cap. 9–10** (en la 1.ª edición, cap. 8–9). El
  temario usa la numeración de la 2.ª edición.
- **Forster et al.** se publicó en línea en 2016 (DOI con «2016») pero pertenece al número de
  febrero de 2017 (vol. 33, n.º 1); se cita como 2017.
- **Lee, Leok & McClamroch (CDC 2010)** no tiene versión de acceso abierto propia. El preprint
  arXiv:1003.2005 de los mismos autores («Control of Complex Maneuvers for a Quadrotor UAV using
  Geometric Methods on SE(3)») es una versión extendida que contiene el mismo controlador; se da como
  alternativa abierta.
- **Murray, Li & Sastry**: además del PDF gratuito de los autores, la reedición de CRC Press
  (2017) es ahora de acceso abierto con licencia CC BY 4.0.
- **`manif`**: los bindings de Python (`manifpy`) no están en PyPI; se instalan desde conda-forge
  (pixi) o se compilan desde GitHub con pip (ver README).
- Añadidas como complementarias: Long et al. (2012), Barfoot & Furgale (2014),
  Barrau & Bonnabel (2018) y Dellaert & Kaess (2017), por su relación directa con los notebooks 02,
  05 y 06.
- Añadidas en la Fase 3: Barrau & Bonnabel (2015) (EKF-SLAM invariante, base del notebook 05),
  Brossard et al. (2022) (preintegración en $SE_2(3)$, notebook 07), Bar-Shalom, Li & Kirubarajan
  (2001) (tests de consistencia), Absil, Mahony & Sepulchre (2008) y Madsen, Nielsen & Tingleff
  (2004) (optimización), y Lupton & Sukkarieh (2012) (origen de la preintegración).

---

## 1. Referencias principales

### [sola2018micro] Solà, Deray & Atchuthan — A micro Lie theory

J. Solà, J. Deray, D. Atchuthan, «A micro Lie theory for state estimation in robotics»,
arXiv:1812.01537 [cs.RO], 2018 (última revisión: v9, diciembre de 2021). También informe técnico
IRI-TR-18-01, Institut de Robòtica i Informàtica Industrial (CSIC-UPC).

- Enlace oficial y acceso abierto: <https://arxiv.org/abs/1812.01537>
- Librería asociada: `manif`, <https://github.com/artivis/manif>, documentación en
  <https://artivis.github.io/manif/>. Artículo de la librería: [deray2020manif].
- **Qué leer**
  - *Fase 1 (núcleo del curso):* secciones II (grupo, acción, espacio tangente, Exp/Log,
    $\oplus/\ominus$, adjunta, derivadas, incertidumbre, integración discreta) y III (jacobianos
    de los bloques elementales). Apéndices de $SO(2)$, $SO(3)$, $SE(2)$ y $SE(3)$ como formulario.
  - *Fase 3:* sección de aplicaciones (localización con EKF y SLAM por grafos) y la de variedades
    compuestas (composite manifolds).
- **Notación:** es la referencia de notación del curso.

### [barfoot2024state] Barfoot — State Estimation for Robotics

T. D. Barfoot, *State Estimation for Robotics*, 2.ª ed., Cambridge University Press, 2024.
ISBN 978-1-009-29989-3 (tapa dura), 978-1-009-29990-9 (e-book). DOI
[10.1017/9781009299909](https://doi.org/10.1017/9781009299909).

- Enlace oficial: <https://doi.org/10.1017/9781009299909>
- Versión del autor (borrador oficial de la 2.ª edición, en su web):
  <https://asrl.utias.utoronto.ca/~tdb/bib/barfoot_ser24.pdf>
- **Qué leer**
  - *Fase 1:* cap. 7 (primer de geometría 3D: rotaciones, poses, modelos de movimiento) como
    repaso; **cap. 8 (grupos de Lie matriciales)**: geometría de $SO(3)$/$SE(3)$, exponencial,
    adjuntas, BCH, cálculo y optimización, cinemática, y la parte de probabilidad y estadística
    (incertidumbre de poses y composición).
  - *Fase 3:* **cap. 9** (problemas de estimación de pose: alineación de nubes de puntos,
    relajación de pose graphs, navegación inercial, nueva en la 2.ª ed.) y **cap. 10** (pose y
    puntos: bundle adjustment, SLAM). Para el ESKF, los cap. 3–4 como repaso de estimación.
- **Ojo con la notación:** Barfoot usa también el orden $(\rho, \phi)$ (traslación primero), pero
  perturba por la **izquierda** por defecto. Al comparar jacobianos hay que intercambiar $J_r$ y $J_l$.

### [lynch2017modern] Lynch & Park — Modern Robotics

K. M. Lynch, F. C. Park, *Modern Robotics: Mechanics, Planning, and Control*, Cambridge University
Press, 2017. ISBN 978-1-107-15630-2. DOI
[10.1017/9781316661239](https://doi.org/10.1017/9781316661239).

- Enlace oficial: <https://doi.org/10.1017/9781316661239>
- PDF gratuito oficial de los autores (preprint actualizado, diciembre de 2019) y vídeos:
  <https://hades.mech.northwestern.edu/index.php/Modern_Robotics>
- **Qué leer**
  - *Fase 2:* **cap. 3** (movimientos de sólido rígido: rotaciones, twists, coordenadas
    exponenciales, wrenches), **cap. 4** (cinemática directa con PoE) y **cap. 5** (cinemática de
    velocidades y estática: jacobiano espacial y del cuerpo, singularidades, manipulabilidad);
    además, §6.2 (cinemática inversa numérica) y apéndice C (Denavit–Hartenberg). Complementario:
    cap. 8 (dinámica recursiva), donde reaparece el corchete de la derivada del jacobiano.
  - *Fase 4:* cap. 2.4 (restricciones holónomas y no holónomas) y **cap. 13.3** (robots móviles
    no holónomos: controlabilidad con corchetes de Lie, planificación y control realimentado).
- **Ojo con la notación:** twist $\mathcal{V} = (\omega, v)$, rotación primero. El curso usa
  $(v, \omega)$; la Fase 2 da la permutación.

### [murray1994mathematical] Murray, Li & Sastry — A Mathematical Introduction to Robotic Manipulation

R. M. Murray, Z. Li, S. S. Sastry, *A Mathematical Introduction to Robotic Manipulation*, CRC Press,
Boca Raton, 1994. ISBN 0-8493-7981-4. Reedición de acceso abierto: CRC Press / Taylor & Francis,
2017, DOI [10.1201/9781315136370](https://doi.org/10.1201/9781315136370), licencia CC BY 4.0.

- Enlace oficial (acceso abierto): <https://www.taylorfrancis.com/books/oa-mono/10.1201/9781315136370/>
- Edición electrónica gratuita de los autores: <https://www.cds.caltech.edu/~murray/mlswiki>
- **Qué leer**
  - *Fase 2:* **cap. 2** (movimiento de sólido rígido: rotaciones, movimientos rígidos, velocidades,
    wrenches y tornillos recíprocos) y **cap. 3** (cinemática de manipuladores con PoE, jacobiano).
    Apéndice A (grupos de Lie y cinemática) como complemento.
  - *Fase 4:* **cap. 7** (comportamiento no holónomo: controlabilidad y teorema de Frobenius,
    ejemplos, base de Philip Hall) y, del **cap. 8** (planificación no holónoma), la forma
    encadenada y las condiciones para transformar un sistema a ella (§5.4 de la teoría).
- **Ojo con la notación:** twist $\xi = (v, \omega)$, el mismo orden que el curso.

### [sola2017quaternion] Solà — Quaternion kinematics for the error-state Kalman filter

J. Solà, «Quaternion kinematics for the error-state Kalman filter», arXiv:1711.02508 [cs.RO], 2017.

- Enlace oficial y acceso abierto: <https://arxiv.org/abs/1711.02508>
- **Qué leer (Fase 3):** cuaterniones y rotaciones, convenciones (Hamilton frente a JPL),
  perturbaciones y derivadas en $SO(3)$; **cinemática del estado de error para sistemas guiados por
  IMU** y **fusión de la IMU con otros sensores mediante el ESKF** (inyección del error y reset).
  Es la base de la sesión 3.1.

### [barrau2017invariant] Barrau & Bonnabel — The Invariant EKF as a Stable Observer

A. Barrau, S. Bonnabel, «The Invariant Extended Kalman Filter as a Stable Observer», *IEEE
Transactions on Automatic Control*, vol. 62, n.º 4, pp. 1797–1812, abril de 2017. DOI
[10.1109/TAC.2016.2594085](https://doi.org/10.1109/TAC.2016.2594085).

- Enlace oficial: <https://doi.org/10.1109/TAC.2016.2594085>
- Acceso abierto: arXiv:1410.1465, <https://arxiv.org/abs/1410.1465>; HAL:
  <https://hal.science/hal-01692380>
- **Qué leer (Fase 3):** definición de sistemas afines en el grupo (group-affine), teorema de la
  **dinámica del error autónoma** y **propiedad log-lineal**, que son la base teórica del
  notebook 05; después, los resultados de estabilidad del IEKF como observador determinista.

### [forster2017onmanifold] Forster, Carlone, Dellaert & Scaramuzza — On-Manifold Preintegration

C. Forster, L. Carlone, F. Dellaert, D. Scaramuzza, «On-Manifold Preintegration for Real-Time
Visual-Inertial Odometry», *IEEE Transactions on Robotics*, vol. 33, n.º 1, pp. 1–21, febrero de
2017. DOI [10.1109/TRO.2016.2597321](https://doi.org/10.1109/TRO.2016.2597321).
Premio al mejor artículo de IEEE T-RO 2017.

- Enlace oficial: <https://ieeexplore.ieee.org/document/7557075>
- Acceso abierto: arXiv:1512.02363, <https://arxiv.org/abs/1512.02363>
- **Qué leer (Fase 3):** preliminares de geometría en $SO(3)$ (jacobianos derecho, aproximaciones
  de primer orden), **modelo de IMU y preintegración** (medidas preintegradas, propagación del
  ruido, actualización del sesgo a primer orden) y el apéndice con las derivadas. Su notación es
  cercana a la del curso (perturbación por la derecha). La implementación está en GTSAM. Es la base del notebook 07.

### [mahony2008nonlinear] Mahony, Hamel & Pflimlin — Nonlinear Complementary Filters on SO(3)

R. Mahony, T. Hamel, J.-M. Pflimlin, «Nonlinear Complementary Filters on the Special Orthogonal
Group», *IEEE Transactions on Automatic Control*, vol. 53, n.º 5, pp. 1203–1218, junio de 2008.
DOI [10.1109/TAC.2008.923738](https://doi.org/10.1109/TAC.2008.923738).

- Enlace oficial: <https://doi.org/10.1109/TAC.2008.923738>
- Acceso abierto: HAL, <https://hal.science/hal-00488376>
- **Qué leer (Fase 3):** el filtro complementario **directo**, el **pasivo** y el **explícito**
  (este último usa directamente las medidas vectoriales del acelerómetro y del magnetómetro), con su
  análisis de Lyapunov y la estimación del sesgo del giróscopo. Es la base del notebook 08.

### [lee2010geometric] Lee, Leok & McClamroch — Geometric tracking control of a quadrotor UAV on SE(3)

T. Lee, M. Leok, N. H. McClamroch, «Geometric tracking control of a quadrotor UAV on SE(3)», en
*49th IEEE Conference on Decision and Control (CDC)*, Atlanta, GA, EE. UU., 15–17 de diciembre de
2010, pp. 5420–5425. DOI [10.1109/CDC.2010.5717652](https://doi.org/10.1109/CDC.2010.5717652).

- Enlace oficial: <https://ieeexplore.ieee.org/document/5717652>
- Versión abierta relacionada (extendida, mismos autores): arXiv:1003.2005,
  <https://arxiv.org/abs/1003.2005>
- **Qué leer (Fase 4):** modelo del cuadrotor, **funciones de error en $SO(3)$** ($e_R$,
  $e_\Omega$), **controlador de seguimiento de posición** y la demostración de estabilidad
  exponencial casi global. Es la base del notebook 09.
- *Nota:* el intervalo de páginas procede de los índices habituales; no lo he podido contrastar en la
  ficha de IEEE Xplore.

### [bullo2005geometric] Bullo & Lewis — Geometric Control of Mechanical Systems

F. Bullo, A. D. Lewis, *Geometric Control of Mechanical Systems: Modeling, Analysis, and Design for
Simple Mechanical Control Systems*, Texts in Applied Mathematics, vol. 49, Springer, Nueva York,
2005. ISBN 978-0-387-22195-3. DOI [10.1007/978-1-4899-7276-7](https://doi.org/10.1007/978-1-4899-7276-7).

- Enlace oficial: <https://link.springer.com/book/10.1007/978-1-4899-7276-7>
- Web de los autores (material suplementario y erratas, no el libro):
  <https://motion.me.ucsb.edu/book-gcms/>
- **Qué leer (Fase 4):** **cap. 5** (grupos de Lie, sistemas en grupos y simetrías), **cap. 7**
  (controlabilidad) y **cap. 8** (controlabilidad de bajo orden y reducción cinemática); para las
  funciones de error de configuración y el seguimiento, el capítulo de estabilización y seguimiento
  de sistemas totalmente actuados (cap. 11, «Stabilization and tracking for fully actuated
  systems», pp. 529–558). Es la lectura más exigente del curso; usa conexiones afines (affine connections).
  Para la sesión 4.6 basta la parte de sistemas invariantes por la izquierda del cap. 5.

---

## 2. Referencias complementarias

### [chirikjian2009stochastic] y [chirikjian2012stochastic] Chirikjian — Stochastic Models, Information Theory, and Lie Groups

G. S. Chirikjian, *Stochastic Models, Information Theory, and Lie Groups, Volume 1: Classical
Results and Geometric Methods*, Applied and Numerical Harmonic Analysis, Birkhäuser, Boston, 2009.
ISBN 978-0-8176-4802-2. DOI [10.1007/978-0-8176-4803-9](https://doi.org/10.1007/978-0-8176-4803-9).

G. S. Chirikjian, *Stochastic Models, Information Theory, and Lie Groups, Volume 2: Analytic Methods
and Modern Applications*, Applied and Numerical Harmonic Analysis, Birkhäuser, Boston, 2012.
ISBN 978-0-8176-4943-2. DOI [10.1007/978-0-8176-4944-9](https://doi.org/10.1007/978-0-8176-4944-9).

- Enlaces oficiales: <https://link.springer.com/book/10.1007/978-0-8176-4803-9>,
  <https://link.springer.com/book/10.1007/978-0-8176-4944-9>
- **Qué leer:** *Fase 1*, los capítulos del vol. 1 dedicados a grupos de Lie (introducción y
  ejemplos) para una visión más matemática; *Fases 1 y 3*, en el vol. 2, la propagación de errores
  y la difusión en grupos de Lie, que fundamentan la «distribución banana».

### [isidori1995nonlinear] Isidori — Nonlinear Control Systems

A. Isidori, *Nonlinear Control Systems*, 3.ª ed., Communications and Control Engineering,
Springer, Londres, 1995. ISBN 978-3-540-19916-8. DOI
[10.1007/978-1-84628-615-5](https://doi.org/10.1007/978-1-84628-615-5) (edición electrónica).

- Enlace oficial: <https://link.springer.com/book/10.1007/978-1-84628-615-5>
- **Qué leer:** *Fase 1 (sesión 1.9) y Fase 4*: cap. 1 (distribuciones, teorema de Frobenius,
  descomposiciones locales y accesibilidad). Los cap. 4–5 (linealización exacta SISO y MIMO) son la
  referencia de la tesis; sirven para la comparación de la sesión 3.4. Es también la referencia de
  la **convención de signo del corchete** de campos que usa el curso.

### [long2012banana] Long, Wolfe, Mashner & Chirikjian — The Banana Distribution is Gaussian

A. W. Long, K. C. Wolfe, M. J. Mashner, G. S. Chirikjian, «The Banana Distribution is Gaussian:
A Localization Study with Exponential Coordinates», en *Robotics: Science and Systems VIII*,
Sídney, Australia, julio de 2012. DOI [10.15607/RSS.2012.VIII.034](https://doi.org/10.15607/RSS.2012.VIII.034).

- Enlace oficial y acceso abierto: <https://www.roboticsproceedings.org/rss08/p34.html>
- **Qué leer (Fase 1, notebook 02):** el artículo completo (es corto). Muestra que la nube de
  odometría en forma de plátano es casi gaussiana en coordenadas exponenciales de $SE(2)$.

### [barfoot2014associating] Barfoot & Furgale — Associating Uncertainty With Three-Dimensional Poses

T. D. Barfoot, P. T. Furgale, «Associating Uncertainty With Three-Dimensional Poses for Use in
Estimation Problems», *IEEE Transactions on Robotics*, vol. 30, n.º 3, pp. 679–693, junio de 2014.
DOI [10.1109/TRO.2014.2298059](https://doi.org/10.1109/TRO.2014.2298059).

- Enlace oficial: <https://doi.org/10.1109/TRO.2014.2298059>
- **Qué leer (Fase 1, sesión 1.8):** composición de poses inciertas en $SE(3)$ con términos de
  segundo y cuarto orden, y fusión de poses. Perturbación por la izquierda (ver nota en Barfoot 2024).

### [barrau2018invariant] Barrau & Bonnabel — Invariant Kalman Filtering

A. Barrau, S. Bonnabel, «Invariant Kalman Filtering», *Annual Review of Control, Robotics, and
Autonomous Systems*, vol. 1, pp. 237–257, 2018. DOI
[10.1146/annurev-control-060117-105010](https://doi.org/10.1146/annurev-control-060117-105010).

- Enlace oficial: <https://doi.org/10.1146/annurev-control-060117-105010>
- Acceso abierto: HAL, <https://hal.science/hal-01982804>
- **Qué leer (Fase 3):** introducción didáctica al IEKF; presenta el grupo de poses extendidas
  $SE_2(3)$ para la navegación inercial (sesión 3.7). Es más accesible que el artículo de 2017;
  conviene leerlo antes.

### [dellaert2017factor] Dellaert & Kaess — Factor Graphs for Robot Perception

F. Dellaert, M. Kaess, «Factor Graphs for Robot Perception», *Foundations and Trends in Robotics*,
vol. 6, n.º 1–2, pp. 1–139, 2017. DOI [10.1561/2300000043](https://doi.org/10.1561/2300000043).

- Enlace oficial: <https://www.nowpublishers.com/article/Details/ROB-043>
- Versión de los autores: <https://www.cs.cmu.edu/~kaess/pub/Dellaert17fnt.html>
- **Qué leer (Fase 3, notebook 06):** cap. 2 (smoothing and mapping), cap. 3 (dispersión) y
  **cap. 7 (optimización en variedades)**. Es la referencia conceptual de GTSAM.

---

### [brockett1984robotic] Brockett — Robotic manipulators and the product of exponentials formula

R. W. Brockett, «Robotic manipulators and the product of exponentials formula», en P. A. Fuhrmann
(ed.), *Mathematical Theory of Networks and Systems*, Lecture Notes in Control and Information
Sciences, vol. 58, Springer, Berlín, 1984, pp. 120–129. DOI
[10.1007/BFb0031048](https://doi.org/10.1007/BFb0031048).

- Enlace oficial: <https://doi.org/10.1007/BFb0031048> (sin versión de acceso abierto).
- Presentado en el simposio MTNS de 1983; algunas fuentes lo citan con ese año. Las actas son
  de 1984.
- **Qué leer (Fase 2):** el artículo completo, después del §4 de la teoría. Es el origen de la
  fórmula del producto de exponenciales.

### [barrau2015ekfslam] Barrau & Bonnabel — An EKF-SLAM algorithm with consistency properties

A. Barrau, S. Bonnabel, «An EKF-SLAM algorithm with consistency properties», preprint
arXiv:1510.06263, 2015 (v3, 2016).

- Acceso abierto: arXiv, <https://arxiv.org/abs/1510.06263>
- **Qué leer (Fase 3, §4.4–4.5 y notebook 05):** el grupo $SE_{1+K}(2)$ para SLAM, la constancia
  de $H$ y de las direcciones no observables, y el análisis de la inconsistencia del EKF-SLAM
  clásico (§3.2).

### [brossard2022associating] Brossard, Barrau, Chauchat & Bonnabel — Associating Uncertainty to Extended Poses

M. Brossard, A. Barrau, P. Chauchat, S. Bonnabel, «Associating Uncertainty to Extended Poses for on
Lie Group IMU Preintegration With Rotating Earth», *IEEE Transactions on Robotics*, vol. 38, n.º 2,
pp. 998–1015, 2022. DOI [10.1109/TRO.2021.3100156](https://doi.org/10.1109/TRO.2021.3100156).

- Enlace oficial: <https://doi.org/10.1109/TRO.2021.3100156>
- Acceso abierto: arXiv, <https://arxiv.org/abs/2007.14097>; HAL, <https://hal.science/hal-03460485>
- **Qué leer (Fase 3, §9–10 y notebook 07):** la integración de la IMU como
  $\Gamma\,\Phi(X)\,\Upsilon$ en $SE_2(3)$ y la preintegración con errores en el grupo. Las
  secciones sobre la rotación de la Tierra son opcionales.

### [barshalom2001estimation] Bar-Shalom, Li & Kirubarajan — Estimation with Applications to Tracking and Navigation

Y. Bar-Shalom, X.-R. Li, T. Kirubarajan, *Estimation with Applications to Tracking and
Navigation: Theory, Algorithms and Software*, Wiley, Nueva York, 2001. DOI
[10.1002/0471221279](https://doi.org/10.1002/0471221279).

- Enlace oficial: <https://doi.org/10.1002/0471221279> (sin versión de acceso abierto).
- **Qué leer (Fase 3, §6):** §5.4 (pp. 232–244), los tests de consistencia de un estimador
  (NEES, NIS) con Monte Carlo.

### [absil2008optimization] Absil, Mahony & Sepulchre — Optimization Algorithms on Matrix Manifolds

P.-A. Absil, R. Mahony, R. Sepulchre, *Optimization Algorithms on Matrix Manifolds*, Princeton
University Press, 2008.

- Enlace oficial: <https://press.princeton.edu/isbn/9780691132983>
- Texto completo en línea, alojado por la editorial: <https://press.princeton.edu/absil>
- Web del libro (autores, erratas): <https://sites.uclouvain.be/absil/amsbook/>
- **Qué leer (Fase 3, §7):** cap. 4, en especial la definición de retracción (Def. 4.1.1): el
  marco general del que $X\,\mathrm{Exp}(\delta)$ es un caso particular.

### [madsen2004methods] Madsen, Nielsen & Tingleff — Methods for Non-Linear Least Squares Problems

K. Madsen, H. B. Nielsen, O. Tingleff, *Methods for Non-Linear Least Squares Problems*, 2.ª ed.,
Informatics and Mathematical Modelling, Technical University of Denmark, 2004.

- Acceso abierto (DTU): <https://www2.imm.dtu.dk/pubdb/pubs/3215-full.html>
- **Qué leer (Fase 3, §7.3):** Gauss–Newton y Levenberg–Marquardt, con la estrategia de ajuste del
  amortiguamiento que usa `lielib.pose_graph`.

### [lupton2012visual] Lupton & Sukkarieh — Visual-Inertial-Aided Navigation for High-Dynamic Motion

T. Lupton, S. Sukkarieh, «Visual-Inertial-Aided Navigation for High-Dynamic Motion in Built
Environments Without Initial Conditions», *IEEE Transactions on Robotics*, vol. 28, n.º 1,
pp. 61–76, 2012. DOI [10.1109/TRO.2011.2170332](https://doi.org/10.1109/TRO.2011.2170332).

- Enlace oficial: <https://doi.org/10.1109/TRO.2011.2170332> (sin versión de acceso abierto).
- **Qué leer (Fase 3, §10):** la idea original de preintegrar la IMU entre instantes clave, que
  Forster et al. (2017) llevaron a la variedad.

### [bhat2000topological] Bhat & Bernstein — A topological obstruction to continuous global stabilization of rotational motion

S. P. Bhat, D. S. Bernstein, «A topological obstruction to continuous global stabilization of
rotational motion and the unwinding phenomenon», *Systems & Control Letters*, vol. 39, n.º 1,
pp. 63–70, 2000. DOI [10.1016/S0167-6911(99)00090-0](https://doi.org/10.1016/S0167-6911(99)00090-0).

- Enlace oficial: <https://doi.org/10.1016/S0167-6911(99)00090-0>
- Copia del autor (Universidad de Míchigan):
  <https://public.websites.umich.edu/~dsbaero/library/BhatTopObstrSCL2000.pdf>
- **Qué leer (Fase 4, §1.4 y §2.4):** el teorema de la obstrucción (ningún campo continuo en
  $SO(3)\times\mathbb R^3$ tiene un equilibrio globalmente asintóticamente estable) y la discusión
  del unwinding con cuaterniones, que reproduce el notebook 09.

### [brockett1983asymptotic] Brockett — Asymptotic stability and feedback stabilization

R. W. Brockett, «Asymptotic stability and feedback stabilization», en R. W. Brockett,
R. S. Millman, H. J. Sussmann (eds.), *Differential Geometric Control Theory*, Progress in
Mathematics, vol. 27, Birkhäuser, Boston, 1983, pp. 181–191.

- El capítulo no tiene DOI (el volumen de 1983 no está registrado en Crossref) y no he localizado
  ninguna versión abierta. El volumen recoge las actas del congreso de Michigan Technological
  University (junio–julio de 1982).
- Las páginas 181–191 coinciden en todas las fuentes consultadas, aunque no las he visto en el
  propio volumen.
- **Qué leer (Fase 4, §6.3):** la condición necesaria para la estabilización por realimentación
  continua e invariante en el tiempo y el ejemplo del integrador no holónomo.

### [murray1993nonholonomic] Murray & Sastry — Nonholonomic motion planning: steering using sinusoids

R. M. Murray, S. S. Sastry, «Nonholonomic motion planning: steering using sinusoids», *IEEE
Transactions on Automatic Control*, vol. 38, n.º 5, pp. 700–716, mayo de 1993.
DOI [10.1109/9.277235](https://doi.org/10.1109/9.277235).

- Enlace oficial: <https://doi.org/10.1109/9.277235>
- Versión abierta (web de R. M. Murray):
  <https://murray.cds.caltech.edu/Nonholonomic_Motion_Planning:_Steering_Using_Sinusoids>;
  informe técnico de Berkeley: <https://www2.eecs.berkeley.edu/Pubs/TechRpts/1991/1758.html>
- **Qué leer (Fase 4, §5.4):** la forma encadenada, la transformación del coche (y del coche con
  remolques) a esa forma y el guiado con senoides.

### [kanayama1990stable] Kanayama, Kimura, Miyazaki & Noguchi — A stable tracking control method for an autonomous mobile robot

Y. Kanayama, Y. Kimura, F. Miyazaki, T. Noguchi, «A stable tracking control method for an
autonomous mobile robot», en *Proc. IEEE International Conference on Robotics and Automation
(ICRA)*, Cincinnati, OH, EE. UU., 13–18 de mayo de 1990, pp. 384–389.
DOI [10.1109/ROBOT.1990.126006](https://doi.org/10.1109/ROBOT.1990.126006).

- Enlace oficial: <https://doi.org/10.1109/ROBOT.1990.126006>
- Copia en el archivo de la Naval Postgraduate School:
  <https://calhoun.nps.edu/bitstream/handle/10945/40155/Kanamaya_A_stable_tracking_control.pdf?sequence=1>
- No hay que confundirlo con 10.1109/IROS.1991.174669, que es otro trabajo de los mismos autores
  («… for a non-holonomic mobile robot», IROS 1991).
- **Qué leer (Fase 4, §7):** el error de seguimiento en el marco del robot, la ley de control y su
  función de Lyapunov. Es la base del notebook 10.

## 3. Software

### [deray2020manif] manif

J. Deray, J. Solà, «Manif: A micro Lie theory library for state estimation in robotics
applications», *Journal of Open Source Software*, vol. 5, n.º 46, 1371, 2020. DOI
[10.21105/joss.01371](https://doi.org/10.21105/joss.01371).

- Código: <https://github.com/artivis/manif> (C++ con bindings de Python `manifpy`, vía conda-forge o compilados desde GitHub).
- Misma notación y convenciones que el curso.

### [yi2021differentiable] jaxlie

Librería de grupos de Lie en JAX: <https://github.com/brentyi/jaxlie>, documentación en
<https://brentyi.github.io/jaxlie/>. Sus autores piden citar: B. Yi, M. Lee, A. Kloss,
R. Martín-Martín, J. Bohg, «Differentiable Factor Graph Optimization for Learning Smoothers»,
IEEE/RSJ IROS, 2021.

- **Ojo con la notación:** `jaxlie` ordena el tangente de $SE(3)$ como (traslación, rotación),
  igual que el curso, pero los cuaterniones como $(w, x, y, z)$.

### modern_robotics (Fase 2)

Librería oficial de *Modern Robotics* (Lynch & Park), en Python, MATLAB y Mathematica:
<https://github.com/NxRLab/ModernRobotics>; paquete `modern_robotics` en PyPI (licencia MIT).
Se usa en `tests/test_validacion_externa.py` y en el notebook 03 para validar la cinemática PoE,
los jacobianos y la cinemática inversa de `lielib.poe`.

- **Ojo con la notación:** orden $(\omega, v)$ y un eje de tornillo por **columna**. Se convierte
  con `lielib.poe.to_lp` / `from_lp`.

### GTSAM (opcional, Fase 3)

<https://gtsam.org>, código en <https://github.com/borglab/gtsam> (paquete `gtsam` en PyPI).
