# Álgebra y Grupos de Lie aplicados a la Localización y Control de Robots

Curso de posgrado, en español, sobre los dos usos de la teoría de Lie que aparecen en robótica
y sobre el punto en el que se encuentran.

## Idea conductora

En robótica la palabra «Lie» aparece en dos contextos que suelen enseñarse por separado:

1. **El álgebra de Lie de campos vectoriales (vector fields).** Es la herramienta del control no
   lineal: corchetes de Lie (Lie brackets) $[f,g]$, derivadas de Lie (Lie derivatives) $L_f h$,
   distribuciones involutivas (involutive distributions), teorema de Frobenius, linealización exacta
   (exact / feedback linearization) y controlabilidad de Chow–Rashevskii.
2. **Los grupos de Lie matriciales (matrix Lie groups) donde vive el estado del robot.**
   $SO(2)$, $SO(3)$, $SE(2)$, $SE(3)$ y $SE_2(3)$, con su álgebra $\mathfrak{g}$, los mapas
   $\exp/\log$ y $\mathrm{Exp}/\mathrm{Log}$, los operadores $\oplus/\ominus$, la adjunta
   $\mathrm{Ad}_X$, los jacobianos derecho e izquierdo (right / left Jacobians) $J_r$, $J_l$ y la
   incertidumbre definida en el espacio tangente (tangent space). Es la herramienta de la
   estimación y la localización.

El curso construye el segundo bloque desde cero y lo conecta explícitamente con el primero. El
**punto de unión** es la controlabilidad del uniciclo, un robot no holónomo (nonholonomic) en
$SE(2)$. Sus campos de entrada son campos invariantes por la izquierda (left-invariant vector
fields) del grupo, y el corchete de Lie de esos campos coincide con el conmutador de matrices
(matrix commutator) en $\mathfrak{se}(2)$.

## Objetivos

Al terminar el curso, el estudiante será capaz de:

- Manipular con soltura los grupos $SO(2)$, $SO(3)$, $SE(2)$, $SE(3)$ y $SE_2(3)$ y deducir a mano
  sus mapas exponencial y logaritmo, su adjunta y sus jacobianos.
- Implementar una librería mínima de grupos de Lie (`lielib`) y verificar cada jacobiano con
  diferencias finitas (finite differences).
- Representar y propagar incertidumbre en el espacio tangente y explicar por qué una gaussiana en
  $(x, y, \theta)$ falla para la odometría.
- Diseñar e implementar un EKF en la variedad (on-manifold EKF), un Invariant EKF y un pose graph
  resuelto con Gauss-Newton en el grupo.
- Formular la cinemática de manipuladores con screw theory y el producto de exponenciales
  (product of exponentials, PoE).
- Diseñar controladores geométricos en $SO(3)$ y $SE(3)$ y analizar la controlabilidad de
  sistemas no holónomos con corchetes de Lie.

## Mapa del curso

| Fase | Tema | Notebooks |
|------|------|-----------|
| 1 | [Grupos de Lie «para ingenieros»](fase1_grupos_de_lie/teoria.md) | 01, 02 |
| 2 | [Cinemática y screw theory](fase2_cinematica_screw/teoria.md) | 03 |
| 3 | [Localización](fase3_localizacion/teoria.md) | 04, 05, 06, 07, 08 |
| 4 | [Control geométrico](fase4_control_geometrico/teoria.md) | 09, 10 |

El temario detallado, con la duración estimada de cada fase, está en [TEMARIO.md](TEMARIO.md).
La bibliografía verificada, con qué leer en cada fase, está en
[bibliografia/BIBLIOGRAFIA.md](bibliografia/BIBLIOGRAFIA.md).

```
curso_lie_robotica/
├── README.md, TEMARIO.md
├── bibliografia/            BIBLIOGRAFIA.md + referencias.bib
├── fase1_grupos_de_lie/     teoria.md (índice), teoria/ (un archivo por tema), figuras/,
│                            ejercicios.md, soluciones.md
├── fase2_cinematica_screw/  teoria.md (índice), teoria/ (un archivo por tema), figuras/,
│                            ejercicios.md, soluciones.md
├── fase3_localizacion/      teoria.md (índice), teoria/ (un archivo por tema), figuras/,
│                            ejercicios.md, soluciones.md
├── fase4_control_geometrico/ teoria.md (índice), teoria/ (un archivo por tema), figuras/,
│                            ejercicios.md, soluciones.md
├── lielib/                  librería propia: so2, se2, so3, se3, se23, utils (grupos);
│                            poe (Fase 2); ekf_se2, slam_se2, pose_graph, imu,
│                            observadores (Fase 3); cuadrotor, noholonomos, uniciclo (Fase 4)
├── notebooks/               01 … 10
└── tests/                   pytest de lielib
```

## Convenciones (obligatorias en todo el curso)

- **Notación de Solà et al. (2018)**, «A micro Lie theory…»:
  - $\mathrm{Exp}: \mathbb{R}^n \to \mathcal{M}$ y $\mathrm{Log}: \mathcal{M} \to \mathbb{R}^n$
    (con mayúscula) entre el grupo y el espacio vectorial;
    $\exp: \mathfrak{m} \to \mathcal{M}$ y $\log: \mathcal{M} \to \mathfrak{m}$ entre el grupo y
    el álgebra.
  - $(\cdot)^\wedge$ (hat): $\mathbb{R}^n \to \mathfrak{m}$; $(\cdot)^\vee$ (vee):
    $\mathfrak{m} \to \mathbb{R}^n$.
  - Perturbación por la **derecha** por defecto:
    $X \oplus \tau = X \cdot \mathrm{Exp}(\tau)$, $\;Y \ominus X = \mathrm{Log}(X^{-1} Y)$.
  - Adjunta $\mathrm{Ad}_X$; jacobianos $J_r$, $J_l$.
- **Orden del vector tangente** (traslación primero, rotación al final):
  - $SE(2)$: $\tau = (\rho_x, \rho_y, \theta)$.
  - $SE(3)$: $\tau = (\rho, \theta) \in \mathbb{R}^6$, $\rho, \theta \in \mathbb{R}^3$.
  - $SE_2(3)$: $\tau = (\rho, \nu, \theta) \in \mathbb{R}^9$ (posición, velocidad, rotación).

  Cada módulo lo vuelve a declarar al principio. *Modern Robotics* usa el orden contrario,
  $\mathcal{V} = (\omega, v)$; la Fase 2 da la conversión explícita.
- **Corchete de campos vectoriales**, convención de Isidori:
  $[f, g](x) = \dfrac{\partial g}{\partial x} f(x) - \dfrac{\partial f}{\partial x} g(x)$.
  Con esta convención, para campos invariantes por la izquierda $\tilde A(X) = X A$ se cumple
  $[\tilde A, \tilde B] = \widetilde{[A,B]}$, con $[A,B] = AB - BA$.
- **Notación matemática** en LaTeX dentro de Markdown (`$...$`, `$$...$$`).
- **Idioma:** español; cada término técnico lleva su nombre en inglés entre paréntesis la primera
  vez que aparece en cada módulo.

## Cómo usar el curso

### Instalación

Se necesita Python 3.11 o posterior. Hay dos opciones.

Los bindings de Python de [`manif`](https://github.com/artivis/manif) (`manifpy`) no están en
PyPI: pixi los toma ya compilados de conda-forge y pip los compila desde GitHub. Las dos opciones
instalan la misma versión (0.0.5).

**Opción A: pixi (recomendada).** No necesita compilador. El `pyproject.toml` define un entorno de
[pixi](https://pixi.sh) con todo lo necesario:

```bash
curl -fsSL https://pixi.sh/install.sh | bash   # instala pixi (una vez)
pixi install            # crea el entorno (Python 3.12 + conda-forge + PyPI)
pixi run test           # ejecuta pytest
pixi run lab            # abre JupyterLab
pixi run notebooks      # ejecuta todos los notebooks y guarda sus salidas
```

**Opción B: pip + venv.** Para compilar `manif` hacen falta un compilador de C++ y Eigen 3 (pip
descarga CMake por su cuenta); la compilación tarda menos de un minuto.

```bash
sudo apt install build-essential libeigen3-dev   # Ubuntu/Debian
# macOS: xcode-select --install && brew install eigen
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt   # incluye manif desde GitHub
pip install -e .                  # la librería del curso, lielib
pytest
```

Si en tu sistema hay ROS (o cualquier otra cosa que defina `PYTHONPATH`), ejecuta los tests con
`PYTHONPATH= pytest`: los paquetes de ROS que entran por esa variable rompen pytest. pixi ya lo
hace por su cuenta.

**GTSAM (opcional).** [GTSAM](https://gtsam.org) es la librería de *factor graphs* de Georgia Tech.
El curso solo la usa en un punto: comprobar que el Gauss-Newton escrito a mano del notebook 06
(pose graph, Fase 3) da el mismo resultado. Sin ella, ese test y esa celda del notebook se saltan
y todo lo demás funciona igual. Para instalarla:

```bash
pixi install -e fase3          # con pixi: entorno «fase3» = el de siempre + GTSAM
pixi run -e fase3 pytest       #   y se usa añadiendo «-e fase3» a cada orden
pip install gtsam              # con pip: basta con esto dentro del venv
```

### Itinerario recomendado

1. Lee la teoría de la fase y haz los ejercicios antes de mirar las soluciones.
2. Abre el notebook correspondiente: cada uno repasa la teoría, implementa desde cero, valida contra
   `manif`/`jaxlie` y termina con ejercicios propuestos.
3. Las funciones que se escriben en los notebooks se consolidan en `lielib/`; cada jacobiano tiene
   un test de `pytest` con diferencias finitas.

### Para quien imparte el curso

Cada fase está pensada como un bloque autocontenido de clases más prácticas. En
[TEMARIO.md](TEMARIO.md) hay una propuesta de reparto en sesiones de 2 horas y una estimación del
trabajo autónomo del estudiante.
