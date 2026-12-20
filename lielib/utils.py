"""Utilidades comunes de lielib.

Contenido:

1. Funciones escalares que aparecen en las formas cerradas de Exp, Log y los jacobianos
   (sin(θ)/θ, (1 - cos θ)/θ², …), evaluadas de forma numéricamente estable cerca de θ = 0.
2. Jacobianos por diferencias finitas en variedades (finite differences on manifolds), que es la
   herramienta con la que se verifica *cada* jacobiano analítico del curso.
3. Gráficos: poses de SE(2), elipses de covarianza y regiones de masa de distribuciones 2D
   cualesquiera (como la «banana» de una gaussiana definida en el tangente de SE(2)).

Convenciones: perturbación por la derecha, X ⊕ τ = X · Exp(τ).
"""

from __future__ import annotations

from collections.abc import Callable
from math import factorial
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

Array = NDArray[np.float64]

# ---------------------------------------------------------------------------------------------
# 1. Funciones escalares estables
# ---------------------------------------------------------------------------------------------
#
# Todas son funciones pares y analíticas en θ = 0. Lejos de 0 se usa la expresión cerrada; cerca
# de 0, su serie de Taylor, porque la expresión cerrada sufre cancelación catastrófica (por
# ejemplo, θ - sin θ ≈ θ³/6 pierde unos 2·log10(1/θ) dígitos). Los umbrales están elegidos para
# que el error relativo de ambas ramas sea < 1e-12 (ver tests/test_utils.py).


def sinc(theta: float) -> float:
    """sin(θ)/θ."""
    t = float(theta)
    if abs(t) < 1e-4:
        t2 = t * t
        return 1.0 - t2 / 6.0 + t2 * t2 / 120.0
    return np.sin(t) / t


def one_minus_cos_over_sq(theta: float) -> float:
    """(1 - cos θ)/θ².

    Se usa la identidad 1 - cos θ = 2 sin²(θ/2), que evita la cancelación catastrófica.
    """
    s = sinc(0.5 * float(theta))
    return 0.5 * s * s


def _even_series(theta: float, coeff, terms: int = 10) -> float:
    """Σ_{k<terms} coeff(k) θ^{2k}. Con |θ| < 1 y 10 términos, el truncamiento es < 1e-30."""
    t2 = float(theta) ** 2
    acc, p = 0.0, 1.0
    for k in range(terms):
        acc += coeff(k) * p
        p *= t2
    return acc


def theta_minus_sin_over_cube(theta: float) -> float:
    """(θ - sin θ)/θ³ = Σ (-1)^k θ^{2k} / (2k+3)!  (vale 1/6 en θ = 0)."""
    t = float(theta)
    if abs(t) < 1.0:
        return _even_series(t, lambda k: (-1) ** k / factorial(2 * k + 3))
    return (t - np.sin(t)) / (t * t * t)


def cos_taylor2_over_4th(theta: float) -> float:
    """(1 - θ²/2 - cos θ)/θ⁴ = -Σ (-1)^k θ^{2k} / (2k+4)!  (vale -1/24 en θ = 0).

    Aparece en el jacobiano de SE(3).
    """
    t = float(theta)
    if abs(t) < 1.0:
        return _even_series(t, lambda k: -((-1) ** k) / factorial(2 * k + 4))
    return (1.0 - 0.5 * t * t - np.cos(t)) / t**4


def sin_taylor3_over_5th(theta: float) -> float:
    """(θ - sin θ - θ³/6)/θ⁵ = -Σ (-1)^k θ^{2k} / (2k+5)!  (vale -1/120 en θ = 0).

    Aparece en el jacobiano de SE(3).
    """
    t = float(theta)
    if abs(t) < 1.0:
        return _even_series(t, lambda k: -((-1) ** k) / factorial(2 * k + 5))
    return (t - np.sin(t) - t**3 / 6.0) / t**5


def jr_inv_coeff(theta: float) -> float:
    """1/θ² - (1 + cos θ)/(2 θ sin θ)  (vale 1/12 en θ = 0). Coeficiente de J_r⁻¹ en SO(3).

    Es (1 - (θ/2) cot(θ/2))/θ², cuya serie usa números de Bernoulli:
    1/12 + θ²/720 + θ⁴/30240 + θ⁶/1209600 + θ⁸/47900160 + …
    """
    t = float(theta)
    if abs(t) < 0.2:
        t2 = t * t
        return 1.0 / 12.0 + t2 * (1.0 / 720.0 + t2 * (1.0 / 30240.0 + t2 * (1.0 / 1209600.0 + t2 / 47900160.0)))
    return 1.0 / (t * t) - (1.0 + np.cos(t)) / (2.0 * t * np.sin(t))


# ---------------------------------------------------------------------------------------------
# 2. Diferencias finitas en variedades
# ---------------------------------------------------------------------------------------------

Plus = Callable[[Any, Array], Any]
Minus = Callable[[Any, Any], Array]


def vec_plus(x: ArrayLike, d: ArrayLike) -> Array:
    """⊕ de un espacio vectorial: x + d."""
    return np.asarray(x, dtype=float) + np.asarray(d, dtype=float)


def vec_minus(y: ArrayLike, x: ArrayLike) -> Array:
    """⊖ de un espacio vectorial: y - x."""
    return np.atleast_1d(np.asarray(y, dtype=float) - np.asarray(x, dtype=float))


def numerical_jacobian(
    f: Callable[[Any], Any],
    x: Any,
    dim_in: int,
    plus_in: Plus = vec_plus,
    minus_out: Minus = vec_minus,
    eps: float = 1e-6,
) -> Array:
    """Jacobiano derecho de ``f`` en ``x`` por diferencias centradas.

    Implementa la definición del curso (Solà et al., 2018, ec. 41) con perturbación por la derecha:

    .. math::
        J^{f}_{x}[:, i] \\approx \\frac{f(x \\oplus h e_i) \\ominus f(x \\oplus (-h e_i))}{2h}.

    Args:
        f: función a derivar. Su dominio y su codominio pueden ser grupos o espacios vectoriales.
        x: punto de evaluación.
        dim_in: dimensión del espacio tangente del dominio.
        plus_in: operador ⊕ del dominio (por defecto, la suma de vectores).
        minus_out: operador ⊖ del codominio (por defecto, la resta de vectores).
        eps: paso h.

    Returns:
        Matriz de tamaño (dim_out, dim_in).
    """
    cols = []
    for i in range(dim_in):
        d = np.zeros(dim_in)
        d[i] = eps
        y_plus = f(plus_in(x, d))
        y_minus = f(plus_in(x, -d))
        cols.append(np.atleast_1d(minus_out(y_plus, y_minus)) / (2.0 * eps))
    return np.column_stack(cols)


def jacobian_series(ad_tau: ArrayLike, side: str = "right", terms: int = 40) -> Array:
    r"""Jacobiano derecho o izquierdo como serie de potencias de la adjunta del álgebra.

    .. math::
        J_r(\tau) = \sum_{k \ge 0} \frac{(-\mathrm{ad}_\tau)^k}{(k+1)!}, \qquad
        J_l(\tau) = \sum_{k \ge 0} \frac{(\mathrm{ad}_\tau)^k}{(k+1)!}

    Válido en cualquier grupo de Lie (ejercicio 14). Sirve para comprobar las formas cerradas.
    """
    A = np.asarray(ad_tau, dtype=float)
    if side == "right":
        A = -A
    elif side != "left":
        raise ValueError("side debe ser 'right' o 'left'")
    n = A.shape[0]
    J = np.zeros((n, n))
    term = np.eye(n)  # A^k / (k+1)!
    for k in range(terms):
        J += term
        term = term @ A / (k + 2)
    return J


# ---------------------------------------------------------------------------------------------
# 3. Gráficos
# ---------------------------------------------------------------------------------------------


#: Colores del curso (paleta categórica validada, modo claro), en orden fijo de uso.
COLORES = {
    "azul": "#257de0",
    "naranja": "#f47230",
    "aqua": "#00b894",
    "amarillo": "#f2a600",
    "magenta": "#ee7fac",
    "verde": "#008a17",
    "violeta": "#6a4ce2",
    "rojo": "#ec4647",
    "texto": "#191919",
    "texto_sec": "#666666",
    "rejilla": "#e5e5e5",
}


def estilo_figuras() -> None:
    """Estilo común de Matplotlib para los notebooks: fondo blanco, ejes y rejilla discretos,
    líneas de 2 px y colores categóricos en orden fijo."""
    import matplotlib as mpl

    c = COLORES
    mpl.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.edgecolor": c["texto_sec"],
            "axes.labelcolor": c["texto"],
            "axes.titlesize": 11,
            "axes.titleweight": "bold",
            "axes.labelsize": 10,
            "axes.grid": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "grid.color": c["rejilla"],
            "grid.linewidth": 0.8,
            "xtick.color": c["texto_sec"],
            "ytick.color": c["texto_sec"],
            "text.color": c["texto"],
            "lines.linewidth": 2.0,
            "lines.markersize": 4,
            "legend.frameon": False,
            "legend.fontsize": 9,
            "figure.dpi": 110,
            "axes.prop_cycle": mpl.cycler(
                color=[c[k] for k in ("azul", "naranja", "aqua", "amarillo", "magenta", "verde", "violeta", "rojo")]
            ),
        }
    )


def plot_pose_se2(ax: Any, X: ArrayLike, length: float = 0.3, **kwargs: Any) -> None:
    """Dibuja una pose de SE(2) (matriz 3x3) como un punto con una flecha en la dirección x_b."""
    X = np.asarray(X, dtype=float)
    t = X[:2, 2]
    xb = X[:2, 0] * length
    color = kwargs.pop("color", "k")
    ax.plot(t[0], t[1], "o", color=color, ms=4, **kwargs)
    ax.arrow(t[0], t[1], xb[0], xb[1], head_width=0.3 * length, color=color, length_includes_head=True)


def covariance_ellipse(mean: ArrayLike, cov: ArrayLike, nsigma: float = 3.0, n: int = 200) -> Array:
    """Puntos (n, 2) de la elipse ``{x : (x-μ)ᵀ Σ⁻¹ (x-μ) = nsigma²}`` de una gaussiana 2D."""
    mean = np.asarray(mean, dtype=float)
    cov = np.asarray(cov, dtype=float)
    L = np.linalg.cholesky(cov)
    a = np.linspace(0.0, 2.0 * np.pi, n)
    circle = np.stack([np.cos(a), np.sin(a)])
    return (mean[:, None] + nsigma * L @ circle).T


def mass_region_2d(
    points: ArrayLike,
    mass: float,
    lims: ArrayLike,
    bins: int = 220,
    smooth: float = 2.0,
) -> tuple[Array, Array, Array, float]:
    """Región de máxima densidad que contiene la fracción ``mass`` de una distribución 2D.

    Se estima a partir de muestras con un histograma suavizado. Sirve para dibujar la marginal en
    (x, y) de distribuciones sin forma cerrada, como la gaussiana de SE(2) definida en el tangente
    (la «banana» de la odometría; Long et al., 2012).

    Args:
        points: muestras (n, 2).
        mass: probabilidad que debe contener la región (por ejemplo 0.95).
        lims: [[xmin, xmax], [ymin, ymax]] del histograma.
        bins: número de celdas por eje.
        smooth: desviación típica del suavizado gaussiano, en celdas.

    Returns:
        (xc, yc, H, nivel): centros de las celdas, densidad (ny, nx) y nivel de densidad de la
        frontera. Para dibujarla: ``ax.contour(xc, yc, H, levels=[nivel])``.
    """
    from scipy.ndimage import gaussian_filter

    P = np.asarray(points, dtype=float)
    H, xe, ye = np.histogram2d(P[:, 0], P[:, 1], bins=bins, range=lims, density=True)
    H = gaussian_filter(H, smooth)
    h = np.sort(H.ravel())[::-1]
    acum = np.cumsum(h) / h.sum()
    nivel = float(h[np.searchsorted(acum, mass)])
    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    return xc, yc, H.T, nivel
