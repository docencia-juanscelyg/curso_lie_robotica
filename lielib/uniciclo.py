"""Seguimiento de trayectorias del uniciclo en SE(2) (Fase 4).

El uniciclo es un sistema invariante por la izquierda en SE(2):
    Ẋ = X u^,   u = (v, 0, ω)   (orden del tangente: (ρ_x, ρ_y, θ)).

Error de seguimiento en el marco del robot (Kanayama et al., 1990):
    E = X⁻¹ X_d = (x_e, y_e, θ_e),   Ė = −u^ E + E u_d^.

Ley de Kanayama:
    v = v_d cos θ_e + k_x x_e,
    ω = ω_d + v_d (k_y y_e + k_θ sin θ_e),
con la función de Lyapunov V = ½(x_e² + y_e²) + (1 − cos θ_e)/k_y y
    V̇ = −k_x x_e² − v_d k_θ sin² θ_e / k_y.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
from numpy.typing import ArrayLike

from . import se2

Array = np.ndarray

__all__ = [
    "Trayectoria", "circulo", "ocho", "recta", "error", "kanayama", "lyapunov", "dinamica_error",
    "lineal_error", "simular",
]


@dataclass
class Trayectoria:
    """Referencia factible: X_d(t) en SE(2) y entradas u_d(t) = (v_d, ω_d) con Ẋ_d = X_d u_d^."""

    X: Callable[[float], Array]
    u: Callable[[float], Array]


def _desde_xy(p, dp, ddp):
    """Referencia a partir de una curva plana p(t) (con ṗ ≠ 0): θ_d = atan2(ẏ, ẋ), v_d = ‖ṗ‖, ω_d = θ̇_d."""
    def X(t):
        (x, y), (dx, dy) = p(t), dp(t)
        return se2.from_xytheta(x, y, np.arctan2(dy, dx))

    def u(t):
        (dx, dy), (ddx, ddy) = dp(t), ddp(t)
        v = np.hypot(dx, dy)
        return np.array([v, (dx * ddy - dy * ddx) / v**2])

    return Trayectoria(X, u)


def circulo(radio: float = 2.0, v: float = 1.0) -> Trayectoria:
    w = v / radio
    return _desde_xy(lambda t: (radio * np.sin(w * t), radio * (1 - np.cos(w * t))),
                     lambda t: (v * np.cos(w * t), v * np.sin(w * t)),
                     lambda t: (-v * w * np.sin(w * t), v * w * np.cos(w * t)))


def ocho(a: float = 3.0, w: float = 0.25) -> Trayectoria:
    """Lemniscata de Gerono: p(t) = (a sin wt, (a/2) sin 2wt)."""
    return _desde_xy(lambda t: (a * np.sin(w * t), a / 2 * np.sin(2 * w * t)),
                     lambda t: (a * w * np.cos(w * t), a * w * np.cos(2 * w * t)),
                     lambda t: (-a * w**2 * np.sin(w * t), -2 * a * w**2 * np.sin(2 * w * t)))


def recta(v: float = 1.0) -> Trayectoria:
    return Trayectoria(lambda t: se2.from_xytheta(v * t, 0.0, 0.0), lambda t: np.array([v, 0.0]))


def error(X: ArrayLike, Xd: ArrayLike) -> Array:
    """(x_e, y_e, θ_e): posición de X_d vista desde X y diferencia de rumbos (θ_e ∈ (−π, π])."""
    E = se2.between(X, Xd)
    return np.array([E[0, 2], E[1, 2], np.arctan2(E[1, 0], E[0, 0])])


def kanayama(e: ArrayLike, ud: ArrayLike, kx: float = 1.0, ky: float = 4.0, kth: float = 2.0) -> Array:
    """(v, ω) de la ley de Kanayama et al. (1990)."""
    xe, ye, te = e
    vd, wd = ud
    return np.array([vd * np.cos(te) + kx * xe, wd + vd * (ky * ye + kth * np.sin(te))])


def lyapunov(e: ArrayLike, ky: float = 4.0) -> float:
    xe, ye, te = e
    return 0.5 * (xe**2 + ye**2) + (1 - np.cos(te)) / ky


def dinamica_error(e: ArrayLike, u: ArrayLike, ud: ArrayLike) -> Array:
    """ė en coordenadas (x_e, y_e, θ_e), equivalente a Ė = −u^E + E u_d^.

    ẋ_e = ω y_e − v + v_d cos θ_e,  ẏ_e = −ω x_e + v_d sin θ_e,  θ̇_e = ω_d − ω.
    """
    xe, ye, te = e
    v, w = u
    vd, wd = ud
    return np.array([w * ye - v + vd * np.cos(te), -w * xe + vd * np.sin(te), wd - w])


def lineal_error(ud: ArrayLike) -> tuple[Array, Array]:
    """Linealización del error en ξ = Log(E) ≈ 0 con u = u_d + w, w = (δv, δω):

    ξ̇ = −ad_{u_d} ξ − B w,  con B = [e₁ e₃] (las direcciones de control en se(2)).
    Devuelve (A, B̃) con A = −ad_{u_d} y B̃ = −B.
    """
    vd, wd = ud
    A = -se2.ad(np.array([vd, 0.0, wd]))
    B = -np.array([[1.0, 0.0], [0.0, 0.0], [0.0, 1.0]])
    return A, B


def simular(X0: ArrayLike, tray: Trayectoria, T: float, dt: float = 0.01,
            ley: Callable[[Array, Array, float], Array] | None = None,
            limite: tuple[float, float] | None = None) -> dict:
    """Integra Ẋ = X u^ con retención de orden cero: X_{k+1} = X_k Exp((v, 0, ω) dt) (exacto con u constante).

    ``ley(e, u_d, t)`` devuelve (v, ω); por defecto, Kanayama. ``limite`` = (v_max, ω_max) satura las entradas.
    """
    ley = ley or (lambda e, ud, t: kanayama(e, ud))
    n = int(round(T / dt))
    X = np.asarray(X0, float)
    out = {"t": [], "X": [], "Xd": [], "e": [], "u": [], "ud": []}
    for i in range(n + 1):
        t = i * dt
        Xd, ud = tray.X(t), tray.u(t)
        e = error(X, Xd)
        u = np.asarray(ley(e, ud, t), float)
        if limite is not None:
            u = np.clip(u, -np.asarray(limite), np.asarray(limite))
        for key, val in (("t", t), ("X", X), ("Xd", Xd), ("e", e), ("u", u), ("ud", ud)):
            out[key].append(val)
        X = X @ se2.Exp(np.array([u[0], 0.0, u[1]]) * dt)
    return {key: np.array(val) for key, val in out.items()}
