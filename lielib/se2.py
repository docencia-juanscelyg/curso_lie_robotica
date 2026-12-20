"""SE(2): movimientos rígidos del plano.

Elemento del grupo: matriz homogénea X = [[R, t], [0, 1]] ∈ ℝ³ˣ³, con R ∈ SO(2), t ∈ ℝ².
Vector tangente: **τ = (ρx, ρy, θ)** (traslación primero, rotación al final).
Álgebra: 𝔰𝔢(2) = {[[θ[1]ₓ, ρ], [0, 0]]}.

Fórmulas (deducidas en fase1_grupos_de_lie/teoria/05_exp_log.md, 07_adjunta.md,
08_jacobianos.md y ejercicios 5, 6, 8 y 14):

- Exp(τ) = [[R(θ), V(θ) ρ], [0, 1]],  V(θ) = (sin θ/θ) I + ((1 - cos θ)/θ) [1]ₓ.
- Ad_X = [[R, -[1]ₓ t], [0, 1]].
- J_r(τ), J_l(τ) = J_r(-τ) en forma cerrada (Solà et al., 2018, ecs. 163-164).
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from . import so2
from .utils import Array, one_minus_cos_over_sq, sinc, theta_minus_sin_over_cube

DOF = 3
DIM = 3

#: [1]ₓ
_E = so2.E


def _tau(tau: ArrayLike) -> Array:
    return np.asarray(tau, dtype=float).reshape(DOF)


# --- construcción y acceso -------------------------------------------------------------------------


def from_rt(R: ArrayLike, t: ArrayLike) -> Array:
    X = np.eye(3)
    X[:2, :2] = np.asarray(R, dtype=float)
    X[:2, 2] = np.asarray(t, dtype=float)
    return X


def from_xytheta(x: float, y: float, theta: float) -> Array:
    """Pose a partir de coordenadas (x, y, θ). ¡Ojo!: (x, y, θ) **no** es el vector tangente."""
    return from_rt(so2.Exp(theta), [x, y])


def to_xytheta(X: ArrayLike) -> Array:
    X = np.asarray(X, dtype=float)
    return np.array([X[0, 2], X[1, 2], np.arctan2(X[1, 0], X[0, 0])])


def rotation(X: ArrayLike) -> Array:
    return np.asarray(X, dtype=float)[:2, :2]


def translation(X: ArrayLike) -> Array:
    return np.asarray(X, dtype=float)[:2, 2]


# --- álgebra -----------------------------------------------------------------------------------


def hat(tau: ArrayLike) -> Array:
    """(ρx, ρy, θ) ↦ [[0, -θ, ρx], [θ, 0, ρy], [0, 0, 0]]."""
    rx, ry, th = _tau(tau)
    return np.array([[0.0, -th, rx], [th, 0.0, ry], [0.0, 0.0, 0.0]])


def vee(tau_hat: ArrayLike) -> Array:
    M = np.asarray(tau_hat, dtype=float)
    return np.array([M[0, 2], M[1, 2], M[1, 0]])


def ad(tau: ArrayLike) -> Array:
    """Adjunta del álgebra: [τ₁^, τ₂^]^∨ = ad_{τ₁} τ₂.

    ad_τ = [[θ[1]ₓ, -[1]ₓ ρ], [0, 0]] = [[0, -θ, ρy], [θ, 0, -ρx], [0, 0, 0]].
    """
    rx, ry, th = _tau(tau)
    return np.array([[0.0, -th, ry], [th, 0.0, -rx], [0.0, 0.0, 0.0]])


# --- exponencial y logaritmo ---------------------------------------------------------------------


def V(theta: float) -> Array:
    """V(θ) = (sin θ/θ) I + ((1 - cos θ)/θ) [1]ₓ = ∫₀¹ R(sθ) ds  (ejercicio 5)."""
    a = sinc(theta)
    b = theta * one_minus_cos_over_sq(theta)
    return np.array([[a, -b], [b, a]])


def V_inv(theta: float) -> Array:
    a = sinc(theta)
    b = theta * one_minus_cos_over_sq(theta)
    return np.array([[a, b], [-b, a]]) / (a * a + b * b)


def Exp(tau: ArrayLike) -> Array:
    """ℝ³ → SE(2)."""
    rho, th = _tau(tau)[:2], _tau(tau)[2]
    return from_rt(so2.Exp(th), V(th) @ rho)


def Log(X: ArrayLike) -> Array:
    """SE(2) → ℝ³, con θ ∈ (-π, π]."""
    th = so2.Log(rotation(X))[0]
    rho = V_inv(th) @ translation(X)
    return np.array([rho[0], rho[1], th])


def exp(tau_hat: ArrayLike) -> Array:
    return Exp(vee(tau_hat))


def log(X: ArrayLike) -> Array:
    return hat(Log(X))


# --- operaciones de grupo ------------------------------------------------------------------------


def identity() -> Array:
    return np.eye(3)


def inverse(X: ArrayLike) -> Array:
    """X⁻¹ = [[Rᵀ, -Rᵀ t], [0, 1]]."""
    R, t = rotation(X), translation(X)
    return from_rt(R.T, -R.T @ t)


def compose(X: ArrayLike, Y: ArrayLike) -> Array:
    return np.asarray(X, dtype=float) @ np.asarray(Y, dtype=float)


def act(X: ArrayLike, p: ArrayLike) -> Array:
    """X·p = R p + t."""
    return rotation(X) @ np.asarray(p, dtype=float) + translation(X)


def plus(X: ArrayLike, tau: ArrayLike) -> Array:
    """X ⊕ τ = X·Exp(τ)  (perturbación por la derecha, en el marco local)."""
    return compose(X, Exp(tau))


def minus(Y: ArrayLike, X: ArrayLike) -> Array:
    """Y ⊖ X = Log(X⁻¹ Y)."""
    return Log(compose(inverse(X), Y))


def lplus(X: ArrayLike, tau: ArrayLike) -> Array:
    """τ ⊕ X = Exp(τ)·X  (perturbación por la izquierda, en el marco global)."""
    return compose(Exp(tau), X)


def lminus(Y: ArrayLike, X: ArrayLike) -> Array:
    """Log(Y X⁻¹)."""
    return Log(compose(Y, inverse(X)))


def between(X: ArrayLike, Y: ArrayLike) -> Array:
    return compose(inverse(X), Y)


def is_valid(X: ArrayLike, tol: float = 1e-9) -> bool:
    X = np.asarray(X, dtype=float)
    return (
        X.shape == (3, 3)
        and so2.is_valid(X[:2, :2], tol)
        and np.allclose(X[2], [0.0, 0.0, 1.0], atol=tol)
    )


def random(rng: np.random.Generator, scale: float = 2.0) -> Array:
    return from_rt(so2.random(rng), rng.uniform(-scale, scale, size=2))


# --- adjunta y jacobianos ------------------------------------------------------------------------


def Ad(X: ArrayLike) -> Array:
    """Ad_X = [[R, -[1]ₓ t], [0, 1]], es decir, columna de traslación (t_y, -t_x)."""
    R, t = rotation(X), translation(X)
    A = np.eye(3)
    A[:2, :2] = R
    A[:2, 2] = [t[1], -t[0]]
    return A


def Jr(tau: ArrayLike) -> Array:
    """Jacobiano derecho de SE(2)."""
    r1, r2, th = _tau(tau)
    a = sinc(th)
    c2 = one_minus_cos_over_sq(th)
    c3 = theta_minus_sin_over_cube(th)
    b = th * c2
    return np.array(
        [
            [a, b, r1 * th * c3 - r2 * c2],
            [-b, a, r1 * c2 + r2 * th * c3],
            [0.0, 0.0, 1.0],
        ]
    )


def Jl(tau: ArrayLike) -> Array:
    """Jacobiano izquierdo de SE(2): J_l(τ) = J_r(-τ)."""
    return Jr(-_tau(tau))


def Jr_inv(tau: ArrayLike) -> Array:
    return np.linalg.inv(Jr(tau))


def Jl_inv(tau: ArrayLike) -> Array:
    return np.linalg.inv(Jl(tau))


def jac_inverse(X: ArrayLike) -> Array:
    """J^{X⁻¹}_X = -Ad_X."""
    return -Ad(X)


def jac_compose(X: ArrayLike, Y: ArrayLike) -> tuple[Array, Array]:
    """(J^{XY}_X, J^{XY}_Y) = (Ad_{Y⁻¹}, I)."""
    return Ad(inverse(Y)), np.eye(3)


def jac_act(X: ArrayLike, p: ArrayLike) -> tuple[Array, Array]:
    """(J^{X·p}_X, J^{X·p}_p) = ([R, R[1]ₓ p], R)."""
    R = rotation(X)
    p = np.asarray(p, dtype=float)
    J_X = np.zeros((2, 3))
    J_X[:, :2] = R
    J_X[:, 2] = R @ _E @ p
    return J_X, R


def jac_plus(X: ArrayLike, tau: ArrayLike) -> tuple[Array, Array]:
    """(J^{X⊕τ}_X, J^{X⊕τ}_τ) = (Ad_{Exp(τ)}⁻¹, J_r(τ))."""
    return Ad(inverse(Exp(tau))), Jr(tau)


def jac_minus(Y: ArrayLike, X: ArrayLike) -> tuple[Array, Array]:
    """(J^{Y⊖X}_Y, J^{Y⊖X}_X) = (J_r⁻¹(τ), -J_l⁻¹(τ)), con τ = Y ⊖ X."""
    tau = minus(Y, X)
    return Jr_inv(tau), -Jl_inv(tau)
