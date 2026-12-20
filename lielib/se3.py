"""SE(3): movimientos rígidos del espacio.

Elemento del grupo: matriz homogénea X = [[R, t], [0, 1]] ∈ ℝ⁴ˣ⁴, con R ∈ SO(3), t ∈ ℝ³.
Vector tangente: **τ = (ρ, θ) ∈ ℝ⁶** (traslación primero, rotación al final).
Álgebra: 𝔰𝔢(3) = {[[θ^, ρ], [0, 0]]}.

Fórmulas (fase1_grupos_de_lie/teoria/05_exp_log.md, 07_adjunta.md,
08_jacobianos.md y ejercicio 6):

- Exp(τ) = [[Exp(θ), V(θ) ρ], [0, 1]], con V(θ) = J_l^{SO(3)}(θ).
- Ad_X = [[R, [t]ₓ R], [0, R]];  ad_τ = [[θ^, ρ^], [0, θ^]].
- J_l(τ) = [[J_l(θ), Q(ρ, θ)], [0, J_l(θ)]];  J_r(τ) = J_l(-τ)
  (Barfoot y Furgale, 2014; Solà et al., 2018, ec. 180).
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from . import so3
from .utils import Array, cos_taylor2_over_4th, sin_taylor3_over_5th, theta_minus_sin_over_cube

DOF = 6
DIM = 4


def _tau(tau: ArrayLike) -> Array:
    return np.asarray(tau, dtype=float).reshape(DOF)


# --- construcción y acceso -------------------------------------------------------------------------


def from_rt(R: ArrayLike, t: ArrayLike) -> Array:
    X = np.eye(4)
    X[:3, :3] = np.asarray(R, dtype=float)
    X[:3, 3] = np.asarray(t, dtype=float)
    return X


def rotation(X: ArrayLike) -> Array:
    return np.asarray(X, dtype=float)[:3, :3]


def translation(X: ArrayLike) -> Array:
    return np.asarray(X, dtype=float)[:3, 3]


# --- álgebra -----------------------------------------------------------------------------------


def hat(tau: ArrayLike) -> Array:
    """(ρ, θ) ↦ [[θ^, ρ], [0, 0]]."""
    t = _tau(tau)
    M = np.zeros((4, 4))
    M[:3, :3] = so3.hat(t[3:])
    M[:3, 3] = t[:3]
    return M


def vee(tau_hat: ArrayLike) -> Array:
    M = np.asarray(tau_hat, dtype=float)
    return np.concatenate([M[:3, 3], so3.vee(M[:3, :3])])


def ad(tau: ArrayLike) -> Array:
    """ad_τ = [[θ^, ρ^], [0, θ^]]."""
    t = _tau(tau)
    A = np.zeros((6, 6))
    A[:3, :3] = so3.hat(t[3:])
    A[:3, 3:] = so3.hat(t[:3])
    A[3:, 3:] = so3.hat(t[3:])
    return A


# --- exponencial y logaritmo ---------------------------------------------------------------------


def V(theta: ArrayLike) -> Array:
    """V(θ) = J_l^{SO(3)}(θ) = I + ((1 - cos θ)/θ²) θ^ + ((θ - sin θ)/θ³) (θ^)²."""
    return so3.Jl(theta)


def Exp(tau: ArrayLike) -> Array:
    t = _tau(tau)
    rho, th = t[:3], t[3:]
    return from_rt(so3.Exp(th), V(th) @ rho)


def Log(X: ArrayLike) -> Array:
    th = so3.Log(rotation(X))
    rho = so3.Jl_inv(th) @ translation(X)
    return np.concatenate([rho, th])


def exp(tau_hat: ArrayLike) -> Array:
    return Exp(vee(tau_hat))


def log(X: ArrayLike) -> Array:
    return hat(Log(X))


# --- operaciones de grupo ------------------------------------------------------------------------


def identity() -> Array:
    return np.eye(4)


def inverse(X: ArrayLike) -> Array:
    R, t = rotation(X), translation(X)
    return from_rt(R.T, -R.T @ t)


def compose(X: ArrayLike, Y: ArrayLike) -> Array:
    return np.asarray(X, dtype=float) @ np.asarray(Y, dtype=float)


def act(X: ArrayLike, p: ArrayLike) -> Array:
    return rotation(X) @ np.asarray(p, dtype=float) + translation(X)


def plus(X: ArrayLike, tau: ArrayLike) -> Array:
    return compose(X, Exp(tau))


def minus(Y: ArrayLike, X: ArrayLike) -> Array:
    return Log(compose(inverse(X), Y))


def lplus(X: ArrayLike, tau: ArrayLike) -> Array:
    return compose(Exp(tau), X)


def lminus(Y: ArrayLike, X: ArrayLike) -> Array:
    return Log(compose(Y, inverse(X)))


def between(X: ArrayLike, Y: ArrayLike) -> Array:
    return compose(inverse(X), Y)


def is_valid(X: ArrayLike, tol: float = 1e-9) -> bool:
    X = np.asarray(X, dtype=float)
    return X.shape == (4, 4) and so3.is_valid(X[:3, :3], tol) and np.allclose(X[3], [0, 0, 0, 1], atol=tol)


def random(rng: np.random.Generator, scale: float = 2.0) -> Array:
    return from_rt(so3.random(rng), rng.uniform(-scale, scale, size=3))


# --- adjunta y jacobianos ------------------------------------------------------------------------


def Ad(X: ArrayLike) -> Array:
    """Ad_X = [[R, [t]ₓ R], [0, R]]."""
    R, t = rotation(X), translation(X)
    A = np.zeros((6, 6))
    A[:3, :3] = R
    A[:3, 3:] = so3.hat(t) @ R
    A[3:, 3:] = R
    return A


def Q(rho: ArrayLike, theta: ArrayLike) -> Array:
    """Bloque Q(ρ, θ) del jacobiano izquierdo de SE(3).

    Q = ½ ρ^ + a (θ^ρ^ + ρ^θ^ + θ^ρ^θ^) + b (θ^θ^ρ^ + ρ^θ^θ^ - 3 θ^ρ^θ^)
        + c (θ^ρ^θ^θ^ + θ^θ^ρ^θ^),
    con a = (θ - sin θ)/θ³, b = (θ² + 2 cos θ - 2)/(2θ⁴), c = (2θ - 3 sin θ + θ cos θ)/(2θ⁵).
    """
    th = np.linalg.norm(theta)
    P = so3.hat(rho)
    T = so3.hat(theta)
    TT = T @ T
    TPT = T @ P @ T
    a = theta_minus_sin_over_cube(th)
    b = -cos_taylor2_over_4th(th)
    c = -0.5 * cos_taylor2_over_4th(th) + 1.5 * sin_taylor3_over_5th(th)
    return (
        0.5 * P
        + a * (T @ P + P @ T + TPT)
        + b * (TT @ P + P @ TT - 3.0 * TPT)
        + c * (TPT @ T + T @ TPT)
    )


def Jl(tau: ArrayLike) -> Array:
    t = _tau(tau)
    rho, th = t[:3], t[3:]
    J = np.zeros((6, 6))
    Jl3 = so3.Jl(th)
    J[:3, :3] = Jl3
    J[:3, 3:] = Q(rho, th)
    J[3:, 3:] = Jl3
    return J


def Jr(tau: ArrayLike) -> Array:
    """J_r(τ) = J_l(-τ)."""
    return Jl(-_tau(tau))


def Jl_inv(tau: ArrayLike) -> Array:
    """[[J_l⁻¹, -J_l⁻¹ Q J_l⁻¹], [0, J_l⁻¹]] (inversa por bloques)."""
    t = _tau(tau)
    rho, th = t[:3], t[3:]
    Ji = so3.Jl_inv(th)
    J = np.zeros((6, 6))
    J[:3, :3] = Ji
    J[:3, 3:] = -Ji @ Q(rho, th) @ Ji
    J[3:, 3:] = Ji
    return J


def Jr_inv(tau: ArrayLike) -> Array:
    return Jl_inv(-_tau(tau))


def jac_inverse(X: ArrayLike) -> Array:
    return -Ad(X)


def jac_compose(X: ArrayLike, Y: ArrayLike) -> tuple[Array, Array]:
    return Ad(inverse(Y)), np.eye(6)


def jac_act(X: ArrayLike, p: ArrayLike) -> tuple[Array, Array]:
    """(J^{X·p}_X, J^{X·p}_p) = ([R, -R [p]ₓ], R)."""
    R = rotation(X)
    J_X = np.zeros((3, 6))
    J_X[:, :3] = R
    J_X[:, 3:] = -R @ so3.hat(p)
    return J_X, R


def jac_plus(X: ArrayLike, tau: ArrayLike) -> tuple[Array, Array]:
    return Ad(inverse(Exp(tau))), Jr(tau)


def jac_minus(Y: ArrayLike, X: ArrayLike) -> tuple[Array, Array]:
    tau = minus(Y, X)
    return Jr_inv(tau), -Jl_inv(tau)
