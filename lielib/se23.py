"""SE₂(3): poses extendidas (orientación, velocidad y posición).

Elemento del grupo: matriz 5×5

    X = [[R, v, p],
         [0, 1, 0],
         [0, 0, 1]],   R ∈ SO(3), v, p ∈ ℝ³,

con la disposición de columnas de Barrau y Bonnabel (2017). Composición:
X₁X₂ = (R₁R₂, v₁ + R₁v₂, p₁ + R₁p₂).

Vector tangente: **τ = (ρ, ν, θ) ∈ ℝ⁹** (posición, velocidad, rotación; traslaciones primero).
Álgebra: 𝔰𝔢₂(3) = {[[θ^, ν, ρ], [0, 0, 0], [0, 0, 0]]}.

Fórmulas (fase3_localizacion/teoria/09_se23.md): cada traslación se comporta como la de SE(3),
acoplada solo con la rotación:

- Exp(τ) = (Exp(θ), J_l(θ) ν, J_l(θ) ρ), con J_l = J_l^{SO(3)} = V de SE(3).
- Ad_X = [[R, 0, p^R], [0, R, v^R], [0, 0, R]];  ad_τ = [[θ^, 0, ρ^], [0, θ^, ν^], [0, 0, θ^]].
- J_l(τ) = [[J_l(θ), 0, Q(ρ, θ)], [0, J_l(θ), Q(ν, θ)], [0, 0, J_l(θ)]];  J_r(τ) = J_l(-τ),
  con el bloque Q de SE(3) (Barfoot y Furgale, 2014).

``manif`` (clase ``SE_2_3``) ordena el tangente como (ρ, θ, ν); ``to_manif``/``from_manif`` convierten.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from . import so3
from .se3 import Q
from .utils import Array

DOF = 9
DIM = 5

RHO, NU, THETA = slice(0, 3), slice(3, 6), slice(6, 9)


def _tau(tau: ArrayLike) -> Array:
    return np.asarray(tau, dtype=float).reshape(DOF)


# --- construcción y acceso -------------------------------------------------------------------------


def from_rvp(R: ArrayLike, v: ArrayLike, p: ArrayLike) -> Array:
    X = np.eye(5)
    X[:3, :3] = np.asarray(R, dtype=float)
    X[:3, 3] = np.asarray(v, dtype=float)
    X[:3, 4] = np.asarray(p, dtype=float)
    return X


def rotation(X: ArrayLike) -> Array:
    return np.asarray(X, dtype=float)[:3, :3]


def velocity(X: ArrayLike) -> Array:
    return np.asarray(X, dtype=float)[:3, 3]


def position(X: ArrayLike) -> Array:
    return np.asarray(X, dtype=float)[:3, 4]


# --- álgebra -----------------------------------------------------------------------------------


def hat(tau: ArrayLike) -> Array:
    """(ρ, ν, θ) ↦ [[θ^, ν, ρ], [0, 0, 0], [0, 0, 0]]."""
    t = _tau(tau)
    M = np.zeros((5, 5))
    M[:3, :3] = so3.hat(t[THETA])
    M[:3, 3] = t[NU]
    M[:3, 4] = t[RHO]
    return M


def vee(tau_hat: ArrayLike) -> Array:
    M = np.asarray(tau_hat, dtype=float)
    return np.concatenate([M[:3, 4], M[:3, 3], so3.vee(M[:3, :3])])


def ad(tau: ArrayLike) -> Array:
    """ad_τ = [[θ^, 0, ρ^], [0, θ^, ν^], [0, 0, θ^]]."""
    t = _tau(tau)
    A = np.zeros((9, 9))
    T = so3.hat(t[THETA])
    A[RHO, RHO] = T
    A[NU, NU] = T
    A[THETA, THETA] = T
    A[RHO, THETA] = so3.hat(t[RHO])
    A[NU, THETA] = so3.hat(t[NU])
    return A


# --- exponencial y logaritmo ---------------------------------------------------------------------


def Exp(tau: ArrayLike) -> Array:
    t = _tau(tau)
    th = t[THETA]
    V = so3.Jl(th)
    return from_rvp(so3.Exp(th), V @ t[NU], V @ t[RHO])


def Log(X: ArrayLike) -> Array:
    th = so3.Log(rotation(X))
    Vi = so3.Jl_inv(th)
    return np.concatenate([Vi @ position(X), Vi @ velocity(X), th])


def exp(tau_hat: ArrayLike) -> Array:
    return Exp(vee(tau_hat))


def log(X: ArrayLike) -> Array:
    return hat(Log(X))


# --- operaciones de grupo ------------------------------------------------------------------------


def identity() -> Array:
    return np.eye(5)


def inverse(X: ArrayLike) -> Array:
    R = rotation(X)
    return from_rvp(R.T, -R.T @ velocity(X), -R.T @ position(X))


def compose(X: ArrayLike, Y: ArrayLike) -> Array:
    return np.asarray(X, dtype=float) @ np.asarray(Y, dtype=float)


def act(X: ArrayLike, p: ArrayLike) -> Array:
    """Acción sobre un punto del espacio: X·p = R p + p_X (la velocidad no interviene)."""
    return rotation(X) @ np.asarray(p, dtype=float) + position(X)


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
    abajo = np.array([[0, 0, 0, 1, 0], [0, 0, 0, 0, 1]], dtype=float)
    return X.shape == (5, 5) and so3.is_valid(X[:3, :3], tol) and np.allclose(X[3:], abajo, atol=tol)


def random(rng: np.random.Generator, scale: float = 2.0) -> Array:
    return from_rvp(so3.random(rng), rng.uniform(-scale, scale, 3), rng.uniform(-scale, scale, 3))


# --- adjunta y jacobianos ------------------------------------------------------------------------


def Ad(X: ArrayLike) -> Array:
    """Ad_X = [[R, 0, p^R], [0, R, v^R], [0, 0, R]]."""
    R = rotation(X)
    A = np.zeros((9, 9))
    A[RHO, RHO] = R
    A[NU, NU] = R
    A[THETA, THETA] = R
    A[RHO, THETA] = so3.hat(position(X)) @ R
    A[NU, THETA] = so3.hat(velocity(X)) @ R
    return A


def Jl(tau: ArrayLike) -> Array:
    t = _tau(tau)
    th = t[THETA]
    J3 = so3.Jl(th)
    J = np.zeros((9, 9))
    J[RHO, RHO] = J3
    J[NU, NU] = J3
    J[THETA, THETA] = J3
    J[RHO, THETA] = Q(t[RHO], th)
    J[NU, THETA] = Q(t[NU], th)
    return J


def Jr(tau: ArrayLike) -> Array:
    """J_r(τ) = J_l(-τ)."""
    return Jl(-_tau(tau))


def Jl_inv(tau: ArrayLike) -> Array:
    """Inversa por bloques: [[J⁻¹, 0, -J⁻¹Q_ρJ⁻¹], [0, J⁻¹, -J⁻¹Q_νJ⁻¹], [0, 0, J⁻¹]]."""
    t = _tau(tau)
    th = t[THETA]
    Ji = so3.Jl_inv(th)
    J = np.zeros((9, 9))
    J[RHO, RHO] = Ji
    J[NU, NU] = Ji
    J[THETA, THETA] = Ji
    J[RHO, THETA] = -Ji @ Q(t[RHO], th) @ Ji
    J[NU, THETA] = -Ji @ Q(t[NU], th) @ Ji
    return J


def Jr_inv(tau: ArrayLike) -> Array:
    return Jl_inv(-_tau(tau))


def jac_inverse(X: ArrayLike) -> Array:
    return -Ad(X)


def jac_compose(X: ArrayLike, Y: ArrayLike) -> tuple[Array, Array]:
    return Ad(inverse(Y)), np.eye(9)


def jac_act(X: ArrayLike, p: ArrayLike) -> tuple[Array, Array]:
    """(J^{X·p}_X, J^{X·p}_p) = ([R, 0, -R [p]ₓ], R)."""
    R = rotation(X)
    J_X = np.zeros((3, 9))
    J_X[:, RHO] = R
    J_X[:, THETA] = -R @ so3.hat(p)
    return J_X, R


def jac_plus(X: ArrayLike, tau: ArrayLike) -> tuple[Array, Array]:
    return Ad(inverse(Exp(tau))), Jr(tau)


def jac_minus(Y: ArrayLike, X: ArrayLike) -> tuple[Array, Array]:
    tau = minus(Y, X)
    return Jr_inv(tau), -Jl_inv(tau)


# --- conversión con manif ------------------------------------------------------------------------

_PERM_MANIF = np.r_[0:3, 6:9, 3:6]  # (ρ, ν, θ) ↔ (ρ, θ, ν): la permutación es su propia inversa


def to_manif(tau: ArrayLike) -> Array:
    """(ρ, ν, θ) → (ρ, θ, ν), el orden de ``manif.SE_2_3Tangent``. Vale para filas de matrices."""
    return np.asarray(tau, dtype=float)[_PERM_MANIF]


def from_manif(tau: ArrayLike) -> Array:
    return np.asarray(tau, dtype=float)[_PERM_MANIF]


def perm_matrix() -> Array:
    """Matriz P con P τ = to_manif(τ). Una matriz 9×9 M del curso es P M P en el orden de manif."""
    return np.eye(9)[_PERM_MANIF]
