"""SO(2): rotaciones del plano.

Elemento del grupo: matriz de rotación R ∈ ℝ²ˣ² (RᵀR = I, det R = 1).
Vector tangente: τ = (θ,) ∈ ℝ¹ (array de forma (1,)).
Álgebra: 𝔰𝔬(2) = {θ [1]ₓ}, con [1]ₓ = [[0, -1], [1, 0]].

SO(2) es conmutativo: Ad = 1, J_r = J_l = 1. Ver
fase1_grupos_de_lie/teoria/03_grupos_matriciales.md y 05_exp_log.md.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from .utils import Array

DOF = 1
DIM = 2

#: Generador de 𝔰𝔬(2): [1]ₓ.
E = np.array([[0.0, -1.0], [1.0, 0.0]])


def _tau(tau: ArrayLike) -> Array:
    return np.atleast_1d(np.asarray(tau, dtype=float)).reshape(DOF)


# --- álgebra -----------------------------------------------------------------------------------


def hat(tau: ArrayLike) -> Array:
    """τ = (θ,) ↦ θ [1]ₓ ∈ 𝔰𝔬(2)."""
    return _tau(tau)[0] * E


def vee(tau_hat: ArrayLike) -> Array:
    """θ [1]ₓ ↦ (θ,)."""
    M = np.asarray(tau_hat, dtype=float)
    return np.array([M[1, 0]])


def ad(tau: ArrayLike) -> Array:
    """Adjunta del álgebra (1x1): SO(2) es abeliano, así que ad = 0."""
    _tau(tau)
    return np.zeros((1, 1))


# --- exponencial y logaritmo ---------------------------------------------------------------------


def Exp(tau: ArrayLike) -> Array:
    """ℝ¹ → SO(2): R(θ)."""
    th = _tau(tau)[0]
    c, s = np.cos(th), np.sin(th)
    return np.array([[c, -s], [s, c]])


def Log(R: ArrayLike) -> Array:
    """SO(2) → ℝ¹: θ = atan2(R₂₁, R₁₁) ∈ (-π, π]."""
    R = np.asarray(R, dtype=float)
    return np.array([np.arctan2(R[1, 0], R[0, 0])])


def exp(tau_hat: ArrayLike) -> Array:
    """𝔰𝔬(2) → SO(2)."""
    return Exp(vee(tau_hat))


def log(R: ArrayLike) -> Array:
    """SO(2) → 𝔰𝔬(2)."""
    return hat(Log(R))


# --- operaciones de grupo ------------------------------------------------------------------------


def identity() -> Array:
    return np.eye(2)


def inverse(R: ArrayLike) -> Array:
    return np.asarray(R, dtype=float).T


def compose(R1: ArrayLike, R2: ArrayLike) -> Array:
    return np.asarray(R1, dtype=float) @ np.asarray(R2, dtype=float)


def act(R: ArrayLike, p: ArrayLike) -> Array:
    """Acción sobre un punto del plano: R·p."""
    return np.asarray(R, dtype=float) @ np.asarray(p, dtype=float)


def plus(R: ArrayLike, tau: ArrayLike) -> Array:
    """R ⊕ τ = R·Exp(τ)."""
    return compose(R, Exp(tau))


def minus(R2: ArrayLike, R1: ArrayLike) -> Array:
    """R₂ ⊖ R₁ = Log(R₁⁻¹ R₂)."""
    return Log(compose(inverse(R1), R2))


def between(R1: ArrayLike, R2: ArrayLike) -> Array:
    """R₁⁻¹ R₂."""
    return compose(inverse(R1), R2)


def is_valid(R: ArrayLike, tol: float = 1e-9) -> bool:
    R = np.asarray(R, dtype=float)
    return R.shape == (2, 2) and np.allclose(R.T @ R, np.eye(2), atol=tol) and abs(np.linalg.det(R) - 1) < tol


def random(rng: np.random.Generator) -> Array:
    return Exp(rng.uniform(-np.pi, np.pi, size=1))


# --- adjunta y jacobianos ------------------------------------------------------------------------


def Ad(R: ArrayLike) -> Array:
    """Ad_R = 1."""
    return np.eye(1)


def Jr(tau: ArrayLike) -> Array:
    _tau(tau)
    return np.eye(1)


def Jl(tau: ArrayLike) -> Array:
    _tau(tau)
    return np.eye(1)


def Jr_inv(tau: ArrayLike) -> Array:
    return Jr(tau)


def Jl_inv(tau: ArrayLike) -> Array:
    return Jl(tau)


def jac_inverse(R: ArrayLike) -> Array:
    """J^{R⁻¹}_R = -Ad_R = -1."""
    return -Ad(R)


def jac_compose(R1: ArrayLike, R2: ArrayLike) -> tuple[Array, Array]:
    """(J^{R₁R₂}_{R₁}, J^{R₁R₂}_{R₂}) = (Ad_{R₂}⁻¹, I) = (1, 1)."""
    return np.eye(1), np.eye(1)


def jac_act(R: ArrayLike, p: ArrayLike) -> tuple[Array, Array]:
    """(J^{R·p}_R, J^{R·p}_p) = (R [1]ₓ p, R)."""
    R = np.asarray(R, dtype=float)
    p = np.asarray(p, dtype=float)
    return (R @ E @ p).reshape(2, 1), R


def jac_plus(R: ArrayLike, tau: ArrayLike) -> tuple[Array, Array]:
    """(J^{R⊕τ}_R, J^{R⊕τ}_τ) = (Ad_{Exp(τ)}⁻¹, J_r(τ))."""
    return np.eye(1), Jr(tau)


def jac_minus(R2: ArrayLike, R1: ArrayLike) -> tuple[Array, Array]:
    """(J^{R₂⊖R₁}_{R₂}, J^{R₂⊖R₁}_{R₁}) = (J_r⁻¹(τ), -J_l⁻¹(τ))."""
    return np.eye(1), -np.eye(1)
