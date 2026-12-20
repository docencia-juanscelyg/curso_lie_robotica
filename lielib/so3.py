"""SO(3): rotaciones del espacio.

Elemento del grupo: matriz de rotación R ∈ ℝ³ˣ³ (RᵀR = I, det R = 1).
Vector tangente: **τ = θ = θ u ∈ ℝ³** (vector de rotación, eje-ángulo).
Álgebra: 𝔰𝔬(3) = matrices antisimétricas 3x3, θ^ = [θ]ₓ.

Fórmulas (fase1_grupos_de_lie/teoria/05_exp_log.md, 08_jacobianos.md
y ejercicios 4 y 11):

- Rodrigues: Exp(θ) = I + (sin θ/θ) θ^ + ((1 - cos θ)/θ²) (θ^)².
- J_r(θ) = I - ((1 - cos θ)/θ²) θ^ + ((θ - sin θ)/θ³) (θ^)²;  J_l(θ) = J_r(-θ) = J_r(θ)ᵀ.
- Ad_R = R; ad_θ = θ^.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from .utils import Array, jr_inv_coeff, one_minus_cos_over_sq, sinc, theta_minus_sin_over_cube

DOF = 3
DIM = 3


def _tau(tau: ArrayLike) -> Array:
    return np.asarray(tau, dtype=float).reshape(DOF)


# --- álgebra -----------------------------------------------------------------------------------


def hat(tau: ArrayLike) -> Array:
    """θ ↦ [θ]ₓ, la matriz antisimétrica tal que [θ]ₓ v = θ × v."""
    x, y, z = _tau(tau)
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def vee(tau_hat: ArrayLike) -> Array:
    M = np.asarray(tau_hat, dtype=float)
    return np.array([M[2, 1], M[0, 2], M[1, 0]])


def ad(tau: ArrayLike) -> Array:
    """ad_θ = θ^, porque [θ₁^, θ₂^] = (θ₁ × θ₂)^ (ejercicio 2)."""
    return hat(tau)


# --- exponencial y logaritmo ---------------------------------------------------------------------


def Exp(tau: ArrayLike) -> Array:
    """Fórmula de Rodrigues."""
    w = _tau(tau)
    th = np.linalg.norm(w)
    W = hat(w)
    return np.eye(3) + sinc(th) * W + one_minus_cos_over_sq(th) * (W @ W)


def Log(R: ArrayLike) -> Array:
    """SO(3) → ℝ³, con ‖θ‖ ∈ [0, π].

    θ = atan2(sin θ, cos θ), con cos θ = (tr R - 1)/2 y sin θ · u = (R - Rᵀ)^∨ / 2.
    Cerca de θ = π la parte antisimétrica se anula y el eje se obtiene de la parte simétrica,
    R + Rᵀ = 2 cos θ I + 2(1 - cos θ) u uᵀ.
    """
    R = np.asarray(R, dtype=float)
    c = np.clip(0.5 * (np.trace(R) - 1.0), -1.0, 1.0)
    w = 0.5 * vee(R - R.T)  # = sin θ · u
    s = np.linalg.norm(w)
    th = np.arctan2(s, c)
    if th < np.pi - 1e-2:
        return w / sinc(th)  # θ u = (θ / sin θ) · (sin θ u)
    # Rama cercana a π.
    B = 0.5 * (R + R.T) - c * np.eye(3)  # = (1 - cos θ) u uᵀ
    k = int(np.argmax(np.diag(B)))
    u = B[:, k] / np.linalg.norm(B[:, k])
    if u @ w < 0.0:
        u = -u
    return th * u


def exp(tau_hat: ArrayLike) -> Array:
    return Exp(vee(tau_hat))


def log(R: ArrayLike) -> Array:
    return hat(Log(R))


# --- operaciones de grupo ------------------------------------------------------------------------


def identity() -> Array:
    return np.eye(3)


def inverse(R: ArrayLike) -> Array:
    return np.asarray(R, dtype=float).T


def compose(R1: ArrayLike, R2: ArrayLike) -> Array:
    return np.asarray(R1, dtype=float) @ np.asarray(R2, dtype=float)


def act(R: ArrayLike, p: ArrayLike) -> Array:
    return np.asarray(R, dtype=float) @ np.asarray(p, dtype=float)


def plus(R: ArrayLike, tau: ArrayLike) -> Array:
    """R ⊕ θ = R·Exp(θ)."""
    return compose(R, Exp(tau))


def minus(R2: ArrayLike, R1: ArrayLike) -> Array:
    """R₂ ⊖ R₁ = Log(R₁ᵀ R₂)."""
    return Log(compose(inverse(R1), R2))


def lplus(R: ArrayLike, tau: ArrayLike) -> Array:
    """θ ⊕ R = Exp(θ)·R."""
    return compose(Exp(tau), R)


def lminus(R2: ArrayLike, R1: ArrayLike) -> Array:
    return Log(compose(R2, inverse(R1)))


def between(R1: ArrayLike, R2: ArrayLike) -> Array:
    return compose(inverse(R1), R2)


def is_valid(R: ArrayLike, tol: float = 1e-9) -> bool:
    R = np.asarray(R, dtype=float)
    return R.shape == (3, 3) and np.allclose(R.T @ R, np.eye(3), atol=tol) and abs(np.linalg.det(R) - 1) < tol


def random(rng: np.random.Generator) -> Array:
    """Rotación aleatoria uniforme (cuaternión unitario gaussiano normalizado)."""
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
            [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
            [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
        ]
    )


# --- adjunta y jacobianos ------------------------------------------------------------------------


def Ad(R: ArrayLike) -> Array:
    """Ad_R = R."""
    return np.asarray(R, dtype=float).copy()


def Jr(tau: ArrayLike) -> Array:
    w = _tau(tau)
    th = np.linalg.norm(w)
    W = hat(w)
    return np.eye(3) - one_minus_cos_over_sq(th) * W + theta_minus_sin_over_cube(th) * (W @ W)


def Jl(tau: ArrayLike) -> Array:
    """J_l(θ) = J_r(-θ)."""
    return Jr(-_tau(tau))


def Jr_inv(tau: ArrayLike) -> Array:
    """J_r⁻¹(θ) = I + ½ θ^ + (1/θ² - (1 + cos θ)/(2θ sin θ)) (θ^)²."""
    w = _tau(tau)
    th = np.linalg.norm(w)
    W = hat(w)
    return np.eye(3) + 0.5 * W + jr_inv_coeff(th) * (W @ W)


def Jl_inv(tau: ArrayLike) -> Array:
    return Jr_inv(-_tau(tau))


def jac_inverse(R: ArrayLike) -> Array:
    """J^{R⁻¹}_R = -Ad_R = -R."""
    return -Ad(R)


def jac_compose(R1: ArrayLike, R2: ArrayLike) -> tuple[Array, Array]:
    """(J^{R₁R₂}_{R₁}, J^{R₁R₂}_{R₂}) = (R₂ᵀ, I)."""
    return inverse(R2), np.eye(3)


def jac_act(R: ArrayLike, p: ArrayLike) -> tuple[Array, Array]:
    """(J^{R·p}_R, J^{R·p}_p) = (-R [p]ₓ, R)."""
    R = np.asarray(R, dtype=float)
    return -R @ hat(p), R


def jac_plus(R: ArrayLike, tau: ArrayLike) -> tuple[Array, Array]:
    """(J^{R⊕θ}_R, J^{R⊕θ}_θ) = (Exp(θ)ᵀ, J_r(θ))."""
    return inverse(Exp(tau)), Jr(tau)


def jac_minus(R2: ArrayLike, R1: ArrayLike) -> tuple[Array, Array]:
    """(J^{R₂⊖R₁}_{R₂}, J^{R₂⊖R₁}_{R₁}) = (J_r⁻¹(τ), -J_l⁻¹(τ)), con τ = R₂ ⊖ R₁."""
    tau = minus(R2, R1)
    return Jr_inv(tau), -Jl_inv(tau)
