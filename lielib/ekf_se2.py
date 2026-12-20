"""Localización en SE(2) con landmarks conocidos: EKF clásico, ESKF e Invariant EKF.

Escenario común (fase3_localizacion/teoria/02_ekf_se2.md):

- Movimiento (odometría en el marco del robot): X_{k+1} = X_k · Exp(u_k + w_k), w_k ~ N(0, Q),
  con u = (ρx, ρy, θ) el incremento medido.
- Observación de un landmark ℓ ∈ ℝ² en el marco del robot: y = X⁻¹·ℓ + v, v ~ N(0, R).

Los tres filtros comparten modelos y solo difieren en **dónde vive el error**:

=================  ==============================  ================================================
filtro             error                           estado medio
=================  ==============================  ================================================
EKF clásico        e = x − x̂ en (x, y, θ)           vector x̂ = (x, y, θ)
ESKF (derecha)     δ = X̂⁻¹X = Exp(δ)  (X̂ ⊕ δ)       matriz X̂ ∈ SE(2)
RIEKF              η = X X̂⁻¹ = Exp(ξ) (ξ ⊕ X̂)       matriz X̂ ∈ SE(2)
=================  ==============================  ================================================

El RIEKF usa el error invariante por la derecha porque la observación y = X⁻¹ℓ es
«invariante por la izquierda» en la nomenclatura de Barrau y Bonnabel (2017): su jacobiano
H = [I, [1]ₓℓ] no depende del estado estimado.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from . import se2, so2
from .utils import Array

E = np.array([[0.0, -1.0], [1.0, 0.0]])  # [1]ₓ


def wrap(a: float | Array) -> float | Array:
    """Ángulo en (−π, π]."""
    return np.arctan2(np.sin(a), np.cos(a))


# --- modelos ------------------------------------------------------------------------------------


def mover(X: ArrayLike, u: ArrayLike) -> Array:
    """X ⊕ u = X · Exp(u)."""
    return se2.plus(X, u)


def observar(X: ArrayLike, l: ArrayLike) -> Array:
    """Posición del landmark ℓ en el marco del robot: X⁻¹·ℓ = Rᵀ(ℓ − t)."""
    return se2.act(se2.inverse(X), l)


def simular(
    rng: np.random.Generator,
    X0: ArrayLike,
    us: ArrayLike,
    Q: ArrayLike,
    landmarks: ArrayLike,
    R: ArrayLike,
    alcance: float = np.inf,
) -> tuple[list[Array], list[list[tuple[int, Array]]]]:
    """Trayectoria real y medidas. Devuelve (poses X_0..X_N, medidas[k] = [(j, y_j), ...] en X_k)."""
    Xs = [np.asarray(X0, dtype=float)]
    medidas: list[list[tuple[int, Array]]] = [[]]
    Lq, Lr = np.linalg.cholesky(Q), np.linalg.cholesky(R)
    for u in np.asarray(us, dtype=float):
        X = mover(Xs[-1], u + Lq @ rng.normal(size=3))
        Xs.append(X)
        obs = []
        for j, l in enumerate(np.asarray(landmarks, dtype=float)):
            yb = observar(X, l)
            if np.linalg.norm(yb) <= alcance:
                obs.append((j, yb + Lr @ rng.normal(size=2)))
        medidas.append(obs)
    return Xs, medidas


# --- EKF clásico en (x, y, θ) -----------------------------------------------------------------------


def clasico_f(x: ArrayLike, u: ArrayLike) -> Array:
    """f(x, u): la misma composición X·Exp(u) escrita en coordenadas (x, y, θ)."""
    x = np.asarray(x, dtype=float)
    Xn = mover(se2.from_xytheta(*x), u)
    xn = se2.to_xytheta(Xn)
    xn[2] = x[2] + u[2]  # sin envolver: el ángulo se trata como un número real más
    return xn


def clasico_F(x: ArrayLike, u: ArrayLike) -> tuple[Array, Array]:
    """(∂f/∂x, ∂f/∂u) en coordenadas.

    f = (t + R(θ) t_u, θ + θ_u), con Exp(u) = (R_u, t_u):
    ∂f/∂x = [[I, [1]ₓ R(θ) t_u], [0, 1]];  ∂f/∂u = diag(R(θ'), 1) · J_r(u)  (θ' = θ + θ_u).
    """
    x = np.asarray(x, dtype=float)
    Ru = so2.Exp(x[2])
    tu = se2.translation(se2.Exp(u))
    F = np.eye(3)
    F[:2, 2] = E @ Ru @ tu
    M = np.eye(3)
    M[:2, :2] = so2.Exp(x[2] + u[2])
    return F, M @ se2.Jr(u)


def clasico_h(x: ArrayLike, l: ArrayLike) -> Array:
    return observar(se2.from_xytheta(*x), l)


def clasico_H(x: ArrayLike, l: ArrayLike) -> Array:
    """∂h/∂x con h = R(θ)ᵀ(ℓ − t): [−Rᵀ, −[1]ₓ Rᵀ(ℓ − t)]."""
    x = np.asarray(x, dtype=float)
    Rt = so2.Exp(x[2]).T
    yb = Rt @ (np.asarray(l, dtype=float) - x[:2])
    H = np.zeros((2, 3))
    H[:, :2] = -Rt
    H[:, 2] = -E @ yb
    return H


def clasico_predecir(x, P, u, Q):
    F, G = clasico_F(x, u)
    return clasico_f(x, u), F @ P @ F.T + G @ Q @ G.T


def clasico_actualizar(x, P, y, l, R):
    H = clasico_H(x, l)
    z = np.asarray(y, dtype=float) - clasico_h(x, l)
    S = H @ P @ H.T + R
    K = P @ H.T @ np.linalg.inv(S)
    x = np.asarray(x, dtype=float) + K @ z
    IKH = np.eye(3) - K @ H
    return x, IKH @ P @ IKH.T + K @ R @ K.T  # forma de Joseph


# --- ESKF: error a la derecha, X = X̂ · Exp(δ) ----------------------------------------------------------


def eskf_predecir(X, P, u, Q):
    """X̂ ← X̂·Exp(u); P ← F P Fᵀ + G Q Gᵀ con F = Ad_{Exp(u)}⁻¹, G = J_r(u)."""
    F, G = se2.jac_plus(X, u)
    return mover(X, u), F @ P @ F.T + G @ Q @ G.T


def eskf_H(X, l) -> Array:
    """∂(X⁻¹·ℓ)/∂δ = [−I, −[1]ₓ ŷ], con ŷ = X̂⁻¹·ℓ (depende de la estimación)."""
    yb = observar(X, l)
    H = np.zeros((2, 3))
    H[:, :2] = -np.eye(2)
    H[:, 2] = -E @ yb
    return H


def eskf_actualizar(X, P, y, l, R, reset: bool = True):
    """Corrección y reinyección X̂ ← X̂ ⊕ δ̂. Con ``reset`` se aplica P ← J_r(δ̂) P J_r(δ̂)ᵀ."""
    H = eskf_H(X, l)
    z = np.asarray(y, dtype=float) - observar(X, l)
    S = H @ P @ H.T + R
    K = P @ H.T @ np.linalg.inv(S)
    d = K @ z
    IKH = np.eye(3) - K @ H
    P = IKH @ P @ IKH.T + K @ R @ K.T
    if reset:
        J = se2.Jr(d)
        P = J @ P @ J.T
    return se2.plus(X, d), P


# --- RIEKF: error invariante por la derecha, X = Exp(ξ) · X̂ --------------------------------------------


def riekf_predecir(X, P, u, Q):
    """X̂ ← X̂·Exp(u); ξ' = ξ + Ad_{X̂'} J_r(u) w: F = I (dinámica del error autónoma)."""
    Xn = mover(X, u)
    G = se2.Ad(Xn) @ se2.Jr(u)
    return Xn, P + G @ Q @ G.T


def riekf_H(l) -> Array:
    """Jacobiano de la innovación z = ℓ − X̂·y respecto a ξ: [I, [1]ₓℓ]. No depende de X̂."""
    H = np.zeros((2, 3))
    H[:, :2] = np.eye(2)
    H[:, 2] = E @ np.asarray(l, dtype=float)
    return H


def riekf_actualizar(X, P, y, l, R, reset: bool = True):
    """z = ℓ − X̂·y ≈ Hξ − R̂v; X̂ ← Exp(Kz)·X̂. Con ``reset``, P ← J_l(ξ̂) P J_l(ξ̂)ᵀ."""
    l = np.asarray(l, dtype=float)
    H = riekf_H(l)
    Rh = se2.rotation(X)
    N = Rh @ R @ Rh.T
    z = l - se2.act(X, y)
    S = H @ P @ H.T + N
    K = P @ H.T @ np.linalg.inv(S)
    xi = K @ z
    IKH = np.eye(3) - K @ H
    P = IKH @ P @ IKH.T + K @ N @ K.T
    if reset:
        J = se2.Jl(xi)
        P = J @ P @ J.T
    return se2.lplus(X, xi), P


# --- errores y consistencia ---------------------------------------------------------------------------


def error_clasico(X_real, x_est) -> Array:
    e = se2.to_xytheta(X_real) - np.asarray(x_est, dtype=float)
    e[2] = wrap(e[2])
    return e


def error_derecha(X_real, X_est) -> Array:
    """δ = X_real ⊖ X̂ = Log(X̂⁻¹ X_real) (error del ESKF)."""
    return se2.minus(X_real, X_est)


def error_invariante_derecha(X_real, X_est) -> Array:
    """ξ = Log(X_real X̂⁻¹) (error del RIEKF)."""
    return se2.lminus(X_real, X_est)


def nees(e: ArrayLike, P: ArrayLike) -> float:
    """Normalized estimation error squared: eᵀ P⁻¹ e (∼ χ²₃ si el filtro es consistente)."""
    e = np.asarray(e, dtype=float)
    return float(e @ np.linalg.solve(P, e))


def ejecutar(filtro: str, X0_est, P0, us, medidas, landmarks, Q, R, reset: bool = True):
    """Ejecuta un filtro sobre una secuencia. ``filtro`` ∈ {'clasico', 'eskf', 'riekf'}.

    P0 se da en el error del ESKF (δ, a la derecha de X̂₀); se transforma al de cada filtro:
    ξ = Ad_{X̂₀} δ (exacto) y, para el clásico, e ≈ diag(R̂₀, 1) δ (primer orden).
    Devuelve listas de estimaciones (matrices SE(2)) y covarianzas.
    """
    X0_est = np.asarray(X0_est, dtype=float)
    landmarks = np.asarray(landmarks, dtype=float)
    if filtro == "clasico":
        M = np.eye(3)
        M[:2, :2] = se2.rotation(X0_est)
        x, P = se2.to_xytheta(X0_est), M @ P0 @ M.T
    elif filtro == "eskf":
        x, P = X0_est, np.array(P0, dtype=float)
    elif filtro == "riekf":
        A = se2.Ad(X0_est)
        x, P = X0_est, A @ P0 @ A.T
    else:
        raise ValueError(filtro)
    est, covs = [], []

    def guardar():
        est.append(se2.from_xytheta(*x) if filtro == "clasico" else x)
        covs.append(P)

    for j, y in medidas[0]:
        x, P = _actualizar(filtro, x, P, y, landmarks[j], R, reset)
    guardar()
    for k, u in enumerate(np.asarray(us, dtype=float)):
        x, P = _predecir(filtro, x, P, u, Q)
        for j, y in medidas[k + 1]:
            x, P = _actualizar(filtro, x, P, y, landmarks[j], R, reset)
        guardar()
    return est, covs


def _predecir(filtro, x, P, u, Q):
    return {"clasico": clasico_predecir, "eskf": eskf_predecir, "riekf": riekf_predecir}[filtro](x, P, u, Q)


def _actualizar(filtro, x, P, y, l, R, reset):
    if filtro == "clasico":
        return clasico_actualizar(x, P, y, l, R)
    if filtro == "eskf":
        return eskf_actualizar(x, P, y, l, R, reset)
    return riekf_actualizar(x, P, y, l, R, reset)


def errores_y_nees(filtro: str, Xs_real, est, covs) -> tuple[Array, Array]:
    """Errores en la representación de cada filtro y su NEES en cada instante."""
    f_err = {
        "clasico": lambda Xr, Xe: error_clasico(Xr, se2.to_xytheta(Xe)),
        "eskf": error_derecha,
        "riekf": error_invariante_derecha,
    }[filtro]
    errs = np.array([f_err(Xr, Xe) for Xr, Xe in zip(Xs_real, est)])
    ns = np.array([nees(e, P) for e, P in zip(errs, covs)])
    return errs, ns
