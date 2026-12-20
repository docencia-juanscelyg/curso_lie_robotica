"""EKF-SLAM en el plano: EKF clásico, ESKF y Invariant EKF en el grupo SE_{1+K}(2).

Estado: pose del robot (R, t) y K landmarks ℓ₁…ℓ_K del mapa.

- **EKF clásico:** vector (x, y, θ, ℓ₁, …, ℓ_K) con errores aditivos.
- **ESKF:** pose con error a la derecha, X = X̂·Exp(δ), y landmarks aditivos, ℓ = ℓ̂ + δℓ.
- **RIEKF:** el estado completo es un elemento del grupo SE_{1+K}(2) (Barrau y Bonnabel, 2015),

      X = [[R, t, ℓ₁, …, ℓ_K],
           [0, 1, 0, …, 0  ],
           …
           [0, 0, 0, …, 1  ]] ∈ ℝ^{(3+K)×(3+K)},

  con error invariante por la derecha η = X X̂⁻¹ = Exp(ξ) y tangente
  ξ = (ρ, ρ₁, …, ρ_K, θ) (traslaciones primero, rotación al final, como en SE(2)).

Fórmulas de SE_{1+K}(2) (fase3_localizacion/teoria/04_iekf.md):

- Exp(ξ) = (Exp(θ), V(θ)ρ, V(θ)ρ₁, …, V(θ)ρ_K), con la V(θ) de SE(2).
- Ad_X ξ = (Rρ − θ[1]ₓt, Rρ₁ − θ[1]ₓℓ₁, …, θ).

El orden de los landmarks en el estado es el de su primera observación.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from . import se2, so2
from .ekf_se2 import E, clasico_F, clasico_f, mover, wrap
from .utils import Array, jacobian_series

# --- el grupo SE_{1+K}(2) -------------------------------------------------------------------------------
# Representamos un elemento por (R, t, L), con L de tamaño K×2, en lugar de la matriz completa.


def g_Exp(xi: ArrayLike) -> tuple[Array, Array, Array]:
    xi = np.asarray(xi, dtype=float)
    th = xi[-1]
    V = se2.V(th)
    rhos = xi[:-1].reshape(-1, 2)
    return so2.Exp(th), V @ rhos[0], rhos[1:] @ V.T


def g_compose(A, B):
    """(R_A, t_A, L_A)·(R_B, t_B, L_B) = (R_A R_B, t_A + R_A t_B, L_A + L_B R_Aᵀ)."""
    Ra, ta, La = A
    Rb, tb, Lb = B
    return Ra @ Rb, ta + Ra @ tb, La + Lb @ Ra.T


def g_Ad(X) -> Array:
    R, t, L = X
    K = L.shape[0]
    n = 3 + 2 * K
    A = np.zeros((n, n))
    for c, col in enumerate([t, *L]):
        A[2 * c : 2 * c + 2, 2 * c : 2 * c + 2] = R
        A[2 * c : 2 * c + 2, -1] = -E @ col
    A[-1, -1] = 1.0
    return A


def g_ad(xi: ArrayLike) -> Array:
    xi = np.asarray(xi, dtype=float)
    n = xi.size
    th = xi[-1]
    A = np.zeros((n, n))
    for c in range((n - 1) // 2):
        A[2 * c : 2 * c + 2, 2 * c : 2 * c + 2] = th * E
        A[2 * c : 2 * c + 2, -1] = -E @ xi[2 * c : 2 * c + 2]
    return A


def g_Jl(xi: ArrayLike) -> Array:
    return jacobian_series(g_ad(xi), side="left")


# --- estado de los filtros ---------------------------------------------------------------------------


class Estado:
    """Estimación de un filtro de SLAM.

    ``pose`` es una matriz SE(2) (en el clásico se guarda además el ángulo sin envolver),
    ``L`` la lista de landmarks estimados (K×2), ``ids`` sus identificadores y ``P`` la covarianza
    en el error propio de cada filtro, con el orden de ``orden_error``.
    """

    def __init__(self, filtro: str, pose: ArrayLike, P0_pose: ArrayLike):
        self.filtro = filtro
        self.pose = np.asarray(pose, dtype=float)
        self.theta = float(se2.to_xytheta(self.pose)[2])
        self.L = np.zeros((0, 2))
        self.ids: list[int] = []
        P0 = np.asarray(P0_pose, dtype=float)  # en el error δ del ESKF
        if filtro == "clasico":
            M = np.eye(3)
            M[:2, :2] = se2.rotation(self.pose)
            self.P = M @ P0 @ M.T
        elif filtro == "eskf":
            self.P = P0.copy()
        elif filtro == "riekf":
            A = se2.Ad(self.pose)
            self.P = A @ P0 @ A.T
        else:
            raise ValueError(filtro)

    # Índices: clásico y ESKF usan (x, y, θ, ℓ₁, …); el RIEKF, (ρ, ρ₁, …, θ).
    def idx_pose(self) -> Array:
        n = self.P.shape[0]
        return np.r_[0:3] if self.filtro != "riekf" else np.r_[0, 1, n - 1]

    def idx_landmark(self, i: int) -> Array:
        return np.r_[3 + 2 * i, 4 + 2 * i] if self.filtro != "riekf" else np.r_[2 + 2 * i, 3 + 2 * i]

    def grupo(self):
        return se2.rotation(self.pose), se2.translation(self.pose), self.L


# --- predicción ---------------------------------------------------------------------------------------


def predecir(s: Estado, u: ArrayLike, Q: ArrayLike) -> None:
    u = np.asarray(u, dtype=float)
    n = s.P.shape[0]
    if s.filtro == "clasico":
        x = np.r_[se2.translation(s.pose), s.theta]
        F3, G3 = clasico_F(x, u)
        xn = clasico_f(x, u)
        s.pose, s.theta = se2.from_xytheta(*xn), xn[2]
        F, G = np.eye(n), np.zeros((n, 3))
        F[:3, :3], G[:3] = F3, G3
        s.P = F @ s.P @ F.T + G @ Q @ G.T
    elif s.filtro == "eskf":
        F3, G3 = se2.jac_plus(s.pose, u)
        s.pose = mover(s.pose, u)
        F, G = np.eye(n), np.zeros((n, 3))
        F[:3, :3], G[:3] = F3, G3
        s.P = F @ s.P @ F.T + G @ Q @ G.T
    else:
        s.pose = mover(s.pose, u)
        Emb = np.zeros((n, 3))  # ruido de la pose en las ranuras (ρ, θ) del tangente de SE_{1+K}(2)
        Emb[[0, 1, n - 1], [0, 1, 2]] = 1.0
        G = g_Ad(s.grupo()) @ Emb @ se2.Jr(u)
        s.P = s.P + G @ Q @ G.T  # F = I: la dinámica del error invariante es autónoma


# --- observación y actualización ---------------------------------------------------------------------


def _jac_obs(s: Estado, i: int) -> tuple[Array, Array]:
    """(predicción, jacobiano) de la observación del landmark i, en las coordenadas de cada filtro."""
    n = s.P.shape[0]
    H = np.zeros((2, n))
    R, t = se2.rotation(s.pose), se2.translation(s.pose)
    l = s.L[i]
    yb = R.T @ (l - t)
    if s.filtro == "clasico":
        H[:, :2] = -R.T
        H[:, 2] = -E @ yb
        H[:, s.idx_landmark(i)] = R.T
        return yb, H
    if s.filtro == "eskf":
        H[:, :2] = -np.eye(2)
        H[:, 2] = -E @ yb
        H[:, s.idx_landmark(i)] = R.T
        return yb, H
    # RIEKF: innovación z = X̂·y − ℓ̂ en el marco del mundo; H constante: [−I, …, +I(i), …, 0]
    H[:, 0:2] = -np.eye(2)
    H[:, s.idx_landmark(i)] = np.eye(2)
    return yb, H


def actualizar(s: Estado, j: int, y: ArrayLike, R_med: ArrayLike, reset: bool | None = None) -> None:
    """Corrige con la observación y del landmark j (lo inicializa si es nuevo).

    ``reset`` (por defecto: sí en el ESKF, no en el RIEKF) aplica la corrección de primer orden de la
    covarianza tras reinyectar el error. En el RIEKF esa corrección, J_l(ξ̂), mezcla el subespacio
    no observable (giro y traslación globales) con direcciones observables y vuelve el filtro
    inconsistente: Barrau y Bonnabel (2015) no la usan (teoría §4, ejercicio 10).
    """
    if reset is None:
        reset = s.filtro != "riekf"
    y = np.asarray(y, dtype=float)
    if j not in s.ids:
        _inicializar_landmark(s, j, y, R_med)
        return
    i = s.ids.index(j)
    yb, H = _jac_obs(s, i)
    Rh = se2.rotation(s.pose)
    if s.filtro == "riekf":
        z = Rh @ (y - yb)  # = X̂·y − ℓ̂
        N = Rh @ R_med @ Rh.T
    else:
        z = y - yb
        N = R_med
    S = H @ s.P @ H.T + N
    K = s.P @ H.T @ np.linalg.inv(S)
    d = K @ z
    IKH = np.eye(s.P.shape[0]) - K @ H
    s.P = IKH @ s.P @ IKH.T + K @ N @ K.T
    _inyectar(s, d, reset)


def _inyectar(s: Estado, d: Array, reset: bool) -> None:
    if s.filtro == "clasico":
        x = np.r_[se2.translation(s.pose), s.theta] + d[:3]
        s.pose, s.theta = se2.from_xytheta(*x), x[2]
        s.L = s.L + d[3:].reshape(-1, 2)
    elif s.filtro == "eskf":
        s.pose = se2.plus(s.pose, d[:3])
        s.theta = float(se2.to_xytheta(s.pose)[2])
        s.L = s.L + d[3:].reshape(-1, 2)
        if reset:
            J = np.eye(d.size)
            J[:3, :3] = se2.Jr(d[:3])
            s.P = J @ s.P @ J.T
    else:
        R, t, L = g_compose(g_Exp(d), s.grupo())
        s.pose, s.L = se2.from_rt(R, t), L
        s.theta = float(se2.to_xytheta(s.pose)[2])
        if reset:
            J = g_Jl(d)
            s.P = J @ s.P @ J.T


def _inicializar_landmark(s: Estado, j: int, y: Array, R_med: Array) -> None:
    """ℓ̂ = X̂·y y aumento de la covarianza con los jacobianos de esa inicialización."""
    R, t = se2.rotation(s.pose), se2.translation(s.pose)
    l = R @ y + t
    n = s.P.shape[0]
    if s.filtro == "clasico":
        Gx = np.zeros((2, n))
        Gx[:, :2] = np.eye(2)
        Gx[:, 2] = E @ R @ y
        Gv = R
    elif s.filtro == "eskf":
        Gx = np.zeros((2, n))
        Gx[:, :2] = R
        Gx[:, 2] = R @ E @ y
        Gv = R
    else:
        # ρ_ℓ ≈ ρ − R̂v: el error del landmark nuevo solo depende del de la posición del robot
        Gx = np.zeros((2, n))
        Gx[:, :2] = np.eye(2)
        Gv = -R
    Pll = Gx @ s.P @ Gx.T + Gv @ R_med @ Gv.T
    Plx = Gx @ s.P
    if s.filtro == "riekf":  # el nuevo bloque va antes de θ, que es la última componente
        k = n - 1
        Pn = np.zeros((n + 2, n + 2))
        keep = np.r_[0:k, k + 2]
        Pn[np.ix_(keep, keep)] = s.P
        Pn[k : k + 2, k : k + 2] = Pll
        Pn[k : k + 2, keep] = Plx
        Pn[keep, k : k + 2] = Plx.T
    else:
        Pn = np.block([[s.P, Plx.T], [Plx, Pll]])
    s.P = Pn
    s.L = np.vstack([s.L, l])
    s.ids.append(j)


# --- errores de la pose -------------------------------------------------------------------------------


def error_pose(s: Estado, X_real: ArrayLike) -> tuple[Array, Array]:
    """Error de la pose en el formato de cada filtro y su bloque de covarianza (para el NEES)."""
    ip = s.idx_pose()
    P = s.P[np.ix_(ip, ip)]
    if s.filtro == "clasico":
        e = se2.to_xytheta(X_real) - np.r_[se2.translation(s.pose), s.theta]
        e[2] = wrap(e[2])
    elif s.filtro == "eskf":
        e = se2.minus(X_real, s.pose)
    else:
        e = se2.lminus(X_real, s.pose)
    return e, P


def ejecutar(filtro: str, X0_est, P0_pose, us, medidas, Q, R_med, reset: bool | None = None):
    """Ejecuta un filtro de SLAM. Devuelve la lista de estados (copias ligeras: pose, P de pose, θ)."""
    s = Estado(filtro, X0_est, P0_pose)
    hist = []

    def guardar():
        ip = s.idx_pose()
        hist.append((s.pose.copy(), s.P[np.ix_(ip, ip)].copy(), s.L.copy(), list(s.ids)))

    for j, y in medidas[0]:
        actualizar(s, j, y, R_med, reset)
    guardar()
    for k, u in enumerate(np.asarray(us, dtype=float)):
        predecir(s, u, Q)
        for j, y in medidas[k + 1]:
            actualizar(s, j, y, R_med, reset)
        guardar()
    return s, hist


def nees_pose(filtro: str, X_real, pose_est, P_pose) -> float:
    if filtro == "clasico":
        e = se2.to_xytheta(X_real) - se2.to_xytheta(pose_est)
        e[2] = wrap(e[2])
    elif filtro == "eskf":
        e = se2.minus(X_real, pose_est)
    else:
        e = se2.lminus(X_real, pose_est)
    return float(e @ np.linalg.solve(P_pose, e))
