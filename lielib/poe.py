"""Cinemática de cadenas serie con el producto de exponenciales (PoE).

Convenciones (fase2_cinematica_screw/teoria.md):

- Twists y ejes de tornillo en el orden del curso, **traslación primero**:
  𝒱 = (v, ω) ∈ ℝ⁶ y 𝒮 = (v, ω). Lynch & Park usan (ω, v): ver ``to_lp`` / ``from_lp``.
- Wrenches en el orden dual, **fuerza primero**: ℱ = (f, m), de modo que la potencia es
  𝒱ᵀℱ = v·f + ω·m.
- PoE espacial: T(θ) = Exp(𝒮₁θ₁)···Exp(𝒮ₙθₙ) M.
  PoE del cuerpo: T(θ) = M Exp(ℬ₁θ₁)···Exp(ℬₙθₙ), con ℬᵢ = Ad_{M⁻¹} 𝒮ᵢ.
- Jacobiano espacial J_s y del cuerpo J_b: 𝒱_s = J_s θ̇, 𝒱_b = J_b θ̇, J_s = Ad_T J_b.
  En el lenguaje de la Fase 1, J_b es el jacobiano **derecho** de θ ↦ T(θ) y J_s el **izquierdo**.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from numpy.typing import ArrayLike

from . import se3
from .utils import Array

# --- Ejes de tornillo --------------------------------------------------------------------------


def screw_revolute(omega: ArrayLike, q: ArrayLike, h: float = 0.0) -> Array:
    """Eje de tornillo de una articulación de rotación (o de paso h).

    Args:
        omega: dirección del eje (se normaliza).
        q: un punto cualquiera del eje.
        h: paso (pitch); 0 para una articulación de rotación pura.

    Returns:
        𝒮 = (−ω×q + hω, ω).
    """
    w = np.asarray(omega, dtype=float)
    w = w / np.linalg.norm(w)
    q = np.asarray(q, dtype=float)
    return np.concatenate([-np.cross(w, q) + h * w, w])


def screw_prismatic(v: ArrayLike) -> Array:
    """Eje de tornillo de una articulación prismática: 𝒮 = (v, 0), con ‖v‖ = 1."""
    v = np.asarray(v, dtype=float)
    return np.concatenate([v / np.linalg.norm(v), np.zeros(3)])


def screw_params(xi: ArrayLike, tol: float = 1e-12) -> dict:
    """Descompone un twist en eje de tornillo, paso y magnitud (teorema de Chasles).

    Returns:
        Diccionario con ``omega`` (dirección unitaria del eje), ``q`` (punto del eje más cercano al
        origen), ``h`` (paso; ``inf`` si es traslación pura) y ``magnitud`` (ángulo, o distancia si
        h = ∞). Para el twist nulo devuelve magnitud 0 y el resto a None.
    """
    xi = np.asarray(xi, dtype=float)
    v, w = xi[:3], xi[3:]
    nw = np.linalg.norm(w)
    if nw < tol:
        nv = np.linalg.norm(v)
        if nv < tol:
            return {"omega": None, "q": None, "h": None, "magnitud": 0.0}
        return {"omega": v / nv, "q": np.zeros(3), "h": np.inf, "magnitud": nv}
    w_u, v_u = w / nw, v / nw
    h = float(w_u @ v_u)
    q = np.cross(w_u, v_u)  # punto del eje más cercano al origen
    return {"omega": w_u, "q": q, "h": h, "magnitud": nw}


# --- Conversión al orden de Lynch & Park ----------------------------------------------------------

_P = np.block([[np.zeros((3, 3)), np.eye(3)], [np.eye(3), np.zeros((3, 3))]])


def to_lp(x: ArrayLike) -> Array:
    """(v, ω) → (ω, v). Vale también para wrenches: (f, m) → (m, f), y para las filas de un jacobiano."""
    return _P @ np.asarray(x, dtype=float)


def from_lp(x: ArrayLike) -> Array:
    """(ω, v) → (v, ω). La permutación es su propia inversa."""
    return _P @ np.asarray(x, dtype=float)


def ad_matrix_to_lp(A: ArrayLike) -> Array:
    """Expresa una matriz 6×6 que actúa sobre twists (Ad, ad, …) en el orden de Lynch & Park."""
    return _P @ np.asarray(A, dtype=float) @ _P


# --- Cinemática directa --------------------------------------------------------------------------


def _as_screws(S: ArrayLike | Sequence) -> Array:
    S = np.asarray(S, dtype=float)
    if S.ndim != 2 or S.shape[1] != 6:
        raise ValueError("los ejes se pasan como matriz n×6 (un eje por fila)")
    return S


def body_screws(M: ArrayLike, S: ArrayLike) -> Array:
    """ℬᵢ = Ad_{M⁻¹} 𝒮ᵢ: ejes en el marco de la herramienta en la configuración de referencia."""
    return _as_screws(S) @ se3.Ad(se3.inverse(M)).T


def fk_space(M: ArrayLike, S: ArrayLike, theta: ArrayLike) -> Array:
    """PoE espacial: T(θ) = Exp(𝒮₁θ₁)···Exp(𝒮ₙθₙ) M."""
    S = _as_screws(S)
    T = np.eye(4)
    for Si, ti in zip(S, np.asarray(theta, dtype=float)):
        T = T @ se3.Exp(Si * ti)
    return T @ np.asarray(M, dtype=float)


def fk_body(M: ArrayLike, B: ArrayLike, theta: ArrayLike) -> Array:
    """PoE del cuerpo: T(θ) = M Exp(ℬ₁θ₁)···Exp(ℬₙθₙ)."""
    B = _as_screws(B)
    T = np.asarray(M, dtype=float).copy()
    for Bi, ti in zip(B, np.asarray(theta, dtype=float)):
        T = T @ se3.Exp(Bi * ti)
    return T


# --- Denavit–Hartenberg ---------------------------------------------------------------------------


def dh_transform(a: float, alpha: float, d: float, theta: float) -> Array:
    """Transformación DH estándar: Rot_z(θ)·Trans_z(d)·Trans_x(a)·Rot_x(α)."""
    ct, st, ca, sa = np.cos(theta), np.sin(theta), np.cos(alpha), np.sin(alpha)
    return np.array(
        [
            [ct, -st * ca, st * sa, a * ct],
            [st, ct * ca, -ct * sa, a * st],
            [0.0, sa, ca, d],
            [0.0, 0.0, 0.0, 1.0],
        ]
    )


def fk_dh(dh: ArrayLike, theta: ArrayLike) -> Array:
    """Cinemática directa encadenando matrices DH. ``dh`` es n×4 con columnas (a, α, d, θ_offset)."""
    T = np.eye(4)
    for (a, alpha, d, off), ti in zip(np.asarray(dh, dtype=float), np.asarray(theta, dtype=float)):
        T = T @ dh_transform(a, alpha, d, ti + off)
    return T


def dh_frames(dh: ArrayLike, theta: ArrayLike) -> list[Array]:
    """Marcos {0}, {1}, …, {n} de la convención DH en la configuración θ."""
    frames = [np.eye(4)]
    for (a, alpha, d, off), ti in zip(np.asarray(dh, dtype=float), np.asarray(theta, dtype=float)):
        frames.append(frames[-1] @ dh_transform(a, alpha, d, ti + off))
    return frames


def screws_from_dh(dh: ArrayLike) -> tuple[Array, Array]:
    """Pasa de una tabla DH (solo articulaciones de rotación) a la descripción PoE (M, 𝒮).

    En la configuración de referencia θ = 0, la articulación i gira alrededor del eje z del marco
    {i−1}, que pasa por el origen de ese marco.
    """
    frames = dh_frames(dh, np.zeros(len(dh)))
    S = np.array([screw_revolute(F[:3, 2], F[:3, 3]) for F in frames[:-1]])
    return frames[-1], S


# --- Jacobianos --------------------------------------------------------------------------------


def jacobian_space(S: ArrayLike, theta: ArrayLike) -> Array:
    """J_s: columna i = Ad_{Exp(𝒮₁θ₁)···Exp(𝒮_{i−1}θ_{i−1})} 𝒮ᵢ."""
    S = _as_screws(S)
    theta = np.asarray(theta, dtype=float)
    J = np.zeros((6, len(theta)))
    P = np.eye(4)
    for i, (Si, ti) in enumerate(zip(S, theta)):
        J[:, i] = se3.Ad(P) @ Si
        P = P @ se3.Exp(Si * ti)
    return J


def jacobian_body(B: ArrayLike, theta: ArrayLike) -> Array:
    """J_b: columna i = Ad_{(Exp(ℬ_{i+1}θ_{i+1})···Exp(ℬₙθₙ))⁻¹} ℬᵢ."""
    B = _as_screws(B)
    theta = np.asarray(theta, dtype=float)
    n = len(theta)
    J = np.zeros((6, n))
    P = np.eye(4)
    for i in range(n - 1, -1, -1):
        J[:, i] = se3.Ad(P) @ B[i]
        P = P @ se3.Exp(-B[i] * theta[i])
    return J


def jacobian_space_derivative(S: ArrayLike, theta: ArrayLike) -> Array:
    """Derivadas del jacobiano espacial: H[:, j, i] = ∂J_{s,j}/∂θᵢ.

    Vale ad_{J_{s,i}} J_{s,j} si i < j y 0 si i ≥ j: la segunda derivada de la cinemática es un
    corchete de Lie entre las columnas del jacobiano.
    """
    J = jacobian_space(S, theta)
    n = J.shape[1]
    H = np.zeros((6, n, n))
    for j in range(n):
        for i in range(j):
            H[:, j, i] = se3.ad(J[:, i]) @ J[:, j]
    return H


def tool_point_velocity_jacobian(J_b: ArrayLike, T: ArrayLike) -> Array:
    """Jacobiano de la velocidad del origen de la herramienta en ejes del mundo: ṗ = R J_b[v] θ̇."""
    return se3.rotation(T) @ np.asarray(J_b, dtype=float)[:3]


# --- Wrenches y estática ----------------------------------------------------------------------------


def wrench_transform(T_ab: ArrayLike, F_a: ArrayLike) -> Array:
    """Expresa en el marco {b} un wrench dado en {a}: ℱ_b = Ad_{T_ab}ᵀ ℱ_a.

    Con ℱ = (f, m): f_b = R_abᵀ f_a y m_b = R_abᵀ (m_a − t_ab × f_a).
    """
    return se3.Ad(T_ab).T @ np.asarray(F_a, dtype=float)


def joint_torques(J: ArrayLike, F: ArrayLike) -> Array:
    """Pares articulares que equilibran un wrench ℱ en la herramienta: τ = Jᵀ ℱ (mismo marco que J)."""
    return np.asarray(J, dtype=float).T @ np.asarray(F, dtype=float)


def manipulability(J: ArrayLike) -> dict:
    """Medidas de manipulabilidad de un jacobiano (o de un bloque de él).

    Returns:
        ``mu`` = √det(J Jᵀ) (volumen del elipsoide), ``semiejes`` (√ de los autovalores de J Jᵀ,
        de mayor a menor), ``direcciones`` (autovectores en columnas) y ``condicion`` (cociente
        entre el semieje mayor y el menor; ``inf`` en una singularidad).
    """
    J = np.asarray(J, dtype=float)
    A = J @ J.T
    lam, V = np.linalg.eigh(A)
    lam = np.clip(lam[::-1], 0.0, None)
    V = V[:, ::-1]
    semi = np.sqrt(lam)
    return {
        "mu": float(np.sqrt(max(np.linalg.det(A), 0.0))),
        "semiejes": semi,
        "direcciones": V,
        "condicion": float(semi[0] / semi[-1]) if semi[-1] > 1e-14 else np.inf,
    }


# --- Cinemática inversa -------------------------------------------------------------------------


def ik_newton(
    M: ArrayLike,
    B: ArrayLike,
    T_d: ArrayLike,
    theta0: ArrayLike,
    exacto: bool = False,
    tol: float = 1e-12,
    max_iter: int = 50,
    amortiguamiento: float = 0.0,
) -> tuple[Array, list[float], bool]:
    """Cinemática inversa por Newton–Raphson en SE(3) con el jacobiano del cuerpo.

    Residuo r(θ) = T_d ⊖ T(θ) = Log(T(θ)⁻¹ T_d). Paso: θ ← θ + A⁺ r, con

    - ``exacto=False``: A = J_b (algoritmo de Lynch & Park, §6.2);
    - ``exacto=True``: A = J_l⁻¹(r) J_b, la derivada exacta de r (Fase 1, jacobiano de ⊖).

    Con ``amortiguamiento`` λ > 0 se usa A⁺ = Aᵀ(AAᵀ + λ²I)⁻¹ (mínimos cuadrados amortiguados).

    Returns:
        (θ, historial de ‖r‖, convergió).
    """
    B = _as_screws(B)
    theta = np.asarray(theta0, dtype=float).copy()
    hist = []
    for _ in range(max_iter + 1):
        r = se3.minus(T_d, fk_body(M, B, theta))
        hist.append(float(np.linalg.norm(r)))
        if hist[-1] < tol:
            return theta, hist, True
        A = jacobian_body(B, theta)
        if exacto:
            A = se3.Jl_inv(r) @ A
        if amortiguamiento > 0:
            paso = A.T @ np.linalg.solve(A @ A.T + amortiguamiento**2 * np.eye(6), r)
        else:
            paso = np.linalg.pinv(A) @ r
        theta = theta + paso
    return theta, hist, False


# --- Utilidades ----------------------------------------------------------------------------------


def joint_origins_from_dh(dh: ArrayLike, theta: ArrayLike) -> Array:
    """Orígenes de los marcos DH (útil para dibujar el robot como una poligonal)."""
    return np.array([F[:3, 3] for F in dh_frames(dh, theta)])


# --- Robots de ejemplo del curso (dimensiones propias, en metros) ------------------------------

#: Brazo antropomórfico 6R con muñeca esférica. Tabla DH estándar, columnas (a, α, d, θ_offset).
DH_6R = np.array(
    [
        [0.00, np.pi / 2, 0.40, 0.0],
        [0.45, 0.0, 0.00, np.pi / 2],
        [0.05, np.pi / 2, 0.00, 0.0],
        [0.00, -np.pi / 2, 0.42, 0.0],
        [0.00, np.pi / 2, 0.00, 0.0],
        [0.00, 0.0, 0.08, 0.0],
    ]
)


def planar_3r(lengths: ArrayLike = (1.0, 0.8, 0.5)) -> tuple[Array, Array]:
    """Brazo plano 3R (ejes paralelos a z). Devuelve (M, 𝒮) con la herramienta al final del eslabón 3."""
    L = np.asarray(lengths, dtype=float)
    x = np.concatenate([[0.0], np.cumsum(L)])
    S = np.array([screw_revolute([0, 0, 1], [x[i], 0, 0]) for i in range(3)])
    M = np.eye(4)
    M[0, 3] = x[-1]
    return M, S


def planar_joint_points(lengths: ArrayLike, theta: ArrayLike) -> Array:
    """Posiciones (x, y) de base, articulaciones y herramienta de un brazo plano (para dibujar)."""
    ang = np.cumsum(np.asarray(theta, dtype=float))
    L = np.asarray(lengths, dtype=float)
    pts = np.zeros((len(L) + 1, 2))
    pts[1:] = np.cumsum(np.column_stack([L * np.cos(ang), L * np.sin(ang)]), axis=0)
    return pts


__all__ = [
    "screw_revolute", "screw_prismatic", "screw_params", "to_lp", "from_lp", "ad_matrix_to_lp",
    "body_screws", "fk_space", "fk_body", "dh_transform", "fk_dh", "dh_frames", "screws_from_dh",
    "jacobian_space", "jacobian_body", "jacobian_space_derivative", "tool_point_velocity_jacobian",
    "wrench_transform", "joint_torques", "manipulability", "ik_newton", "joint_origins_from_dh",
    "DH_6R", "planar_3r", "planar_joint_points",
]
