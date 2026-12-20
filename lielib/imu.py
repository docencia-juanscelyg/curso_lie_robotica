"""IMU en SE₂(3): simulación, integración directa y preintegración en la variedad.

Estado navegacional: X = (R, v, p) ∈ SE₂(3) (``lielib.se23``), tangente τ = (ρ, ν, θ).
Medidas de la IMU en el marco del cuerpo: ω̃ = ω + b_g + η_g, ã = a + b_a + η_a, con a la
**fuerza específica** a = Rᵀ(p̈ − g).

Integración exacta para ω y a constantes en [t, t+Δt] salvo por el giro durante el paso
(el esquema de Forster et al., 2017), escrita en el grupo
(fase3_localizacion/teoria/10_preintegracion.md):

    X_{k+1} = Γ_{Δt} · Φ_{Δt}(X_k) · Υ_k,

- Υ_k = (Exp(ω̃Δt), ãΔt, ½ãΔt²): incremento medido, en el marco del cuerpo;
- Φ_{Δt}(R, v, p) = (R, v, p + vΔt): automorfismo del grupo (avance del tiempo);
- Γ_{Δt} = (I, gΔt, ½gΔt²): efecto de la gravedad, en el marco del mundo.

La preintegración entre i y j aplica la misma recursión con X_i = I y sin gravedad:
ΔX_ij = Φ(…Φ(Φ(Υ_i)Υ_{i+1})…)Υ_{j−1}, y X_j = Γ_{Δt_ij} Φ_{Δt_ij}(X_i) ΔX_ij.

Como Φ es un automorfismo, Φ(X·Exp(δ)) = Φ(X)·Exp(F δ) con F lineal y **exacta**:
el error a la derecha de ΔX se propaga linealmente, δ_{k+1} = Ad_{Υ_k⁻¹} F δ_k + B_k η_k.
Orden del sesgo: b = (b_a, b_g) (traslación primero, como el tangente).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike

from . import se23, so3
from .utils import Array

G_ESTANDAR = np.array([0.0, 0.0, -9.81])


# --- piezas del modelo -----------------------------------------------------------------------------


def Upsilon(w: ArrayLike, a: ArrayLike, dt: float) -> Array:
    w, a = np.asarray(w, float), np.asarray(a, float)
    return se23.from_rvp(so3.Exp(w * dt), a * dt, 0.5 * a * dt**2)


def Phi(X: ArrayLike, dt: float) -> Array:
    """Φ_Δt(R, v, p) = (R, v, p + vΔt): automorfismo de SE₂(3)."""
    X = np.array(X, dtype=float)
    X[:3, 4] += X[:3, 3] * dt
    return X


def F_Phi(dt: float) -> Array:
    """Acción lineal de Φ_Δt en el tangente: (ρ, ν, θ) ↦ (ρ + νΔt, ν, θ)."""
    F = np.eye(9)
    F[se23.RHO, se23.NU] = dt * np.eye(3)
    return F


def Gamma(dt: float, g: ArrayLike = G_ESTANDAR) -> Array:
    g = np.asarray(g, float)
    return se23.from_rvp(np.eye(3), g * dt, 0.5 * g * dt**2)


def B_ruido(w: ArrayLike, dt: float) -> Array:
    """∂ Log(Υ̂⁻¹Υ(ω+η_g, a+η_a)) / ∂(η_a, η_g) en η = 0 (9×6).

    ρ = ½Δt² R_Υᵀ η_a,  ν = Δt R_Υᵀ η_a,  θ = Δt J_r(ωΔt) η_g,  con R_Υ = Exp(ωΔt).
    """
    w = np.asarray(w, float)
    RtT = so3.Exp(w * dt).T
    B = np.zeros((9, 6))
    B[se23.RHO, 0:3] = 0.5 * dt**2 * RtT
    B[se23.NU, 0:3] = dt * RtT
    B[se23.THETA, 3:6] = dt * so3.Jr(w * dt)
    return B


# --- integración directa -------------------------------------------------------------------------------


def paso(X: ArrayLike, w: ArrayLike, a: ArrayLike, dt: float, g: ArrayLike = G_ESTANDAR) -> Array:
    """Un paso de integración: X ← Γ Φ(X) Υ."""
    return Gamma(dt, g) @ Phi(X, dt) @ Upsilon(w, a, dt)


def integrar(X0, ws, accs, dt, g=G_ESTANDAR, bias=(np.zeros(3), np.zeros(3))) -> list[Array]:
    """Integra una secuencia de medidas (corrigiendo un sesgo conocido b = (b_a, b_g))."""
    ba, bg = (np.asarray(b, float) for b in bias)
    Xs = [np.asarray(X0, dtype=float)]
    for w, a in zip(ws, accs):
        Xs.append(paso(Xs[-1], np.asarray(w) - bg, np.asarray(a) - ba, dt, g))
    return Xs


# --- preintegración ----------------------------------------------------------------------------------------


@dataclass
class Preintegrada:
    """Medida preintegrada entre dos instantes.

    - ``dX``: ΔX_ij ∈ SE₂(3) con el sesgo de linealización ``bias``.
    - ``P``: covarianza 9×9 del error a la derecha δ (ΔX_real = ΔX̂·Exp(δ)).
    - ``Jb``: jacobiano 9×6 de ΔX respecto al sesgo: ΔX(b̂ + δb) ≈ ΔX(b̂)·Exp(Jb δb).
    - ``dt``: Δt_ij.
    """

    dX: Array
    P: Array
    Jb: Array
    dt: float
    bias: tuple[Array, Array]

    def corregir(self, ba: ArrayLike, bg: ArrayLike) -> Array:
        """ΔX con otro sesgo, a primer orden, sin volver a integrar."""
        db = np.r_[np.asarray(ba, float) - self.bias[0], np.asarray(bg, float) - self.bias[1]]
        return se23.plus(self.dX, self.Jb @ db)

    def predecir(self, Xi: ArrayLike, g: ArrayLike = G_ESTANDAR, dX: ArrayLike | None = None) -> Array:
        """X_j = Γ_{Δt_ij} Φ_{Δt_ij}(X_i) ΔX_ij."""
        dX = self.dX if dX is None else dX
        return Gamma(self.dt, g) @ Phi(Xi, self.dt) @ dX


def preintegrar(ws, accs, dt: float, Sigma_eta: ArrayLike, bias=(np.zeros(3), np.zeros(3))) -> Preintegrada:
    """Preintegra medidas IMU con el sesgo de linealización ``bias`` = (b_a, b_g).

    ``Sigma_eta`` es la covarianza 6×6 de (η_a, η_g) **por muestra** (ruido discreto).
    Recursión: δ_{k+1} = A_k δ_k + B_k η_k,  J_{k+1} = A_k J_k − B_k,  A_k = Ad_{Υ_k⁻¹} F_Φ.
    """
    ba, bg = (np.asarray(b, float) for b in bias)
    S = np.asarray(Sigma_eta, float)
    dX = se23.identity()
    P = np.zeros((9, 9))
    Jb = np.zeros((9, 6))
    F = F_Phi(dt)
    for w, a in zip(ws, accs):
        wc, ac = np.asarray(w) - bg, np.asarray(a) - ba
        U = Upsilon(wc, ac, dt)
        A = se23.Ad(se23.inverse(U)) @ F
        B = B_ruido(wc, dt)
        dX = Phi(dX, dt) @ U
        P = A @ P @ A.T + B @ S @ B.T
        Jb = A @ Jb - B
    return Preintegrada(dX, P, Jb, dt * len(ws), (ba, bg))


# --- simulación de una IMU ------------------------------------------------------------------------------


@dataclass
class Trayectoria:
    """Trayectoria analítica: θ(t) (vector de rotación) y p(t), con sus derivadas."""

    theta: callable
    dtheta: callable
    p: callable
    dp: callable
    ddp: callable

    def estado(self, t: float) -> Array:
        return se23.from_rvp(so3.Exp(self.theta(t)), self.dp(t), self.p(t))

    def omega(self, t: float) -> Array:
        """ω del cuerpo, exacta: d/dt Exp(θ(t)) = Exp(θ)·(J_r(θ) θ̇)^."""
        return so3.Jr(self.theta(t)) @ self.dtheta(t)

    def fuerza_especifica(self, t: float, g: ArrayLike = G_ESTANDAR) -> Array:
        return so3.Exp(self.theta(t)).T @ (self.ddp(t) - np.asarray(g, float))


def trayectoria_ejemplo(escala: float = 1.0) -> Trayectoria:
    """Vuelo suave tipo lemniscata con balanceo, cabeceo y guiñada (ejemplo de los notebooks)."""
    A, B, C, w = 4.0 * escala, 2.0 * escala, 0.5 * escala, 0.5

    def theta(t):
        return np.array([0.2 * np.sin(0.7 * t), 0.15 * np.sin(0.9 * t + 0.4), 0.3 * t])

    def dtheta(t):
        return np.array([0.14 * np.cos(0.7 * t), 0.135 * np.cos(0.9 * t + 0.4), 0.3])

    def p(t):
        return np.array([A * np.sin(w * t), B * np.sin(2 * w * t), C * np.sin(0.3 * t)])

    def dp(t):
        return np.array([A * w * np.cos(w * t), 2 * B * w * np.cos(2 * w * t), 0.3 * C * np.cos(0.3 * t)])

    def ddp(t):
        return np.array([-A * w**2 * np.sin(w * t), -4 * B * w**2 * np.sin(2 * w * t), -0.09 * C * np.sin(0.3 * t)])

    return Trayectoria(theta, dtheta, p, dp, ddp)


def simular_imu(
    rng: np.random.Generator,
    tray: Trayectoria,
    t0: float,
    n: int,
    dt: float,
    sigma_a: float = 0.0,
    sigma_g: float = 0.0,
    ba: ArrayLike = (0, 0, 0),
    bg: ArrayLike = (0, 0, 0),
    g: ArrayLike = G_ESTANDAR,
) -> tuple[Array, Array]:
    """Medidas (ω̃_k, ã_k), k = 0..n−1, tomadas en el punto medio de cada intervalo.

    ``sigma_a``, ``sigma_g`` son desviaciones típicas **por muestra** (ruido discreto).
    El punto medio hace que el error de integración sea O(Δt²) por paso.
    """
    ts = t0 + (np.arange(n) + 0.5) * dt
    ws = np.array([tray.omega(t) for t in ts]) + np.asarray(bg, float) + sigma_g * rng.normal(size=(n, 3))
    accs = np.array([tray.fuerza_especifica(t, g) for t in ts]) + np.asarray(ba, float) + sigma_a * rng.normal(
        size=(n, 3)
    )
    return ws, accs
