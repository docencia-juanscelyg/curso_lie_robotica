"""Observadores no lineales de actitud en SO(3): filtros complementarios de Mahony et al. (2008).

Medidas en el marco del cuerpo:

- giróscopo: Ω_y = Ω + b + ruido (sesgo b constante);
- n direcciones conocidas en el mundo v₀ᵢ (gravedad, campo magnético), medidas en el cuerpo
  vᵢ = Rᵀ v₀ᵢ (+ ruido).

Error del observador: R̃ = R̂ᵀ R (fase3_localizacion/teoria/11_observadores_so3.md).

- **Pasivo** (con una actitud reconstruida R_y, por ejemplo con TRIAD):
  ω = vex(P_a(R̂ᵀR_y)),  Ṙ̂ = R̂ (Ω_y − b̂ + k_P ω)^,  ḃ = −k_I ω.
- **Explícito** (con las direcciones, sin reconstruir R_y):
  ω = Σ kᵢ vᵢ × v̂ᵢ, v̂ᵢ = R̂ᵀv₀ᵢ,  y las mismas ecuaciones de R̂ y b̂.

P_a(M) = (M − Mᵀ)/2 es la parte antisimétrica y vex = ∨ de so(3).
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from . import so3
from .utils import Array


def Pa(M: ArrayLike) -> Array:
    M = np.asarray(M, float)
    return 0.5 * (M - M.T)


def triad(v1: ArrayLike, v2: ArrayLike, v01: ArrayLike, v02: ArrayLike) -> Array:
    """Actitud R (cuerpo → mundo) a partir de dos direcciones: vᵢ = Rᵀ v₀ᵢ. Prioriza la primera."""

    def base(a, b):
        a = np.asarray(a, float) / np.linalg.norm(a)
        c = np.cross(a, b)
        c /= np.linalg.norm(c)
        return np.column_stack([a, c, np.cross(a, c)])

    return base(v01, v02) @ base(v1, v2).T


def innovacion_pasiva(R_est: ArrayLike, R_y: ArrayLike) -> Array:
    return so3.vee(Pa(np.asarray(R_est).T @ R_y))


def innovacion_explicita(R_est: ArrayLike, vs: ArrayLike, v0s: ArrayLike, ks: ArrayLike) -> Array:
    R_est = np.asarray(R_est, float)
    w = np.zeros(3)
    for k, v, v0 in zip(ks, vs, v0s):
        w += k * np.cross(v, R_est.T @ np.asarray(v0, float))
    return w


def paso(R_est, b_est, gyro, w_mes, kP: float, kI: float, dt: float) -> tuple[Array, Array]:
    """R̂ ← R̂·Exp((Ω_y − b̂ + k_P ω)Δt),  b̂ ← b̂ − k_I ω Δt."""
    R_new = np.asarray(R_est, float) @ so3.Exp((np.asarray(gyro) - b_est + kP * w_mes) * dt)
    return R_new, np.asarray(b_est, float) - kI * w_mes * dt


def filtrar(
    gyros: ArrayLike,
    vs: ArrayLike,
    v0s: ArrayLike,
    dt: float,
    kP: float,
    kI: float,
    R0: ArrayLike | None = None,
    b0: ArrayLike | None = None,
    forma: str = "explicito",
    ks: ArrayLike | None = None,
) -> tuple[list[Array], Array]:
    """Ejecuta el filtro. ``vs[k]`` son las direcciones medidas en el instante k (n×3).

    ``forma`` ∈ {'explicito', 'pasivo'}; el pasivo reconstruye R_y con TRIAD de las dos primeras.
    Devuelve (lista de R̂_k, matriz de b̂_k).
    """
    gyros = np.asarray(gyros, float)
    vs = np.asarray(vs, float)
    v0s = np.asarray(v0s, float)
    ks = np.ones(len(v0s)) if ks is None else np.asarray(ks, float)
    R = np.eye(3) if R0 is None else np.asarray(R0, float)
    b = np.zeros(3) if b0 is None else np.asarray(b0, float)
    Rs, bs = [R], [b]
    for gyro, v in zip(gyros, vs):
        if forma == "explicito":
            w = innovacion_explicita(R, v, v0s, ks)
        elif forma == "pasivo":
            w = innovacion_pasiva(R, triad(v[0], v[1], v0s[0], v0s[1]))
        else:
            raise ValueError(forma)
        R, b = paso(R, b, gyro, w, kP, kI, dt)
        Rs.append(R)
        bs.append(b)
    return Rs, np.array(bs)


def lyapunov(R_est: ArrayLike, R: ArrayLike, b_est: ArrayLike, b: ArrayLike, kI: float) -> float:
    """V = ½ tr(I − R̃) + (1/(2k_I)) ‖b̃‖², con R̃ = R̂ᵀR y b̃ = b − b̂ (forma pasiva)."""
    Rt = np.asarray(R_est).T @ np.asarray(R)
    bt = np.asarray(b) - np.asarray(b_est)
    return float(0.5 * np.trace(np.eye(3) - Rt) + bt @ bt / (2 * kI))


def angulo_error(R_est: ArrayLike, R: ArrayLike) -> float:
    """‖Log(R̂ᵀR)‖ en radianes."""
    return float(np.linalg.norm(so3.Log(np.asarray(R_est).T @ np.asarray(R))))
