"""Control geométrico en SO(3) y SE(3): actitud y cuadrotor (Fase 4).

Sigue a Lee, Leok y McClamroch (2010) con una diferencia de convenio: aquí el eje z del mundo
apunta **hacia arriba**, como en la IMU de la Fase 3. El empuje es +f·R·e₃ y la gravedad −m·g·e₃
(en el artículo, z apunta hacia abajo: empuje −f·R·e₃ y gravedad +m·g·e₃).

Modelo:
    ẋ = v,   m v̇ = f R e₃ − m g e₃,   Ṙ = R Ω^,   J Ω̇ + Ω × JΩ = M.

Funciones de error en SO(3) (R_d es la actitud deseada):
    Ψ(R, R_d) = ½ tr(I − R_dᵀR),   e_R = ½ (R_dᵀR − RᵀR_d)^∨,   e_Ω = Ω − RᵀR_d Ω_d.

Todas las funciones trabajan con arrays de NumPy. Integración: Runge–Kutta–Munthe-Kaas de orden 4
(RKMK4), con R = R₀·Exp(σ) y σ̇ = J_r(σ)⁻¹Ω, de modo que R queda siempre en SO(3).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from numpy.typing import ArrayLike

from . import so3

Array = np.ndarray
E3 = np.array([0.0, 0.0, 1.0])
G = 9.81

__all__ = [
    "E3", "G", "psi", "error_R", "error_Omega", "control_actitud", "normalizar", "actitud_deseada",
    "Parametros", "Ganancias", "Referencia", "helice", "lemniscata", "punto_fijo", "controlador",
    "dinamica", "simular", "simular_actitud",
]


# --- funciones de error en SO(3) ----------------------------------------------------------------------


def psi(R: ArrayLike, Rd: ArrayLike) -> float:
    """Ψ = ½ tr(I − R_dᵀR) = 1 − cos(ángulo de R_dᵀR) ∈ [0, 2]."""
    return 0.5 * float(np.trace(np.eye(3) - np.asarray(Rd).T @ np.asarray(R)))


def error_R(R: ArrayLike, Rd: ArrayLike) -> Array:
    """e_R = ½ (R_dᵀR − RᵀR_d)^∨ = sin(α)·n, con R_dᵀR = Exp(α n)."""
    R, Rd = np.asarray(R, float), np.asarray(Rd, float)
    return 0.5 * so3.vee(Rd.T @ R - R.T @ Rd)


def error_Omega(R: ArrayLike, Om: ArrayLike, Rd: ArrayLike, Omd: ArrayLike) -> Array:
    """e_Ω = Ω − RᵀR_d Ω_d: velocidad angular relativa, expresada en el cuerpo."""
    return np.asarray(Om, float) - np.asarray(R).T @ np.asarray(Rd) @ np.asarray(Omd, float)


def control_actitud(R, Om, Rd, Omd, dOmd, J, kR: float, kOm: float) -> Array:
    """Momento de Lee et al.: M = −k_R e_R − k_Ω e_Ω + Ω×JΩ − J(Ω^RᵀR_dΩ_d − RᵀR_dΩ̇_d).

    En lazo cerrado, J ė_Ω = −k_R e_R − k_Ω e_Ω.
    """
    R, Om, Rd, J = (np.asarray(a, float) for a in (R, Om, Rd, J))
    eR, eOm = error_R(R, Rd), error_Omega(R, Om, Rd, Omd)
    RtRd = R.T @ Rd
    return (-kR * eR - kOm * eOm + np.cross(Om, J @ Om)
            - J @ (so3.hat(Om) @ RtRd @ np.asarray(Omd, float) - RtRd @ np.asarray(dOmd, float)))


# --- actitud deseada y sus derivadas --------------------------------------------------------------------


def normalizar(u: ArrayLike, du: ArrayLike, ddu: ArrayLike) -> tuple[Array, Array, Array]:
    """n = u/‖u‖ y sus dos primeras derivadas temporales.

    Con r = ‖u‖: ṙ = n·u̇, ṅ = (u̇ − n ṙ)/r, r̈ = ṅ·u̇ + n·ü, n̈ = (ü − 2ṅṙ − n r̈)/r.
    """
    u, du, ddu = (np.asarray(a, float) for a in (u, du, ddu))
    r = np.linalg.norm(u)
    n = u / r
    dr = n @ du
    dn = (du - n * dr) / r
    ddr = dn @ du + n @ ddu
    ddn = (ddu - 2 * dn * dr - n * ddr) / r
    return n, dn, ddn


def actitud_deseada(b3, db3, ddb3, b1, db1, ddb1) -> tuple[Array, Array, Array]:
    """R_d = [b₂ × b₃, b₂, b₃] con b₂ = (b₃ × b₁)/‖b₃ × b₁‖, y (Ω_d, Ω̇_d).

    Ω_d = (R_dᵀṘ_d)^∨ y Ω̇_d = (R_dᵀR̈_d − Ω_d^Ω_d^)^∨, porque R̈ = R(Ω^)² + R Ω̇^.
    """
    c, dc, ddc = (np.cross(b3, b1), np.cross(db3, b1) + np.cross(b3, db1),
                  np.cross(ddb3, b1) + 2 * np.cross(db3, db1) + np.cross(b3, ddb1))
    b2, db2, ddb2 = normalizar(c, dc, ddc)
    a = np.cross(b2, b3)
    da = np.cross(db2, b3) + np.cross(b2, db3)
    dda = np.cross(ddb2, b3) + 2 * np.cross(db2, db3) + np.cross(b2, ddb3)
    Rd = np.column_stack([a, b2, b3])
    dRd = np.column_stack([da, db2, db3])
    ddRd = np.column_stack([dda, ddb2, ddb3])
    W = Rd.T @ dRd
    Omd = so3.vee(0.5 * (W - W.T))
    Wh = so3.hat(Omd)
    A = Rd.T @ ddRd - Wh @ Wh
    dOmd = so3.vee(0.5 * (A - A.T))
    return Rd, Omd, dOmd


# --- cuadrotor ------------------------------------------------------------------------------------------


@dataclass
class Parametros:
    m: float = 4.34                                           # kg (valores del ejemplo de Lee et al.)
    J: Array = field(default_factory=lambda: np.diag([0.0820, 0.0845, 0.1377]))  # kg·m²
    g: float = G


@dataclass
class Ganancias:
    kx: float = 16.0
    kv: float = 5.6
    kR: float = 8.81
    kOm: float = 2.54


@dataclass
class Referencia:
    """Trayectoria deseada: posición con sus cuatro primeras derivadas y dirección de guiñada b₁."""

    x: Callable[[float], Array]          # devuelve (x, ẋ, ẍ, x⃛, x⁗) apiladas (5×3)
    b1: Callable[[float], Array]         # devuelve (b₁, ḃ₁, b̈₁) apiladas (3×3)


def _b1_guinada(psi_fun: Callable[[float], tuple[float, float, float]]):
    def b1(t):
        p, dp, ddp = psi_fun(t)
        c, s = np.cos(p), np.sin(p)
        return np.array([[c, s, 0.0], [-s * dp, c * dp, 0.0],
                         [-c * dp**2 - s * ddp, -s * dp**2 + c * ddp, 0.0]])
    return b1


def helice(radio: float = 1.0, w: float = 1.0, vz: float = 0.2, guinada: float = 0.0) -> Referencia:
    """x_d(t) = (r cos wt, r sin wt, v_z t), con guiñada constante."""
    def x(t):
        c, s = np.cos(w * t), np.sin(w * t)
        r = radio
        return np.array([
            [r * c, r * s, vz * t],
            [-r * w * s, r * w * c, vz],
            [-r * w**2 * c, -r * w**2 * s, 0.0],
            [r * w**3 * s, -r * w**3 * c, 0.0],
            [r * w**4 * c, r * w**4 * s, 0.0],
        ])
    return Referencia(x, _b1_guinada(lambda t: (guinada, 0.0, 0.0)))


def lemniscata(a: float = 2.0, w: float = 0.5, z: float = 1.0, guinada_rate: float = 0.2) -> Referencia:
    """x_d(t) = (a sin wt, a sin wt cos wt, z) (lemniscata de Gerono), con guiñada ψ = ψ̇·t."""
    def x(t):
        s, c = np.sin(w * t), np.cos(w * t)
        s2, c2 = np.sin(2 * w * t), np.cos(2 * w * t)
        h = a / 2  # a sin cos = (a/2) sin 2wt
        return np.array([
            [a * s, h * s2, z],
            [a * w * c, 2 * h * w * c2, 0.0],
            [-a * w**2 * s, -4 * h * w**2 * s2, 0.0],
            [-a * w**3 * c, -8 * h * w**3 * c2, 0.0],
            [a * w**4 * s, 16 * h * w**4 * s2, 0.0],
        ])
    return Referencia(x, _b1_guinada(lambda t: (guinada_rate * t, guinada_rate, 0.0)))


def punto_fijo(p: ArrayLike, guinada: float = 0.0) -> Referencia:
    p = np.asarray(p, float)
    return Referencia(lambda t: np.vstack([p, np.zeros((4, 3))]), _b1_guinada(lambda t: (guinada, 0.0, 0.0)))


def controlador(t: float, x, v, R, Om, ref: Referencia, par: Parametros, k: Ganancias) -> tuple[float, Array, dict]:
    """Controlador de seguimiento de Lee et al. (z hacia arriba). Devuelve (f, M, info).

    F_d = −k_x e_x − k_v e_v + m g e₃ + m ẍ_d;  f = F_d·R e₃;  b₃d = F_d/‖F_d‖.
    Las derivadas de F_d (y con ellas Ω_d, Ω̇_d) se calculan analíticamente usando el modelo:
    ė_v = (f R e₃)/m − g e₃ − ẍ_d,  ë_v = (ḟ R e₃ + f R Ω^ e₃)/m − x⃛_d.
    """
    X = ref.x(t)
    xd, dxd, ddxd, dddxd, ddddxd = X
    b1, db1, ddb1 = ref.b1(t)
    m, g = par.m, par.g
    ex, ev = x - xd, v - dxd
    Fd = -k.kx * ex - k.kv * ev + m * g * E3 + m * ddxd
    b3 = R @ E3
    f = float(Fd @ b3)
    dev = f * b3 / m - g * E3 - ddxd
    dFd = -k.kx * ev - k.kv * dev + m * dddxd
    db3 = R @ np.cross(Om, E3)
    df = float(dFd @ b3 + Fd @ db3)
    ddev = (df * b3 + f * db3) / m - dddxd
    ddFd = -k.kx * dev - k.kv * ddev + m * ddddxd
    b3d, db3d, ddb3d = normalizar(Fd, dFd, ddFd)
    Rd, Omd, dOmd = actitud_deseada(b3d, db3d, ddb3d, b1, db1, ddb1)
    M = control_actitud(R, Om, Rd, Omd, dOmd, par.J, k.kR, k.kOm)
    info = {"xd": xd, "ex": ex, "ev": ev, "Rd": Rd, "Omd": Omd, "dOmd": dOmd, "Fd": Fd,
            "eR": error_R(R, Rd), "eOm": error_Omega(R, Om, Rd, Omd), "psi": psi(R, Rd)}
    return f, M, info


def dinamica(x, v, R, Om, f: float, M: ArrayLike, par: Parametros) -> tuple[Array, Array, Array]:
    """(ẋ, v̇, Ω̇) del cuadrotor; la actitud evoluciona con Ṙ = RΩ^."""
    dv = f * (R @ E3) / par.m - par.g * E3
    dOm = np.linalg.solve(par.J, np.asarray(M, float) - np.cross(Om, par.J @ Om))
    return v, dv, dOm


def _rkmk4(estado, deriv, t, dt):
    """Un paso RKMK4 para (x, v, R, Ω) con R = R₀ Exp(σ), σ̇ = J_r(σ)⁻¹Ω.

    ``deriv(t, x, v, R, Ω)`` devuelve (ẋ, v̇, Ω̇); se evalúa en t, t + dt/2 y t + dt.
    """
    x, v, R, Om = estado

    def F(tt, s):
        xs, vs, sig, Oms = s
        Rs = R @ so3.Exp(sig)
        dx, dv, dOm = deriv(tt, xs, vs, Rs, Oms)
        return np.array([dx, dv, so3.Jr_inv(sig) @ Oms, dOm])

    s0 = np.array([x, v, np.zeros(3), Om])
    k1 = F(t, s0)
    k2 = F(t + 0.5 * dt, s0 + 0.5 * dt * k1)
    k3 = F(t + 0.5 * dt, s0 + 0.5 * dt * k2)
    k4 = F(t + dt, s0 + dt * k3)
    s1 = s0 + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return s1[0], s1[1], R @ so3.Exp(s1[2]), s1[3]


def simular(x0, v0, R0, Om0, ref: Referencia, par: Parametros, k: Ganancias, T: float, dt: float = 0.002,
            par_real: Parametros | None = None, perturbacion: Callable[[float], Array] | None = None) -> dict:
    """Simula el lazo cerrado. ``par`` es lo que conoce el controlador; ``par_real``, la planta.

    ``perturbacion(t)`` es una fuerza externa (en el mundo) sobre la planta.
    Devuelve un diccionario con t, x, v, R, Om, xd, f, M, eR, eOm, psi, ex.
    """
    pr = par if par_real is None else par_real
    n = int(round(T / dt))
    estado = (np.asarray(x0, float), np.asarray(v0, float), np.asarray(R0, float), np.asarray(Om0, float))
    out = {key: [] for key in ("t", "x", "v", "R", "Om", "xd", "f", "M", "eR", "eOm", "psi", "ex")}
    def deriv(tt, xs, vs, Rs, Oms):
        fs, Ms, _ = controlador(tt, xs, vs, Rs, Oms, ref, par, k)
        dx, dv, dOm = dinamica(xs, vs, Rs, Oms, fs, Ms, pr)
        if perturbacion is not None:
            dv = dv + perturbacion(tt) / pr.m
        return dx, dv, dOm

    t = 0.0
    for i in range(n + 1):
        x, v, R, Om = estado
        f, M, info = controlador(t, x, v, R, Om, ref, par, k)
        for key, val in (("t", t), ("x", x), ("v", v), ("R", R), ("Om", Om), ("xd", info["xd"]), ("f", f),
                         ("M", M), ("eR", info["eR"]), ("eOm", info["eOm"]), ("psi", info["psi"]),
                         ("ex", info["ex"])):
            out[key].append(val)
        if i == n:
            break
        estado = _rkmk4(estado, deriv, t, dt)
        t = (i + 1) * dt
    return {key: np.array(val) for key, val in out.items()}


def simular_actitud(R0, Om0, J, ley: Callable[[float, Array, Array], Array], T: float, dt: float = 0.002) -> dict:
    """Sólido rígido libre con momento ``ley(t, R, Ω)``; RKMK4. Devuelve t, R, Om, M."""
    J = np.asarray(J, float)
    n = int(round(T / dt))
    R, Om = np.asarray(R0, float), np.asarray(Om0, float)
    out = {"t": [], "R": [], "Om": [], "M": []}
    for i in range(n + 1):
        t = i * dt
        M = ley(t, R, Om)
        out["t"].append(t); out["R"].append(R); out["Om"].append(Om); out["M"].append(M)
        if i == n:
            break

        def deriv(tt, xs, vs, Rs, Oms):
            Ms = ley(tt, Rs, Oms)
            return np.zeros(3), np.zeros(3), np.linalg.solve(J, Ms - np.cross(Oms, J @ Oms))

        _, _, R, Om = _rkmk4((np.zeros(3), np.zeros(3), R, Om), deriv, t, dt)
    return {key: np.array(val) for key, val in out.items()}
