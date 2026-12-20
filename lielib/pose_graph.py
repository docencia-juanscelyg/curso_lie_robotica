"""Pose graphs: mínimos cuadrados en el grupo con Gauss–Newton y Levenberg–Marquardt.

Variables: poses X_0, …, X_{N−1} de un grupo G (``se2`` o ``se3`` de lielib).
Factores: medidas relativas Z_ij ≈ X_i⁻¹X_j con matriz de información Ω_ij.

Residuo de un factor (fase3_localizacion/teoria/08_pose_graphs.md):

    r_ij = Log(Z_ij⁻¹ X_i⁻¹ X_j) = X_j ⊖ (X_i Z_ij),

con jacobianos respecto a perturbaciones por la derecha de X_i y X_j:

    ∂r/∂X_j = J_r⁻¹(r),      ∂r/∂X_i = −J_l⁻¹(r) Ad_{Z_ij⁻¹} = −J_r⁻¹(r) Ad_{X_j⁻¹X_i}.

Coste: F(X) = ½ Σ r_ijᵀ Ω_ij r_ij. Cada iteración resuelve (H + λD) δ = −b con H = Σ JᵀΩJ
y b = Σ JᵀΩr (matrices dispersas) y actualiza X_k ← X_k ⊕ δ_k. La primera pose se fija
(libertad de gauge).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from numpy.typing import ArrayLike

from .utils import Array


@dataclass
class Factor:
    i: int
    j: int
    Z: Array
    Omega: Array


@dataclass
class Resultado:
    poses: list[Array]
    costes: list[float] = field(default_factory=list)
    lambdas: list[float] = field(default_factory=list)
    convergio: bool = False


def residuo(G, Xi: ArrayLike, Xj: ArrayLike, Z: ArrayLike) -> Array:
    return G.Log(G.compose(G.inverse(G.compose(Xi, Z)), Xj))


def jacobianos(G, Xi, Xj, Z) -> tuple[Array, Array, Array]:
    """(r, ∂r/∂X_i, ∂r/∂X_j)."""
    r = residuo(G, Xi, Xj, Z)
    Jj = G.Jr_inv(r)
    Ji = -G.Jl_inv(r) @ G.Ad(G.inverse(Z))
    return r, Ji, Jj


def coste(G, poses: list[Array], factores: list[Factor]) -> float:
    c = 0.0
    for f in factores:
        r = residuo(G, poses[f.i], poses[f.j], f.Z)
        c += 0.5 * r @ f.Omega @ r
    return float(c)


def sistema_normal(G, poses: list[Array], factores: list[Factor]) -> tuple[sps.csr_matrix, Array, float]:
    """(H, b, coste) con H = Σ JᵀΩJ y b = Σ JᵀΩr, en el orden de las poses (dispersa)."""
    d = G.DOF
    n = len(poses)
    filas, cols, vals = [], [], []
    b = np.zeros(n * d)
    c = 0.0
    for f in factores:
        r, Ji, Jj = jacobianos(G, poses[f.i], poses[f.j], f.Z)
        c += 0.5 * r @ f.Omega @ r
        bloques = ((f.i, Ji), (f.j, Jj))
        for a, Ja in bloques:
            b[a * d : (a + 1) * d] += Ja.T @ f.Omega @ r
            for bb, Jb in bloques:
                blk = Ja.T @ f.Omega @ Jb
                ii, jj = np.meshgrid(np.arange(a * d, (a + 1) * d), np.arange(bb * d, (bb + 1) * d), indexing="ij")
                filas.append(ii.ravel())
                cols.append(jj.ravel())
                vals.append(blk.ravel())
    H = sps.coo_matrix(
        (np.concatenate(vals), (np.concatenate(filas), np.concatenate(cols))), shape=(n * d, n * d)
    ).tocsr()  # coo → csr suma las entradas repetidas
    return H, b, float(c)


def optimizar(
    G,
    poses0: list[ArrayLike],
    factores: list[Factor],
    metodo: str = "gn",
    max_iter: int = 50,
    tol: float = 1e-10,
    lambda0: float = 1e-4,
    fijas: tuple[int, ...] = (0,),
) -> Resultado:
    """Gauss–Newton (``metodo='gn'``) o Levenberg–Marquardt (``'lm'``) sobre el grupo.

    LM usa el amortiguamiento de Marquardt, D = diag(H), y ajusta λ según el cociente entre la
    reducción real del coste y la predicha por el modelo cuadrático.
    """
    d = G.DOF
    poses = [np.asarray(X, dtype=float).copy() for X in poses0]
    n = len(poses)
    libres = np.setdiff1d(np.arange(n * d), np.concatenate([np.arange(k * d, (k + 1) * d) for k in fijas]))
    res = Resultado(poses)
    lam = lambda0
    H, b, c = sistema_normal(G, poses, factores)
    res.costes.append(c)
    for _ in range(max_iter):
        Hl = H[libres][:, libres]
        bl = b[libres]
        if metodo == "lm":
            D = sps.diags(Hl.diagonal())
            A = (Hl + lam * D).tocsc()
        else:
            A = Hl.tocsc()
        dl = spla.spsolve(A, -bl)
        delta = np.zeros(n * d)
        delta[libres] = dl
        nuevas = [G.plus(X, delta[k * d : (k + 1) * d]) for k, X in enumerate(poses)]
        c_nuevo = coste(G, nuevas, factores)
        if metodo == "lm":
            pred = -(dl @ bl + 0.5 * dl @ (Hl @ dl))  # reducción predicha por el modelo
            rho = (c - c_nuevo) / pred if pred > 0 else -1.0
            if rho <= 0:  # paso rechazado: más amortiguamiento
                lam *= 10.0
                res.lambdas.append(lam)
                continue
            lam = max(lam * max(1 / 3, 1 - (2 * rho - 1) ** 3), 1e-12)
            res.lambdas.append(lam)
        poses = nuevas
        H, b, c_prev = sistema_normal(G, poses, factores)
        res.costes.append(c_prev)
        if abs(c - c_prev) <= tol * max(1.0, c) or np.linalg.norm(dl) < tol:
            c = c_prev
            res.convergio = True
            break
        c = c_prev
    res.poses = poses
    return res


# --- datos sintéticos ---------------------------------------------------------------------------------


def generar_se2(
    rng: np.random.Generator,
    G,
    n_vueltas: int = 3,
    lado: int = 8,
    paso: float = 1.0,
    sigma_odo: ArrayLike = (0.05, 0.05, 0.02),
    sigma_lazo: ArrayLike = (0.05, 0.05, 0.02),
    radio_lazo: float = 1.0,
) -> tuple[list[Array], list[Array], list[Factor]]:
    """Trayectoria en cuadrado (estilo «Manhattan») que repite ``n_vueltas`` vueltas.

    Devuelve (poses reales, poses iniciales por odometría, factores). Los factores de cierre de
    lazo unen poses de vueltas distintas que están a menos de ``radio_lazo``.
    """
    Ue = G.Exp([paso, 0.0, 0.0])
    Ug = G.Exp([paso, 0.0, np.pi / 2])
    reales = [G.identity()]
    for v in range(n_vueltas):
        for lado_k in range(4):
            for s in range(lado):
                reales.append(G.compose(reales[-1], Ug if s == lado - 1 else Ue))
    so, sl = np.asarray(sigma_odo, float), np.asarray(sigma_lazo, float)
    Oo, Ol = np.diag(1 / so**2), np.diag(1 / sl**2)
    factores = []
    for k in range(len(reales) - 1):
        Z = G.plus(G.between(reales[k], reales[k + 1]), so * rng.normal(size=3))
        factores.append(Factor(k, k + 1, Z, Oo))
    pts = np.array([G.translation(X) for X in reales])
    periodo = 4 * lado
    for i in range(len(reales)):
        for j in range(i + periodo // 2, len(reales)):
            if np.linalg.norm(pts[i] - pts[j]) < radio_lazo and (j - i) >= periodo // 2:
                Z = G.plus(G.between(reales[i], reales[j]), sl * rng.normal(size=3))
                factores.append(Factor(i, j, Z, Ol))
    iniciales = [G.identity()]
    for f in factores:
        if f.j == f.i + 1:
            iniciales.append(G.compose(iniciales[-1], f.Z))
    return reales, iniciales, factores


def ate(G, reales: list[Array], estimadas: list[Array]) -> float:
    """Error absoluto de trayectoria (RMSE de posición), con la primera pose como ancla común."""
    e = [G.translation(Xr) - G.translation(Xe) for Xr, Xe in zip(reales, estimadas)]
    return float(np.sqrt(np.mean(np.sum(np.square(e), axis=1))))
