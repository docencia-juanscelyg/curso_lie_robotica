"""Genera los diagramas de la teoría de la Fase 3 (SVG) a partir de lielib.

Uso (desde la raíz del repositorio):

    pixi run python fase3_localizacion/figuras/generar_figuras.py [--png DIR]

Con ``--png DIR`` guarda además una copia PNG de cada figura en DIR (útil para revisarlas).
Las figuras de resultados usan versiones reducidas de los Monte Carlo de los notebooks 04–08.

Convenciones: X ⊕ δ = X Exp(δ); SE(2) τ = (ρx, ρy, θ); SE₂(3) τ = (ρ, ν, θ).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
from scipy.stats import chi2  # noqa: E402

from lielib import ekf_se2 as ek  # noqa: E402
from lielib import imu, se2, se23, so3  # noqa: E402
from lielib import observadores as ob  # noqa: E402
from lielib import pose_graph as pg  # noqa: E402
from lielib import slam_se2 as sl  # noqa: E402
from lielib.utils import COLORES as C  # noqa: E402
from lielib.utils import estilo_figuras, mass_region_2d  # noqa: E402

OUT = Path(__file__).resolve().parent
PNG_DIR: Path | None = None

estilo_figuras()
plt.rcParams.update({"mathtext.fontset": "stix", "svg.hashsalt": "curso-lie-f3", "font.size": 10})
COL_F = {"clasico": "naranja", "eskf": "azul", "riekf": "aqua"}
NOM_F = {"clasico": "EKF clásico", "eskf": "ESKF", "riekf": "RIEKF"}

# ---------------------------------------------------------------------------------------------
# Utilidades de dibujo
# ---------------------------------------------------------------------------------------------


def guardar(fig, nombre):
    fig.savefig(OUT / f"{nombre}.svg", bbox_inches="tight", metadata={"Date": None})
    if PNG_DIR is not None:
        fig.savefig(PNG_DIR / f"{nombre}.png", bbox_inches="tight", dpi=110)
    plt.close(fig)


def lienzo(w, h, xlim, ylim):
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_axis_off()
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    return fig, ax


def caja(ax, x, y, w, h, texto, color, fs=10, alpha="18"):
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y - h / 2), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.12",
            fc=C[color] + alpha, ec=C[color], lw=1.6,
        )
    )
    ax.text(x, y, texto, ha="center", va="center", fontsize=fs, color=C["texto"], linespacing=1.5)


def flecha(ax, p, q, color="texto_sec", texto=None, curv=0.0, off=(0, 0), fs=9, lw=1.5, shrink=4, ls="-"):
    ax.annotate(
        "", xy=q, xytext=p,
        arrowprops=dict(arrowstyle="-|>", color=C[color], lw=lw, shrinkA=shrink, shrinkB=shrink,
                        connectionstyle=f"arc3,rad={curv}", mutation_scale=12, linestyle=ls),
    )
    if texto:
        m = (np.asarray(p) + np.asarray(q)) / 2 + np.asarray(off)
        ax.text(m[0], m[1], texto, ha="center", va="center", fontsize=fs, color=C["texto"])


def pose(ax, X, color, L=0.35, ms=4, alpha=1.0):
    t = se2.translation(X)
    d = se2.rotation(X)[:, 0] * L
    ax.plot(*t, "o", color=C[color], ms=ms, alpha=alpha)
    ax.annotate("", xy=t + d, xytext=t, arrowprops=dict(arrowstyle="-|>", color=C[color], lw=1.5,
                                                         mutation_scale=10, alpha=alpha))


def region95(ax, pts, color, lims, ls="-", bins=160, smooth=2.0):
    xc, yc, H, nivel = mass_region_2d(pts, 0.95, lims, bins=bins, smooth=smooth)
    ax.contour(xc, yc, H, levels=[nivel], colors=[C[color]], linewidths=1.8, linestyles=ls)


def muestras_derecha(rng, X, P, n=3000):
    """Puntos (x, y) de X·Exp(δ), δ ~ N(0, P)."""
    d = rng.multivariate_normal(np.zeros(3), P, n)
    return np.array([se2.translation(se2.plus(X, di)) for di in d])


def muestras_clasico(rng, X, P, n=3000):
    x = se2.to_xytheta(X)
    return rng.multivariate_normal(x, P, n)[:, :2]


# --- escenario común de localización ---------------------------------------------------------------

DT = 0.1
L_LOC = np.array([[2.0, 1.0], [-1.0, 4.0], [3.0, 6.0], [0.0, 8.0], [-3.0, 3.0], [5.0, 3.0]])
Q_LOC = np.diag([0.02, 0.01, 0.01]) ** 2
R_LOC = np.diag([0.1, 0.1]) ** 2


def us_circulo(n, v=1.0, w=0.25):
    return np.tile([v * DT, 0.0, w * DT], (n, 1))


# ---------------------------------------------------------------------------------------------
# 0. Mapa de la fase
# ---------------------------------------------------------------------------------------------


def fig_00():
    fig, ax = lienzo(10, 5.2, (0, 10), (0, 5.2))
    caja(ax, 5, 4.55, 7.0, 0.7, "gaussiana concentrada en el tangente  ·  jacobianos de la Fase 1", "violeta")
    caja(ax, 2.2, 3.2, 3.4, 0.8, "filtros\nESKF (§1–2) · IEKF (§4)", "azul")
    caja(ax, 7.8, 3.2, 3.4, 0.8, "optimización\nGauss–Newton, pose graphs (§7–8)", "naranja")
    caja(ax, 5, 1.85, 4.2, 0.8, "sistemas afines en el grupo (§3)\nerror log-lineal", "aqua")
    caja(ax, 2.2, 0.55, 3.4, 0.7, "consistencia: NEES (§6)", "azul", fs=9)
    caja(ax, 7.8, 0.55, 3.4, 0.7, "preintegración IMU en $SE_2(3)$ (§9–10)", "naranja", fs=9)
    caja(ax, 5, 0.55, 1.9, 0.7, "linealización\nexacta (§5)", "magenta", fs=8.5)
    caja(ax, 9.25, 1.85, 1.3, 0.8, "observ.\n$SO(3)$\n(§11)", "verde", fs=8)
    for x in (2.2, 7.8):
        flecha(ax, (5 - 0.5 * np.sign(5 - x) * 0, 4.2), (x, 3.6))
    flecha(ax, (2.6, 2.8), (4.0, 2.2))
    flecha(ax, (7.4, 2.8), (6.0, 2.2))
    flecha(ax, (2.2, 2.8), (2.2, 0.9))
    flecha(ax, (6.6, 1.5), (7.4, 0.9))
    flecha(ax, (5, 1.45), (5, 0.9))
    flecha(ax, (7.1, 1.85), (8.6, 1.85), ls="--")
    guardar(fig, "00_mapa")


# ---------------------------------------------------------------------------------------------
# 1. Un ciclo del ESKF
# ---------------------------------------------------------------------------------------------


def fig_01():
    rng = np.random.default_rng(1)
    X = se2.identity()
    P = np.diag([0.05, 0.05, 0.05]) ** 2
    Q = np.diag([0.03, 0.02, 0.05]) ** 2
    u = np.array([0.5, 0.0, 0.25])
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    lims = [[-0.4, 3.0], [-0.8, 2.2]]
    # (a) predicción
    ax = axs[0]
    traj = [X]
    Ps = [P]
    for _ in range(5):
        Xn, P = ek.eskf_predecir(traj[-1], P, u, Q)
        traj.append(Xn)
        Ps.append(P)
    for k in (0, 2, 5):
        pts = muestras_derecha(rng, traj[k], Ps[k])
        region95(ax, pts, "azul", lims)
    for Xk in traj:
        pose(ax, Xk, "texto", L=0.2, ms=3)
    ax.set_title("(a) predicción: $P \\leftarrow FPF^\\top + GQG^\\top$")
    ax.set_aspect("equal")
    ax.set_xlim(*lims[0]); ax.set_ylim(*lims[1])
    # (b) corrección con un landmark
    ax = axs[1]
    Xp, Pp = traj[-1], Ps[-1]
    l = np.array([1.2, 2.0])
    Xreal = se2.plus(Xp, np.array([0.08, -0.12, 0.15]))
    y = ek.observar(Xreal, l)
    Xc, Pc = ek.eskf_actualizar(Xp, Pp, y, l, np.eye(2) * 0.05**2)
    region95(ax, muestras_derecha(rng, Xp, Pp), "azul", lims, ls="--")
    region95(ax, muestras_derecha(rng, Xc, Pc), "aqua", lims)
    pose(ax, Xp, "azul", L=0.25)
    pose(ax, Xc, "aqua", L=0.25)
    pose(ax, Xreal, "texto", L=0.25, ms=3)
    ax.plot(*l, "s", color=C["texto"], ms=7)
    ax.plot([se2.translation(Xreal)[0], l[0]], [se2.translation(Xreal)[1], l[1]], ":", color=C["texto_sec"], lw=1)
    ax.plot([], [], "--", color=C["azul"], label="antes de corregir")
    ax.plot([], [], "-", color=C["aqua"], label="tras $\\hat X\\oplus\\hat\\delta$")
    ax.plot([], [], "o", color=C["texto"], label="pose real")
    ax.legend(loc="lower left")
    ax.set_title("(b) corrección con un landmark")
    ax.set_aspect("equal")
    ax.set_xlim(*lims[0]); ax.set_ylim(*lims[1])
    for a in axs:
        a.set_xlabel("x [m]"); a.set_ylabel("y [m]")
    guardar(fig, "01_eskf")


# ---------------------------------------------------------------------------------------------
# 2. Localización: clásico frente a ESKF con rumbo inicial incierto
# ---------------------------------------------------------------------------------------------


def fig_02():
    rng = np.random.default_rng(4)
    us = us_circulo(120)
    P0 = np.diag([0.3, 0.3, 0.9]) ** 2
    X0 = se2.plus(se2.identity(), [0.2, -0.3, 0.6])
    Xs, med = ek.simular(rng, X0, us, Q_LOC, L_LOC, R_LOC, alcance=3.5)
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={"width_ratios": [1, 1.15]})
    ax = axs[0]
    tr = np.array([se2.translation(X) for X in Xs])
    ax.plot(tr[:, 0], tr[:, 1], color=C["texto"], lw=1.6, label="real")
    for f in ("clasico", "eskf"):
        est, _ = ek.ejecutar(f, se2.identity(), P0, us, med, L_LOC, Q_LOC, R_LOC)
        te = np.array([se2.translation(X) for X in est])
        ax.plot(te[:, 0], te[:, 1], color=C[COL_F[f]], lw=1.6, label=NOM_F[f])
    ax.plot(L_LOC[:, 0], L_LOC[:, 1], "s", color=C["texto"], ms=7, label="landmarks")
    ax.set_aspect("equal")
    ax.set_xlim(-5, 7); ax.set_ylim(-2, 9.5)
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.legend(loc="upper right", fontsize=8.5)
    ax.set_title("(a) localización, $\\sigma_\\theta(0) = 0.9$ rad")
    # (b) predicción sin landmarks: dónde está realmente el robot
    ax = axs[1]
    k = 20
    n = 8000
    d0 = rng.multivariate_normal(np.zeros(3), P0, n)
    pts = []
    for d in d0:
        X = se2.plus(se2.identity(), d)
        for u in us[:k]:
            X = ek.mover(X, u + rng.multivariate_normal(np.zeros(3), Q_LOC))
        pts.append(se2.translation(X))
    pts = np.array(pts)
    Xe, Pe = se2.identity(), P0.copy()
    x, Pc = np.zeros(3), P0.copy()
    for u in us[:k]:
        Xe, Pe = ek.eskf_predecir(Xe, Pe, u, Q_LOC)
        x, Pc = ek.clasico_predecir(x, Pc, u, Q_LOC)
    lims = [[-2.5, 4.0], [-2.5, 4.0]]
    ax.plot(pts[::3, 0], pts[::3, 1], ".", color=C["texto_sec"], ms=1.5, alpha=0.35)
    region95(ax, pts, "texto", lims, bins=90, smooth=2.5)
    region95(ax, muestras_derecha(rng, Xe, Pe, 8000), "azul", lims, bins=90, smooth=2.5)
    from lielib.utils import covariance_ellipse

    el = covariance_ellipse(x[:2], Pc[:2, :2], nsigma=np.sqrt(chi2.ppf(0.95, 2)))
    ax.plot(el[:, 0], el[:, 1], color=C["naranja"], lw=1.8)
    ax.plot([], [], "-", color=C["texto"], label="Monte Carlo (95 %)")
    ax.plot([], [], "-", color=C["azul"], label="ESKF (95 %)")
    ax.plot([], [], "-", color=C["naranja"], label="EKF clásico (95 %)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8.5)
    ax.set_aspect("equal")
    ax.set_xlim(*lims[0]); ax.set_ylim(*lims[1])
    ax.set_xlabel("x [m]")
    ax.set_title(f"(b) {k} predicciones sin landmarks")
    guardar(fig, "02_ekf_se2")


# ---------------------------------------------------------------------------------------------
# 3. Propiedad log-lineal en la odometría
# ---------------------------------------------------------------------------------------------


def fig_03():
    rng = np.random.default_rng(2)
    u = np.array([0.3, 0.0, 0.12])
    N = 20
    Xh = se2.identity()
    P0 = np.diag([0.15, 0.15, 0.6]) ** 2
    xi0 = rng.multivariate_normal(np.zeros(3), P0, 400)  # error a la derecha δ
    Xr = [se2.plus(Xh, d) for d in xi0]
    for _ in range(N):
        Xh = ek.mover(Xh, u)
        Xr = [ek.mover(X, u) for X in Xr]
    # predicción log-lineal: δ_N = Ad_{Exp(u)}^{-N} δ_0 exacto
    A = np.linalg.matrix_power(se2.Ad(se2.inverse(se2.Exp(u))), N)
    pred = np.array([se2.translation(se2.plus(Xh, A @ d)) for d in xi0])
    real = np.array([se2.translation(X) for X in Xr])
    # EKF clásico: misma P0 transformada y propagada con sus jacobianos
    x = np.zeros(3)
    Pc = P0.copy()
    for _ in range(N):
        F, _ = ek.clasico_F(x, u)
        x = ek.clasico_f(x, u)
        Pc = F @ Pc @ F.T
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    ini = np.array([se2.translation(se2.plus(se2.identity(), d)) for d in xi0])
    ax.plot(ini[:, 0], ini[:, 1], ".", color=C["azul"], ms=3, alpha=0.5, label="errores iniciales")
    ax.plot(real[:, 0], real[:, 1], "o", mfc="none", mec=C["texto_sec"], ms=4, label="propagación exacta")
    ax.plot(pred[:, 0], pred[:, 1], "x", color=C["aqua"], ms=3.5, label="EDO lineal en $\\xi$ + Exp")
    from lielib.utils import covariance_ellipse

    el = covariance_ellipse(x[:2], Pc[:2, :2], nsigma=2.45)
    ax.plot(el[:, 0], el[:, 1], color=C["naranja"], label="EKF clásico (95 %)")
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.legend(loc="lower left", fontsize=8.5)
    ax.set_title(f"Odometría del uniciclo, {N} pasos: el error se propaga linealmente en el tangente")
    guardar(fig, "03_log_lineal")


# ---------------------------------------------------------------------------------------------
# 4. EKF-SLAM: NEES y rumbo
# ---------------------------------------------------------------------------------------------


def slam_mc(n_mc=15, N=400, seed=3):
    rng = np.random.default_rng(seed)
    us = np.tile([1.0 * DT, 0, 0.2 * DT], (N, 1))
    ang = np.linspace(0, 2 * np.pi, 13)[:-1]
    rad = np.where(np.arange(12) % 2 == 0, 3.0, 7.0)
    L = np.c_[rad * np.cos(ang), rad * np.sin(ang) + 5]
    Q = np.diag([0.05, 0.05, 0.03]) ** 2
    R = np.diag([0.1, 0.1]) ** 2
    P0 = np.eye(3) * 1e-8
    res = {f: {"nees": [], "sd": [], "e": []} for f in COL_F}
    for _ in range(n_mc):
        Xs, med = ek.simular(rng, se2.identity(), us, Q, L, R)
        for f in COL_F:
            _, h = sl.ejecutar(f, se2.identity(), P0, us, med, Q, R)
            res[f]["nees"].append([sl.nees_pose(f, Xr, p, P) for Xr, (p, P, _, _) in zip(Xs, h)])
            res[f]["sd"].append([np.sqrt(P[2, 2]) for (_, P, _, _) in h])
            res[f]["e"].append([ek.wrap(se2.to_xytheta(Xr)[2] - se2.to_xytheta(p)[2]) for Xr, (p, _, _, _) in zip(Xs, h)])
    return res, n_mc


def fig_04():
    res, M = slam_mc()
    t = np.arange(len(res["eskf"]["nees"][0])) * DT
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axs[0]
    lo, hi = chi2.ppf([0.025, 0.975], 3 * M) / M
    ax.axhspan(lo, hi, color=C["rejilla"], alpha=0.8, label=f"banda 95 % ($M$={M})")
    for f in COL_F:
        ax.plot(t, np.mean(res[f]["nees"], axis=0), color=C[COL_F[f]], lw=1.6, label=NOM_F[f])
    ax.set_yscale("log")
    ax.set_xlabel("t [s]"); ax.set_ylabel("NEES medio de la pose")
    ax.set_title("(a) consistencia")
    ax.legend(loc="upper left")
    ax = axs[1]
    for f in COL_F:
        rmse = np.sqrt(np.mean(np.square(res[f]["e"]), axis=0))
        sd = np.mean(res[f]["sd"], axis=0)
        ax.plot(t, sd, "--", color=C[COL_F[f]], lw=1.4)
        ax.plot(t, rmse, "-", color=C[COL_F[f]], lw=1.6, label=NOM_F[f])
    ax.plot([], [], "-", color=C["texto_sec"], label="RMSE real")
    ax.plot([], [], "--", color=C["texto_sec"], label="$\\sigma$ estimada")
    ax.set_xlabel("t [s]"); ax.set_ylabel("rumbo [rad]")
    ax.set_title("(b) rumbo: error real frente a desviación estimada")
    ax.set_ylim(0, 0.065)
    ax.legend(loc="upper center", fontsize=8, ncol=3)
    guardar(fig, "04_iekf_slam")


# ---------------------------------------------------------------------------------------------
# 5. Puente con la linealización exacta
# ---------------------------------------------------------------------------------------------


def fig_05():
    fig, ax = lienzo(10, 4.6, (0, 10), (0, 4.6))
    ax.text(0.2, 4.3, "linealización exacta por realimentación", fontsize=10.5, weight="bold")
    caja(ax, 1.2, 3.4, 1.9, 0.8, "$\\dot x = f(x) + g(x)u$", "magenta")
    caja(ax, 5.0, 3.4, 2.3, 0.8, "$z = T(x)$\n$u = \\alpha(x) + \\beta(x)v$", "magenta", fs=9)
    caja(ax, 8.8, 3.4, 1.9, 0.8, "$\\dot z = Az + Bv$", "magenta")
    flecha(ax, (2.15, 3.4), (3.85, 3.4), texto="involutividad", off=(0, 0.3), fs=8)
    flecha(ax, (6.15, 3.4), (7.85, 3.4))
    ax.text(0.2, 1.95, "error invariante (IEKF)", fontsize=10.5, weight="bold")
    caja(ax, 1.2, 1.0, 1.9, 0.9, "$\\dot X = f_u(X)$\n$\\dot{\\hat X} = f_u(\\hat X)$", "aqua", fs=9)
    caja(ax, 5.0, 1.0, 2.3, 0.9, "$\\eta = X\\hat X^{-1}$\n$\\xi = \\mathrm{Log}\\,\\eta$", "aqua", fs=9)
    caja(ax, 8.8, 1.0, 1.9, 0.9, "$\\dot\\xi = A_u\\,\\xi$\n(exacto)", "aqua", fs=9)
    flecha(ax, (2.15, 1.0), (3.85, 1.0), texto="afín en el grupo", off=(0, 0.33), fs=8)
    flecha(ax, (6.15, 1.0), (7.85, 1.0), texto="sin realimentación", off=(0, 0.33), fs=8)
    guardar(fig, "05_puente")


# ---------------------------------------------------------------------------------------------
# 6. NEES y bandas χ²
# ---------------------------------------------------------------------------------------------


def fig_06():
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.8))
    x = np.linspace(0, 14, 400)
    ax = axs[0]
    ax.plot(x, chi2.pdf(x, 3), color=C["azul"])
    lo, hi = chi2.ppf([0.025, 0.975], 3)
    ax.fill_between(x, 0, chi2.pdf(x, 3), where=(x >= lo) & (x <= hi), color=C["azul"], alpha=0.15)
    ax.axvline(3, color=C["texto_sec"], ls="--", lw=1)
    ax.set_xlabel("$\\epsilon = e^\\top P^{-1}e$"); ax.set_ylabel("densidad")
    ax.set_title("(a) NEES de una ejecución: $\\chi^2_3$")
    ax = axs[1]
    Ms = np.arange(1, 201)
    lo = chi2.ppf(0.025, 3 * Ms) / Ms
    hi = chi2.ppf(0.975, 3 * Ms) / Ms
    ax.fill_between(Ms, lo, hi, color=C["aqua"], alpha=0.25)
    ax.plot(Ms, lo, color=C["aqua"]); ax.plot(Ms, hi, color=C["aqua"])
    ax.axhline(3, color=C["texto_sec"], ls="--", lw=1)
    ax.set_xscale("log")
    ax.set_xlabel("número de ejecuciones $M$"); ax.set_ylabel("NEES medio")
    ax.set_title("(b) banda del 95 % para la media")
    guardar(fig, "06_nees")


# ---------------------------------------------------------------------------------------------
# 7–8. Pose graph
# ---------------------------------------------------------------------------------------------


def datos_pose_graph():
    rng = np.random.default_rng(7)
    return pg.generar_se2(rng, se2, n_vueltas=3, lado=8, sigma_odo=(0.05, 0.05, 0.03), radio_lazo=0.5)


def fig_07():
    reales, ini, fs = datos_pose_graph()
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for m, col, nom in (("gn", "azul", "Gauss–Newton"), ("lm", "naranja", "Levenberg–Marquardt")):
        r = pg.optimizar(se2, ini, fs, metodo=m)
        ax.semilogy(np.arange(len(r.costes)), r.costes, "o-", color=C[col], label=nom)
    ax.set_xlabel("iteración"); ax.set_ylabel("coste $F$")
    ax.legend()
    ax.set_title("Pose graph: coste por iteración")
    guardar(fig, "07_gn_lm")


def fig_08():
    reales, ini, fs = datos_pose_graph()
    r = pg.optimizar(se2, ini, fs, metodo="gn")
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw={"width_ratios": [1.3, 1]})
    ax = axs[0]
    P = lambda Xs: np.array([se2.translation(X) for X in Xs])  # noqa: E731
    pr, pi, po = P(reales), P(ini), P(r.poses)
    lazos = sorted({k for f in fs if f.j != f.i + 1 for k in (f.i, f.j)})
    ax.plot(pr[:, 0], pr[:, 1], color=C["texto"], lw=1.4, label="real")
    ax.plot(pi[:, 0], pi[:, 1], color=C["naranja"], lw=1.4, label=f"odometría (ATE {pg.ate(se2, reales, ini):.2f} m)")
    ax.plot(po[:, 0], po[:, 1], color=C["azul"], lw=1.4, label=f"Gauss–Newton (ATE {pg.ate(se2, reales, r.poses):.2f} m)")
    ax.plot(po[lazos, 0], po[lazos, 1], "o", color=C["magenta"], ms=3.5, zorder=5, label="poses con cierre de lazo")
    ax.set_aspect("equal")
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.set_title("(a) trayectorias")
    ax = axs[1]
    H, _, _ = pg.sistema_normal(se2, r.poses, fs)
    ax.spy(H, markersize=0.6, color=C["azul"])
    ax.set_title("(b) no nulos de $H$")
    ax.grid(False)
    guardar(fig, "08_pose_graph")


# ---------------------------------------------------------------------------------------------
# 9. SE₂(3)
# ---------------------------------------------------------------------------------------------


def fig_09():
    fig = plt.figure(figsize=(7, 5.5))
    ax = fig.add_subplot(111, projection="3d")
    X = se23.from_rvp(so3.Exp([0.2, -0.3, 0.5]), [0.8, 0.3, 0.2], [0.5, 0.4, 0.3])

    def triada(Y, L=0.3, alpha=1.0):
        o = se23.position(Y)
        for k, c in enumerate(("rojo", "verde", "azul")):
            e = o + L * se23.rotation(Y)[:, k]
            ax.plot([o[0], e[0]], [o[1], e[1]], [o[2], e[2]], color=C[c], lw=1.8, alpha=alpha)

    triada(X)
    o, v = se23.position(X), se23.velocity(X)
    ax.quiver(*o, *(0.6 * v), color=C["violeta"], lw=2, arrow_length_ratio=0.15)
    ax.text(*(o + 0.6 * v + [0.05, 0, -0.08]), "$v$", color=C["violeta"], fontsize=12)
    casos = [
        (np.r_[1.0, 0, 0, 0, 0, 0, 0, 0, 0], "aqua", "solo $\\rho$"),
        (np.r_[1.0, 0, 0, 0, 0, 0, 0, 0, 2.0], "magenta", "$\\rho$ y $\\theta$"),
    ]
    for tau, col, nom in casos:
        pts = np.array([se23.position(se23.plus(X, s * tau)) for s in np.linspace(0, 1, 50)])
        ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color=C[col], label=nom)
        triada(se23.plus(X, tau), L=0.2, alpha=0.6)
    Xn = se23.plus(X, np.r_[0, 0, 0, 0, 0.8, 0.4, 0, 0, 0])
    ax.quiver(*o, *(0.6 * se23.velocity(Xn)), color=C["naranja"], lw=2, arrow_length_ratio=0.15)
    ax.plot([], [], color=C["naranja"], label="solo $\\nu$: cambia $v$, no $p$")
    ax.legend(loc="upper left", title="$s\\mapsto X\\,\\mathrm{Exp}(s\\tau)$, posición")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
    ax.view_init(elev=22, azim=-55)
    ax.set_title("Pose extendida $(R, v, p)$")
    guardar(fig, "09_se23")


# ---------------------------------------------------------------------------------------------
# 10. Preintegración
# ---------------------------------------------------------------------------------------------


def fig_10():
    rng = np.random.default_rng(10)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1, 1.2]})
    ax = axs[0]
    ax.set_axis_off()
    ax.set_xlim(0, 10); ax.set_ylim(0, 4)
    for x in np.linspace(1, 9, 33):
        ax.plot([x, x], [1.6, 2.0], color=C["texto_sec"], lw=1)
    for x, nom in ((1, "$X_i$"), (9, "$X_j$")):
        ax.plot(x, 1.8, "o", ms=14, mfc="white", mec=C["azul"], mew=2)
        ax.text(x, 1.15, nom, ha="center", fontsize=11)
    ax.text(5, 2.3, "medidas IMU $(\\tilde\\omega_k, \\tilde a_k)$", ha="center", fontsize=9)
    flecha(ax, (1.2, 2.9), (8.8, 2.9), color="naranja", curv=-0.15)
    ax.text(5, 3.65, "$\\Delta X_{ij},\\ P,\\ J_b$", ha="center", fontsize=11, color=C["texto"])
    ax.text(5, 0.4, "$X_j = \\Gamma\\,\\Phi(X_i)\\,\\Delta X_{ij}$", ha="center", fontsize=11)
    ax.set_title("(a) un factor resume muchas medidas")
    ax = axs[1]
    tr = imu.trayectoria_ejemplo()
    dt, n = 0.01, 100
    ws, accs = imu.simular_imu(rng, tr, 0.0, n, dt)
    sa, sg = 0.05, 0.01
    S = np.diag([sa**2] * 3 + [sg**2] * 3)
    pasos = np.arange(10, n + 1, 10)
    pred, mc = [], []
    for m in pasos:
        pre = imu.preintegrar(ws[:m], accs[:m], dt, S)
        pred.append(np.sqrt(np.diag(pre.P)))
        ds = []
        for _ in range(200):
            w2 = ws[:m] + sg * rng.normal(size=(m, 3))
            a2 = accs[:m] + sa * rng.normal(size=(m, 3))
            ds.append(se23.minus(imu.preintegrar(w2, a2, dt, 0 * S).dX, pre.dX))
        mc.append(np.std(ds, axis=0))
    pred, mc = np.array(pred), np.array(mc)
    t = pasos * dt
    for idx, col, nom in ((0, "azul", "$\\rho_x$"), (3, "naranja", "$\\nu_x$"), (6, "aqua", "$\\theta_x$")):
        ax.plot(t, pred[:, idx], color=C[col], label=f"{nom} predicha")
        ax.plot(t, mc[:, idx], "o", color=C[col], ms=4, mfc="white", label=f"{nom} Monte Carlo")
    ax.set_yscale("log")
    ax.set_xlabel("tiempo de preintegración [s]"); ax.set_ylabel("desviación típica")
    ax.legend(fontsize=7.5, ncol=2)
    ax.set_title("(b) covarianza preintegrada frente a Monte Carlo")
    guardar(fig, "10_preintegracion")


# ---------------------------------------------------------------------------------------------
# 11. Filtro complementario
# ---------------------------------------------------------------------------------------------


def fig_11():
    rng = np.random.default_rng(11)
    tr = imu.trayectoria_ejemplo()
    dt, n = 0.01, 3000
    ts = (np.arange(n) + 0.5) * dt
    b = np.array([0.02, -0.03, 0.01])
    gy = np.array([tr.omega(t) for t in ts]) + b + 0.005 * rng.normal(size=(n, 3))
    Rs = [so3.Exp(tr.theta(k * dt)) for k in range(n + 1)]
    v0 = np.array([[0, 0, 1.0], [0.6, 0, 0.8]])
    vs = np.array([[Rs[k].T @ v + 0.02 * rng.normal(size=3) for v in v0] for k in range(n)])
    R0 = so3.Exp([2.0, 0.5, -0.3]) @ Rs[0]
    kI = 0.3
    Re, be = ob.filtrar(gy, vs, v0, dt, kP=1.0, kI=kI, R0=R0)
    Rg = [R0]
    for w in gy:
        Rg.append(Rg[-1] @ so3.Exp(w * dt))
    t = np.arange(n + 1) * dt
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
    ax = axs[0]
    ax.plot(t, np.degrees([ob.angulo_error(a, c) for a, c in zip(Re, Rs)]), color=C["azul"], label="complementario")
    ax.plot(t, np.degrees([ob.angulo_error(a, c) for a, c in zip(Rg, Rs)]), color=C["naranja"], label="solo giróscopo")
    ax.set_yscale("log")
    ax.set_xlabel("t [s]"); ax.set_ylabel("error [°]")
    ax.legend()
    ax.set_title("(a) error de actitud")
    ax = axs[1]
    ax.semilogy(t, [ob.lyapunov(a, c, bb, b, kI) for a, c, bb in zip(Re, Rs, be)], color=C["aqua"])
    ax.set_xlabel("t [s]"); ax.set_title("(b) función de Lyapunov $V$")
    ax = axs[2]
    for k, col in enumerate(("rojo", "verde", "azul")):
        ax.plot(t, be[:, k], color=C[col], label=f"$\\hat b_{'xyz'[k]}$")
        ax.axhline(b[k], color=C[col], ls="--", lw=1)
    ax.set_xlabel("t [s]"); ax.set_ylabel("rad/s")
    ax.legend()
    ax.set_title("(c) sesgo del giróscopo")
    guardar(fig, "11_observador")


# ---------------------------------------------------------------------------------------------
# 12. Mapa de objetos
# ---------------------------------------------------------------------------------------------


def fig_12():
    fig, ax = lienzo(10, 4.6, (0, 10), (0, 4.6))
    caja(ax, 1.6, 3.7, 2.6, 0.8, "error a la derecha $\\delta$\n$X = \\hat X\\,\\mathrm{Exp}(\\delta)$", "azul", fs=9)
    caja(ax, 1.6, 1.4, 2.6, 0.8, "error a la izquierda $\\xi$\n$X = \\mathrm{Exp}(\\xi)\\,\\hat X$", "aqua", fs=9)
    flecha(ax, (1.6, 3.25), (1.6, 1.85), texto="$\\xi = \\mathrm{Ad}_{\\hat X}\\delta$", off=(0.8, 0))
    caja(ax, 5.0, 3.7, 2.6, 0.8, "ESKF\n$F = \\mathrm{Ad}_{\\mathrm{Exp}(u)}^{-1}$", "azul", fs=9)
    caja(ax, 5.0, 1.4, 2.6, 0.8, "RIEKF\n$F = I$, $H$ constante", "aqua", fs=9)
    caja(ax, 8.4, 3.7, 2.6, 0.8, "pose graph\n$r = \\mathrm{Log}(Z^{-1}X_i^{-1}X_j)$", "naranja", fs=9)
    caja(ax, 8.4, 1.4, 2.6, 0.8, "preintegración\n$\\delta' = \\mathrm{Ad}_{\\Upsilon^{-1}}F\\delta + B\\eta$", "naranja", fs=9)
    flecha(ax, (2.9, 3.7), (3.7, 3.7)); flecha(ax, (2.9, 1.4), (3.7, 1.4))
    flecha(ax, (6.3, 3.7), (7.1, 3.7))
    flecha(ax, (6.3, 1.4), (7.1, 1.4))
    ax.text(5, 2.55, "misma $\\mathrm{Ad}$ y mismos $J_r$, $J_l$ de la Fase 1", ha="center", fontsize=9, color=C["texto_sec"])
    ax.text(5, 0.35, "afín en el grupo  ⟹  propagación del error lineal y exacta", ha="center", fontsize=9.5,
            color=C["texto_sec"])
    guardar(fig, "12_mapa")


# ---------------------------------------------------------------------------------------------
# 13. Lecturas
# ---------------------------------------------------------------------------------------------


def fig_13():
    refs = [
        "Solà (2017)",
        "Solà et al. (2018)",
        "Barrau y Bonnabel (2017)",
        "Barrau y Bonnabel (2015)",
        "Barrau y Bonnabel (2018)",
        "Isidori (1995)",
        "Bar-Shalom et al. (2001)",
        "Dellaert y Kaess (2017)",
        "Absil et al. (2008)",
        "Madsen et al. (2004)",
        "Barfoot (2024)",
        "Forster et al. (2017)",
        "Lupton y Sukkarieh (2012)",
        "Brossard et al. (2022)",
        "Mahony et al. (2008)",
    ]
    # 2 = principal, 1 = complementaria; columnas §1..§11
    M = np.zeros((len(refs), 11), dtype=int)
    tabla = {
        0: {1: 2}, 1: {2: 2}, 2: {3: 2, 4: 2, 5: 1, 9: 2}, 3: {4: 2}, 4: {3: 1, 4: 1},
        5: {5: 2}, 6: {6: 2}, 7: {7: 2, 8: 2}, 8: {7: 1}, 9: {7: 1}, 10: {1: 1, 2: 1, 8: 1, 10: 1},
        11: {10: 2}, 12: {10: 1}, 13: {9: 1, 10: 1}, 14: {11: 2},
    }
    for r, d in tabla.items():
        for s, v in d.items():
            M[r, s - 1] = v
    fig, ax = plt.subplots(figsize=(8.5, 5.8))
    for r, fila in enumerate(M):
        for s, v in enumerate(fila):
            if v == 2:
                ax.plot(s, r, "o", color=C["azul"], ms=10)
            elif v == 1:
                ax.plot(s, r, "o", mfc="white", mec=C["azul"], mew=1.8, ms=9)
    ax.set_yticks(range(len(refs)), refs)
    ax.set_xticks(range(11), [f"§{i}" for i in range(1, 12)])
    ax.invert_yaxis()
    ax.set_xlim(-0.6, 10.6)
    ax.plot([], [], "o", color=C["azul"], label="lectura principal")
    ax.plot([], [], "o", mfc="white", mec=C["azul"], mew=1.8, label="complementaria")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=2)
    ax.set_title("Qué leer para cada sección de la teoría")
    guardar(fig, "13_lecturas")


FIGURAS = [fig_00, fig_01, fig_02, fig_03, fig_04, fig_05, fig_06, fig_07, fig_08, fig_09, fig_10, fig_11,
           fig_12, fig_13]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--png", type=Path, default=None, help="carpeta para copias PNG de revisión")
    ap.add_argument("--solo", type=str, default=None, help="generar solo las figuras indicadas (p. ej. 01,04)")
    args = ap.parse_args()
    if args.png is not None:
        args.png.mkdir(parents=True, exist_ok=True)
        PNG_DIR = args.png
    sel = None if args.solo is None else {int(s) for s in args.solo.split(",")}
    for k, f in enumerate(FIGURAS):
        if sel is None or k in sel:
            f()
            print("ok", f.__name__)
