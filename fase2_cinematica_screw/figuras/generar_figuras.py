"""Genera los diagramas de la teoría de la Fase 2 (SVG) a partir de lielib.

Uso (desde la raíz del repositorio):

    pixi run python fase2_cinematica_screw/figuras/generar_figuras.py [--png DIR]

Con ``--png DIR`` guarda además una copia PNG de cada figura en DIR (útil para revisarlas).

Convenciones: twists 𝒱 = (v, ω) y ejes 𝒮 = (v, ω), traslación primero; wrenches ℱ = (f, m).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Polygon  # noqa: E402

from lielib import poe, se3, so3  # noqa: E402
from lielib.utils import COLORES as C  # noqa: E402
from lielib.utils import estilo_figuras  # noqa: E402

OUT = Path(__file__).resolve().parent
PNG_DIR: Path | None = None
L3 = np.array([1.0, 0.8, 0.5])  # longitudes del brazo plano 3R
M3, S3 = poe.planar_3r(L3)
B3 = poe.body_screws(M3, S3)
M6, S6 = poe.screws_from_dh(poe.DH_6R)
B6 = poe.body_screws(M6, S6)
COL_ART = ["azul", "naranja", "aqua", "amarillo", "magenta", "violeta"]

estilo_figuras()
plt.rcParams.update({"mathtext.fontset": "stix", "svg.hashsalt": "curso-lie-f2", "font.size": 10})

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


def apagar(ax):
    ax.set_axis_off()
    ax.set_aspect("equal")


def caja(ax, x, y, w, h, texto, color, fs=10, alpha="18"):
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y - h / 2), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.12",
            fc=C[color] + alpha, ec=C[color], lw=1.6,
        )
    )
    ax.text(x, y, texto, ha="center", va="center", fontsize=fs, color=C["texto"], linespacing=1.5)


def flecha(ax, p, q, color="texto_sec", texto=None, curv=0.0, off=(0, 0), fs=9, lw=1.5, estilo="-|>",
           shrink=4, ha="center", ls="-"):
    ax.annotate(
        "", xy=q, xytext=p,
        arrowprops=dict(arrowstyle=estilo, color=C[color], lw=lw, shrinkA=shrink, shrinkB=shrink,
                        connectionstyle=f"arc3,rad={curv}", mutation_scale=12, linestyle=ls),
    )
    if texto:
        m = (np.asarray(p) + np.asarray(q)) / 2 + np.asarray(off)
        ax.text(m[0], m[1], texto, ha=ha, va="center", fontsize=fs, color=C["texto"])


def marco2d(ax, o, ang, L=0.35, color="texto", etiqueta=None, off=(-0.08, -0.08)):
    o = np.asarray(o, dtype=float)
    ex = np.array([np.cos(ang), np.sin(ang)])
    ey = np.array([-np.sin(ang), np.cos(ang)])
    flecha(ax, o, o + L * ex, color, shrink=0, lw=1.8)
    flecha(ax, o, o + 0.7 * L * ey, color, shrink=0, lw=1.0)
    if etiqueta:
        ax.text(o[0] + off[0], o[1] + off[1], etiqueta, ha="right", va="top", fontsize=10)


def brazo_plano(ax, theta, color="azul", alpha=1.0, lw=3, base=True, herramienta=True):
    P = poe.planar_joint_points(L3, theta)
    ax.plot(P[:, 0], P[:, 1], "-", color=C[color], lw=lw, alpha=alpha, solid_capstyle="round")
    ax.plot(P[:-1, 0], P[:-1, 1], "o", ms=7, mfc="white", mec=C[color], mew=1.8, alpha=alpha)
    if herramienta:
        ax.plot(*P[-1], "s", ms=5, color=C[color], alpha=alpha)
    if base:
        ax.add_patch(Polygon([[-0.12, -0.12], [0.12, -0.12], [0, 0]], closed=True, fc=C["texto_sec"], ec="none"))
    return P


def triada(ax, T, L=0.12, lw=1.6, alpha=1.0, cols=("rojo", "verde", "azul")):
    o = T[:3, 3]
    for k in range(3):
        e = o + L * T[:3, k]
        ax.plot([o[0], e[0]], [o[1], e[1]], [o[2], e[2]], color=C[cols[k]], lw=lw, alpha=alpha)


def ejes3d(ax, lim, elev=22, azim=-60):
    ax.set_xlim(*lim[0]); ax.set_ylim(*lim[1]); ax.set_zlim(*lim[2])
    ax.set_box_aspect([lim[i][1] - lim[i][0] for i in range(3)])
    ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel("x [m]", labelpad=-6); ax.set_ylabel("y [m]", labelpad=-6); ax.set_zlabel("z [m]", labelpad=-6)
    ax.tick_params(labelsize=7, pad=-2)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_facecolor("white")
        a.pane.set_edgecolor(C["rejilla"])


# ---------------------------------------------------------------------------------------------
# 0. Diccionario
# ---------------------------------------------------------------------------------------------


def fig_00():
    filas = [
        (r"vector tangente $\tau \in \mathbb{R}^6$", r"twist $\mathcal{V}$, eje de tornillo $\mathcal{S}$", "§1–§2"),
        (r"velocidad local / global", r"twist del cuerpo $\mathcal{V}_b$ / espacial $\mathcal{V}_s$", "§1"),
        (r"$\mathrm{Ad}_X$", "cambio de marco de twists y ejes", "§1, §4"),
        ("(dual del álgebra)", r"wrench $\mathcal{F}$, cambia con $\mathrm{Ad}^{\top}$", "§3"),
        (r"$\mathrm{Exp}(\tau)$", "movimiento helicoidal; PoE", "§2, §4"),
        (r"$J_r$, $J_l$ de una función", r"$J_b$, $J_s$", "§6"),
        (r"$\mathrm{ad}_\tau$ (corchete)", "segunda derivada de la cinemática", "§6.5"),
        (r"$Y \ominus X$ y su jacobiano", "cinemática inversa por Newton", "§8"),
    ]
    n = len(filas)
    fig, ax = lienzo(10, 0.62 * n + 1.0, (0, 12), (-0.2, n + 0.8))
    ax.text(2.6, n + 0.35, "Fase 1 (grupos de Lie)", ha="center", fontsize=11, weight="bold", color=C["texto"])
    ax.text(7.6, n + 0.35, "Fase 2 (cinemática)", ha="center", fontsize=11, weight="bold", color=C["texto"])
    for k, (a, b, s) in enumerate(filas):
        y = n - 1 - k + 0.35
        caja(ax, 2.6, y, 4.6, 0.72, a, "azul", fs=9.5)
        caja(ax, 7.6, y, 4.6, 0.72, b, "naranja", fs=9.5, alpha="10" if k != 3 else "30")
        flecha(ax, (4.95, y), (5.25, y), "texto_sec", shrink=0)
        ax.text(10.15, y, s, ha="left", va="center", fontsize=9, color=C["texto_sec"])
    guardar(fig, "00_diccionario")


# ---------------------------------------------------------------------------------------------
# 1. Twists
# ---------------------------------------------------------------------------------------------


def fig_01():
    w = 0.6
    c = np.array([2.2, 1.2])
    cuerpo = np.array([[1.3, 0.6], [3.2, 0.7], [3.4, 1.8], [2.0, 2.1], [1.2, 1.6]])

    def vel(p):
        r = np.asarray(p) - c
        return w * np.array([-r[1], r[0]])

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
    for k, ax in enumerate(axs):
        apagar(ax)
        ax.add_patch(Polygon(cuerpo, closed=True, fc=C["azul"] + "14", ec=C["azul"], lw=1.4))
        ax.plot(*c, "o", color=C["texto"], ms=5)
        ax.text(c[0] + 0.08, c[1] + 0.1, "$c$ (centro de giro)", fontsize=9)
        ax.annotate("", xy=c + 0.3 * np.array([np.cos(2.4), np.sin(2.4)]),
                    xytext=c + 0.3 * np.array([np.cos(0.6), np.sin(0.6)]),
                    arrowprops=dict(arrowstyle="-|>", color=C["naranja"], lw=1.6, connectionstyle="arc3,rad=0.6",
                                    mutation_scale=10))
        ax.text(c[0] - 0.05, c[1] + 0.42, r"$\omega$", fontsize=11, ha="center")
        marco2d(ax, (0, 0), 0, 0.5, "texto_sec", r"$\{s\}$")
        ax.set_xlim(-0.6, 3.9); ax.set_ylim(-1.6, 2.5)
    ax = axs[0]
    for x in np.linspace(1.4, 3.2, 5):
        for y in np.linspace(0.8, 1.8, 3):
            p = np.array([x, y])
            flecha(ax, p, p + 0.5 * vel(p), "azul", shrink=0, lw=0.9)
    ax.plot([0, c[0]], [0, c[1]], ":", color=C["texto_sec"], lw=1)
    flecha(ax, (0, 0), 0.9 * vel((0, 0)), "naranja", shrink=0, lw=2.4)
    ax.text(*(0.9 * vel((0, 0)) + np.array([0.08, -0.05])),
            r"$v_s = \omega \times (0 - c)$" "\n(punto del sólido «extendido»\nque pasa por el origen)", fontsize=9,
            va="top")
    ax.set_title(r"(a) Twist espacial: $v_s$ no es la velocidad de ningún origen del cuerpo", fontsize=10)
    ax = axs[1]
    ob, ang = np.array([3.0, 0.9]), 0.5
    marco2d(ax, ob, ang, 0.45, "azul", None)
    ax.text(ob[0] + 0.05, ob[1] - 0.12, r"$\{b\}$", fontsize=10, va="top")
    flecha(ax, ob, ob + 0.9 * vel(ob), "naranja", shrink=0, lw=2.4)
    ax.plot([ob[0], c[0]], [ob[1], c[1]], ":", color=C["texto_sec"], lw=1)
    ax.text(ob[0] - 0.3, ob[1] - 0.45,
            r"$v_b = R^\top \dot t$" "\n(velocidad del origen de $\\{b\\}$\nen ejes $x_b$, $y_b$)", fontsize=9, va="top")
    ax.text(0.0, -1.3, r"$\mathcal{V}_s = \mathrm{Ad}_T\,\mathcal{V}_b$: mismo movimiento, dos marcos", fontsize=10)
    ax.set_title(r"(b) Twist del cuerpo: velocidad del origen de $\{b\}$", fontsize=10)
    plt.tight_layout()
    guardar(fig, "01_twists")


# ---------------------------------------------------------------------------------------------
# 2. Tornillos
# ---------------------------------------------------------------------------------------------


def fig_02():
    fig = plt.figure(figsize=(11, 5))
    # (a) hélice
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    q, s_hat, h = np.array([0.0, 0.0, 0.0]), np.array([0, 0, 1.0]), 0.08
    S = poe.screw_revolute(s_hat, q, h)
    X0 = se3.from_rt(so3.Exp([0.0, 0.0, 0.0]), [0.6, 0.0, 0.0])
    th = np.linspace(0, 4 * np.pi, 300)
    P = np.array([(se3.Exp(S * t) @ X0)[:3, 3] for t in th])
    ax.plot([0, 0], [0, 0], [-0.1, 1.2], color=C["texto_sec"], lw=1.5, ls="--")
    ax.plot(*P.T, color=C["naranja"], lw=1.6)
    for t in np.linspace(0, 4 * np.pi, 9):
        triada(ax, se3.Exp(S * t) @ X0, L=0.16)
    ax.text(0.05, 0.05, 1.22, r"eje $\hat s$", fontsize=9)
    ax.text(0.65, 0.0, -0.12, r"$X_0$", fontsize=9)
    ejes3d(ax, [(-0.8, 0.8), (-0.8, 0.8), (-0.1, 1.2)])
    ax.set_title(r"(a) $\mathrm{Exp}(\mathcal{S}\theta)\,X_0$, paso $h = 0{,}08$ m/rad", fontsize=10)
    # (b) Chasles
    ax = fig.add_subplot(1, 2, 2, projection="3d")
    T = se3.from_rt(so3.Exp([0.4, -0.9, 1.3]), [0.9, 0.7, 0.5])
    p = poe.screw_params(se3.Log(T))
    Sx = poe.screw_revolute(p["omega"], p["q"], p["h"])
    s = np.linspace(0, 1, 100)
    path = np.array([se3.Exp(Sx * p["magnitud"] * si)[:3, 3] for si in s])
    a = np.array([p["q"] - 1.2 * p["omega"], p["q"] + 1.2 * p["omega"]])
    ax.plot(*a.T, color=C["texto_sec"], lw=1.5, ls="--")
    ax.plot(*path.T, color=C["naranja"], lw=1.8)
    for si in np.linspace(0, 1, 6):
        triada(ax, se3.Exp(Sx * p["magnitud"] * si), L=0.18, alpha=0.35 if 0 < si < 1 else 1.0)
    ax.text(0, 0, -0.12, r"$I$", fontsize=10)
    ax.text(*(T[:3, 3] + [0.05, 0.05, 0.08]), r"$T$", fontsize=10)
    ax.text(*(a[1] + [0, 0, 0.05]), "eje de tornillo", fontsize=9)
    ax.set_title(f"(b) Chasles: $T = \\mathrm{{Exp}}(\\mathcal{{S}}\\theta)$, $h = {p['h']:.2f}$ m/rad, "
                 f"$\\theta = {p['magnitud']:.2f}$ rad", fontsize=10)
    ejes3d(ax, [(-0.6, 1.4), (-0.6, 1.4), (-0.4, 1.2)])
    plt.tight_layout()
    guardar(fig, "02_tornillos")


# ---------------------------------------------------------------------------------------------
# 3. Wrenches
# ---------------------------------------------------------------------------------------------


def fig_03():
    fig, ax = lienzo(7.5, 5.0, (-0.6, 4.6), (-1.5, 2.7))
    cuerpo = np.array([[1.0, 0.8], [3.6, 0.9], [3.8, 2.2], [1.4, 2.4]])
    ax.add_patch(Polygon(cuerpo, closed=True, fc=C["azul"] + "14", ec=C["azul"], lw=1.4))
    r = np.array([3.2, 2.1])
    f = np.array([0.2, -1.0])
    flecha(ax, r, r + 0.9 * f, "naranja", shrink=0, lw=2.6)
    ax.plot(*r, "o", color=C["naranja"], ms=5)
    ax.text(r[0] + 0.25, r[1] - 0.45, "$f$", fontsize=12)
    marco2d(ax, (0, 0), 0.0, 0.5, "texto", r"$\{a\}$")
    ob = np.array([1.6, 1.2])
    marco2d(ax, ob, 0.6, 0.45, "azul", None)
    ax.text(ob[0] - 0.05, ob[1] - 0.1, r"$\{b\}$", fontsize=10, ha="right", va="top")
    ax.plot([0, r[0]], [0, r[1]], ":", color=C["texto_sec"], lw=1.2)
    ax.plot([ob[0], r[0]], [ob[1], r[1]], ":", color=C["azul"], lw=1.2)
    ma = np.cross(np.r_[r, 0], np.r_[f, 0])[2]
    mb = np.cross(np.r_[r - ob, 0], np.r_[f, 0])[2]
    ax.text(1.0, -0.35, rf"$m_a = r \times f = {ma:.2f}$".replace(".", "{,}"), fontsize=10)
    ax.text(1.0, -0.75, rf"$m_b = (r - t_{{ab}}) \times f = {mb:.2f}$".replace(".", "{,}"), fontsize=10)
    ax.text(-0.5, -1.25, r"$\mathcal{F}_b = \mathrm{Ad}_{T_{ab}}^{\top}\,\mathcal{F}_a$:  la fuerza es la misma; "
            "el momento depende del brazo de palanca", fontsize=9.5)
    guardar(fig, "03_wrenches")


# ---------------------------------------------------------------------------------------------
# 4. PoE
# ---------------------------------------------------------------------------------------------


def fig_04():
    th = np.array([0.6, 0.8, 0.9])
    pasos = [
        (np.zeros(3), r"$M$"),
        (np.array([0, 0, th[2]]), r"$\mathrm{Exp}(\mathcal{S}_3\theta_3)\,M$"),
        (np.array([0, th[1], th[2]]), r"$\mathrm{Exp}(\mathcal{S}_2\theta_2)\mathrm{Exp}(\mathcal{S}_3\theta_3)\,M$"),
        (th, r"$\mathrm{Exp}(\mathcal{S}_1\theta_1)\cdots M = T(\theta)$"),
    ]
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.8))
    ref = poe.planar_joint_points(L3, np.zeros(3))
    for k, (ax, (t, tit)) in enumerate(zip(axs, pasos)):
        apagar(ax)
        if k > 0:
            brazo_plano(ax, pasos[k - 1][0], "texto_sec", alpha=0.35, lw=2, base=False)
        brazo_plano(ax, t, "azul")
        T = poe.fk_space(M3, S3, t)
        marco2d(ax, T[:2, 3], np.arctan2(T[1, 0], T[0, 0]), 0.3, "naranja")
        for i in range(3):
            moved = k > 0 and i >= 3 - k
            ax.plot(*ref[i], "+", color=C["texto_sec"], ms=10, mew=1.2)
            if k == 0:
                ax.text(ref[i][0], ref[i][1] - 0.18, rf"$\mathcal{{S}}_{i + 1}$", ha="center", va="top", fontsize=10)
            del moved
        ax.set_xlim(-0.4, 2.6); ax.set_ylim(-0.6, 2.2)
        ax.set_title(tit, fontsize=9.5)
    axs[0].text(1.2, 1.5, "+ : ejes en la\nconfiguración de\nreferencia", fontsize=8.5, color=C["texto_sec"], ha="center")
    plt.tight_layout()
    guardar(fig, "04_poe")


# ---------------------------------------------------------------------------------------------
# 5. DH frente a PoE
# ---------------------------------------------------------------------------------------------


def fig_05():
    fig = plt.figure(figsize=(11, 5.2))
    lim = [(-0.4, 0.8), (-0.6, 0.6), (0.0, 1.2)]
    # (a) referencia con ejes de tornillo
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    P = poe.joint_origins_from_dh(poe.DH_6R, np.zeros(6))
    ax.plot(*P.T, "-o", color=C["texto_sec"], lw=3, ms=4)
    for i, Si in enumerate(S6):
        p = poe.screw_params(Si)
        # punto del eje próximo al robot: proyección del origen DH correspondiente
        o = P[i] + (np.array([0, 0, 0.2]) if i == 0 else 0)
        q = p["q"] + ((o - p["q"]) @ p["omega"]) * p["omega"]
        seg = np.array([q - 0.22 * p["omega"], q + 0.22 * p["omega"]])
        ax.plot(*seg.T, color=C[COL_ART[i]], lw=2.4)
        ax.text(*(seg[1] + [0.02, 0.02, 0.02]), rf"$\mathcal{{S}}_{i + 1}$", fontsize=9, color=C["texto"])
    triada(ax, M6, L=0.12)
    ax.text(*(M6[:3, 3] + [0.03, 0, -0.08]), "$M$", fontsize=10)
    ejes3d(ax, lim)
    ax.set_title("(a) PoE: $M$ y seis ejes de tornillo", fontsize=10)
    # (b) configuración cualquiera con los marcos DH
    ax = fig.add_subplot(1, 2, 2, projection="3d")
    th = np.array([0.5, -0.4, 0.6, 0.8, 0.9, 0.3])
    F = poe.dh_frames(poe.DH_6R, th)
    P = np.array([Fi[:3, 3] for Fi in F])
    ax.plot(*P.T, "-o", color=C["texto_sec"], lw=3, ms=4)
    for i, Fi in enumerate(F):
        triada(ax, Fi, L=0.09, lw=1.3)
    T = poe.fk_space(M6, S6, th)
    ax.scatter(*T[:3, 3], s=120, facecolors="none", edgecolors=C["texto"], linewidths=1.5)
    err = np.abs(T - F[-1]).max()
    ax.text(*(T[:3, 3] + [0.04, 0.0, 0.05]), f"PoE = DH\n(error {err:.0e})", fontsize=8.5)
    ejes3d(ax, lim)
    ax.set_title(r"(b) DH: un marco por eslabón ($x$ rojo, $y$ verde, $z$ azul)", fontsize=10)
    plt.tight_layout()
    guardar(fig, "05_dh_poe")


# ---------------------------------------------------------------------------------------------
# 6. Jacobianos
# ---------------------------------------------------------------------------------------------


def fig_06():
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
    ax = axs[0]
    apagar(ax)
    th = np.array([0.5, 0.6, 0.7])
    P = brazo_plano(ax, th, "texto_sec", lw=2.5)
    p = P[-1]
    tot = np.zeros(2)
    for i in range(3):
        r = p - P[i]
        v = 0.45 * np.array([-r[1], r[0]])
        tot += v
        ax.plot([P[i][0], p[0]], [P[i][1], p[1]], ":", color=C[COL_ART[i]], lw=1.2)
        flecha(ax, p, p + v, COL_ART[i], shrink=0, lw=2.2)
        u = v / np.linalg.norm(v)
        ax.text(*(p + v + 0.1 * u), f"{i + 1}", fontsize=10, ha="center", va="center", weight="bold")
    flecha(ax, p, p + tot, "texto", shrink=0, lw=1.6, ls="--")
    ax.text(*(p + tot + np.array([0.0, 0.1])), "suma", fontsize=9, ha="center")
    ax.text(1.0, 0.1, r"$i$: aportación de la articulación $i$ con $\dot\theta_i = 1$", fontsize=9)
    ax.set_xlim(-0.6, 2.2); ax.set_ylim(-0.3, 2.6)
    ax.set_title(r"(a) Columnas de $J$: $\omega_i \times (p - q_i)$ en la herramienta", fontsize=10)
    ax = axs[1]
    rng = np.random.default_rng(4)
    th6 = rng.uniform(-2, 2, 6)
    H = poe.jacobian_space_derivative(S6, th6)
    J0 = poe.jacobian_space(S6, th6)
    hs = np.logspace(-1, -5, 25)
    e0, e1 = [], []
    for h in hs:
        a, b = 0.0, 0.0
        for i in range(6):
            d = np.zeros(6); d[i] = h
            Jh = poe.jacobian_space(S6, th6 + d)
            a = max(a, np.abs(Jh - J0).max())
            b = max(b, np.abs(Jh - J0 - h * H[:, :, i]).max())
        e0.append(a); e1.append(b)
    ax.loglog(hs, e0, color=C["naranja"], label=r"orden 0: $J_s(\theta + h e_i) \approx J_s(\theta)$")
    ax.loglog(hs, e1, color=C["azul"], label=r"orden 1 con $\partial J_{s,j}/\partial\theta_i = [J_{s,i}, J_{s,j}]$")
    ax.loglog(hs, 0.3 * hs, ":", color=C["texto_sec"], lw=1)
    ax.loglog(hs, 0.3 * hs**2, ":", color=C["texto_sec"], lw=1)
    ax.text(hs[3], 0.3 * hs[3] * 1.6, "pendiente 1", fontsize=8.5, color=C["texto_sec"])
    ax.text(hs[3], 0.3 * hs[3] ** 2 / 4, "pendiente 2", fontsize=8.5, color=C["texto_sec"], va="top")
    ax.set_xlabel("$h$"); ax.set_ylabel("error máximo")
    ax.legend(loc="upper left", fontsize=8.5)
    ax.set_title("(b) Brazo 6R: la derivada del jacobiano es un corchete", fontsize=10)
    plt.tight_layout()
    guardar(fig, "06_jacobianos")


# ---------------------------------------------------------------------------------------------
# 7. Manipulabilidad
# ---------------------------------------------------------------------------------------------


def _jv_plano(th):
    T = poe.fk_space(M3, S3, th)
    return poe.tool_point_velocity_jacobian(poe.jacobian_body(B3, th), T)[:2], T


def fig_07():
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw={"width_ratios": [1.1, 1]})
    ax = axs[0]
    apagar(ax)
    configs = [1.8, 1.1, 0.55, 0.12]
    for k, t2 in enumerate(configs):
        th = np.array([0.2 + 0.15 * k, t2, 0.0])
        col = COL_ART[k]
        brazo_plano(ax, th, col, alpha=0.55, lw=2, base=(k == 0))
        Jv, T = _jv_plano(th)
        m = poe.manipulability(Jv)
        a = np.linspace(0, 2 * np.pi, 120)
        E = (m["direcciones"] @ np.diag(m["semiejes"]) @ np.vstack([np.cos(a), np.sin(a)])) * 0.22
        ax.plot(T[0, 3] + E[0], T[1, 3] + E[1], color=C[col], lw=2,
                label=rf"$\theta_2 = {t2:.2f}$".replace(".", "{,}"))
    ax.legend(loc="lower right", fontsize=8.5)
    ax.set_xlim(-0.4, 2.9); ax.set_ylim(-0.4, 2.2)
    ax.set_title("(a) Elipses de velocidad de la herramienta ($\\theta_3 = 0$)", fontsize=10)
    ax = axs[1]
    t2s = np.linspace(-np.pi, np.pi, 400)
    mu = [poe.manipulability(_jv_plano(np.array([0.3, t, 0.0]))[0])["mu"] for t in t2s]
    ax.plot(t2s, mu, color=C["azul"])
    for x, lab in ((0, "estirado"), (-np.pi, "plegado"), (np.pi, "plegado")):
        ax.axvline(x, color=C["texto_sec"], lw=1, ls=":")
        ax.text(x + (0.08 if x <= 0 else -0.08), max(mu) * 0.95, lab, fontsize=8.5,
                ha="left" if x <= 0 else "right", va="top", color=C["texto_sec"])
    ax.set_xlabel(r"$\theta_2$ [rad]"); ax.set_ylabel(r"$\mu_3 = \sqrt{\det(J_v J_v^{\top})}$")
    ax.set_xlim(-np.pi, np.pi)
    ax.set_title(r"(b) Manipulabilidad del bloque lineal", fontsize=10)
    plt.tight_layout()
    guardar(fig, "07_manipulabilidad")


# ---------------------------------------------------------------------------------------------
# 8. Cinemática inversa
# ---------------------------------------------------------------------------------------------


def fig_08():
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
    ax = axs[0]
    rng = np.random.default_rng(11)
    th_star = rng.uniform(-1.5, 1.5, 6)
    th0 = th_star + 0.5 * rng.normal(size=6)
    Td = poe.fk_space(M6, S6, th_star)
    curvas = [
        (dict(exacto=False), "azul", "o-", 7, r"Newton (Lynch & Park): $J_b^{+} r$"),
        (dict(exacto=True), "naranja", "s--", 4, r"Newton exacto: $(J_l^{-1}(r) J_b)^{+} r$"),
        (dict(amortiguamiento=0.08), "aqua", "^-", 4, r"amortiguado, $\lambda = 0{,}08$"),
    ]
    for kw, col, fmt, ms, lab in curvas:
        _, hist, _ = poe.ik_newton(M6, B6, Td, th0, tol=1e-15, max_iter=25, **kw)
        ax.semilogy(range(len(hist)), np.maximum(hist, 1e-16), fmt, color=C[col], ms=ms, label=lab,
                    mfc="white" if fmt.startswith("o") else C[col])
    ax.set_xlabel("iteración"); ax.set_ylabel(r"$\|r\| = \|\mathrm{Log}(T(\theta)^{-1}T_d)\|$")
    ax.set_ylim(1e-16, 10)
    ax.legend(fontsize=8.5)
    ax.set_title("(a) Brazo 6R: convergencia desde la misma semilla", fontsize=10)
    ax = axs[1]
    apagar(ax)
    th_obj = np.array([1.3, -1.1, 1.2])
    Td3 = poe.fk_space(M3, S3, th_obj)
    th = np.array([0.1, 0.4, 0.3])
    hist_th = [th.copy()]
    for _ in range(6):
        r = se3.minus(Td3, poe.fk_space(M3, S3, th))
        th = th + np.linalg.pinv(poe.jacobian_body(B3, th)) @ r
        hist_th.append(th.copy())
    n = len(hist_th)
    for k, t in enumerate(hist_th):
        brazo_plano(ax, t, "azul", alpha=0.15 + 0.85 * k / (n - 1), lw=2, base=(k == 0))
    marco2d(ax, Td3[:2, 3], np.arctan2(Td3[1, 0], Td3[0, 0]), 0.3, "naranja")
    ax.text(Td3[0, 3] + 0.1, Td3[1, 3] + 0.12, "$T_d$", fontsize=11)
    ax.text(1.9, 0.6, "iteración 0", fontsize=9, color=C["texto_sec"])
    ax.set_xlim(-1.2, 2.6); ax.set_ylim(-0.4, 2.2)
    ax.set_title("(b) Brazo 3R: iteraciones de Newton (más oscuro = más tarde)", fontsize=10)
    plt.tight_layout()
    guardar(fig, "08_ik")


# ---------------------------------------------------------------------------------------------
# 9. Mapa espacial / cuerpo
# ---------------------------------------------------------------------------------------------


def fig_09():
    fig, ax = lienzo(9, 5.0, (0, 12), (0, 6.6))
    ax.text(2.5, 6.25, r"marco espacial $\{s\}$", ha="center", fontsize=11, weight="bold")
    ax.text(9.5, 6.25, r"marco del cuerpo $\{b\}$", ha="center", fontsize=11, weight="bold")
    filas = [
        (r"$\mathcal{V}_s$", r"$\mathcal{V}_b$", r"$\mathrm{Ad}_T$", False),
        (r"$\mathcal{S}_i$", r"$\mathcal{B}_i$", r"$\mathrm{Ad}_M$", False),
        (r"$J_s$", r"$J_b$", r"$\mathrm{Ad}_T$", False),
        (r"$\mathcal{F}_s$", r"$\mathcal{F}_b$", r"$\mathrm{Ad}_T^{\top}$", True),
    ]
    for k, (a, b, op, dual) in enumerate(filas):
        y = 5.2 - 1.3 * k
        col = "naranja" if dual else "azul"
        caja(ax, 2.5, y, 2.4, 0.85, a, col, fs=12)
        caja(ax, 9.5, y, 2.4, 0.85, b, col, fs=12)
        if dual:
            flecha(ax, (3.8, y), (8.2, y), "texto_sec", op, off=(0, 0.3), fs=11)
        else:
            flecha(ax, (8.2, y), (3.8, y), "texto_sec", op, off=(0, 0.3), fs=11)
    ax.text(6.0, 0.25, "azul: álgebra (twists, ejes, jacobianos)   ·   naranja: dual (wrenches)",
            ha="center", fontsize=9, color=C["texto_sec"])
    guardar(fig, "09_mapa")


# ---------------------------------------------------------------------------------------------
# 10. Lecturas
# ---------------------------------------------------------------------------------------------


def fig_10():
    refs = ["Lynch & Park, cap. 3", "Lynch & Park, cap. 4 y ap. C", "Lynch & Park, cap. 5",
            "Lynch & Park, §6.2 y cap. 8", "Murray, Li & Sastry, cap. 2", "Murray, Li & Sastry, cap. 3",
            "Murray, Li & Sastry, ap. A", "Brockett (1984)", "Solà et al. (2018)"]
    tabla = {
        0: [1, 0, 0, 0, 0, 0, 1, 0, 1], 1: [2, 0, 0, 0, 1, 0, 0, 0, 0], 2: [2, 0, 0, 0, 1, 0, 0, 0, 0],
        3: [2, 0, 0, 0, 1, 0, 0, 0, 0], 4: [0, 2, 0, 0, 0, 1, 0, 1, 0], 5: [0, 2, 0, 0, 0, 0, 0, 0, 0],
        6: [0, 0, 2, 1, 0, 1, 0, 0, 1], 7: [0, 0, 2, 0, 0, 0, 0, 0, 0], 8: [0, 0, 0, 2, 0, 1, 0, 0, 1],
    }
    fig, ax = plt.subplots(figsize=(9, 3.8))
    for s, fila in tabla.items():
        for r, v in enumerate(fila):
            if v == 2:
                ax.plot(s, r, "o", color=C["azul"], ms=10)
            elif v == 1:
                ax.plot(s, r, "o", mfc="white", mec=C["azul"], mew=1.8, ms=9)
    ax.set_yticks(range(len(refs)), refs)
    ax.set_xticks(range(9), [f"§{i}" for i in range(9)])
    ax.invert_yaxis()
    ax.set_xlim(-0.6, 8.6)
    ax.grid(True, axis="both")
    ax.plot([], [], "o", color=C["azul"], label="lectura principal")
    ax.plot([], [], "o", mfc="white", mec=C["azul"], mew=1.8, label="complementaria")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2)
    ax.set_title("Qué leer para cada sección de la teoría")
    guardar(fig, "10_lecturas")


FIGURAS = [fig_00, fig_01, fig_02, fig_03, fig_04, fig_05, fig_06, fig_07, fig_08, fig_09, fig_10]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--png", type=Path, default=None, help="carpeta para copias PNG de revisión")
    args = ap.parse_args()
    if args.png is not None:
        args.png.mkdir(parents=True, exist_ok=True)
        PNG_DIR = args.png
    for f in FIGURAS:
        f()
        print("ok", f.__name__)
