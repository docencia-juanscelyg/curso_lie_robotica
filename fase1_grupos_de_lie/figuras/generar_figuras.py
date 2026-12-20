"""Genera los diagramas de la teoría de la Fase 1 (SVG) a partir de lielib.

Uso (desde la raíz del repositorio):

    pixi run python fase1_grupos_de_lie/figuras/generar_figuras.py [--png DIR]

Con ``--png DIR`` guarda además una copia PNG de cada figura en DIR (útil para revisarlas).

Convenciones: perturbación por la derecha, X ⊕ τ = X·Exp(τ); SE(2): τ = (ρx, ρy, θ).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

from lielib import se2, so3  # noqa: E402
from lielib.utils import COLORES as C  # noqa: E402
from lielib.utils import covariance_ellipse, estilo_figuras, mass_region_2d, plot_pose_se2  # noqa: E402

OUT = Path(__file__).resolve().parent
PNG_DIR: Path | None = None

estilo_figuras()
plt.rcParams.update({"mathtext.fontset": "stix", "svg.hashsalt": "curso-lie", "font.size": 10})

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
           shrink=4, ha="center"):
    ax.annotate(
        "", xy=q, xytext=p,
        arrowprops=dict(arrowstyle=estilo, color=C[color], lw=lw, shrinkA=shrink, shrinkB=shrink,
                        connectionstyle=f"arc3,rad={curv}", mutation_scale=12),
    )
    if texto:
        m = (np.asarray(p) + np.asarray(q)) / 2 + np.asarray(off)
        ax.text(m[0], m[1], texto, ha=ha, va="center", fontsize=fs, color=C["texto"])


def ejes_mundo(ax, o=(0, 0), L=0.5, etiqueta="W"):
    o = np.asarray(o, dtype=float)
    flecha(ax, o, o + [L, 0], "texto_sec", shrink=0, lw=1.2)
    flecha(ax, o, o + [0, L], "texto_sec", shrink=0, lw=1.2)
    ax.text(o[0] - 0.08, o[1] - 0.08, etiqueta, ha="right", va="top", fontsize=9, color=C["texto_sec"])


def marco(ax, X, L=0.4, color="azul", etiqueta=None, fs=9):
    """Dibuja el marco de una pose de SE(2): eje x_b con flecha llena e y_b más fino."""
    X = np.asarray(X)
    o, xb, yb = X[:2, 2], X[:2, 0], X[:2, 1]
    flecha(ax, o, o + L * xb, color, shrink=0, lw=2)
    flecha(ax, o, o + 0.6 * L * yb, color, shrink=0, lw=1)
    ax.plot(*o, "o", color=C[color], ms=4)
    if etiqueta:
        ax.text(o[0] - 0.06, o[1] - 0.06, etiqueta, ha="right", va="top", fontsize=fs, color=C["texto"])


def matriz(ax, x, y, filas, dx=0.75, dy=0.5, fs=11, pre=None):
    """Escribe una matriz con corchetes centrada en (x, y); las entradas son mathtext."""
    n, m = len(filas), len(filas[0])
    x0 = x - (m - 1) * dx / 2
    y0 = y + (n - 1) * dy / 2
    for i, fila in enumerate(filas):
        for j, e in enumerate(fila):
            ax.text(x0 + j * dx, y0 - i * dy, e, ha="center", va="center", fontsize=fs)
    w, h = (m - 1) * dx / 2 + 0.45 * dx, (n - 1) * dy / 2 + 0.4 * dy
    for sg in (-1, 1):
        xb = x + sg * w
        ax.plot([xb + sg * -0.12, xb, xb, xb + sg * -0.12], [y - h, y - h, y + h, y + h], color=C["texto"], lw=1)
    if pre:
        ax.text(x - w - 0.15, y, pre, ha="right", va="center", fontsize=fs)


def circulo(ax, r=1.0, color="texto_sec", lw=1.2, **kw):
    a = np.linspace(0, 2 * np.pi, 300)
    ax.plot(r * np.cos(a), r * np.sin(a), color=C[color], lw=lw, **kw)


def odometria(M, n_pasos, d, sig, rng):
    """Monte Carlo de la odometría del notebook 02 (posiciones finales y poses)."""
    S_u = np.diag(np.square(sig))
    L = np.linalg.cholesky(S_u)
    X = np.repeat(np.eye(3)[None], M, axis=0)
    for _ in range(n_pasos):
        u = np.array([d, 0.0, 0.0]) + rng.normal(size=(M, 3)) @ L.T
        X = X @ np.array([se2.Exp(ui) for ui in u])
    Xb, S = np.eye(3), np.zeros((3, 3))
    A, J = se2.Ad(se2.inverse(se2.Exp([d, 0, 0]))), se2.Jr([d, 0, 0])
    for _ in range(n_pasos):
        S = A @ S @ A.T + J @ S_u @ J.T
        Xb = Xb @ se2.Exp([d, 0, 0])
    return X, Xb, S


# ---------------------------------------------------------------------------------------------
# 0. Dos álgebras de Lie
# ---------------------------------------------------------------------------------------------


def fig_00():
    fig, ax = lienzo(9, 4.6, (0, 10), (0, 5.2))
    caja(ax, 2.4, 3.6, 4.2, 2.6,
         "Campos vectoriales\n(control no lineal)\n"
         r"$[f,g] = \frac{\partial g}{\partial x}f - \frac{\partial f}{\partial x}g$" "\n"
         r"$L_f h,\ \ \mathrm{ad}_f\, g$" "\n"
         "involutividad · Chow–Rashevskii", "naranja")
    caja(ax, 7.6, 3.6, 4.2, 2.6,
         "Grupos de Lie matriciales\n(estimación)\n"
         r"$[A,B] = AB - BA$" "\n"
         r"$\mathrm{Exp},\ \mathrm{Log},\ \mathrm{Ad}_X,\ J_r,\ J_l$" "\n"
         "covarianzas en el tangente", "azul")
    caja(ax, 5.0, 0.95, 5.6, 1.3,
         "Puente (§12): campos invariantes por la izquierda\n"
         r"$\tilde A(X) = XA, \qquad [\tilde A, \tilde B] = \widetilde{[A,B]}$"
         "\nEjemplo: el uniciclo en $SE(2)$", "aqua")
    flecha(ax, (2.6, 2.25), (3.9, 1.65), "texto_sec")
    flecha(ax, (7.4, 2.25), (6.1, 1.65), "texto_sec")
    guardar(fig, "00_dos_algebras")


# ---------------------------------------------------------------------------------------------
# 1. Motivación
# ---------------------------------------------------------------------------------------------


def fig_01():
    fig, axs = plt.subplots(1, 3, figsize=(12, 4), gridspec_kw={"width_ratios": [1, 1, 0.8]})
    # (a) promediar ángulos
    ax = axs[0]
    apagar(ax)
    circulo(ax)
    for g in (179, -179):
        a = np.deg2rad(g)
        ax.plot(np.cos(a), np.sin(a), "o", color=C["azul"], ms=7)
        ax.text(1.12 * np.cos(a) - 0.05, 1.12 * np.sin(a) + (0.12 if g > 0 else -0.12), f"{g}°",
                ha="right", va="center", fontsize=9)
    ax.plot(1, 0, "X", color=C["naranja"], ms=9)
    ax.text(1.12, 0.12, "media aritmética\n0°", ha="left", va="bottom", fontsize=9, color=C["texto"])
    ax.plot(-1, 0, "o", mfc="none", mec=C["aqua"], mew=2, ms=13)
    ax.text(-1.2, -0.35, "media en el\ntangente: 180°", ha="center", va="top", fontsize=9)
    ax.set_xlim(-1.9, 2.1); ax.set_ylim(-1.5, 1.5)
    ax.set_title("(a) Promediar orientaciones")
    # (b) componer movimientos
    ax = axs[1]
    apagar(ax)
    ejes_mundo(ax, L=0.4)
    X1 = se2.from_xytheta(1, 0, 0)
    X2 = X1 @ se2.from_xytheta(0, 0, np.pi / 2)
    X3 = X2 @ se2.from_xytheta(1, 0, 0)
    ax.plot([0, 1, 1], [0, 0, 1], color=C["azul"])
    for X in (X2, X3):
        marco(ax, X, 0.3, "azul")
    ax.plot([0, 2], [0, 0], color=C["naranja"], ls="--")
    marco(ax, se2.from_xytheta(2, 0, np.pi / 2), 0.3, "naranja")
    ax.text(1.15, 1.0, "real: (1, 1, 90°)", fontsize=9, color=C["texto"], ha="left", va="center")
    ax.text(2.0, -0.25, "suma de incrementos:\n(2, 0, 90°)", fontsize=9, ha="center", va="top")
    ax.set_xlim(-0.4, 2.6); ax.set_ylim(-0.9, 1.6)
    ax.set_title("(b) Componer movimientos")
    # (c) banana
    ax = axs[2]
    rng = np.random.default_rng(3)
    X, Xb, S = odometria(1500, 50, 0.2, [0.01, 0.002, 0.03], rng)
    P = X[:, :2, 2]
    ax.plot(P[:, 0], P[:, 1], ".", color=C["azul"], ms=2, alpha=0.4, rasterized=True)
    cov = np.cov(np.column_stack([P, np.arctan2(X[:, 1, 0], X[:, 0, 0])]).T)
    el = covariance_ellipse(P.mean(axis=0), cov[:2, :2], nsigma=2.45)
    ax.plot(el[:, 0], el[:, 1], color=C["naranja"])
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.text(9.05, 3.4, "Monte Carlo", color=C["texto"], fontsize=9, ha="right")
    ax.text(10.15, -2.6, "gaussiana en\n(x, y, θ)", color=C["texto"], fontsize=9, ha="left")
    ax.set_xlim(8.0, 10.9)
    ax.set_title("(c) Incertidumbre de la odometría")
    plt.tight_layout()
    guardar(fig, "01_motivacion")


# ---------------------------------------------------------------------------------------------
# 2. Variedades y acción de grupo
# ---------------------------------------------------------------------------------------------


def fig_02():
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    # (a) carta local de S¹
    ax = axs[0]
    apagar(ax)
    circulo(ax, color="texto_sec")
    a = np.linspace(0.3, 1.3, 50)
    ax.plot(np.cos(a), np.sin(a), color=C["azul"], lw=4, alpha=0.8)
    ax.text(0.62, 1.05, r"$U \subset \mathcal{M}$", fontsize=11, color=C["texto"])
    ax.plot([-1.2, 1.6], [-1.7, -1.7], color=C["texto_sec"], lw=1.2)
    ax.plot([0.3, 1.3], [-1.7, -1.7], color=C["aqua"], lw=4)
    ax.text(1.65, -1.7, r"$\mathbb{R}$", fontsize=11, va="center")
    flecha(ax, (0.9, 0.35), (0.8, -1.55), "texto_sec", r"carta $\varphi$", curv=-0.25, off=(0.45, 0))
    ax.set_xlim(-1.5, 2.0); ax.set_ylim(-2.1, 1.4)
    ax.set_title("(a) Variedad: localmente es $\\mathbb{R}^m$")
    # (b) acción de SE(2) sobre puntos
    ax = axs[1]
    apagar(ax)
    ejes_mundo(ax, L=0.5)
    X = se2.from_xytheta(1.6, 0.6, 0.7)
    marco(ax, X, 0.6, "azul", "B")
    pB = np.array([1.0, 0.5])
    pW = se2.act(X, pB)
    ax.plot(*pW, "o", color=C["naranja"], ms=7)
    ax.plot([X[0, 2], pW[0]], [X[1, 2], pW[1]], color=C["naranja"], ls=":", lw=1.2)
    ax.plot([0, pW[0]], [0, pW[1]], color=C["texto_sec"], ls=":", lw=1.2)
    ax.text(pW[0] + 0.08, pW[1] + 0.05, r"${}^{W}\!p = X \cdot {}^{B}\!p = R\,{}^{B}\!p + t$", fontsize=10)
    ax.text(1.0, 0.15, r"$X = {}^{W}\!X_{B}$", fontsize=10, color=C["azul"])
    ax.set_xlim(-0.4, 3.6); ax.set_ylim(-0.4, 2.4)
    ax.set_title("(b) Acción de grupo: $SE(2)$ sobre puntos")
    plt.tight_layout()
    guardar(fig, "02_variedad_accion")


# ---------------------------------------------------------------------------------------------
# 3. Composición de poses
# ---------------------------------------------------------------------------------------------


def fig_03():
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    ax = axs[0]
    apagar(ax)
    ejes_mundo(ax, L=0.45)
    XWB = se2.from_xytheta(1.2, 0.3, 0.6)
    XBC = se2.from_xytheta(1.0, 0.4, 0.9)
    XWC = XWB @ XBC
    marco(ax, XWB, 0.45, "azul", "B")
    marco(ax, XWC, 0.45, "aqua")
    ax.text(XWC[0, 2] + 0.1, XWC[1, 2] - 0.05, "C", fontsize=9, va="top")
    flecha(ax, (0, 0), XWB[:2, 2], "azul", r"${}^{W}\!X_{B}$", curv=-0.2, off=(0.15, -0.2), shrink=6)
    flecha(ax, XWB[:2, 2], XWC[:2, 2], "aqua", r"${}^{B}\!X_{C}$", curv=-0.2, off=(0.3, -0.05), shrink=6)
    flecha(ax, (0, 0), XWC[:2, 2], "texto_sec", r"${}^{W}\!X_{C} = {}^{W}\!X_{B}\,{}^{B}\!X_{C}$", curv=0.25,
           off=(-0.75, 0.25), shrink=6)
    ax.set_xlim(-0.6, 2.6); ax.set_ylim(-0.5, 2.3)
    ax.set_title("(a) Encadenar marcos = multiplicar matrices")
    ax = axs[1]
    apagar(ax)
    ejes_mundo(ax, L=0.35)
    A = se2.from_xytheta(1.0, 0.0, 0.0)          # avanzar 1
    B = se2.from_xytheta(0.0, 0.0, np.pi / 2)    # girar 90°
    marco(ax, A @ B, 0.4, "azul")
    marco(ax, B @ A, 0.4, "naranja")
    ax.text(1.1, -0.25, "avanzar y girar\n$X_1 X_2$", fontsize=9, ha="center", va="top")
    ax.text(-0.15, 1.0, "girar y avanzar\n$X_2 X_1$", fontsize=9, ha="right", va="center")
    ax.set_xlim(-1.3, 1.9); ax.set_ylim(-1.0, 1.6)
    ax.set_title("(b) $SE(2)$ no es conmutativo")
    plt.tight_layout()
    guardar(fig, "03_composicion")


# ---------------------------------------------------------------------------------------------
# 4. Espacio tangente y hat/vee
# ---------------------------------------------------------------------------------------------


def fig_04():
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.3), gridspec_kw={"width_ratios": [1, 1.25]})
    ax = axs[0]
    apagar(ax)
    circulo(ax)
    ax.plot(1, 0, "o", color=C["texto"], ms=5)
    ax.text(1.08, -0.12, r"$\mathcal{E}$", fontsize=12)
    ax.plot([1, 1], [-1.1, 1.1], color=C["azul"], lw=1.6)
    ax.text(1.06, 1.05, r"$T_{\mathcal{E}}\mathcal{M} = \mathfrak{m}$", fontsize=11, color=C["azul"])
    flecha(ax, (1, 0), (1, 0.6), "azul", shrink=0, lw=2.2)
    ax.text(1.07, 0.35, r"$v^\wedge$", fontsize=11, color=C["texto"])
    a = 2.1
    p = np.array([np.cos(a), np.sin(a)])
    tg = np.array([-np.sin(a), np.cos(a)])
    ax.plot(*np.column_stack([p - 1.0 * tg, p + 1.0 * tg]), color=C["naranja"], lw=1.6)
    ax.plot(*p, "o", color=C["texto"], ms=5)
    ax.text(p[0] + 0.1, p[1] - 0.12, "$X$", fontsize=12)
    flecha(ax, p, p + 0.6 * tg, "naranja", shrink=0, lw=2.2)
    ax.text(*(p + 0.65 * tg + [-0.1, 0.12]), r"$\dot X = X\,v^\wedge$", fontsize=11, ha="right")
    ax.text(*(p - 1.0 * tg + [0.05, -0.12]), r"$T_X\mathcal{M}$", fontsize=11, color=C["naranja"])
    ax.set_xlim(-2.2, 2.0); ax.set_ylim(-1.5, 1.6)
    ax.set_title("(a) Tangente en la identidad y en $X$")
    ax = axs[1]
    ax.set_axis_off()
    ax.set_xlim(0, 10); ax.set_ylim(0, 6)
    caja(ax, 2.0, 3.2, 3.2, 2.2, "$\\mathbb{R}^3$\n" r"$\omega = (\omega_1, \omega_2, \omega_3)$", "naranja", fs=11)
    caja(ax, 7.6, 3.2, 4.0, 2.7, "", "azul", fs=11)
    ax.text(7.6, 4.15, r"$\mathfrak{so}(3)$", ha="center", va="center", fontsize=11)
    matriz(ax, 8.05, 2.85, [["$0$", r"$-\omega_3$", r"$\omega_2$"], [r"$\omega_3$", "$0$", r"$-\omega_1$"],
                            [r"$-\omega_2$", r"$\omega_1$", "$0$"]], dx=0.8, dy=0.45, fs=10.5, pre=r"$\omega^\wedge =$")
    flecha(ax, (3.7, 3.8), (5.55, 3.8), "texto_sec", r"hat $(\cdot)^\wedge$", off=(0, 0.35))
    flecha(ax, (5.55, 2.6), (3.7, 2.6), "texto_sec", r"vee $(\cdot)^\vee$", off=(0, -0.35))
    ax.text(5.0, 0.6, r"$\omega^\wedge p = \omega \times p, \qquad [\omega_1^\wedge, \omega_2^\wedge] = (\omega_1\times\omega_2)^\wedge$",
            ha="center", fontsize=10)
    ax.set_title("(b) Hat y vee en $SO(3)$")
    plt.tight_layout()
    guardar(fig, "04_tangente")


# ---------------------------------------------------------------------------------------------
# 5. Exp y Log
# ---------------------------------------------------------------------------------------------


def fig_05():
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.3))
    ax = axs[0]
    apagar(ax)
    circulo(ax)
    ax.plot([1, 1], [-1.4, 2.6], color=C["azul"], lw=1.6)
    ax.text(1.08, -1.3, r"$\mathbb{R} \cong \mathfrak{so}(2)$", fontsize=11, color=C["azul"])
    ax.plot(1, 0, "o", color=C["texto"], ms=5)
    ax.text(1.1, 0, r"$0 \mapsto \mathcal{E}$", fontsize=11, va="center")
    th = 1.0
    q = np.array([np.cos(th), np.sin(th)])
    for y, lab, rad in ((th, r"$\theta$", 0.35), (th + 2 * np.pi * 0.25, r"$\theta + 2\pi$", 0.5)):
        ax.plot(1, y, "o", color=C["azul"], ms=5)
        ax.text(1.1, y, lab, fontsize=11, va="center")
        flecha(ax, (1, y), q, "naranja", curv=rad, shrink=5)
    ax.text(1.12, 1.45, "(escala comprimida)", fontsize=8, color=C["texto_sec"], va="center")
    ax.plot(*q, "o", color=C["texto"], ms=6)
    ax.text(-0.1, 1.45, r"$\mathrm{Exp}(\theta) = \mathrm{Exp}(\theta + 2\pi)$", ha="right", va="center",
            fontsize=10)
    ax.text(-0.3, -0.25, r"$\mathcal{M} = SO(2)$", fontsize=11, color=C["texto_sec"])
    ax.set_xlim(-2.4, 2.4); ax.set_ylim(-1.5, 2.8)
    ax.set_title("(a) Exp «enrolla» el tangente: no es inyectiva")
    ax = axs[1]
    s = np.linspace(0, 1, 80)
    for tau, col, lab in (((1.5, 0, 0), "azul", r"$\omega = 0$"), ((1.5, 0, 1.2), "naranja", r"$\omega = 1{,}2$"),
                          ((1.5, 0, 2.4), "aqua", r"$\omega = 2{,}4$")):
        P = np.array([se2.Exp(si * np.array(tau))[:2, 2] for si in s])
        ax.plot(P[:, 0], P[:, 1], color=C[col])
        plot_pose_se2(ax, se2.Exp(tau), length=0.22, color=C[col])
        ax.text(*(P[-1] + [0.0, 0.1 if tau[2] == 0 else 0.02]), lab, fontsize=10,
                ha="center" if tau[2] == 0 else "left")
    plot_pose_se2(ax, np.eye(3), length=0.22, color=C["texto"])
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.set_xlim(-0.2, 2.0); ax.set_ylim(-0.15, 1.35)
    ax.set_title(r"(b) $s \mapsto \mathrm{Exp}(s\tau)$ en $SE(2)$: rectas $\to$ arcos")
    plt.tight_layout()
    guardar(fig, "05_exp_log")

    # Diagrama conmutativo ℝⁿ – 𝔪 – 𝓜.
    fig, ax = lienzo(7.5, 3.8, (0, 10), (0, 5))
    caja(ax, 1.6, 3.9, 2.4, 1.1, r"$\mathbb{R}^n$" "\n" r"$\tau$", "naranja", fs=12)
    caja(ax, 8.4, 3.9, 2.4, 1.1, r"$\mathfrak{m}$" "\n" r"$\tau^\wedge$", "azul", fs=12)
    caja(ax, 5.0, 0.9, 2.6, 1.1, r"$\mathcal{M}$" "\n" r"$X$", "aqua", fs=12)
    flecha(ax, (2.9, 4.15), (7.1, 4.15), "texto_sec", "hat", off=(0, 0.3))
    flecha(ax, (7.1, 3.65), (2.9, 3.65), "texto_sec", "vee", off=(0, -0.3))
    flecha(ax, (8.3, 3.3), (6.3, 1.2), "texto_sec", "exp", curv=-0.15, off=(0.55, 0.1))
    flecha(ax, (5.9, 1.55), (7.7, 3.3), "texto_sec", "log", curv=-0.15, off=(-0.4, 0.15))
    flecha(ax, (1.7, 3.3), (3.7, 1.2), "texto_sec", "Exp", curv=0.15, off=(-0.55, 0.1))
    flecha(ax, (4.1, 1.55), (2.3, 3.3), "texto_sec", "Log", curv=0.15, off=(0.4, 0.15))
    ax.text(5.0, 2.65, r"$\mathrm{Exp}(\tau) = \exp(\tau^\wedge)$", ha="center", fontsize=10)
    guardar(fig, "05_mapa_exp_log")


# ---------------------------------------------------------------------------------------------
# 6. ⊕ y ⊖
# ---------------------------------------------------------------------------------------------


def fig_06():
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.3))
    ax = axs[0]
    apagar(ax)
    a0, da = 0.5, 1.1
    circulo(ax)
    p = np.array([np.cos(a0), np.sin(a0)])
    tg = np.array([-np.sin(a0), np.cos(a0)])
    ax.plot(*np.column_stack([p - 0.5 * tg, p + 1.6 * tg]), color=C["azul"], lw=1.4)
    flecha(ax, p, p + da * tg, "azul", shrink=0, lw=2.2)
    ax.text(*(p + 0.55 * da * tg + [0.12, 0.08]), r"$\tau = Y \ominus X$", fontsize=11)
    q = np.array([np.cos(a0 + da), np.sin(a0 + da)])
    arc = np.linspace(a0, a0 + da, 40)
    ax.plot(np.cos(arc), np.sin(arc), color=C["naranja"], lw=3)
    flecha(ax, p + da * tg, q, "naranja", "Exp", curv=0.2, off=(-0.3, 0.2), shrink=3)
    for pt, lab, off in ((p, "$X$", (0.08, -0.12)), (q, r"$Y = X \oplus \tau$", (-0.1, 0.12))):
        ax.plot(*pt, "o", color=C["texto"], ms=6)
        ax.text(pt[0] + off[0], pt[1] + off[1], lab, fontsize=11, ha="left" if off[0] > 0 else "right")
    ax.text(-0.6, -0.35, r"$\mathcal{M}$", fontsize=12, color=C["texto_sec"])
    ax.set_xlim(-1.6, 2.2); ax.set_ylim(-1.3, 2.1)
    ax.set_title(r"(a) $\oplus$ sale de $X$ por su tangente")
    ax = axs[1]
    apagar(ax)
    ejes_mundo(ax, L=0.35)
    X = se2.from_xytheta(1.0, 0.6, np.pi / 3)
    tau = np.array([0.8, 0.0, 0.0])
    marco(ax, X, 0.35, "texto", "X")
    marco(ax, se2.plus(X, tau), 0.35, "azul")
    marco(ax, se2.lplus(X, tau), 0.35, "naranja")
    flecha(ax, X[:2, 2], se2.plus(X, tau)[:2, 2], "azul", shrink=6, lw=1, estilo="->")
    flecha(ax, X[:2, 2], se2.lplus(X, tau)[:2, 2], "naranja", shrink=6, lw=1, estilo="->")
    ax.text(*(se2.plus(X, tau)[:2, 2] + [0.25, 0.0]), r"$X \oplus \tau = X\,\mathrm{Exp}(\tau)$" "\n(local: «hacia delante»)",
            fontsize=9)
    ax.text(*(se2.lplus(X, tau)[:2, 2] + [0.1, -0.25]), r"$\tau \oplus X = \mathrm{Exp}(\tau)\,X$" "\n(global: «hacia $+x$»)",
            fontsize=9)
    ax.text(0.2, -0.45, r"$\tau = (0{,}8;\ 0;\ 0)$", fontsize=9, color=C["texto_sec"])
    ax.set_xlim(-0.5, 3.4); ax.set_ylim(-0.7, 2.2)
    ax.set_title("(b) Derecha (local) frente a izquierda (global)")
    plt.tight_layout()
    guardar(fig, "06_oplus_ominus")


# ---------------------------------------------------------------------------------------------
# 7. Adjunta
# ---------------------------------------------------------------------------------------------


def fig_07():
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.4), gridspec_kw={"width_ratios": [1.1, 1]})
    ax = axs[0]
    apagar(ax)
    X = se2.from_xytheta(1.0, 1.0, np.pi / 2)
    d = 0.6
    tau = np.array([0.0, 0.0, d])
    marco(ax, X, 0.4, "texto")
    ax.text(1.12, 0.92, "$X$", fontsize=11, va="top")
    marco(ax, se2.plus(X, tau), 0.4, "azul")
    marco(ax, se2.Exp(tau) @ X, 0.4, "naranja")
    arco = np.array([se2.Exp([0, 0, a])[:2, :2] @ X[:2, 2] for a in np.linspace(0, d, 30)])
    ax.plot(arco[:, 0], arco[:, 1], color=C["naranja"], lw=1, ls=":")
    ax.plot(0, 0, "+", color=C["texto_sec"], ms=10)
    ax.text(0.05, -0.12, "origen", fontsize=8, color=C["texto_sec"], va="top")
    ax.text(1.15, 1.55, r"$X \oplus \tau = \mathrm{Exp}(\mathrm{Ad}_X\tau)\,X$" "\n(gira sobre sí mismo)",
            fontsize=9, color=C["texto"])
    ax.text(-0.15, 1.75, r"$\mathrm{Exp}(\tau)\,X$" "\n(gira en torno al origen)", fontsize=9, ha="right")
    ax.set_xlim(-1.4, 2.6); ax.set_ylim(-0.4, 2.3)
    ax.set_title(r"(a) Mismo $\tau$, dos marcos: $\tau = (0, 0, \delta)$")
    ax = axs[1]
    ax.set_axis_off(); ax.set_xlim(0, 10); ax.set_ylim(0, 6)
    caja(ax, 1.9, 4.4, 3.6, 1.4, "tangente local en $X$\n" r"$\tau$", "azul", fs=9.5)
    caja(ax, 8.1, 4.4, 3.6, 1.4, "tangente global\n(en $\\mathcal{E}$)  " r"$\tau_g = \mathrm{Ad}_X\,\tau$", "naranja", fs=9.5)
    flecha(ax, (3.95, 4.6), (6.05, 4.6), "texto_sec", r"$\mathrm{Ad}_X$", off=(0, 0.3), fs=11)
    flecha(ax, (6.05, 4.2), (3.95, 4.2), "texto_sec", r"$\mathrm{Ad}_X^{-1}$", off=(0, -0.32), fs=11)
    ax.text(5.0, 2.3, r"$\mathrm{Ad}_X\,\tau = \left(X\,\tau^\wedge X^{-1}\right)^\vee$", ha="center", fontsize=11)
    matriz(ax, 5.9, 1.45, [["$R$", r"$-[1]_\times t$"], ["$0$", "$1$"]], dx=1.3, dy=0.5, fs=11,
           pre=r"$SE(2)$:  $\mathrm{Ad}_X =$")
    ax.text(5.0, 0.6, r"$\Sigma_g = \mathrm{Ad}_X\,\Sigma\,\mathrm{Ad}_X^\top$", ha="center", fontsize=11)
    ax.set_title("(b) La adjunta cambia de marco los vectores tangentes")
    plt.tight_layout()
    guardar(fig, "07_adjunta")


# ---------------------------------------------------------------------------------------------
# 8. Jacobianos
# ---------------------------------------------------------------------------------------------


def _curva(ax, cx, cy, r, a0, a1, color):
    a = np.linspace(a0, a1, 100)
    ax.plot(cx + r * np.cos(a), cy + r * np.sin(a), color=C[color], lw=1.6)


def fig_08():
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1, 1.1]})
    ax = axs[0]
    apagar(ax)
    for (cx, cy, r, a0, a1, aX, name, col, vlen, vlab) in (
        (0.0, -1.2, 2.0, 1.0, 2.2, 1.55, r"$\mathcal{M}$", "azul", 0.6, r"$\tau$"),
        (4.2, -1.0, 1.6, 0.9, 2.3, 1.75, r"$\mathcal{N}$", "naranja", 0.95, r"$J\,\tau$"),
    ):
        _curva(ax, cx, cy, r, a0, a1, "texto_sec")
        p = np.array([cx + r * np.cos(aX), cy + r * np.sin(aX)])
        tg = np.array([-np.sin(aX), np.cos(aX)])
        ax.plot(*np.column_stack([p - 0.7 * tg, p + 1.2 * tg]), color=C[col], lw=1.2)
        flecha(ax, p, p + vlen * tg, col, shrink=0, lw=2.2)
        ax.text(*(p + vlen * tg + [0.0, 0.18]), vlab, fontsize=11, ha="center")
        ax.plot(*p, "o", color=C["texto"], ms=5)
        ax.text(cx + r * np.cos(a0) + 0.05, cy + r * np.sin(a0) - 0.15, name, fontsize=12, color=C["texto_sec"])
    ax.text(-0.05, 0.62, "$X$", fontsize=11, ha="right")
    ax.text(4.25, 0.45, "$f(X)$", fontsize=11, ha="left")
    flecha(ax, (0.25, 0.95), (3.85, 0.75), "texto_sec", r"$f$", curv=-0.3, off=(0, 0.75), fs=12)
    ax.text(2.0, -0.6, r"$f(X \oplus \tau) \approx f(X) \oplus J\tau$" "\n" r"$J = \frac{Df}{DX}$",
            ha="center", fontsize=11)
    ax.set_xlim(-1.3, 5.6); ax.set_ylim(-1.0, 2.6)
    ax.set_title("(a) El jacobiano lleva perturbaciones locales a locales")
    ax = axs[1]
    ax.set_axis_off(); ax.set_xlim(0, 12); ax.set_ylim(0, 6)
    caja(ax, 1.2, 4.2, 1.6, 1.0, "$X$", "aqua", fs=12)
    caja(ax, 4.6, 4.2, 2.4, 1.0, r"$Y = X^{-1}$", "azul", fs=11)
    caja(ax, 8.6, 4.2, 2.6, 1.0, r"$z = Y \cdot p$", "naranja", fs=11)
    flecha(ax, (2.05, 4.2), (3.35, 4.2), "texto_sec")
    flecha(ax, (5.85, 4.2), (7.25, 4.2), "texto_sec")
    ax.text(4.6, 3.1, r"$\frac{DY}{DX} = -\mathrm{Ad}_X$", ha="center", fontsize=11)
    ax.text(8.6, 3.1, r"$\frac{Dz}{DY} = [\,R_Y \ \ R_Y[1]_\times p\,]$", ha="center", fontsize=11)
    ax.text(6.0, 1.4, r"$\frac{Dz}{DX} = \frac{Dz}{DY}\,\frac{DY}{DX}$", ha="center", fontsize=13)
    ax.text(6.0, 0.55, "regla de la cadena (ejercicio 8d)", ha="center", fontsize=9, color=C["texto_sec"])
    ax.set_title("(b) Bloques elementales y regla de la cadena")
    plt.tight_layout()
    guardar(fig, "08_jacobianos")


# ---------------------------------------------------------------------------------------------
# 9. BCH
# ---------------------------------------------------------------------------------------------


def fig_09():
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axs[0]
    apagar(ax)
    e = 0.7
    E1, E3 = np.array([1.0, 0, 0]), np.array([0, 0, 1.0])
    pasos = [(E1, "avanzar"), (E3, "girar"), (-E1, "retroceder"), (-E3, "girar al revés")]
    X = np.eye(3)
    poses = [X]
    tray = [X[:2, 2]]
    for v, _ in pasos:
        for si in np.linspace(0, 1, 20)[1:]:
            tray.append((X @ se2.Exp(si * e * v))[:2, 2])
        X = X @ se2.Exp(e * v)
        poses.append(X)
    tray = np.array(tray)
    ax.plot(tray[:, 0], tray[:, 1], color=C["azul"])
    for i, P in enumerate(poses):
        marco(ax, P, 0.15, "texto" if i in (0, 4) else "azul")
    ax.text(0.42, 0.04, "1. avanzar", fontsize=9, ha="center", va="bottom")
    ax.text(0.78, -0.04, "2. girar", fontsize=9, va="top")
    ax.text(0.5, -0.3, "3. retroceder", fontsize=9, va="top")
    ax.text(0.22, -0.52, "4. girar al revés", fontsize=9, va="top")
    flecha(ax, (0, 0), poses[-1][:2, 2], "naranja", shrink=0, lw=2)
    ax.text(-0.02, -0.22, r"$\approx \varepsilon^2\,[E_1, E_3]$" "\n(desplazamiento lateral)", fontsize=9, ha="right")
    ax.set_xlim(-1.3, 1.4); ax.set_ylim(-0.9, 0.5)
    ax.set_title(r"(a) Conmutador de grupo en $SE(2)$, $\varepsilon = 0{,}7$")
    ax = axs[1]
    rng = np.random.default_rng(0)
    a, b = rng.normal(size=3), rng.normal(size=3)
    eps = np.logspace(-0.5, -3, 30)

    def bch(x, y, k):
        r = x + y
        if k >= 2:
            r = r + 0.5 * so3.ad(x) @ y
        if k >= 3:
            r = r + (so3.ad(x) @ so3.ad(x) @ y + so3.ad(y) @ so3.ad(y) @ x) / 12
        return r

    for k, col in ((1, "naranja"), (2, "azul"), (3, "aqua")):
        err = [np.linalg.norm(so3.Log(so3.Exp(t * a) @ so3.Exp(t * b)) - bch(t * a, t * b, k)) for t in eps]
        ax.loglog(eps, err, color=C[col])
        ax.text(eps[0] * 1.15, err[0], f"orden {k}: pendiente {k + 1}", fontsize=9, va="center")
    ax.set_xlabel(r"$\varepsilon$")
    ax.set_ylabel("error de la aproximación")
    ax.set_xlim(eps[-1], eps[0] * 12)
    ax.set_title(r"(b) BCH en $SO(3)$: el error decrece como $\varepsilon^{k+1}$")
    plt.tight_layout()
    guardar(fig, "09_bch")


# ---------------------------------------------------------------------------------------------
# 10. Incertidumbre
# ---------------------------------------------------------------------------------------------


def fig_10():
    rng = np.random.default_rng(7)
    X, Xb, S = odometria(3000, 50, 0.2, [0.01, 0.002, 0.03], rng)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axs[0]
    tau = rng.multivariate_normal(np.zeros(3), S, size=3000)
    ax.plot(tau[:, 2], tau[:, 1], ".", color=C["aqua"], ms=2, alpha=0.4, rasterized=True)
    el = covariance_ellipse([0, 0], S[np.ix_([2, 1], [2, 1])], nsigma=2.45)
    ax.plot(el[:, 0], el[:, 1], color=C["aqua"])
    ax.set_xlabel(r"$\theta$ [rad]")
    ax.set_ylabel(r"$\rho_y$ [m]")
    ax.set_title(r"(a) Gaussiana en el tangente: $\tau \sim \mathcal{N}(0, \Sigma)$")
    ax = axs[1]
    P = X[:, :2, 2]
    ax.plot(P[:, 0], P[:, 1], ".", color=C["azul"], ms=2, alpha=0.35, rasterized=True)
    lims = [[8.4, 10.6], [-5.0, 5.0]]
    taus = rng.multivariate_normal(np.zeros(3), S, size=200_000)
    Pl = np.array([(Xb @ se2.Exp(t))[:2, 2] for t in taus[:60_000]])
    xc, yc, H, nivel = mass_region_2d(Pl, 0.95, lims, bins=160)
    ax.contour(xc, yc, H, levels=[nivel], colors=[C["aqua"]], linewidths=2)
    ax.plot(*covariance_ellipse(Xb[:2, 2], S[:2, :2], nsigma=2.45).T, color=C["naranja"])
    ax.text(9.25, 3.4, r"$\bar X \oplus \tau$ (región del 95 %)", fontsize=9, color=C["texto"], ha="right")
    ax.text(10.15, -3.0, "gaussiana en\n(x, y, θ)", fontsize=9, color=C["texto"])
    ax.text(10.2, 1.2, "Monte Carlo", fontsize=9, color=C["texto"])
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.set_xlim(*lims[0])
    ax.text(0.01, 0.01, "ejes con escalas distintas", transform=ax.transAxes, fontsize=8, color=C["texto_sec"])
    ax.set_title(r"(b) $\mathrm{Exp}$ lleva la elipse a la «banana»")
    plt.tight_layout()
    guardar(fig, "10_incertidumbre")


# ---------------------------------------------------------------------------------------------
# 11. Integración
# ---------------------------------------------------------------------------------------------


def fig_11():
    v, w, dt, n = 1.0, 1.0, 0.6, 8
    fig, ax = plt.subplots(figsize=(6, 4.6))
    a = np.linspace(0, 2 * np.pi, 200)
    ax.plot(np.sin(a), 1 - np.cos(a), color=C["texto_sec"], lw=1, ls=":")
    X = np.eye(3)
    q = np.zeros(3)
    PG, PE = [X[:2, 2]], [q[:2]]
    for _ in range(n):
        X = X @ se2.Exp(np.array([v, 0, w]) * dt)
        q = q + dt * np.array([v * np.cos(q[2]), v * np.sin(q[2]), w])
        PG.append(X[:2, 2]); PE.append(q[:2])
    PG, PE = np.array(PG), np.array(PE)
    ax.lines[0].set_label("trayectoria real")
    ax.plot(PE[:, 0], PE[:, 1], "o-", color=C["naranja"], ms=5, label=r"Euler en $(x, y, \theta)$")
    ax.plot(PG[:, 0], PG[:, 1], "o", color=C["azul"], ms=6,
            label=r"$X_{k+1} = X_k \oplus (v, 0, \omega)\,\Delta t$ (exacto)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0))
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    ax.set_title(r"Uniciclo con $v = \omega = 1$, $\Delta t = 0{,}6$ s")
    guardar(fig, "11_integracion")


# ---------------------------------------------------------------------------------------------
# 12. Puente
# ---------------------------------------------------------------------------------------------


def fig_12():
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
    ax = axs[0]
    apagar(ax)
    th = 0.6
    p = np.array([0.0, 0.0])
    g1 = np.array([np.cos(th), np.sin(th)])
    g3 = np.array([np.sin(th), -np.cos(th)])
    flecha(ax, p, p + g1, "azul", shrink=0, lw=2.5)
    flecha(ax, p, p + 0.8 * g3, "aqua", shrink=0, lw=2.5)
    ax.text(*(p + g1 + [0.05, 0.05]), r"$g_1 = (\cos\theta, \sin\theta, 0)$" "\navanzar", fontsize=10)
    ax.text(*(p + 0.8 * g3 + [0.08, -0.1]), r"$[g_1, g_2] = (\sin\theta, -\cos\theta, 0)$" "\ndesplazamiento lateral",
            fontsize=10)
    a = np.linspace(0.6, 2.6, 40)
    ax.plot(0.35 * np.cos(a), 0.35 * np.sin(a), color=C["naranja"], lw=2)
    flecha(ax, 0.35 * np.array([np.cos(2.5), np.sin(2.5)]), 0.35 * np.array([np.cos(2.65), np.sin(2.65)]),
           "naranja", shrink=0, lw=2)
    ax.text(-0.45, 0.38, r"$g_2 = (0, 0, 1)$" "\ngirar", fontsize=10, ha="right")
    ax.plot(*p, "o", color=C["texto"], ms=6)
    ax.text(-0.2, -1.25, r"rango$\{g_1, g_2, [g_1,g_2]\} = 3$  $\Rightarrow$  controlable (Chow–Rashevskii)",
            fontsize=9.5)
    ax.set_xlim(-1.4, 2.4); ax.set_ylim(-1.5, 1.4)
    ax.set_title("(a) Campos del uniciclo y su corchete")
    ax = axs[1]
    apagar(ax)
    t = 0.6
    p0 = np.array([0.0, 0.0, 0.0])

    def avanzar(q, s):
        return np.array([q[0] + s * np.cos(q[2]), q[1] + s * np.sin(q[2]), q[2]])

    def girar(q, s):
        return q + np.array([0, 0, s])

    seq = [(avanzar, t, "1"), (girar, t, "2"), (avanzar, -t, "3"), (girar, -t, "4")]
    q = p0.copy()
    pts = [q[:2]]
    poses = [q]
    for f, s, _ in seq:
        for si in np.linspace(0, s, 20)[1:]:
            pts.append(f(q, si)[:2])
        q = f(q, s)
        poses.append(q)
    pts = np.array(pts)
    ax.plot(pts[:, 0], pts[:, 1], color=C["azul"])
    for i, qq in enumerate(poses):
        marco(ax, se2.from_xytheta(*qq), 0.2, "texto" if i in (0, 4) else "azul")
    corch = np.array([np.sin(0.0), -np.cos(0.0)])
    flecha(ax, p0[:2], p0[:2] + t**2 * corch, "aqua", shrink=0, lw=2, estilo="-|>")
    ax.text(-0.04, -0.5 * t**2, r"$t^2[g_1, g_2]$", fontsize=10, color=C["texto"], ha="right")
    flecha(ax, p0[:2], poses[-1][:2], "naranja", shrink=0, lw=1.2, estilo="-|>")
    ax.text(0.07, -0.1, "real", fontsize=9, ha="left")
    ax.text(0.38, 0.03, "1. avanzar $t$", fontsize=9, ha="center", va="bottom")
    ax.text(0.66, -0.04, "2. girar $t$", fontsize=9, va="top")
    ax.text(0.42, -0.24, "3. retroceder $t$", fontsize=9, va="top")
    ax.text(0.17, -0.42, "4. girar $-t$", fontsize=9, va="top")
    ax.set_xlim(-0.6, 1.1); ax.set_ylim(-0.6, 0.5)
    ax.set_title(r"(b) Aparcamiento en paralelo, $t = 0{,}6$")
    plt.tight_layout()
    guardar(fig, "12_puente")


# ---------------------------------------------------------------------------------------------
# 13. Formulario: mapa de operaciones
# ---------------------------------------------------------------------------------------------


def fig_13():
    fig, ax = lienzo(10, 5.4, (0, 12), (0, 6.4))
    caja(ax, 2.2, 5.3, 3.6, 1.3, "tangente local en $X$\n" r"$\tau \in \mathbb{R}^n$", "azul", fs=10)
    caja(ax, 9.8, 5.3, 3.6, 1.3, "tangente global\n" r"$\tau_g = \mathrm{Ad}_X\tau \in \mathbb{R}^n$", "naranja", fs=10)
    caja(ax, 6.0, 1.7, 6.4, 2.0,
         r"$\mathcal{M}$" "\n"
         r"$X \oplus \tau = X\,\mathrm{Exp}(\tau) = \mathrm{Exp}(\tau_g)\,X = \tau_g \oplus X$" "\n"
         r"$Y \ominus X = \mathrm{Log}(X^{-1}Y)$", "aqua", fs=10)
    flecha(ax, (4.05, 5.45), (7.95, 5.45), "texto_sec", r"$\mathrm{Ad}_X$", off=(0, 0.3), fs=11)
    flecha(ax, (2.2, 4.6), (3.6, 2.75), "texto_sec", r"$X \oplus \cdot$", curv=0.15, off=(-0.6, 0), fs=10)
    flecha(ax, (9.8, 4.6), (8.4, 2.75), "texto_sec", r"$\cdot \oplus X$", curv=-0.15, off=(0.6, 0), fs=10)
    ax.text(6.0, 4.2,
            r"$J_r(\tau) = \sum_k \frac{(-\mathrm{ad}_\tau)^k}{(k+1)!}, \qquad J_l(\tau) = J_r(-\tau) = \mathrm{Ad}_{\mathrm{Exp}\tau}\,J_r(\tau)$",
            ha="center", fontsize=10)
    guardar(fig, "13_mapa_operaciones")


# ---------------------------------------------------------------------------------------------
# 14. Lecturas
# ---------------------------------------------------------------------------------------------


def fig_14():
    refs = ["Solà et al. (2018)", "Barfoot (2024), cap. 7–8", "Barfoot y Furgale (2014)", "Long et al. (2012)",
            "Isidori (1995), cap. 1"]
    # 2 = lectura principal, 1 = complementaria
    tabla = {
        0: [1, 0, 0, 0, 2], 1: [2, 1, 0, 1, 0], 2: [1, 2, 0, 0, 0], 3: [2, 2, 0, 0, 0],
        4: [2, 2, 0, 0, 0], 5: [2, 2, 1, 0, 0], 6: [2, 1, 0, 0, 0], 7: [2, 2, 0, 0, 0],
        8: [2, 2, 1, 0, 0], 9: [1, 2, 0, 0, 0], 10: [2, 2, 2, 2, 0], 11: [1, 2, 0, 0, 0],
        12: [0, 0, 0, 0, 2],
    }
    fig, ax = plt.subplots(figsize=(9, 3.0))
    for s, fila in tabla.items():
        for r, v in enumerate(fila):
            if v == 2:
                ax.plot(s, r, "o", color=C["azul"], ms=10)
            elif v == 1:
                ax.plot(s, r, "o", mfc="white", mec=C["azul"], mew=1.8, ms=9)
    ax.set_yticks(range(len(refs)), refs)
    ax.set_xticks(range(13), [f"§{i}" for i in range(13)])
    ax.invert_yaxis()
    ax.set_xlim(-0.6, 12.6)
    ax.grid(True, axis="both")
    ax.plot([], [], "o", color=C["azul"], label="lectura principal")
    ax.plot([], [], "o", mfc="white", mec=C["azul"], mew=1.8, label="complementaria")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
    ax.set_title("Qué leer para cada sección de la teoría")
    guardar(fig, "14_lecturas")


FIGURAS = [fig_00, fig_01, fig_02, fig_03, fig_04, fig_05, fig_06, fig_07, fig_08, fig_09, fig_10, fig_11,
           fig_12, fig_13, fig_14]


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
