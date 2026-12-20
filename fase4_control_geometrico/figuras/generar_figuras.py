"""Genera los diagramas de la teoría de la Fase 4 (SVG) a partir de lielib.

Uso (desde la raíz del repositorio):

    pixi run python fase4_control_geometrico/figuras/generar_figuras.py [--png DIR] [--solo 01,03]

Con ``--png DIR`` guarda además una copia PNG de cada figura en DIR (útil para revisarlas).

Convenciones: X ⊕ τ = X Exp(τ); SE(2) τ = (ρx, ρy, θ); z del mundo hacia arriba; corchete de Isidori.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Polygon, Wedge  # noqa: E402

from lielib import cuadrotor as cq  # noqa: E402
from lielib import noholonomos as nh  # noqa: E402
from lielib import se2, so3  # noqa: E402
from lielib import uniciclo as un  # noqa: E402
from lielib.utils import COLORES as C  # noqa: E402
from lielib.utils import estilo_figuras  # noqa: E402

OUT = Path(__file__).resolve().parent
PNG_DIR: Path | None = None

estilo_figuras()
plt.rcParams.update({"mathtext.fontset": "stix", "svg.hashsalt": "curso-lie-f4", "font.size": 10})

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


def angulo(R, Rd):
    return np.degrees(np.arccos(np.clip(1 - cq.psi(R, Rd), -1, 1)))


# ---------------------------------------------------------------------------------------------
# 0. Mapa de la fase
# ---------------------------------------------------------------------------------------------


def fig_00():
    fig, ax = lienzo(10, 5.0, (0, 10), (0, 5.0))
    caja(ax, 2.5, 4.4, 4.2, 0.7, "grupos matriciales: $SO(3)$, $SE(3)$", "azul")
    caja(ax, 7.5, 4.4, 4.2, 0.7, "campos vectoriales: corchetes", "naranja")
    caja(ax, 2.5, 3.15, 4.2, 0.8, "funciones de error $\\Psi$, $e_R$, $e_\\Omega$ (§1)\nobstrucción topológica", "azul",
         fs=9)
    caja(ax, 2.5, 1.9, 4.2, 0.8, "control de actitud (§2)\ncuadrotor en $SE(3)$ (§3)", "azul", fs=9)
    caja(ax, 7.5, 3.15, 4.2, 0.8, "distribuciones, Frobenius,\nChow–Rashevskii (§4)", "naranja", fs=9)
    caja(ax, 7.5, 1.9, 4.2, 0.8, "filtración, Philip Hall,\nforma encadenada (§5)", "naranja", fs=9)
    caja(ax, 5.0, 0.55, 5.6, 0.8, "uniciclo en $SE(2)$: Brockett (§6), seguimiento con $X^{-1}X_d$ (§7)\n"
         "$\\dot\\xi = -\\mathrm{ad}_{u_d}\\xi - w$  ·  $[e_1, e_3] = -e_2$", "aqua", fs=9)
    for x in (2.5, 7.5):
        flecha(ax, (x, 4.05), (x, 3.55))
        flecha(ax, (x, 2.75), (x, 2.3))
    flecha(ax, (2.5, 1.5), (3.6, 0.95))
    flecha(ax, (7.5, 1.5), (6.4, 0.95))
    caja(ax, 8.9, 0.55, 1.3, 0.6, "cierre\n(§8)", "violeta", fs=8.5)
    flecha(ax, (7.8, 0.55), (8.25, 0.55))
    guardar(fig, "00_mapa")


# ---------------------------------------------------------------------------------------------
# 1. Funciones de error
# ---------------------------------------------------------------------------------------------


def fig_01():
    fig = plt.figure(figsize=(10, 4.0))
    ax = fig.add_subplot(1, 2, 1)
    a = np.linspace(0, np.pi, 400)
    psi = 1 - np.cos(a)
    eR = np.sin(a)
    ax.plot(np.degrees(a), psi, color=C["azul"], lw=2, label="$\\Psi = 1-\\cos\\alpha$")
    ax.plot(np.degrees(a), eR, color=C["naranja"], lw=2, label="$\\|e_R\\| = \\sin\\alpha$")
    ax.plot(np.degrees(a), 0.5 * eR**2, color=C["texto_sec"], lw=1.2, ls="--", label="$\\frac{1}{2}\\|e_R\\|^2$")
    psi1 = 1.5
    m = psi <= psi1
    ax.plot(np.degrees(a[m]), eR[m] ** 2 / (2 - psi1), color=C["texto_sec"], lw=1.2, ls=":",
            label="$\\|e_R\\|^2/(2-\\psi_1)$")
    ax.axvline(90, color=C["rejilla"], lw=1)
    ax.plot(180, 0, "o", color=C["rojo"], ms=7)
    ax.annotate("equilibrio\nespurio", (180, 0), (140, 0.55), fontsize=9, color=C["texto"],
                arrowprops=dict(arrowstyle="-|>", color=C["texto_sec"]))
    ax.set_ylim(0, 2.6)
    ax.set_xlim(0, 185)
    ax.set_xlabel("ángulo de error $\\alpha$ [°]")
    ax.set_xticks([0, 45, 90, 135, 180])
    ax.legend(loc="upper left", fontsize=8.5)
    ax.set_title("(a) $\\Psi$, $e_R$ y sus cotas")

    ax = fig.add_subplot(1, 2, 2)
    ax.set_axis_off()
    ax.set_aspect("equal")
    t = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(t), np.sin(t), color=C["texto_sec"], lw=1.2)
    for ang in np.linspace(0, 2 * np.pi, 24, endpoint=False):
        p = np.array([np.cos(ang), np.sin(ang)])
        tang = np.array([-np.sin(ang), np.cos(ang)])
        mag = -np.sin(ang)  # α̇ = −sin α
        if abs(mag) < 1e-9:
            continue
        ax.annotate("", xy=p + 0.32 * mag * tang, xytext=p,
                    arrowprops=dict(arrowstyle="-|>", color=C["azul"], lw=1.4, mutation_scale=9))
    ax.plot(1, 0, "o", color=C["verde"], ms=8)
    ax.plot(-1, 0, "o", color=C["rojo"], ms=8)
    ax.text(1.12, 0, "$\\alpha = 0$\n(estable)", va="center", fontsize=9)
    ax.text(-1.12, 0, "$\\alpha = \\pi$\n(inestable)", va="center", ha="right", fontsize=9)
    ax.set_xlim(-1.9, 1.9)
    ax.set_ylim(-1.35, 1.35)
    ax.set_title("(b) $\\dot\\alpha = -\\sin\\alpha$ en $S^1$: un cero más es inevitable")
    fig.tight_layout()
    guardar(fig, "01_error_so3")


# ---------------------------------------------------------------------------------------------
# 2. Control de actitud
# ---------------------------------------------------------------------------------------------


def fig_02():
    J = cq.Parametros().J
    Rd = np.eye(3)
    kR, kOm = 1.0, 0.4
    ley = lambda t, R, Om: cq.control_actitud(R, Om, Rd, np.zeros(3), np.zeros(3), J, kR, kOm)  # noqa: E731
    eje = np.array([1.0, 2.0, 0.5])
    eje /= np.linalg.norm(eje)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    cols = ["azul", "aqua", "naranja", "rojo"]
    for col, a0 in zip(cols, (30, 90, 150, 179)):
        out = cq.simular_actitud(so3.Exp(np.radians(a0) * eje), np.zeros(3), J, ley, T=14.0, dt=0.005)
        ang = [angulo(R, Rd) for R in out["R"]]
        V = [kR * cq.psi(R, Rd) + 0.5 * Om @ J @ Om for R, Om in zip(out["R"], out["Om"])]
        axs[0].plot(out["t"], ang, color=C[col], lw=1.8, label=f"{a0}°")
        axs[1].plot(out["t"], V, color=C[col], lw=1.8)
    axs[0].set_xlabel("t [s]")
    axs[0].set_ylabel("ángulo de error [°]")
    axs[0].legend(title="error inicial", fontsize=8.5)
    axs[0].set_title("(a) Regulación desde errores grandes")
    axs[1].set_xlabel("t [s]")
    axs[1].set_ylabel("$V = k_R\\Psi + \\frac{1}{2}\\Omega^\\top J\\Omega$")
    axs[1].set_title("(b) La función de Lyapunov no crece")
    fig.tight_layout()
    guardar(fig, "02_actitud")


# ---------------------------------------------------------------------------------------------
# 3. Cuadrotor
# ---------------------------------------------------------------------------------------------


def fig_03():
    par, k = cq.Parametros(), cq.Ganancias()
    ref = cq.lemniscata()
    out = cq.simular(np.zeros(3), np.zeros(3), np.eye(3), np.zeros(3), ref, par, k, T=12.0, dt=0.005)
    fig = plt.figure(figsize=(12, 3.9))
    ax = fig.add_subplot(1, 3, 1, projection="3d")
    ax.plot(*out["xd"].T, color=C["texto_sec"], lw=1.2, ls="--", label="deseada")
    ax.plot(*out["x"].T, color=C["azul"], lw=1.8, label="real")
    for i in range(0, len(out["t"]), 200):
        p, b3 = out["x"][i], out["R"][i][:, 2] * 0.5
        ax.quiver(*p, *b3, color=C["naranja"], lw=1.2, arrow_length_ratio=0.25)
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_zlabel("z [m]")
    ax.set_zlim(-0.2, 1.6)
    ax.view_init(elev=24, azim=-60)
    ax.legend(fontsize=8, loc="upper left")
    ax.set_title("(a) Lemniscata; $b_3$ cada segundo", fontsize=10)

    ax = fig.add_subplot(1, 3, 2)
    ax.semilogy(out["t"], np.linalg.norm(out["ex"], axis=1) + 1e-16, color=C["azul"], lw=1.8,
                label="$\\|e_x\\|$ [m]")
    ax.semilogy(out["t"], np.maximum(out["psi"], 1e-16), color=C["naranja"], lw=1.8, label="$\\Psi$")
    ax.set_ylim(1e-9, 10)
    ax.set_xlabel("t [s]")
    ax.legend(fontsize=9)
    ax.set_title("(b) Errores de seguimiento")

    R0 = so3.Exp(np.radians(170) * np.array([1.0, 0.3, 0.0]) / np.linalg.norm([1.0, 0.3, 0.0]))
    out2 = cq.simular(np.array([0, 0, 2.0]), np.zeros(3), R0, np.zeros(3), cq.punto_fijo([0, 0, 2.0]), par, k,
                      T=6.0, dt=0.005)
    ax = fig.add_subplot(1, 3, 3)
    ax.plot(out2["t"], [np.degrees(np.arccos(np.clip(R[2, 2], -1, 1))) for R in out2["R"]], color=C["violeta"],
            lw=1.8, label="inclinación de $b_3$ [°]")
    ax2 = ax.twinx()
    ax2.plot(out2["t"], out2["x"][:, 2] - 2.0, color=C["aqua"], lw=1.8, label="error de altura [m]")
    ax2.set_ylabel("error de altura [m]", color=C["aqua"])
    ax.set_ylabel("inclinación [°]", color=C["violeta"])
    ax.set_xlabel("t [s]")
    ax.set_title("(c) Recuperación desde 170°")
    fig.tight_layout()
    guardar(fig, "03_cuadrotor")


# ---------------------------------------------------------------------------------------------
# 4. Frobenius
# ---------------------------------------------------------------------------------------------


def fig_04():
    fig = plt.figure(figsize=(10, 4.2))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    g = np.linspace(-1, 1, 25)
    X, Y = np.meshgrid(g, g)
    for c, col in ((-0.5, "azul"), (0.5, "naranja")):
        ax.plot_surface(X, Y, X * Y + c, color=C[col], alpha=0.25, lw=0)
    # trayectoria con u1 = cos t, u2 = sin 2t sobre la superficie c = 0.5
    t = np.linspace(0, 2 * np.pi, 400)
    x = np.sin(t) * 0.9
    y = 0.5 * (1 - np.cos(2 * t)) * 0.9 - 0.45
    ax.plot(x, y, x * y + 0.5, color=C["texto"], lw=2)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.view_init(elev=22, azim=-55)
    ax.set_title("(a) Involutiva: la trayectoria queda en $z - xy = c$", fontsize=10)

    ax = fig.add_subplot(1, 2, 2)
    # integrador de Brockett: (x, y) recorre un círculo de radio r; z sube 2·área
    r = 1.0
    tt = np.linspace(0, 2 * np.pi, 400)
    xs, ys = r * (np.cos(tt) - 1), r * np.sin(tt)
    dx, dy = np.gradient(xs, tt), np.gradient(ys, tt)
    z = np.concatenate([[0], np.cumsum((xs[1:] * dy[1:] - ys[1:] * dx[1:]) * np.diff(tt))])
    ax.plot(tt, z, color=C["naranja"], lw=2, label="$z(t)$")
    ax.axhline(2 * np.pi * r**2, color=C["texto_sec"], ls="--", lw=1)
    ax.text(0.2, 2 * np.pi * r**2 + 0.2, "$2\\cdot$área $= 2\\pi r^2$", fontsize=9)
    ins = ax.inset_axes([0.58, 0.08, 0.38, 0.38])
    ins.plot(xs, ys, color=C["azul"], lw=1.6)
    ins.set_aspect("equal")
    ins.set_xticks([])
    ins.set_yticks([])
    ins.set_title("$(x, y)$", fontsize=8)
    ax.set_xlabel("t")
    ax.set_ylabel("z")
    ax.set_title("(b) Brockett: un ciclo en $(x, y)$ sube $z$")
    fig.tight_layout()
    guardar(fig, "04_frobenius")


# ---------------------------------------------------------------------------------------------
# 5. Crecimiento y aparcamiento
# ---------------------------------------------------------------------------------------------


def coche_rect(ax, x, y, th, color, L=0.5, W=0.26):
    c, s = np.cos(th), np.sin(th)
    pts = np.array([[-0.15, -W / 2], [L - 0.15, -W / 2], [L - 0.15, W / 2], [-0.15, W / 2]])
    R = np.array([[c, -s], [s, c]])
    pts = pts @ R.T + [x, y]
    ax.add_patch(Polygon(pts, closed=True, fc=C[color] + "30", ec=C[color], lw=1.4))


def maniobra_aparcar(l=1.0, phi=0.5, s=1.2, n=200):
    """Adelante girando a la izquierda, adelante girando a la derecha, atrás en línea recta."""
    q = np.zeros(3)
    tray = [q.copy()]
    for v, ph, dist in ((1, phi, s), (1, -phi, s), (-1, 0.0, None)):
        if dist is None:
            dist = q[0]  # deshacer el avance en x (rumbo ya es 0)
        h = dist / n
        for _ in range(n):
            q = q + h * np.array([v * np.cos(q[2]), v * np.sin(q[2]), v * np.tan(ph) / l])
            tray.append(q.copy())
    return np.array(tray)


def fig_05():
    sistemas = [("uniciclo", nh.uniciclo()), ("coche", nh.coche()), ("coche + remolque", nh.coche_remolque()),
                ("encadenada $n=6$", nh.encadenada(6))]
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.9), gridspec_kw={"width_ratios": [1, 1.25]})
    ax = axs[0]
    nombres = [nom for nom, _ in sistemas]
    for fila, (nom, s) in enumerate(sistemas):
        r = nh.filtracion(s)["crecimiento"]
        for k, rk in enumerate(r):
            lleno = rk == s.n
            ax.add_patch(FancyBboxPatch((k + 0.08, fila + 0.12), 0.84, 0.76, boxstyle="round,pad=0,rounding_size=0.08",
                                        fc=C["aqua"] + ("55" if lleno else "18"), ec=C["aqua"], lw=1.2))
            ax.text(k + 0.5, fila + 0.5, str(rk), ha="center", va="center", fontsize=11,
                    weight="bold" if lleno else "normal")
        ax.text(len(r) + 0.15, fila + 0.5, f"$n = {s.n}$, grado {len(r)}", va="center", fontsize=9,
                color=C["texto_sec"])
    ax.set_xlim(0, 7.4)
    ax.set_ylim(len(sistemas), 0)
    ax.set_yticks(np.arange(len(sistemas)) + 0.5, nombres)
    ax.set_xticks(np.arange(5) + 0.5, [f"$r_{k}$" for k in range(1, 6)])
    ax.tick_params(length=0)
    ax.grid(False)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.set_title("(a) Vectores de crecimiento $r_k = \\dim\\Delta_k$")

    ax = axs[1]
    tr = maniobra_aparcar()
    ax.plot(tr[:, 0], tr[:, 1], color=C["texto_sec"], lw=1.2)
    for i, col in ((0, "azul"), (200, "aqua"), (400, "naranja"), (len(tr) - 1, "violeta")):
        coche_rect(ax, *tr[i], col)
    ax.annotate("", xy=(0, tr[-1, 1]), xytext=(0, 0),
                arrowprops=dict(arrowstyle="-|>", color=C["rojo"], lw=1.8))
    ax.text(0.08, tr[-1, 1] / 2, "desplazamiento\nlateral neto", fontsize=9, color=C["rojo"], va="center")
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("(b) Aparcamiento: la dirección $[g_1,[g_1,g_2]]$")
    fig.tight_layout()
    guardar(fig, "05_crecimiento")


# ---------------------------------------------------------------------------------------------
# 6. Uniciclo en SE(2)
# ---------------------------------------------------------------------------------------------


def fig_06():
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.0))
    ax = axs[0]
    for (x, y, th) in ((0, 0, 0.3), (2.2, 0.6, 1.2), (1.0, 2.0, 2.6), (3.0, 2.3, -0.5)):
        X = se2.from_xytheta(x, y, th)
        R = se2.rotation(X)
        p = np.array([x, y])
        ax.annotate("", xy=p + 0.6 * R[:, 0], xytext=p, arrowprops=dict(arrowstyle="-|>", color=C["azul"], lw=2))
        ax.annotate("", xy=p - 0.6 * R[:, 1], xytext=p,
                    arrowprops=dict(arrowstyle="-|>", color=C["naranja"], lw=2, linestyle="--"))
        ax.add_patch(Wedge(p, 0.28, np.degrees(th) + 10, np.degrees(th) + 100, width=0.04, color=C["aqua"]))
        ax.plot(*p, "o", color=C["texto"], ms=4)
    ax.plot([], [], color=C["azul"], lw=2, label="$\\tilde E_1$: avanzar ($g_1$)")
    ax.plot([], [], color=C["aqua"], lw=2, label="$\\tilde E_3$: girar ($g_2$)")
    ax.plot([], [], color=C["naranja"], lw=2, ls="--", label="$[\\tilde E_1, \\tilde E_3] = -\\tilde E_2$")
    ax.set_aspect("equal")
    ax.set_xlim(-0.8, 4.2)
    ax.set_ylim(-1.0, 3.2)
    ax.legend(fontsize=8.5, loc="upper left")
    ax.set_title("(a) Campos invariantes y su corchete")

    ax = axs[1]
    thmax = 0.3
    for th in np.linspace(-thmax, thmax, 7):
        d = np.array([np.cos(th), np.sin(th)])
        ax.plot([-d[0], d[0]], [-d[1], d[1]], color=C["azul"], lw=1, alpha=0.5)
    poly = np.array([[0, 0], [np.cos(thmax), np.sin(thmax)], [np.cos(thmax), -np.sin(thmax)]]) * 1.05
    ax.add_patch(Polygon(poly, fc=C["azul"] + "22", ec="none"))
    ax.add_patch(Polygon(-poly, fc=C["azul"] + "22", ec="none"))
    ax.annotate("", xy=(0, 0.8), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=C["rojo"], lw=2))
    ax.text(0.05, 0.85, "$(0, \\varepsilon)$: no alcanzable", color=C["rojo"], fontsize=9)
    ax.text(0.55, -0.55, "$(v\\cos\\theta, v\\sin\\theta)$,\n$|\\theta|\\leq 0{,}3$", fontsize=9, color=C["azul"])
    ax.set_aspect("equal")
    ax.set_xlim(-1.2, 1.2)
    ax.set_ylim(-1.0, 1.1)
    ax.axhline(0, color=C["rejilla"], lw=0.8)
    ax.axvline(0, color=C["rejilla"], lw=0.8)
    ax.set_xlabel("$\\dot x$")
    ax.set_ylabel("$\\dot y$")
    ax.set_title("(b) Condición de Brockett")
    fig.tight_layout()
    guardar(fig, "06_uniciclo_se2")


# ---------------------------------------------------------------------------------------------
# 7. Kanayama
# ---------------------------------------------------------------------------------------------


def fig_07():
    tr = un.ocho()
    inits = [se2.from_xytheta(-1.0, 1.5, 2.0), se2.from_xytheta(1.5, -1.5, -1.0), se2.from_xytheta(-2.5, -1.0, 0.0)]
    cols = ["azul", "naranja", "violeta"]
    outs = [un.simular(X0, tr, 30.0, dt=0.01) for X0 in inits]
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    ax = axs[0]
    xd = np.array([se2.translation(X) for X in outs[0]["Xd"]])
    ax.plot(*xd.T, color=C["texto_sec"], lw=1.2, ls="--")
    for o, col in zip(outs, cols):
        p = np.array([se2.translation(X) for X in o["X"]])
        ax.plot(*p.T, color=C[col], lw=1.6)
        pose(ax, o["X"][0], col)
    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title("(a) Trayectorias")
    ax = axs[1]
    o = outs[0]
    for i, (nom, col) in enumerate((("$x_e$", "azul"), ("$y_e$", "naranja"), ("$\\theta_e$", "aqua"))):
        ax.plot(o["t"], o["e"][:, i], color=C[col], lw=1.6, label=nom)
    ax.axhline(0, color=C["rejilla"])
    ax.set_xlabel("t [s]")
    ax.legend(fontsize=9)
    ax.set_title("(b) Error en el marco del robot")
    ax = axs[2]
    for o, col in zip(outs, cols):
        ax.semilogy(o["t"], [un.lyapunov(e) for e in o["e"]], color=C[col], lw=1.6)
    ax.set_xlabel("t [s]")
    ax.set_ylabel("$V$")
    ax.set_title("(c) Lyapunov")
    fig.tight_layout()
    guardar(fig, "07_kanayama")


# ---------------------------------------------------------------------------------------------
# 8. Cierre
# ---------------------------------------------------------------------------------------------


def fig_08():
    fig, ax = lienzo(10, 5.0, (0, 10), (0, 5.0))
    caja(ax, 2.2, 4.3, 3.6, 0.8, "álgebra de un grupo $\\mathfrak{m}$\n(dimensión finita, $AB - BA$)", "azul")
    caja(ax, 7.8, 4.3, 3.6, 0.8, "campos vectoriales\n(dimensión infinita, Isidori)", "naranja")
    puentes = [
        ("Fase 1: campos invariantes por la izquierda\n$[\\tilde A, \\tilde B] = \\widetilde{[A,B]}$", 3.2),
        ("Fase 2: Maurer–Cartan e integrabilidad\nde los jacobianos de un manipulador", 2.35),
        ("Fase 3: error invariante log-lineal\nfrente a linealización exacta", 1.5),
        ("Fase 4: uniciclo, $-\\mathrm{ad}_{u_d}$ contiene $[e_1, e_3]$", 0.65),
    ]
    for texto, y in puentes:
        caja(ax, 5, y, 4.4, 0.7, texto, "aqua", fs=8.5)
        flecha(ax, (2.2, 3.9), (2.8, y + 0.1), curv=0.0, lw=1.0)
        flecha(ax, (7.8, 3.9), (7.2, y + 0.1), curv=0.0, lw=1.0)
    guardar(fig, "08_cierre")


# ---------------------------------------------------------------------------------------------
# 9. Formulario
# ---------------------------------------------------------------------------------------------


def fig_09():
    fig, ax = lienzo(11, 4.6, (0, 11), (0, 4.6))
    ax.text(0.2, 4.35, "cuadrotor", fontsize=10, weight="bold", color=C["azul"])
    caja(ax, 1.3, 3.5, 2.2, 0.8, "$e_x$, $e_v$, $\\ddot x_d$", "azul", fs=9)
    caja(ax, 4.0, 3.5, 2.4, 0.8, "$F_d$\n$f = F_d\\cdot Re_3$", "azul", fs=9)
    caja(ax, 6.8, 3.5, 2.4, 0.8, "$R_d$, $\\Omega_d$, $\\dot\\Omega_d$\n($b_{3d}$, $b_{1d}$)", "azul", fs=9)
    caja(ax, 9.6, 3.5, 2.2, 0.8, "$e_R$, $e_\\Omega$\n$\\to M$", "azul", fs=9)
    flecha(ax, (2.4, 3.5), (2.8, 3.5))
    flecha(ax, (5.2, 3.5), (5.6, 3.5))
    flecha(ax, (8.0, 3.5), (8.5, 3.5))
    ax.text(0.2, 2.05, "uniciclo", fontsize=10, weight="bold", color=C["naranja"])
    caja(ax, 1.3, 1.2, 2.2, 0.8, "$X$, $X_d$", "naranja", fs=9)
    caja(ax, 4.0, 1.2, 2.4, 0.8, "$E = X^{-1}X_d$\n$(x_e, y_e, \\theta_e)$", "naranja", fs=9)
    caja(ax, 6.8, 1.2, 2.4, 0.8, "Kanayama\n$(v, \\omega)$", "naranja", fs=9)
    caja(ax, 9.6, 1.2, 2.2, 0.8, "$X\\,\\mathrm{Exp}(u\\,\\Delta t)$", "naranja", fs=9)
    flecha(ax, (2.4, 1.2), (2.8, 1.2))
    flecha(ax, (5.2, 1.2), (5.6, 1.2))
    flecha(ax, (8.0, 1.2), (8.5, 1.2))
    flecha(ax, (9.6, 0.8), (1.3, 0.8), curv=-0.18, lw=1.0, ls="--")
    flecha(ax, (9.6, 3.1), (1.3, 3.1), curv=-0.18, lw=1.0, ls="--")
    guardar(fig, "09_formulario")


# ---------------------------------------------------------------------------------------------
# 10. Lecturas
# ---------------------------------------------------------------------------------------------


def fig_10():
    refs = ["Lee, Leok y McClamroch (2010)", "Bhat y Bernstein (2000)", "Bullo y Lewis (2005)",
            "Isidori (1995)", "Murray, Li y Sastry (1994)", "Murray y Sastry (1993)", "Lynch y Park (2017)",
            "Brockett (1983)", "Kanayama et al. (1990)", "Solà et al. (2018)", "Barrau y Bonnabel (2017)"]
    M = np.zeros((len(refs), 8))
    tabla = {
        0: {1: 2, 2: 2, 3: 2}, 1: {1: 1}, 2: {1: 1, 2: 1, 4: 1, 6: 1, 8: 1}, 3: {4: 2},
        4: {4: 1, 5: 2}, 5: {5: 1}, 6: {5: 1, 6: 2, 7: 1}, 7: {6: 2}, 8: {7: 2}, 9: {8: 2}, 10: {8: 2},
    }
    for r, d in tabla.items():
        for s, v in d.items():
            M[r, s - 1] = v
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    for r, fila in enumerate(M):
        for s, v in enumerate(fila):
            if v == 2:
                ax.plot(s, r, "o", color=C["azul"], ms=10)
            elif v == 1:
                ax.plot(s, r, "o", mfc="white", mec=C["azul"], mew=1.8, ms=9)
    ax.set_yticks(range(len(refs)), refs)
    ax.set_xticks(range(8), [f"§{i}" for i in range(1, 9)])
    ax.invert_yaxis()
    ax.set_xlim(-0.6, 7.6)
    ax.plot([], [], "o", color=C["azul"], label="lectura principal")
    ax.plot([], [], "o", mfc="white", mec=C["azul"], mew=1.8, label="complementaria")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=2)
    ax.set_title("Qué leer para cada sección de la teoría")
    guardar(fig, "10_lecturas")


FIGURAS = [fig_00, fig_01, fig_02, fig_03, fig_04, fig_05, fig_06, fig_07, fig_08, fig_09, fig_10]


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
