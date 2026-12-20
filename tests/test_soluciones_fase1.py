"""Verificación simbólica (SymPy) y numérica (NumPy) de las soluciones de la Fase 1.

Cada test lleva el número de ejercicio de fase1_grupos_de_lie/soluciones.md.
"""

import numpy as np
import pytest
import sympy as sp

from lielib import se2, so2, so3
from lielib.utils import numerical_jacobian, vec_minus

th, s = sp.symbols("theta s", positive=True)  # θ > 0 evita los Piecewise de θ = 0
E2 = sp.Matrix([[0, -1], [1, 0]])  # [1]ₓ


def skew(w):
    return sp.Matrix([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])


def rot2(a):
    return sp.Matrix([[sp.cos(a), -sp.sin(a)], [sp.sin(a), sp.cos(a)]])


def is_zero(M):
    return all(sp.simplify(e) == 0 for e in sp.Matrix(M))


# ---------------------------------------------------------------------------------------------
# Ejercicio 1
# ---------------------------------------------------------------------------------------------


def test_ej1_axiomas_y_no_conmutatividad(rng):
    for _ in range(20):
        R1, R2 = so3.random(rng), so3.random(rng)
        assert so3.is_valid(R1 @ R2) and so3.is_valid(R1.T)
        assert np.allclose(R1.T @ R1, np.eye(3))
    Rx = so3.Exp([np.pi / 2, 0, 0])
    Rz = so3.Exp([0, 0, np.pi / 2])
    e1 = np.array([1.0, 0, 0])
    assert np.allclose(Rx @ Rz @ e1, [0, 0, 1])
    assert np.allclose(Rz @ Rx @ e1, [0, 1, 0])


def test_ej1_diferencial_suprayectiva():
    """DF(R)[H] = HᵀR + RᵀH tiene rango 6 (= dim Sym(3)) en una rotación racional exacta."""
    A = skew(sp.Rational(1, 2) * sp.Matrix([1, -2, 3]))
    R = (sp.eye(3) - A).inv() * (sp.eye(3) + A)  # transformada de Cayley: rotación racional
    assert R.T * R == sp.eye(3) and R.det() == 1
    Hs = sp.symbols("h0:9")
    H = sp.Matrix(3, 3, Hs)
    D = H.T * R + R.T * H
    comps = [D[i, j] for i in range(3) for j in range(i, 3)]  # 6 componentes de una simétrica
    M = sp.Matrix([[sp.diff(c, h) for h in Hs] for c in comps])
    assert M.rank() == 6


# ---------------------------------------------------------------------------------------------
# Ejercicio 2
# ---------------------------------------------------------------------------------------------


def test_ej2_corchete_es_producto_vectorial():
    a = sp.Matrix(sp.symbols("a1:4", real=True))
    b = sp.Matrix(sp.symbols("b1:4", real=True))
    A, B = skew(a), skew(b)
    assert sp.expand(A * B - B * A - skew(a.cross(b))) == sp.zeros(3)
    # Y exp(tA) ∈ SO(3) para A antisimétrica: comprobación numérica.
    w = np.array([0.3, -1.2, 0.7])
    assert so3.is_valid(so3.Exp(w))


# ---------------------------------------------------------------------------------------------
# Ejercicio 3
# ---------------------------------------------------------------------------------------------


def test_ej3_so2():
    assert sp.simplify((th * E2).exp() - rot2(th)) == sp.zeros(2)
    a, b = 2.0, -2.9
    assert np.allclose(so2.Exp(a) @ so2.Exp(b), so2.Exp(a + b))
    t1, t2 = np.deg2rad(179.0), np.deg2rad(-179.0)
    d = so2.minus(so2.Exp(t2), so2.Exp(t1))[0]
    assert np.isclose(np.rad2deg(d), 2.0)
    media = so2.Log(so2.plus(so2.Exp(t1), 0.5 * d))[0]
    assert np.isclose(abs(np.rad2deg(media)), 180.0)


# ---------------------------------------------------------------------------------------------
# Ejercicio 4
# ---------------------------------------------------------------------------------------------


def test_ej4_rodrigues():
    # Eje unitario genérico parametrizado con dos ángulos.
    al, be = sp.symbols("alpha beta", real=True)
    u = sp.Matrix([sp.cos(al) * sp.cos(be), sp.cos(al) * sp.sin(be), sp.sin(al)])
    U = skew(u)
    # (u^)² = uuᵀ - I  y  (u^)³ = -u^  si ‖u‖ = 1.
    assert is_zero(U * U - (u * u.T - sp.eye(3)))
    assert is_zero(U**3 + U)
    # Las series agrupadas coinciden con sin θ/θ y (1 - cos θ)/θ².
    N = 8
    s_impar = sum((-1) ** k * th ** (2 * k) / sp.factorial(2 * k + 1) for k in range(N))
    s_par = sum((-1) ** k * th ** (2 * k) / sp.factorial(2 * k + 2) for k in range(N))
    assert sp.series(sp.sin(th) / th - s_impar, th, 0, 2 * N).removeO() == 0
    assert sp.series((1 - sp.cos(th)) / th**2 - s_par, th, 0, 2 * N).removeO() == 0


def test_ej4_log_traza(rng):
    for ang in (0.2, 1.0, 2.5, np.pi - 1e-4):
        u = rng.normal(size=3)
        u /= np.linalg.norm(u)
        R = so3.Exp(ang * u)
        assert np.isclose(np.trace(R), 1 + 2 * np.cos(ang))
        assert np.allclose(R - R.T, 2 * np.sin(ang) * so3.hat(u))
        assert np.allclose(R @ u, u)


# ---------------------------------------------------------------------------------------------
# Ejercicio 5
# ---------------------------------------------------------------------------------------------

V_cerrada = sp.sin(th) / th * sp.eye(2) + (1 - sp.cos(th)) / th * E2


def test_ej5_V_integral_y_serie():
    V_int = rot2(s * th).applyfunc(lambda e: sp.integrate(e, (s, 0, 1)))
    assert is_zero(V_int - V_cerrada)
    N = 10
    V_serie = sum(((th * E2) ** j / sp.factorial(j + 1) for j in range(N)), sp.zeros(2))
    diff = (V_cerrada - V_serie).applyfunc(lambda e: sp.series(e, th, 0, N - 1).removeO())
    assert is_zero(diff)


def test_ej5_V_inversa():
    V_inv = th / 2 * sp.Matrix([[sp.cot(th / 2), 1], [-1, sp.cot(th / 2)]])
    assert is_zero((V_cerrada * V_inv - sp.eye(2)).applyfunc(lambda e: e.rewrite(sp.sin)))
    assert np.allclose(
        np.array(V_inv.subs(th, 0.7), dtype=float), se2.V_inv(0.7)
    )


def test_ej5_log_ejemplo():
    X = se2.from_xytheta(1.0, 1.0, np.pi / 2)
    assert np.allclose(se2.Log(X), [np.pi / 2, 0.0, np.pi / 2])


# ---------------------------------------------------------------------------------------------
# Ejercicio 6
# ---------------------------------------------------------------------------------------------


def se2_hat_sym(r1, r2, a):
    return sp.Matrix([[0, -a, r1], [a, 0, r2], [0, 0, 0]])


def test_ej6_adjunta_se2_simbolica():
    tx, ty, phi, r1, r2, a = sp.symbols("t_x t_y phi rho_1 rho_2 a", real=True)
    R = rot2(phi)
    X = sp.Matrix(sp.BlockMatrix([[R, sp.Matrix([tx, ty])], [sp.zeros(1, 2), sp.eye(1)]]))
    Xinv = sp.Matrix(sp.BlockMatrix([[R.T, -R.T * sp.Matrix([tx, ty])], [sp.zeros(1, 2), sp.eye(1)]]))
    M = sp.simplify(X * se2_hat_sym(r1, r2, a) * Xinv)
    lhs = sp.Matrix([M[0, 2], M[1, 2], M[1, 0]])
    Ad = sp.Matrix([[R[0, 0], R[0, 1], ty], [R[1, 0], R[1, 1], -tx], [0, 0, 1]])
    assert is_zero(lhs - Ad * sp.Matrix([r1, r2, a]))


def test_ej6_adjunta_se3(rng):
    from lielib import se3

    for _ in range(5):
        R = so3.random(rng)
        w = rng.normal(size=3)
        assert np.allclose(R @ so3.hat(w) @ R.T, so3.hat(R @ w))  # apartado (b)
        X = se3.random(rng)
        tau = rng.normal(size=6)
        assert np.allclose(X @ se3.hat(tau) @ se3.inverse(X), se3.hat(se3.Ad(X) @ tau))


def test_ej6_homomorfismo(rng):
    X, Y = se2.random(rng), se2.random(rng)
    assert np.allclose(se2.Ad(X @ Y), se2.Ad(X) @ se2.Ad(Y))


# ---------------------------------------------------------------------------------------------
# Ejercicio 7
# ---------------------------------------------------------------------------------------------


def test_ej7_local_global():
    X = se2.from_xytheta(1.0, 1.0, np.pi / 2)
    assert np.allclose(se2.Ad(X), [[0, -1, 1], [1, 0, -1], [0, 0, 1]])
    assert np.allclose(se2.Ad(X) @ [0.1, 0, 0], [0, 0.1, 0])
    d = 0.01
    assert np.allclose(se2.Ad(X) @ [0, 0, d], [d, -d, d])
    for tau in ([0.1, 0, 0], [0, 0, d], [0.3, -0.2, 0.5]):
        assert np.allclose(se2.plus(X, tau), se2.Exp(se2.Ad(X) @ tau) @ X)


# ---------------------------------------------------------------------------------------------
# Ejercicio 8
# ---------------------------------------------------------------------------------------------


def test_ej8_jacobianos_explicitos(rng):
    E = so2.E
    X, Y = se2.random(rng), se2.random(rng)
    R, t = se2.rotation(X), se2.translation(X)
    RY, tY = se2.rotation(Y), se2.translation(Y)
    p = rng.normal(size=2)
    gp = lambda A, d: se2.plus(A, d)  # noqa: E731
    gm = lambda B, A: se2.minus(B, A)  # noqa: E731

    J_inv = np.block([[-R, (E @ t)[:, None]], [np.zeros((1, 2)), -np.ones((1, 1))]])
    assert np.allclose(J_inv, numerical_jacobian(se2.inverse, X, 3, gp, gm), atol=1e-7)

    J_comp = np.block([[RY.T, (E @ RY.T @ tY)[:, None]], [np.zeros((1, 2)), np.ones((1, 1))]])
    assert np.allclose(J_comp, numerical_jacobian(lambda A: A @ Y, X, 3, gp, gm), atol=1e-7)

    # (d) h(X, p) = X⁻¹·p
    h = lambda A, q: se2.act(se2.inverse(A), q)  # noqa: E731
    J_hX = np.column_stack([-np.eye(2), -R.T @ E @ (p - t)])
    assert np.allclose(J_hX, numerical_jacobian(lambda A: h(A, p), X, 3, plus_in=gp), atol=1e-7)
    assert np.allclose(R.T, numerical_jacobian(lambda q: h(X, q), p, 2), atol=1e-7)
    # Regla de la cadena con las funciones de lielib.
    Jg_Y, _ = se2.jac_act(se2.inverse(X), p)
    assert np.allclose(J_hX, Jg_Y @ se2.jac_inverse(X))


# ---------------------------------------------------------------------------------------------
# Ejercicio 9
# ---------------------------------------------------------------------------------------------


def _cov_tangente(Ybar, Ys):
    e = np.array([se2.minus(Y, Ybar) for Y in Ys])
    return e.T @ e / len(e)


@pytest.mark.parametrize("con_incertidumbre_en_X", [False, True])
def test_ej9_propagacion_montecarlo(rng, con_incertidumbre_en_X):
    N = 100_000
    Xbar = se2.from_xytheta(0.5, -1.0, 0.3)
    tau_bar = np.array([1.0, 0.5, 0.8])
    S_tau = np.diag([4e-4, 1e-4, 9e-4])
    S_X = np.diag([1e-4, 4e-4, 2.5e-3])
    d = rng.multivariate_normal(np.zeros(3), S_tau, size=N)
    eps = rng.multivariate_normal(np.zeros(3), S_X, size=N) if con_incertidumbre_en_X else np.zeros((N, 3))
    Ys = [se2.plus(se2.plus(Xbar, e), tau_bar + di) for e, di in zip(eps, d)]
    Ybar = se2.plus(Xbar, tau_bar)
    Jr = se2.Jr(tau_bar)
    S_pred = Jr @ S_tau @ Jr.T
    if con_incertidumbre_en_X:
        A = se2.Ad(se2.inverse(se2.Exp(tau_bar)))
        S_pred = S_pred + A @ S_X @ A.T
    S_mc = _cov_tangente(Ybar, Ys)
    assert np.linalg.norm(S_mc - S_pred) / np.linalg.norm(S_pred) < 0.05


# ---------------------------------------------------------------------------------------------
# Ejercicio 10
# ---------------------------------------------------------------------------------------------


def test_ej10_media_imposible(rng):
    L, sigma, N = 2.0, 0.5, 400_000
    a = rng.normal(0.0, sigma, size=N)
    P = L * np.column_stack([np.cos(a), np.sin(a)])
    assert np.allclose(np.linalg.norm(P, axis=1), L)  # todas las posiciones a distancia L
    mu = P.mean(axis=0)
    assert np.allclose(mu, [L * np.exp(-(sigma**2) / 2), 0.0], atol=5e-3)
    assert np.linalg.norm(mu) < L - 0.2  # la media no es una posición posible
    C = np.cov(P.T)
    assert np.isclose(C[0, 0], L**2 / 2 * (1 - np.exp(-(sigma**2))) ** 2, rtol=0.03)
    assert np.isclose(C[1, 1], L**2 / 2 * (1 - np.exp(-2 * sigma**2)), rtol=0.03)


# ---------------------------------------------------------------------------------------------
# Ejercicio 11
# ---------------------------------------------------------------------------------------------

U_RAC = sp.Matrix([1, 2, 2]) / 3  # eje unitario racional


def _rodrigues_sym(angle, u):
    U = skew(u)
    return sp.eye(3) + sp.sin(angle) * U + (1 - sp.cos(angle)) * U * U


def _Jr_cerrada_sym(angle, u):
    W = angle * skew(u)
    return sp.eye(3) - (1 - sp.cos(angle)) / angle**2 * W + (angle - sp.sin(angle)) / angle**3 * W * W


def test_ej11_Jr_integral():
    integrando = _rodrigues_sym(-s * th, U_RAC)  # Ad_{Exp(-sθ)} = Exp(-sθ) en SO(3)
    Jr_int = integrando.applyfunc(lambda e: sp.integrate(sp.expand(e), (s, 0, 1)))
    assert is_zero(Jr_int - _Jr_cerrada_sym(th, U_RAC))


def test_ej11_Jr_inversa():
    W = th * skew(U_RAC)
    gamma = 1 / th**2 - (1 + sp.cos(th)) / (2 * th * sp.sin(th))
    Jr_inv = sp.eye(3) + W / 2 + gamma * W * W
    prod = (_Jr_cerrada_sym(th, U_RAC) * Jr_inv - sp.eye(3)).applyfunc(sp.trigsimp)
    assert is_zero(prod)
    # Límite del coeficiente en θ → 0.
    assert sp.limit(gamma, th, 0) == sp.Rational(1, 12)


# ---------------------------------------------------------------------------------------------
# Ejercicio 12
# ---------------------------------------------------------------------------------------------


def _bch(G, a, b, orden):
    r = a + b
    if orden >= 2:
        r = r + 0.5 * G.ad(a) @ b
    if orden >= 3:
        r = r + (G.ad(a) @ G.ad(a) @ b + G.ad(b) @ G.ad(b) @ a) / 12.0
    return r


@pytest.mark.parametrize("G", [so3, se2], ids=["SO3", "SE2"])
def test_ej12_bch_ordenes(rng, G):
    a, b = rng.normal(size=G.DOF), rng.normal(size=G.DOF)
    eps = np.logspace(-1, -2.5, 7)
    for orden in (1, 2, 3):
        err = [np.linalg.norm(G.Log(G.Exp(e * a) @ G.Exp(e * b)) - _bch(G, e * a, e * b, orden)) for e in eps]
        pendiente = np.polyfit(np.log(eps), np.log(err), 1)[0]
        assert abs(pendiente - (orden + 1)) < 0.15, (orden, pendiente)


@pytest.mark.parametrize("G", [so3, se2], ids=["SO3", "SE2"])
def test_ej12_conmutador_de_grupo(rng, G):
    a, b = rng.normal(size=G.DOF), rng.normal(size=G.DOF)
    for e in (1e-2, 1e-3):
        C = G.Exp(e * a) @ G.Exp(e * b) @ G.Exp(-e * a) @ G.Exp(-e * b)
        assert np.allclose(G.Log(C) / e**2, G.ad(a) @ b, atol=10 * e)


# ---------------------------------------------------------------------------------------------
# Ejercicio 13 y puente del §12
# ---------------------------------------------------------------------------------------------

x, y = sp.symbols("x y", real=True)
q = sp.Matrix([x, y, th])


def corchete(f, g):
    """Convención de Isidori: [f, g] = (∂g/∂q) f - (∂f/∂q) g."""
    return g.jacobian(q) * f - f.jacobian(q) * g


g1 = sp.Matrix([sp.cos(th), sp.sin(th), 0])
g2 = sp.Matrix([0, 0, 1])


def test_ej13_corchetes_uniciclo():
    g3 = sp.simplify(corchete(g1, g2))
    assert g3 == sp.Matrix([sp.sin(th), -sp.cos(th), 0])
    assert sp.simplify(corchete(g1, g3)) == sp.zeros(3, 1)
    assert sp.simplify(corchete(g2, g3)) == g1
    assert sp.simplify(sp.Matrix.hstack(g1, g2, g3).det()) == 1


def campo_izq(tau):
    """Campo invariante por la izquierda de τ^ ∈ 𝔰𝔢(2) en coordenadas (x, y, θ)."""
    tau = sp.Matrix(tau)
    v = rot2(th) * tau[:2, 0]
    return sp.Matrix([v[0], v[1], tau[2]])


def campo_der(tau):
    """Campo invariante por la derecha: τ^ X, en coordenadas (x, y, θ)."""
    tau = sp.Matrix(tau)
    v = tau[2] * E2 * sp.Matrix([x, y]) + tau[:2, 0]
    return sp.Matrix([v[0], v[1], tau[2]])


def ad_se2_sym(t):
    return sp.Matrix([[0, -t[2], t[1]], [t[2], 0, -t[0]], [0, 0, 0]])


e1, e2, e3 = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])


def test_ej13_campos_invariantes():
    c13 = ad_se2_sym(e1) * e3
    assert c13 == -e2  # [E1, E3] = -E2
    assert ad_se2_sym(e1) * c13 == sp.zeros(3, 1)  # [E1, [E1, E3]] = 0
    assert ad_se2_sym(e3) * c13 == e1  # [E3, [E1, E3]] = E1
    assert campo_izq(e1) == g1 and campo_izq(e3) == g2
    assert sp.simplify(campo_izq(c13) - corchete(g1, g2)) == sp.zeros(3, 1)


@pytest.mark.parametrize("a,b", [(e1, e3), (e2, e3), (sp.Matrix([1, 2, -1]), sp.Matrix([0, -1, 3]))])
def test_puente_signo_invariantes(a, b):
    """[Ã, B̃] = ([A,B])~ para invariantes por la izquierda; signo opuesto por la derecha."""
    c = ad_se2_sym(a) * b
    assert sp.simplify(corchete(campo_izq(a), campo_izq(b)) - campo_izq(c)) == sp.zeros(3, 1)
    assert sp.simplify(corchete(campo_der(a), campo_der(b)) + campo_der(c)) == sp.zeros(3, 1)


def test_ej13_aparcamiento():
    def avanzar(p, t):
        return np.array([p[0] + t * np.cos(p[2]), p[1] + t * np.sin(p[2]), p[2]])

    def girar(p, t):
        return p + np.array([0.0, 0.0, t])

    p0 = np.array([0.3, -0.2, 0.7])
    corch = np.array([np.sin(p0[2]), -np.cos(p0[2]), 0.0])
    for t in (1e-2, 1e-3):
        p = girar(avanzar(girar(avanzar(p0, t), t), -t), -t)
        assert np.allclose((p - p0) / t**2, corch, atol=2 * t)
    # Lo mismo en el grupo: conmutador de Exp.
    t = 1e-3
    X0 = se2.from_xytheta(*p0)
    E1, E3 = np.array([1.0, 0, 0]), np.array([0, 0, 1.0])
    C = se2.Exp(t * E1) @ se2.Exp(t * E3) @ se2.Exp(-t * E1) @ se2.Exp(-t * E3)
    X1 = X0 @ C
    assert np.allclose((se2.to_xytheta(X1) - p0) / t**2, corch, atol=2e-3)


# ---------------------------------------------------------------------------------------------
# Ejercicio 14
# ---------------------------------------------------------------------------------------------


def test_ej14_serie_simbolica_se2():
    r1, r2 = sp.symbols("rho_1 rho_2", real=True)
    rho = sp.Matrix([r1, r2])
    # Exp(-sτ): rotación R(-sθ) y traslación V(-sθ)(-sρ) = -(sin(sθ)/θ) ρ + ((1 - cos(sθ))/θ) Eρ.
    Rm = rot2(-s * th)
    t = -(sp.sin(s * th) / th) * rho + ((1 - sp.cos(s * th)) / th) * E2 * rho
    Ad = sp.Matrix([[Rm[0, 0], Rm[0, 1], t[1]], [Rm[1, 0], Rm[1, 1], -t[0]], [0, 0, 1]])
    Jr_int = Ad.applyfunc(lambda e: sp.integrate(sp.expand(e), (s, 0, 1)))
    a = sp.sin(th) / th
    c2 = (1 - sp.cos(th)) / th**2
    c3 = (th - sp.sin(th)) / th**3
    b = th * c2
    Jr_cerrada = sp.Matrix(
        [[a, b, th * c3 * r1 - c2 * r2], [-b, a, c2 * r1 + th * c3 * r2], [0, 0, 1]]
    )
    assert is_zero(Jr_int - Jr_cerrada)
    # Y coincide numéricamente con lielib.
    vals = {th: 0.9, r1: 1.0, r2: 2.0}
    assert np.allclose(np.array(Jr_cerrada.subs(vals), dtype=float), se2.Jr([1.0, 2.0, 0.9]))


def test_vec_minus_es_resta():
    assert np.allclose(vec_minus([3.0, 1.0], [1.0, 1.0]), [2.0, 0.0])
