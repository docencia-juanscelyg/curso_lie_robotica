"""Verificación de las soluciones de la Fase 4 (fase4_control_geometrico/soluciones.md).

Cada test lleva el número del ejercicio. Convenciones: X ⊕ τ = X Exp(τ); SE(2) τ = (ρx, ρy, θ);
z del mundo hacia arriba; corchete de Isidori [f, g] = (∂g/∂q) f − (∂f/∂q) g.
"""

import numpy as np
import pytest
import sympy as sp

from lielib import cuadrotor as C
from lielib import noholonomos as N
from lielib import se2, so3
from lielib import uniciclo as U
from lielib.utils import numerical_jacobian as _nj

J_QUAD = C.Parametros().J


def numerical_jacobian(f, x):
    x = np.asarray(x, float)
    return _nj(f, x, x.size)


def angulo_eje(rng):
    n = rng.normal(size=3)
    return rng.uniform(0, np.pi), n / np.linalg.norm(n)


# ---------------------------------------------------------------------------------------------
# Ejercicio 1
# ---------------------------------------------------------------------------------------------


def test_ej1_traza_y_gradiente():
    rng = np.random.default_rng(1)
    for _ in range(10):
        M, s = rng.normal(size=(3, 3)), rng.normal(size=3)
        assert np.isclose(-0.5 * np.trace(M @ so3.hat(s)), 0.5 * so3.vee(M - M.T) @ s)
        R, Rd = so3.random(rng), so3.random(rng)
        g = numerical_jacobian(lambda z: np.array([C.psi(R @ so3.Exp(z), Rd)]), np.zeros(3)).ravel()
        np.testing.assert_allclose(g, C.error_R(R, Rd), atol=1e-8)
        a, n = angulo_eje(rng)
        R = Rd @ so3.Exp(a * n)
        assert np.isclose(C.psi(R, Rd), 1 - np.cos(a))
        np.testing.assert_allclose(C.error_R(R, Rd), np.sin(a) * n, atol=1e-12)
        # d) misma dirección que Log, igual a primer orden
        np.testing.assert_allclose(np.cross(C.error_R(R, Rd), so3.Log(Rd.T @ R)), 0, atol=1e-12)
    eps = 1e-4
    R = so3.Exp([eps, 0, 0])
    assert np.abs(C.error_R(R, np.eye(3)) - so3.Log(R)).max() < eps**3


# ---------------------------------------------------------------------------------------------
# Ejercicio 2
# ---------------------------------------------------------------------------------------------


def test_ej2_derivadas_y_C():
    rng = np.random.default_rng(2)
    for _ in range(5):
        A, x = rng.normal(size=(3, 3)), rng.normal(size=3)
        np.testing.assert_allclose(so3.vee(so3.hat(x) @ A + A.T @ so3.hat(x)), (np.trace(A) * np.eye(3) - A) @ x,
                                   atol=1e-12)
        R, Rd = so3.random(rng), so3.random(rng)
        Om, Omd = rng.normal(size=3), rng.normal(size=3)
        eOm = C.error_Omega(R, Om, Rd, Omd)
        h = 1e-6
        Rt = lambda s: (R @ so3.Exp(s * Om), Rd @ so3.Exp(s * Omd))  # noqa: E731
        Rtil = lambda s: Rt(s)[1].T @ Rt(s)[0]  # noqa: E731
        dRtil = (Rtil(h) - Rtil(-h)) / (2 * h)
        np.testing.assert_allclose(dRtil, Rtil(0) @ so3.hat(eOm), atol=1e-7)
        dpsi = (C.psi(*Rt(h)) - C.psi(*Rt(-h))) / (2 * h)
        assert np.isclose(dpsi, C.error_R(R, Rd) @ eOm, atol=1e-7)
        deR = (C.error_R(*Rt(h)) - C.error_R(*Rt(-h))) / (2 * h)
        Rti = Rd.T @ R
        Cm = 0.5 * (np.trace(Rti.T) * np.eye(3) - Rti.T)
        np.testing.assert_allclose(deR, Cm @ eOm, atol=1e-7)
        a, n = angulo_eje(rng)
        Rti = so3.Exp(a * n)
        Cm = 0.5 * (np.trace(Rti.T) * np.eye(3) - Rti.T)
        sv = np.sort(np.linalg.svd(Cm)[1])
        np.testing.assert_allclose(sv, np.sort([abs(np.cos(a)), np.cos(a / 2), np.cos(a / 2)]), atol=1e-12)
        assert sv.max() <= 1 + 1e-12
        np.testing.assert_allclose(Cm @ n, np.cos(a) * n, atol=1e-12)
    n = np.array([0.0, 0.6, 0.8])
    Rti = so3.Exp(np.pi * n)
    np.testing.assert_allclose(0.5 * (np.trace(Rti.T) * np.eye(3) - Rti.T), -np.outer(n, n), atol=1e-12)


# ---------------------------------------------------------------------------------------------
# Ejercicio 3
# ---------------------------------------------------------------------------------------------


def test_ej3_identidad_y_cotas():
    rng = np.random.default_rng(3)
    psi1 = 1.5
    for _ in range(50):
        R, Rd = so3.random(rng), so3.random(rng)
        p, e = C.psi(R, Rd), C.error_R(R, Rd)
        assert np.isclose(e @ e, p * (2 - p))
        assert 0.5 * e @ e <= p + 1e-12
        if p <= psi1:
            assert p <= e @ e / (2 - psi1) + 1e-12
    R = so3.Exp([np.pi, 0, 0])
    assert np.isclose(C.psi(R, np.eye(3)), 2) and np.linalg.norm(C.error_R(R, np.eye(3))) < 1e-12


# ---------------------------------------------------------------------------------------------
# Ejercicio 4
# ---------------------------------------------------------------------------------------------


def grad_psiG(R, G):
    return 0.5 * so3.vee(G @ R - R.T @ G)


def test_ej4_puntos_criticos():
    G = np.diag([1.0, 2.0, 3.0])
    criticos = [np.eye(3), np.diag([1.0, -1, -1]), np.diag([-1.0, 1, -1]), np.diag([-1.0, -1, 1])]
    for R in criticos:
        np.testing.assert_allclose(grad_psiG(R, G), 0, atol=1e-15)
    rng = np.random.default_rng(4)
    R = so3.random(rng)
    g = numerical_jacobian(lambda z: np.array([0.5 * np.trace(G @ (np.eye(3) - R @ so3.Exp(z)))]), np.zeros(3))
    np.testing.assert_allclose(g.ravel(), grad_psiG(R, G), atol=1e-8)
    # descenso de gradiente desde muchos puntos: solo se llega a los cuatro críticos
    for _ in range(40):
        R = so3.random(rng)
        for _ in range(3000):
            R = R @ so3.Exp(-0.2 * grad_psiG(R, G))
        assert min(np.abs(R - Rc).max() for Rc in criticos) < 1e-5
    # con G = I, cualquier giro de π es crítico
    for _ in range(5):
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        np.testing.assert_allclose(C.error_R(so3.Exp(np.pi * n), np.eye(3)), 0, atol=1e-12)
        assert np.linalg.norm(grad_psiG(so3.Exp(np.pi * n), G)) > 1e-3 or np.isclose(np.abs(n).max(), 1)


# ---------------------------------------------------------------------------------------------
# Ejercicio 5
# ---------------------------------------------------------------------------------------------


def test_ej5_lyapunov_y_equilibrio_espurio():
    rng = np.random.default_rng(5)
    kR, kOm = 1.0, 0.4
    Rd = np.eye(3)
    for _ in range(10):
        R, Om = so3.random(rng), rng.normal(size=3)
        M = -kR * C.error_R(R, Rd) - kOm * Om
        dOm = np.linalg.solve(J_QUAD, M - np.cross(Om, J_QUAD @ Om))
        V = lambda s: kR * C.psi(R @ so3.Exp(s * Om), Rd) + 0.5 * (Om + s * dOm) @ J_QUAD @ (Om + s * dOm)  # noqa
        h = 1e-6
        assert np.isclose((V(h) - V(-h)) / (2 * h), -kOm * Om @ Om, atol=1e-6)
    ley = lambda t, R, Om: C.control_actitud(R, Om, Rd, np.zeros(3), np.zeros(3), J_QUAD, kR, kOm)  # noqa: E731
    o = C.simular_actitud(so3.Exp(np.radians(179) * np.array([1.0, 0, 0])), np.zeros(3), J_QUAD, ley, 15.0, 0.005)
    assert C.psi(o["R"][-1], Rd) < 1e-6
    o = C.simular_actitud(np.diag([1.0, -1, -1]), np.zeros(3), J_QUAD, ley, 10.0, 0.01)
    assert C.psi(o["R"][-1], Rd) == 2.0
    o = C.simular_actitud(so3.Exp([np.pi, 0, 0]), np.zeros(3), J_QUAD, ley, 20.0, 0.005)
    assert C.psi(o["R"][-1], Rd) < 1.99
    # c) un punto cercano con Ω = 0 tiene menos energía
    eps = 1e-3
    assert kR * C.psi(so3.Exp([np.pi - eps, 0, 0]), Rd) < 2 * kR


# ---------------------------------------------------------------------------------------------
# Ejercicio 6
# ---------------------------------------------------------------------------------------------


def test_ej6_lazo_cerrado_y_polos():
    rng = np.random.default_rng(6)
    kR, kOm = 3.0, 1.2
    R, Rd = so3.random(rng), so3.random(rng)
    Om, Omd, dOmd = rng.normal(size=(3, 3))
    M = C.control_actitud(R, Om, Rd, Omd, dOmd, J_QUAD, kR, kOm)
    dOm = np.linalg.solve(J_QUAD, M - np.cross(Om, J_QUAD @ Om))
    h = 1e-6
    st = lambda s: (R @ so3.Exp(s * Om), Om + s * dOm, Rd @ so3.Exp(s * Omd), Omd + s * dOmd)  # noqa: E731
    deOm = (C.error_Omega(*st(h)) - C.error_Omega(*st(-h))) / (2 * h)
    eR, eOm = C.error_R(R, Rd), C.error_Omega(R, Om, Rd, Omd)
    np.testing.assert_allclose(J_QUAD @ deOm, -kR * eR - kOm * eOm, atol=1e-6)
    V0 = lambda s: 0.5 * C.error_Omega(*st(s)) @ J_QUAD @ C.error_Omega(*st(s)) + kR * C.psi(st(s)[0], st(s)[2])  # noqa
    assert np.isclose((V0(h) - V0(-h)) / (2 * h), -kOm * eOm @ eOm, atol=1e-6)
    # c) polos con J = jI: jacobiano numérico del lazo cerrado en (θ, ė) alrededor del origen
    j = 0.1
    J = j * np.eye(3)
    kOm_c = 2 * np.sqrt(j * kR)

    def f(z):
        th, w = z[:3], z[3:]
        R = so3.Exp(th)
        M = C.control_actitud(R, w, np.eye(3), np.zeros(3), np.zeros(3), J, kR, kOm_c)
        dw = np.linalg.solve(J, M - np.cross(w, J @ w))
        return np.concatenate([so3.Jr_inv(th) @ w, dw])

    A = numerical_jacobian(f, np.zeros(6))
    eig = np.linalg.eigvals(A)
    np.testing.assert_allclose(eig.real, -np.sqrt(kR / j), atol=1e-3)
    np.testing.assert_allclose(eig.imag, 0, atol=1e-3)


# ---------------------------------------------------------------------------------------------
# Ejercicio 7
# ---------------------------------------------------------------------------------------------


def test_ej7_traslacion_y_error_de_masa():
    rng = np.random.default_rng(7)
    par, k = C.Parametros(), C.Ganancias()
    ref = C.lemniscata()
    for _ in range(5):
        x, v, Om = rng.normal(size=(3, 3))
        R = so3.random(rng)
        t = rng.uniform(0, 10)
        f, M, info = C.controlador(t, x, v, R, Om, ref, par, k)
        dv = C.dinamica(x, v, R, Om, f, M, par)[1]
        dev = dv - ref.x(t)[2]
        X = (info["Fd"] @ R[:, 2]) * R[:, 2] - info["Fd"]
        np.testing.assert_allclose(par.m * dev, -k.kx * info["ex"] - k.kv * info["ev"] + X, atol=1e-10)
        b3d = info["Rd"][:, 2]
        beta = np.arccos(np.clip(b3d @ R[:, 2], -1, 1))
        assert np.isclose(np.linalg.norm(X), np.linalg.norm(info["Fd"]) * np.sin(beta))
    for _ in range(50):  # b) cota con Ψ < 1
        Rd = so3.random(rng)
        a, n = angulo_eje(rng)
        R = Rd @ so3.Exp(0.5 * np.pi * (a / np.pi) * n)
        Fd = rng.normal(size=3)
        Fd = np.linalg.norm(Fd) * Rd[:, 2]
        X = (Fd @ R[:, 2]) * R[:, 2] - Fd
        assert np.linalg.norm(X) <= np.linalg.norm(Fd) * np.linalg.norm(C.error_R(R, Rd)) + 1e-12
    # c) vuelo estacionario con guiñada
    psi_d = 0.7
    f, M, info = C.controlador(0.0, np.array([1.0, 2, 3]), np.zeros(3), np.eye(3), np.zeros(3),
                               C.punto_fijo([1.0, 2, 3], guinada=psi_d), par, k)
    Rz = so3.Exp([0, 0, psi_d])
    np.testing.assert_allclose(info["Rd"], Rz, atol=1e-12)
    # d) error de masa
    phat = C.Parametros(m=0.9 * par.m)
    o = C.simular(np.array([0, 0, 1.0]), np.zeros(3), np.eye(3), np.zeros(3), C.punto_fijo([0, 0, 1.0]), phat, k,
                  T=20.0, dt=0.01, par_real=par)
    assert np.isclose(o["ex"][-1][2], (phat.m - par.m) * par.g / k.kx, rtol=1e-4)
    assert o["ex"][-1][2] < 0


# ---------------------------------------------------------------------------------------------
# Ejercicio 8
# ---------------------------------------------------------------------------------------------


def test_ej8_derivadas_normalizadas_y_Omega_d():
    rng = np.random.default_rng(8)
    for _ in range(5):
        c = rng.normal(size=(3, 3))
        u = lambda t: c[0] + c[1] * t + c[2] * t**2 + np.array([3.0, 0, 0])  # noqa: E731
        t = 0.3
        n, dn, ddn = C.normalizar(u(t), c[1] + 2 * c[2] * t, 2 * c[2])
        assert abs(n @ dn) < 1e-12
        h = 1e-5
        nn = lambda s: u(s) / np.linalg.norm(u(s))  # noqa: E731
        np.testing.assert_allclose(dn, (nn(t + h) - nn(t - h)) / (2 * h), atol=1e-8)
        np.testing.assert_allclose(ddn, (nn(t + h) - 2 * nn(t) + nn(t - h)) / h**2, atol=1e-4)
    # b) Ω̇_d frente a diferencias finitas de R_d en una referencia analítica (sin realimentación)
    b3 = lambda t: np.array([np.sin(t), 0.3 * np.cos(2 * t), 2.0])  # noqa: E731
    b1 = lambda t: np.array([np.cos(0.4 * t), np.sin(0.4 * t), 0.0])  # noqa: E731

    def Rd_y_derivadas(t, h=1e-4):
        n3 = C.normalizar(b3(t), (b3(t + h) - b3(t - h)) / (2 * h), (b3(t + h) - 2 * b3(t) + b3(t - h)) / h**2)
        d1 = (b1(t + h) - b1(t - h)) / (2 * h)
        dd1 = (b1(t + h) - 2 * b1(t) + b1(t - h)) / h**2
        return C.actitud_deseada(*n3, b1(t), d1, dd1)

    t, h = 0.8, 1e-4
    Rd, Omd, dOmd = Rd_y_derivadas(t)
    Rp, Rm = Rd_y_derivadas(t + h)[0], Rd_y_derivadas(t - h)[0]
    np.testing.assert_allclose(Rd.T @ (Rp - Rm) / (2 * h), so3.hat(Omd), atol=1e-5)
    ddR = (Rp - 2 * Rd + Rm) / h**2
    np.testing.assert_allclose(ddR, Rd @ (so3.hat(Omd) @ so3.hat(Omd) + so3.hat(dOmd)), atol=1e-3)


# ---------------------------------------------------------------------------------------------
# Ejercicio 9
# ---------------------------------------------------------------------------------------------


def test_ej9_frobenius_y_brockett():
    x, y, z = sp.symbols("x y z")
    q = sp.Matrix([x, y, z])
    g1, g2 = sp.Matrix([1, 0, y]), sp.Matrix([0, 1, x])
    assert N.corchete(g1, g2, q) == sp.zeros(3, 1)
    dh = sp.Matrix([[sp.diff(z - x * y, s) for s in (x, y, z)]])
    assert dh * g1 == sp.zeros(1, 1) and dh * g2 == sp.zeros(1, 1)
    hb = N.heisenberg()
    assert N.corchete(*hb.g, hb.q) == sp.Matrix([0, 0, 2])
    # Δz = 2·área en un círculo de radio r
    r = 0.7
    t = np.linspace(0, 2 * np.pi, 20001)
    xs, ys = r * np.cos(t) + 0.3, r * np.sin(t) - 0.2
    dz = np.trapezoid(xs * np.gradient(ys, t) - ys * np.gradient(xs, t), t)
    assert np.isclose(dz, 2 * np.pi * r**2, rtol=1e-6)
    # c) forma encadenada de dimensión 3 → Brockett
    z1, z2, z3, u1, u2 = sp.symbols("z1 z2 z3 u1 u2")
    zd = {z1: u1, z2: u2, z3: z2 * u1}
    X, Y, Z = z2, z1, 2 * z3 - z1 * z2
    d = lambda e: sum(sp.diff(e, s) * v for s, v in zd.items())  # noqa: E731
    assert sp.simplify(d(Z) - (X * d(Y) - Y * d(X))) == 0
    assert d(X) == u2 and d(Y) == u1


# ---------------------------------------------------------------------------------------------
# Ejercicio 10
# ---------------------------------------------------------------------------------------------


def test_ej10_crecimiento_coche_y_encadenada():
    s = N.coche()
    x, y, th, ph = s.q
    l = sp.Symbol("l", positive=True)
    g1, g2 = s.g
    c1 = N.corchete(g1, g2, s.q)
    c2 = N.corchete(g1, c1, s.q)
    assert sp.simplify(c1 - sp.Matrix([0, 0, -1 / (l * sp.cos(ph) ** 2), 0])) == sp.zeros(4, 1)
    assert sp.simplify(c2 - sp.Matrix([-sp.sin(th), sp.cos(th), 0, 0]) / (l * sp.cos(ph) ** 2)) == sp.zeros(4, 1)
    det = sp.simplify(sp.Matrix.hstack(g1, g2, c1, c2).det())
    assert sp.simplify(det - 1 / (l**2 * sp.cos(ph) ** 4)) == 0
    for n in range(4, 8):
        s = N.encadenada(n)
        g1, g2 = s.g
        ad = g2
        for k in range(1, n - 1):
            ad = N.corchete(g1, ad, s.q)
            e = sp.zeros(n, 1)
            e[k + 1] = (-1) ** k
            assert ad == e
            assert N.corchete(g2, ad, s.q) == sp.zeros(n, 1)
        assert N.filtracion(s)["crecimiento"] == tuple(range(2, n + 1))


# ---------------------------------------------------------------------------------------------
# Ejercicio 11
# ---------------------------------------------------------------------------------------------


def test_ej11_formas_encadenadas():
    x, y, th, v, w = sp.symbols("x y theta v omega", real=True)
    z = sp.Matrix([th, x * sp.cos(th) + y * sp.sin(th), x * sp.sin(th) - y * sp.cos(th)])
    zd = z.jacobian([x, y, th]) * sp.Matrix([v * sp.cos(th), v * sp.sin(th), w])
    assert sp.simplify(zd - sp.Matrix([w, v - z[2] * w, z[1] * w])) == sp.zeros(3, 1)
    # b) (z2, −z3) = −traslación de X⁻¹
    rng = np.random.default_rng(11)
    for _ in range(5):
        xv, yv, tv = rng.normal(size=3)
        Xi = se2.inverse(se2.from_xytheta(xv, yv, tv))
        zz = [float(e.subs({x: xv, y: yv, th: tv})) for e in z]
        np.testing.assert_allclose(-se2.translation(Xi), [zz[1], -zz[2]], atol=1e-12)
    # c) coche
    s = N.coche()
    xc, yc, thc, ph = s.q
    l = sp.Symbol("l", positive=True)
    vc, wc = sp.symbols("v w")
    zc = sp.Matrix([xc, sp.tan(ph) / (l * sp.cos(thc) ** 3), sp.tan(thc), yc])
    zcd = zc.jacobian(s.q) * s.campo((vc, wc))
    u1 = vc * sp.cos(thc)
    u2 = wc / (l * sp.cos(ph) ** 2 * sp.cos(thc) ** 3) + 3 * vc * sp.sin(thc) * sp.tan(ph) ** 2 / (l**2 * sp.cos(thc) ** 4)
    assert sp.simplify(zcd - sp.Matrix([u1, u2, zc[1] * u1, zc[2] * u1])) == sp.zeros(4, 1)


# ---------------------------------------------------------------------------------------------
# Ejercicio 12
# ---------------------------------------------------------------------------------------------


def test_ej12_hall_witt_y_uniciclo():
    base = N.base_hall(2, 4)
    assert [N.texto(w) for w in base] == ["g1", "g2", "[g1,g2]", "[g1,[g1,g2]]", "[g2,[g1,g2]]",
                                          "[g1,[g1,[g1,g2]]]", "[g2,[g1,[g1,g2]]]", "[g2,[g2,[g1,g2]]]"]
    assert (0, (1, (0, 1))) not in base
    assert [N.witt(2, L) for L in range(1, 7)] == [2, 1, 2, 3, 6, 9]
    assert [N.witt(3, L) for L in range(1, 5)] == [3, 3, 8, 18]
    s = N.coche()
    a, b = s.g
    c = N.corchete(a, b, s.q)
    lhs = N.corchete(a, N.corchete(b, c, s.q), s.q)
    rhs = N.corchete(b, N.corchete(a, c, s.q), s.q)
    assert sp.simplify(lhs - rhs) == sp.zeros(4, 1)
    u = N.uniciclo()
    th = u.q[2]
    val = {N.texto(w): sp.simplify(N.evaluar_palabra(w, u)) for w in N.base_hall(2, 3)}
    assert val["[g1,[g1,g2]]"] == sp.zeros(3, 1)
    assert sp.simplify(val["[g2,[g1,g2]]"] - u.g[0]) == sp.zeros(3, 1)
    E1, E2, E3 = (se2.hat(e) for e in np.eye(3))
    np.testing.assert_allclose(E1 @ (-E2) - (-E2) @ E1, 0)
    np.testing.assert_allclose(E3 @ (-E2) - (-E2) @ E3, E1)
    assert th in val["[g1,g2]"].free_symbols


# ---------------------------------------------------------------------------------------------
# Ejercicio 13
# ---------------------------------------------------------------------------------------------


def test_ej13_brockett_y_linealizaciones():
    rng = np.random.default_rng(13)
    # la componente lateral de F(q, u) en ejes del mundo nunca es (0, ε, 0) con |θ| < π/2
    eps = 0.1
    th = rng.uniform(-1.2, 1.2, 20000)
    v = rng.uniform(-5, 5, 20000)
    F = np.stack([v * np.cos(th), v * np.sin(th)], axis=1)
    dist = np.min(np.linalg.norm(F - [0, eps], axis=1))
    assert dist > eps * np.cos(1.2) * 0.99
    # linealización en el equilibrio
    B = np.array([[1.0, 0], [0, 0], [0, 1]])
    assert np.linalg.matrix_rank(np.hstack([B, 0 * B, 0 * B])) == 2
    # a lo largo de una recta (en el álgebra)
    A, B = U.lineal_error([1.5, 0.0])
    assert np.linalg.matrix_rank(np.hstack([B, A @ B])) == 3


# ---------------------------------------------------------------------------------------------
# Ejercicio 14
# ---------------------------------------------------------------------------------------------


def test_ej14_error_y_lyapunov():
    rng = np.random.default_rng(14)
    for _ in range(5):
        X, Xd = se2.random(rng), se2.random(rng)
        u, ud = np.array([rng.normal(), 0, rng.normal()]), np.array([rng.normal(), 0, rng.normal()])
        h = 1e-6
        Et = lambda s: se2.inverse(X @ se2.Exp(s * u)) @ (Xd @ se2.Exp(s * ud))  # noqa: E731
        dE = (Et(h) - Et(-h)) / (2 * h)
        E = Et(0)
        np.testing.assert_allclose(dE, -se2.hat(u) @ E + E @ se2.hat(ud), atol=1e-7)
        e = U.error(X, Xd)
        de = numerical_jacobian(lambda s: U.error(X @ se2.Exp(s[0] * u), Xd @ se2.Exp(s[0] * ud)), np.zeros(1))
        np.testing.assert_allclose(de.ravel(), U.dinamica_error(e, u[[0, 2]], ud[[0, 2]]), atol=1e-7)
        k = (1.0, 4.0, 2.0)
        uk = U.kanayama(e, ud[[0, 2]], *k)
        g = numerical_jacobian(lambda z: np.array([U.lyapunov(z, k[1])]), e).ravel()
        assert np.isclose(g @ U.dinamica_error(e, uk, ud[[0, 2]]),
                          -k[0] * e[0] ** 2 - ud[0] * k[2] * np.sin(e[2]) ** 2 / k[1], atol=1e-7)
    # d) V(0) < 2/k_y con rumbo casi opuesto: el rumbo nunca cruza ±π
    tr = U.circulo()
    X0 = tr.X(0.0) @ se2.Exp([0.0, 0.0, -3.0])
    assert U.lyapunov(U.error(X0, tr.X(0.0))) < 2 / 4.0
    o = U.simular(X0, tr, 30.0)
    assert np.abs(o["e"][:, 2]).max() < np.pi - 1e-3
    assert np.linalg.norm(o["e"][-1]) < 1e-3


# ---------------------------------------------------------------------------------------------
# Ejercicio 15
# ---------------------------------------------------------------------------------------------


def test_ej15_puente_controlabilidad():
    for ud in ([1.0, 0.0], [0.0, 0.8], [0.7, -0.4], [0.0, 0.0]):
        A, B = U.lineal_error(ud)
        u_d = np.array([ud[0], 0, ud[1]])
        np.testing.assert_allclose(A, -se2.ad(u_d))
        # A frente al jacobiano de la dinámica exacta del error en Log(E)
        Aex = numerical_jacobian(
            lambda xi: se2.vee(-se2.hat(u_d) @ se2.Exp(xi) + se2.Exp(xi) @ se2.hat(u_d)), np.zeros(3))
        np.testing.assert_allclose(A, Aex, atol=1e-8)
        rango = np.linalg.matrix_rank(np.hstack([B, A @ B, A @ A @ B]))
        assert rango == (3 if np.any(np.asarray(ud) != 0) else 2)
        np.testing.assert_allclose((A @ B)[:, 1], se2.ad(u_d) @ [0, 0, 1])
        E1, E3 = se2.hat([1, 0, 0]), se2.hat([0, 0, 1])
        np.testing.assert_allclose((A @ B)[:, 1], ud[0] * se2.vee(E1 @ E3 - E3 @ E1), atol=1e-15)
    # d) polinomio característico del bloque lateral en una recta
    vd, ky, kth, kx = 0.8, 4.0, 2.0, 1.0
    A, B = U.lineal_error([vd, 0.0])
    K = np.array([[kx, 0, 0], [0, vd * ky, vd * kth]])
    Acl = A + B @ K  # w = (δv, δω) = K ξ y B = −[e₁ e₃]: ξ̇ = (A + BK) ξ
    lat = Acl[1:, 1:]
    np.testing.assert_allclose(np.poly(lat), [1, vd * kth, vd**2 * ky], atol=1e-12)
