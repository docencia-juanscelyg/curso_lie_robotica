"""Verificación de las soluciones de la Fase 2 (fase2_cinematica_screw/soluciones.md).

Cada test lleva el número del ejercicio. Convenciones: twists y ejes 𝒮 = (v, ω); wrenches ℱ = (f, m).
"""

import numpy as np
import pytest
import sympy as sp

from lielib import poe, se2, se3, so3
from lielib.utils import numerical_jacobian

# ---------------------------------------------------------------------------------------------
# Utilidades simbólicas
# ---------------------------------------------------------------------------------------------


def skew(w):
    w = sp.Matrix(w)
    return sp.Matrix([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])


def hat6(xi):
    xi = sp.Matrix(xi)
    H = sp.zeros(4, 4)
    H[:3, :3] = skew(xi[3:, 0])
    H[:3, 3] = xi[:3, 0]
    return H


def vee6(H):
    return sp.Matrix([H[0, 3], H[1, 3], H[2, 3], H[2, 1], H[0, 2], H[1, 0]])


def Ad6(T):
    R, t = T[:3, :3], T[:3, 3]
    A = sp.zeros(6, 6)
    A[:3, :3] = R
    A[:3, 3:] = skew(t) * R
    A[3:, 3:] = R
    return A


def ad6(xi):
    xi = sp.Matrix(xi)
    A = sp.zeros(6, 6)
    A[:3, :3] = skew(xi[3:, 0])
    A[:3, 3:] = skew(xi[:3, 0])
    A[3:, 3:] = skew(xi[3:, 0])
    return A


def homog(R, t):
    T = sp.eye(4)
    T[:3, :3] = R
    T[:3, 3] = sp.Matrix(t)
    return T


def rodrigues(s, th):
    """Rotación de ángulo th alrededor del eje unitario s (simbólica)."""
    K = skew(s)
    return sp.eye(3) + sp.sin(th) * K + (1 - sp.cos(th)) * K * K


def exp_screw(s, q, h, th):
    """Exp(𝒮θ) por la fórmula del ejercicio 4 (eje unitario s por q, paso h)."""
    R = rodrigues(s, th)
    return homog(R, (sp.eye(3) - R) * sp.Matrix(q) + h * th * sp.Matrix(s))


def exp_prismatic(v, th):
    return homog(sp.eye(3), th * sp.Matrix(v))


def is_zero(M):
    return sp.simplify(sp.Matrix(M)) == sp.zeros(*sp.Matrix(M).shape)


def rotz(a):
    return sp.Matrix([[sp.cos(a), -sp.sin(a), 0], [sp.sin(a), sp.cos(a), 0], [0, 0, 1]])


th1, th2, th3, th4 = sp.symbols("theta1:5", real=True)
L1, L2, h0 = sp.symbols("L1 L2 h0", positive=True)
Z = (0, 0, 1)


def fk_2r():
    return exp_screw(Z, (0, 0, 0), 0, th1) * exp_screw(Z, (L1, 0, 0), 0, th2) * homog(
        sp.eye(3), (L1 + L2, 0, 0)
    )


# ---------------------------------------------------------------------------------------------
# Ejercicio 1
# ---------------------------------------------------------------------------------------------


def test_ej1_carrusel_twists_constantes():
    t = sp.symbols("t", real=True)
    w, rho, c = sp.symbols("omega rho c", positive=True)
    T = homog(rotz(w * t), (rho * sp.cos(w * t), rho * sp.sin(w * t), c * t))
    Td = T.diff(t)
    Ti = homog(T[:3, :3].T, -T[:3, :3].T * T[:3, 3])
    Vb = sp.simplify(vee6(Ti * Td))
    Vs = sp.simplify(vee6(Td * Ti))
    assert is_zero(Vb - sp.Matrix([0, rho * w, c, 0, 0, w]))
    assert is_zero(Vs - sp.Matrix([0, 0, c, 0, 0, w]))
    assert is_zero(Ad6(T) * Vb - Vs)
    # c) T(t) = Exp(t𝒱_s) T(0): tornillo de eje z, paso c/ω
    T0 = T.subs(t, 0)
    assert is_zero(exp_screw(Z, (0, 0, 0), c / w, w * t) * T0 - T)
    assert is_zero(T0 * sp.simplify((hat6(Vb) * t).exp()) - T)
    p = poe.screw_params(np.array([0, 0, 0.3, 0, 0, 2.0]))
    assert np.isclose(p["h"], 0.15) and np.allclose(p["q"], 0)


# ---------------------------------------------------------------------------------------------
# Ejercicio 2
# ---------------------------------------------------------------------------------------------


def test_ej2_ejes_de_tornillo(rng):
    S = poe.screw_revolute([0, 1, 0], [1, 0, 2])
    assert np.allclose(S, [-2, 0, 1, 0, 1, 0])
    assert np.allclose(poe.screw_revolute([0, 1, 0], [1, 7.3, 2]), S)  # a) otro punto del eje
    p = poe.screw_params(np.array([1.0, 2, 3, 0, 0, 2]))
    assert np.allclose(p["omega"], [0, 0, 1]) and np.isclose(p["magnitud"], 2)
    assert np.isclose(p["h"], 1.5) and np.allclose(p["q"], [-1, 0.5, 0])
    # d) q = ŝ×v/‖ω‖ es el pie de la perpendicular desde el origen
    for _ in range(10):
        s = rng.normal(size=3)
        s /= np.linalg.norm(s)
        q0, h, td = rng.normal(size=3), rng.normal(), rng.uniform(0.5, 3)
        V = td * poe.screw_revolute(s, q0, h)
        q = np.cross(s, V[:3]) / np.linalg.norm(V[3:])
        assert np.isclose(q @ s, 0) and np.allclose(np.cross(q - q0, s), 0)


# ---------------------------------------------------------------------------------------------
# Ejercicio 3
# ---------------------------------------------------------------------------------------------


def test_ej3_poe_2r():
    T = sp.simplify(fk_2r())
    p = sp.Matrix([L1 * sp.cos(th1) + L2 * sp.cos(th1 + th2), L1 * sp.sin(th1) + L2 * sp.sin(th1 + th2), 0])
    assert is_zero(T[:3, 3] - p) and is_zero(T[:3, :3] - rotz(th1 + th2))
    # c) ejes en el marco de la herramienta
    M = homog(sp.eye(3), (L1 + L2, 0, 0))
    Minv = homog(sp.eye(3), (-(L1 + L2), 0, 0))
    S = [sp.Matrix([0, 0, 0, 0, 0, 1]), sp.Matrix([0, -L1, 0, 0, 0, 1])]
    B = [Ad6(Minv) * Si for Si in S]
    assert is_zero(B[0] - sp.Matrix([0, L1 + L2, 0, 0, 0, 1]))
    assert is_zero(B[1] - sp.Matrix([0, L2, 0, 0, 0, 1]))
    assert is_zero(M * exp_screw(Z, (-(L1 + L2), 0, 0), 0, th1) * exp_screw(Z, (-L2, 0, 0), 0, th2) - T)


# ---------------------------------------------------------------------------------------------
# Ejercicio 4
# ---------------------------------------------------------------------------------------------


def test_ej4_exponencial_de_un_tornillo(rng):
    for _ in range(20):
        s = rng.normal(size=3)
        s /= np.linalg.norm(s)
        q, h, th = rng.normal(size=3), rng.normal(), rng.uniform(-3, 3)
        R = so3.Exp(s * th)
        # a) V(θŝ) θ ŝ^ = R − I y V ŝ = ŝ
        V = se3.V(s * th)
        assert np.allclose(V @ so3.hat(s * th), R - np.eye(3))
        assert np.allclose(V @ s, s)
        # b) fórmula cerrada, con q cualquiera (no necesariamente ⊥ ŝ)
        S = poe.screw_revolute(s, q, h)
        T = se3.Exp(S * th)
        assert np.allclose(T[:3, :3], R)
        assert np.allclose(T[:3, 3], (np.eye(3) - R) @ q + h * th * s)
        # c) 𝒮 = Ad_{X_q}(hŝ, ŝ) y conjugación
        Xq = se3.from_rt(np.eye(3), q)
        assert np.allclose(se3.Ad(Xq) @ np.r_[h * s, s], S)
        assert np.allclose(Xq @ se3.Exp(np.r_[h * s, s] * th) @ se3.inverse(Xq), T)
        # d) q se desliza por el eje
        assert np.allclose(se3.act(T, q), q + h * th * s)


# ---------------------------------------------------------------------------------------------
# Ejercicio 5
# ---------------------------------------------------------------------------------------------


def test_ej5_chasles_plano(rng):
    E = np.array([[0.0, -1], [1, 0]])
    phi = sp.symbols("varphi", real=True)
    Es = sp.Matrix([[0, -1], [1, 0]])
    R = sp.Matrix([[sp.cos(phi), -sp.sin(phi)], [sp.sin(phi), sp.cos(phi)]])
    V = (sp.sin(phi) * sp.eye(2) + (1 - sp.cos(phi)) * Es) / phi
    assert is_zero((sp.eye(2) - R) * Es / phi - V)
    assert sp.simplify((sp.eye(2) - R).det() - 2 * (1 - sp.cos(phi))) == 0
    for _ in range(20):
        X = se2.random(rng)
        tau = se2.Log(X)
        rho, ph = tau[:2], tau[2]
        c = E @ rho / ph
        assert np.allclose(se2.act(X, c), c)  # punto fijo
        assert np.allclose(se2.V(ph), np.array(V.subs(phi, ph).evalf(), dtype=float))


def test_ej5_chasles_espacio(rng):
    for _ in range(20):
        T = se3.random(rng)
        p = poe.screw_params(se3.Log(T))
        s, th, h = p["omega"], p["magnitud"], p["h"]
        assert np.isclose(s @ se3.translation(T), h * th)
    T = se3.from_rt(so3.Exp([np.pi / 2, 0, 0]), [1, 2, 0])
    p = poe.screw_params(se3.Log(T))
    assert np.allclose(p["omega"], [1, 0, 0]) and np.isclose(p["magnitud"], np.pi / 2)
    assert np.isclose(p["h"], 2 / np.pi) and np.allclose(p["q"], [0, 1, 1])


# ---------------------------------------------------------------------------------------------
# Ejercicio 6
# ---------------------------------------------------------------------------------------------


def test_ej6_wrenches(rng):
    for _ in range(20):
        T = se3.random(rng)
        R, t = se3.rotation(T), se3.translation(T)
        F = rng.normal(size=6)
        f, m = F[:3], F[3:]
        Fb = poe.wrench_transform(T, F)
        # a) forma explícita e invariancia de la potencia
        assert np.allclose(Fb, np.r_[R.T @ f, R.T @ (m - np.cross(t, f))])
        Vb = rng.normal(size=6)
        assert np.isclose((se3.Ad(T) @ Vb) @ F, Vb @ Fb)
        # b) eje central y paso invariante
        for lam in (0.0, rng.normal()):
            p = np.cross(f, m) / (f @ f) + lam * f
            assert np.allclose(np.cross(f, m - np.cross(p, f)), 0)
        assert np.isclose(f @ m / (f @ f), Fb[:3] @ Fb[3:] / (Fb[:3] @ Fb[:3]))
        # c) reciprocidad
        s = rng.normal(size=3)
        s /= np.linalg.norm(s)
        q = rng.normal(size=3)
        S = poe.screw_revolute(s, q)
        pa = q + rng.normal() * s  # punto del eje
        fa = rng.normal(size=3)
        assert np.isclose(S @ np.r_[fa, np.cross(pa, fa)], 0)  # fuerza que corta el eje
        assert np.isclose(S @ np.r_[np.zeros(3), np.cross(s, rng.normal(size=3))], 0)  # par ⊥ eje
        assert np.isclose(S @ np.r_[s, np.cross(rng.normal(size=3), s)], 0)  # fuerza paralela al eje
        assert np.linalg.matrix_rank(S[None, :]) == 1  # núcleo de dimensión 5


# ---------------------------------------------------------------------------------------------
# Ejercicio 7
# ---------------------------------------------------------------------------------------------


def test_ej7_scara():
    S = [
        sp.Matrix([0, 0, 0, 0, 0, 1]),
        sp.Matrix([0, -L1, 0, 0, 0, 1]),
        sp.Matrix([0, 0, 1, 0, 0, 0]),
        sp.Matrix([0, -(L1 + L2), 0, 0, 0, 1]),
    ]
    E = [
        exp_screw(Z, (0, 0, 0), 0, th1),
        exp_screw(Z, (L1, 0, 0), 0, th2),
        exp_prismatic(Z, th3),
        exp_screw(Z, (L1 + L2, 0, 0), 0, th4),
    ]
    M = homog(sp.eye(3), (L1 + L2, 0, h0))
    T = sp.simplify(E[0] * E[1] * E[2] * E[3] * M)
    x2 = L1 * sp.cos(th1) + L2 * sp.cos(th1 + th2)
    y2 = L1 * sp.sin(th1) + L2 * sp.sin(th1 + th2)
    assert is_zero(T[:3, 3] - sp.Matrix([x2, y2, h0 + th3]))
    assert is_zero(T[:3, :3] - rotz(th1 + th2 + th4))
    # c) columnas del jacobiano espacial
    P = sp.eye(4)
    cols = []
    for Si, Ei in zip(S, E):
        cols.append(sp.simplify(Ad6(P) * Si))
        P = P * Ei
    esperado = [
        sp.Matrix([0, 0, 0, 0, 0, 1]),
        sp.Matrix([L1 * sp.sin(th1), -L1 * sp.cos(th1), 0, 0, 0, 1]),
        sp.Matrix([0, 0, 1, 0, 0, 0]),
        sp.Matrix([y2, -x2, 0, 0, 0, 1]),
    ]
    for a, b in zip(cols, esperado):
        assert is_zero(a - b)
    # d) 𝒱_s = J_s θ̇ derivando T(θ(t))
    t = sp.symbols("t", real=True)
    ths = [sp.Function(f"q{i}")(t) for i in range(4)]
    sub = dict(zip((th1, th2, th3, th4), ths))
    Tt = T.subs(sub)
    Ti = homog(Tt[:3, :3].T, -Tt[:3, :3].T * Tt[:3, 3])
    Vs = vee6(Tt.diff(t) * Ti)
    Js = sp.Matrix.hstack(*cols).subs(sub)
    assert is_zero(Vs - Js * sp.Matrix([q.diff(t) for q in ths]))


# ---------------------------------------------------------------------------------------------
# Ejercicio 8
# ---------------------------------------------------------------------------------------------


def dh_sym(a, al, d, th):
    ca, sa = sp.cos(al), sp.sin(al)
    return homog(rotz(th), (0, 0, d)) * homog(sp.eye(3), (a, 0, 0)) * homog(
        sp.Matrix([[1, 0, 0], [0, ca, -sa], [0, sa, ca]]), (0, 0, 0)
    )


def test_ej8_dh_a_poe(rng):
    d1, a2, a3 = sp.symbols("d1 a2 a3", positive=True)
    tabla = [(0, sp.pi / 2, d1), (a2, 0, 0), (a3, 0, 0)]
    T_dh = sp.eye(4)
    for (a, al, d), th in zip(tabla, (th1, th2, th3)):
        T_dh = T_dh * dh_sym(a, al, d, th)
    # ejes y M de la solución
    y_neg = (0, -1, 0)
    M = homog(sp.Matrix([[1, 0, 0], [0, 0, -1], [0, 1, 0]]), (a2 + a3, 0, d1))
    S = [(Z, (0, 0, 0)), (y_neg, (0, 0, d1)), (y_neg, (a2, 0, d1))]
    T_poe = sp.eye(4)
    for (s, q), th in zip(S, (th1, th2, th3)):
        T_poe = T_poe * exp_screw(s, q, 0, th)
    T_poe = T_poe * M
    assert is_zero(T_dh - T_poe)
    assert is_zero(T_dh.subs({th1: 0, th2: 0, th3: 0}) - M)
    # mismos ejes con lielib (numérico)
    vals = dict(d1=0.4, a2=0.5, a3=0.3)
    dh = np.array([[0, np.pi / 2, vals["d1"], 0], [vals["a2"], 0, 0, 0], [vals["a3"], 0, 0, 0]])
    Mn, Sn = poe.screws_from_dh(dh)
    assert np.allclose(Sn[0], [0, 0, 0, 0, 0, 1])
    assert np.allclose(Sn[1], [vals["d1"], 0, 0, 0, -1, 0])
    assert np.allclose(Sn[2], [vals["d1"], 0, -vals["a2"], 0, -1, 0])
    for _ in range(5):
        th = rng.uniform(-np.pi, np.pi, 3)
        assert np.allclose(poe.fk_space(Mn, Sn, th), poe.fk_dh(dh, th))


# ---------------------------------------------------------------------------------------------
# Ejercicio 9
# ---------------------------------------------------------------------------------------------

JS_2R = sp.Matrix([[0, L1 * sp.sin(th1)], [0, -L1 * sp.cos(th1)], [0, 0], [0, 0], [0, 0], [1, 1]])
JB_2R = sp.Matrix(
    [[L1 * sp.sin(th2), 0], [L1 * sp.cos(th2) + L2, L2], [0, 0], [0, 0], [0, 0], [1, 1]]
)


def test_ej9_jacobianos_2r(rng):
    T = fk_2r()
    Ti = homog(T[:3, :3].T, -T[:3, :3].T * T[:3, 3])
    for i, th in enumerate((th1, th2)):
        assert is_zero(vee6(T.diff(th) * Ti) - JS_2R[:, i])  # columna i de J_s
        assert is_zero(vee6(Ti * T.diff(th)) - JB_2R[:, i])  # columna i de J_b
    assert is_zero(Ad6(T) * JB_2R - JS_2R)  # b)
    # c) determinante del bloque lineal plano de J_b; d) el de J_s es nulo
    assert sp.simplify(JB_2R[:2, :].det() - L1 * L2 * sp.sin(th2)) == 0
    assert sp.simplify(JS_2R[:2, :].det()) == 0
    Jv = sp.Matrix([T[0, 3], T[1, 3]]).jacobian([th1, th2])
    assert sp.simplify(Jv.det() - L1 * L2 * sp.sin(th2)) == 0
    p = T[:3, 3]
    Jv3 = JS_2R[:3, :] - skew(p) * JS_2R[3:, :]
    assert is_zero(Jv3[:2, :] - Jv) and is_zero(Jv3 - T[:3, :3] * JB_2R[:3, :])
    # e) J_b jacobiano derecho y J_s izquierdo (diferencias finitas, lielib)
    M, S = poe.planar_3r((1.0, 0.7, 0.4))
    S = S[:2]
    M = se3.from_rt(np.eye(3), [1.7, 0, 0])
    B = poe.body_screws(M, S)
    for _ in range(5):
        th = rng.uniform(-np.pi, np.pi, 2)
        f = lambda x: poe.fk_space(M, S, x)  # noqa: E731
        Jr = numerical_jacobian(f, th, 2, minus_out=se3.minus)
        Jl = numerical_jacobian(f, th, 2, minus_out=se3.lminus)
        assert np.allclose(Jr, poe.jacobian_body(B, th), atol=1e-7)
        assert np.allclose(Jl, poe.jacobian_space(S, th), atol=1e-7)


# ---------------------------------------------------------------------------------------------
# Ejercicio 10
# ---------------------------------------------------------------------------------------------


def test_ej10_estatica_y_elipses():
    fx, fy = sp.symbols("f_x f_y", real=True)
    T = fk_2r()
    p = T[:3, 3]
    f = sp.Matrix([fx, fy, 0])
    Fs = sp.Matrix.vstack(f, p.cross(f))
    Jv = sp.Matrix([p[0], p[1]]).jacobian([th1, th2])
    tau = JS_2R.T * Fs
    assert is_zero(tau - Jv.T * sp.Matrix([fx, fy]))
    # b) brazo estirado: fuerzas a lo largo del brazo, par nulo
    t0 = tau.subs(th2, 0)
    assert is_zero(t0.subs({fx: sp.cos(th1), fy: sp.sin(th1)}))
    # c) razón áurea
    Jn = np.array(Jv.subs({L1: 1, L2: 1, th1: 0, th2: sp.pi / 2}), dtype=float)
    assert np.allclose(Jn, [[-1, -1], [1, 0]])
    phi = (1 + np.sqrt(5)) / 2
    m = poe.manipulability(Jn)
    assert np.allclose(sorted(m["semiejes"]), [1 / phi, phi])
    assert np.isclose(m["mu"], 1)
    sv_fuerza = 1 / np.linalg.svd(Jn.T, compute_uv=False)
    assert np.allclose(sorted(sv_fuerza), [1 / phi, phi])


# ---------------------------------------------------------------------------------------------
# Ejercicio 11
# ---------------------------------------------------------------------------------------------


def test_ej11_derivada_del_jacobiano(rng):
    M, S = poe.screws_from_dh(poe.DH_6R)
    th = rng.uniform(-np.pi, np.pi, 6)
    J = poe.jacobian_space(S, th)
    H = poe.jacobian_space_derivative(S, th)
    for i in range(6):
        dJ = numerical_jacobian(lambda x: poe.jacobian_space(S, x)[:, :].ravel(), th, 6)[:, i].reshape(6, 6)
        assert np.allclose(H[:, :, i], dJ, atol=1e-7)
        for j in range(6):
            esperado = se3.ad(J[:, i]) @ J[:, j] if i < j else np.zeros(6)
            assert np.allclose(H[:, j, i], esperado, atol=1e-9)


def test_ej11_aceleracion_2r():
    J1, J2 = JS_2R[:, 0], JS_2R[:, 1]
    br = ad6(J1) * J2
    assert is_zero(br - sp.Matrix([L1 * sp.cos(th1), L1 * sp.sin(th1), 0, 0, 0, 0]))
    t = sp.symbols("t", real=True)
    q1, q2 = sp.Function("q1")(t), sp.Function("q2")(t)
    sub = {th1: q1, th2: q2}
    qd = sp.Matrix([q1.diff(t), q2.diff(t)])
    qdd = sp.Matrix([q1.diff(t, 2), q2.diff(t, 2)])
    Vs = (JS_2R * qd).subs(sub)
    dVs = (JS_2R * qdd + br * q1.diff(t) * q2.diff(t)).subs(sub)
    assert is_zero(dVs - Vs.diff(t))  # b)
    p = fk_2r()[:3, 3].subs(sub)
    pd = Vs[:3, 0] + Vs[3:, 0].cross(p)
    assert is_zero(pd - p.diff(t))
    pdd = dVs[:3, 0] + dVs[3:, 0].cross(p) + Vs[3:, 0].cross(pd)
    assert is_zero(pdd - p.diff(t, 2))


# ---------------------------------------------------------------------------------------------
# Ejercicio 12
# ---------------------------------------------------------------------------------------------


@pytest.fixture
def brazo_6r():
    M, S = poe.screws_from_dh(poe.DH_6R)
    return M, poe.body_screws(M, S)


def test_ej12_jacobiano_del_residuo(rng, brazo_6r):
    M, B = brazo_6r
    for _ in range(5):
        th = rng.uniform(-2, 2, 6)
        Td = se3.random(rng)
        r_of = lambda x: se3.minus(Td, poe.fk_body(M, B, x))  # noqa: E731
        r = r_of(th)
        Jn = numerical_jacobian(r_of, th, 6)
        assert np.allclose(Jn, -se3.Jl_inv(r) @ poe.jacobian_body(B, th), atol=1e-6)
        # b) J_l(r) r = r y desarrollo de J_l⁻¹
        assert np.allclose(se3.Jl(r) @ r, r) and np.allclose(se3.Jl_inv(r) @ r, r)
    for eps in (1e-2, 1e-3):
        r = eps * rng.normal(size=6)
        err = np.abs(se3.Jl_inv(r) - (np.eye(6) - 0.5 * se3.ad(r))).max()
        assert err < 5 * eps**2


def test_ej12_pasos_identicos_con_rango_6(rng, brazo_6r):
    M, B = brazo_6r
    for _ in range(10):
        th = rng.uniform(-2, 2, 6)
        Td = se3.random(rng)
        r = se3.minus(Td, poe.fk_body(M, B, th))
        J = poe.jacobian_body(B, th)
        assert np.allclose(np.linalg.pinv(se3.Jl_inv(r) @ J) @ r, np.linalg.pinv(J) @ r, atol=1e-9)
    # e) convergencia cuadrática
    th_sol = np.array([0.3, -0.5, 0.4, 0.8, 1.1, -0.6])
    Td = poe.fk_body(M, B, th_sol)
    _, hist, ok = poe.ik_newton(M, B, Td, th_sol + 0.15)
    assert ok
    e = np.array(hist)
    e = e[e > 1e-10]
    ratios = e[1:] / e[:-1] ** 2
    assert np.all(ratios[-3:] < 50)


def test_ej12_puntos_fijos_distintos_con_n_menor_que_6(brazo_6r):
    M, B = brazo_6r
    B = B[:3]
    th_ref = np.array([0.3, -0.4, 0.6])
    Td = se3.plus(poe.fk_body(M, B, th_ref), np.array([0.02, -0.01, 0.03, 0.05, -0.04, 0.02]))

    def itera(exacto):
        th = th_ref.copy()
        for _ in range(200):
            r = se3.minus(Td, poe.fk_body(M, B, th))
            J = poe.jacobian_body(B, th)
            A = se3.Jl_inv(r) @ J if exacto else J
            th = th + np.linalg.pinv(A) @ r
        r = se3.minus(Td, poe.fk_body(M, B, th))
        J = poe.jacobian_body(B, th)
        grad = -(se3.Jl_inv(r) @ J).T @ r
        return th, np.linalg.norm(r), np.linalg.norm(grad), np.linalg.norm(J.T @ r)

    th_lp, r_lp, g_lp, jr_lp = itera(False)
    th_ex, r_ex, g_ex, jr_ex = itera(True)
    assert jr_lp < 1e-12 and g_ex < 1e-12  # cada uno en su punto fijo
    assert g_lp > 1e-5  # el de Lynch & Park no es estacionario para ‖r‖²
    assert r_ex < r_lp
    assert np.linalg.norm(th_lp - th_ex) > 1e-4


# ---------------------------------------------------------------------------------------------
# Ejercicio 13
# ---------------------------------------------------------------------------------------------


def test_ej13_maurer_cartan_espacial_y_cuerpo(rng, brazo_6r):
    M, B = brazo_6r
    S = (se3.Ad(M) @ B.T).T
    th = rng.uniform(-np.pi, np.pi, 6)
    dJs = [numerical_jacobian(lambda x: poe.jacobian_space(S, x)[:, j], th, 6) for j in range(6)]
    dJb = [numerical_jacobian(lambda x: poe.jacobian_body(B, x)[:, j], th, 6) for j in range(6)]
    Js, Jb = poe.jacobian_space(S, th), poe.jacobian_body(B, th)
    for i in range(6):
        for j in range(6):
            mc_s = dJs[j][:, i] - dJs[i][:, j]
            mc_b = dJb[j][:, i] - dJb[i][:, j]
            assert np.allclose(mc_s, se3.ad(Js[:, i]) @ Js[:, j], atol=1e-7)
            assert np.allclose(mc_b, -se3.ad(Jb[:, i]) @ Jb[:, j], atol=1e-7)
    # simbólico en el 2R
    for J, signo in ((JS_2R, 1), (JB_2R, -1)):
        lhs = J[:, 1].diff(th1) - J[:, 0].diff(th2)
        assert is_zero(lhs - signo * ad6(J[:, 0]) * J[:, 1])


def test_ej13_contraejemplo_no_integrable():
    A1 = np.array([0, 0, 0, 0, 0, 1.0])
    A2 = np.array([1.0, 0, 0, 0, 0, 0])
    assert np.allclose(se3.ad(A1) @ A2, [0, 1, 0, 0, 0, 0])
    # uniciclo (Fase 1, ejercicio 13): [g1, g2] con la convención de Isidori
    x, y, th = sp.symbols("x y theta", real=True)
    X = sp.Matrix([x, y, th])
    g1 = sp.Matrix([sp.cos(th), sp.sin(th), 0])
    g2 = sp.Matrix([0, 0, 1])
    br = g2.jacobian(X) * g1 - g1.jacobian(X) * g2
    assert sp.Matrix.hstack(g1, g2, br).det() != 0  # no involutiva: rango 3
