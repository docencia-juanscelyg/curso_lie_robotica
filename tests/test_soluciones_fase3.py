"""Verificación de las soluciones de la Fase 3 (fase3_localizacion/soluciones.md).

Cada test lleva el número del ejercicio. Convenciones: X ⊕ δ = X Exp(δ); SE(2) τ = (ρx, ρy, θ);
SE₂(3) τ = (ρ, ν, θ); errores η^L = X̂⁻¹X (ESKF, δ) y η^R = XX̂⁻¹ (RIEKF, ξ).
"""

import numpy as np
import pytest
import sympy as sp
from scipy.linalg import expm
from scipy.stats import chi2

from lielib import ekf_se2 as ek
from lielib import imu, se2, se23, so3
from lielib import observadores as ob
from lielib import pose_graph as pg
from lielib import slam_se2 as sl
from lielib.utils import numerical_jacobian as _nj

E = ek.E


def numerical_jacobian(f, x):
    """Jacobiano de f en el vector x por diferencias centradas (dominio vectorial)."""
    x = np.asarray(x, float)
    return _nj(f, x, x.size)


def rand_se23(rng, s=1.0):
    return se23.Exp(s * rng.normal(size=9))


# ---------------------------------------------------------------------------------------------
# Ejercicio 1 — gaussiana concentrada a la derecha y a la izquierda
# ---------------------------------------------------------------------------------------------


def test_ej1_derecha_izquierda_exacta():
    rng = np.random.default_rng(1)
    for G, n in ((se2, 3), (se23, 9)):
        X = G.Exp(rng.normal(size=n))
        for _ in range(5):
            d = 1.5 * rng.normal(size=n)  # errores grandes: la relación es exacta
            xi = G.Ad(X) @ d
            np.testing.assert_allclose(G.Exp(xi) @ X, X @ G.Exp(d), atol=1e-10)


def test_ej1_covarianza_global_y_brazo():
    rng = np.random.default_rng(2)
    X = se2.from_xytheta(3.0, -1.0, 0.4)
    A = se2.Ad(X)
    # c) solo incertidumbre de rumbo local: en el mundo aparece un brazo (t_y, −t_x)
    np.testing.assert_allclose(A[:2, 2], [-1.0, -3.0])
    np.testing.assert_allclose(A[:2, 2], -E @ se2.translation(X))
    # b) Monte Carlo
    P = np.diag([0.02, 0.01, 0.05]) ** 2
    ds = rng.multivariate_normal(np.zeros(3), P, 40000)
    xis = np.array([se2.lminus(se2.plus(X, d), X) for d in ds])
    np.testing.assert_allclose(np.cov(xis.T), A @ P @ A.T, rtol=0.03, atol=1e-7)


# ---------------------------------------------------------------------------------------------
# Ejercicio 2 — jacobianos de observación en SE(2)
# ---------------------------------------------------------------------------------------------


def test_ej2_jacobianos_observacion():
    rng = np.random.default_rng(3)
    for _ in range(5):
        X = se2.random(rng)
        l = rng.normal(size=2) * 3
        x = se2.to_xytheta(X)
        yh = ek.observar(X, l)
        H_e = np.hstack([-np.eye(2), -(E @ yh)[:, None]])
        H_c = np.hstack([-se2.rotation(X).T, -(E @ yh)[:, None]])
        num_e = numerical_jacobian(lambda d: ek.observar(se2.plus(X, d), l), np.zeros(3))
        num_c = numerical_jacobian(lambda z: ek.clasico_h(z, l), x)
        np.testing.assert_allclose(H_e, num_e, atol=1e-7)
        np.testing.assert_allclose(H_c, num_c, atol=1e-7)
        np.testing.assert_allclose(H_e, ek.eskf_H(X, l), atol=1e-12)
        np.testing.assert_allclose(H_c, ek.clasico_H(x, l), atol=1e-12)
        # c) relación entre ambos: H_e = H_c · diag(R, 1)
        M = np.eye(3)
        M[:2, :2] = se2.rotation(X)
        np.testing.assert_allclose(H_c @ M, H_e, atol=1e-12)


# ---------------------------------------------------------------------------------------------
# Ejercicio 3 — NEES y χ²
# ---------------------------------------------------------------------------------------------


def test_ej3_nees_chi2():
    rng = np.random.default_rng(4)
    n, M = 3, 50
    lo, hi = chi2.ppf([0.025, 0.975], M * n) / M
    assert abs(lo - 2.36) < 0.01 and abs(hi - 3.72) < 0.01
    A = rng.normal(size=(n, n))
    P = A @ A.T + np.eye(n)
    e = rng.multivariate_normal(np.zeros(n), P, 200000)
    eps = np.einsum("ij,jk,ik->i", e, np.linalg.inv(P), e)
    assert abs(eps.mean() - n) < 0.03 and abs(eps.var() - 2 * n) < 0.15
    # c) filtro optimista (declara P/2): E[ε] = 2n; sesgo b: E[ε] = n + bᵀP⁻¹b
    eps2 = np.einsum("ij,jk,ik->i", e, np.linalg.inv(P / 2), e)
    assert abs(eps2.mean() - 2 * n) < 0.06
    b = np.array([1.0, -0.5, 0.3])
    eb = e + b
    eps3 = np.einsum("ij,jk,ik->i", eb, np.linalg.inv(P), eb)
    assert abs(eps3.mean() - (n + b @ np.linalg.solve(P, b))) < 0.04


# ---------------------------------------------------------------------------------------------
# Ejercicio 4 — el reset
# ---------------------------------------------------------------------------------------------


def test_ej4_reset_derecha_e_izquierda():
    rng = np.random.default_rng(5)
    dh = np.array([0.3, -0.2, 0.5])
    for _ in range(5):
        e = 1e-4 * rng.normal(size=3)
        d = dh + e
        lhs = se2.Log(se2.Exp(-dh) @ se2.Exp(d))
        np.testing.assert_allclose(lhs, se2.Jr(dh) @ e, atol=1e-7)
        lhs = se2.Log(se2.Exp(d) @ se2.Exp(-dh))
        np.testing.assert_allclose(lhs, se2.Jl(dh) @ e, atol=1e-7)
    # c) J_r = I − ½ ad + O(‖δ̂‖²)
    s = 1e-3
    np.testing.assert_allclose(se2.Jr(s * dh), np.eye(3) - 0.5 * se2.ad(s * dh), atol=1e-6)


def test_ej4_reset_monte_carlo():
    rng = np.random.default_rng(6)
    dh = np.array([0.15, -0.1, 0.3])
    P = np.diag([0.08, 0.06, 0.1]) ** 2
    ds = rng.multivariate_normal(dh, P, 60000)
    dplus = np.array([se2.Log(se2.Exp(-dh) @ se2.Exp(d)) for d in ds])
    C = np.cov(dplus.T)
    Pr = se2.Jr(dh) @ P @ se2.Jr(dh).T
    assert np.linalg.norm(C - Pr) < 0.25 * np.linalg.norm(C - P)


# ---------------------------------------------------------------------------------------------
# Ejercicio 5 — sistemas afines en el grupo
# ---------------------------------------------------------------------------------------------


def afin_defecto(f, X, Y):
    return f(X @ Y) - (f(X) @ Y + X @ f(Y) - X @ f(np.eye(len(X))) @ Y)


def f_imu(w, a, g):
    def f(X):
        R, v = X[:3, :3], X[:3, 3]
        M = np.zeros((5, 5))
        M[:3, :3] = R @ so3.hat(w)
        M[:3, 3] = R @ a + g
        M[:3, 4] = v
        return M

    return f


def test_ej5_sistemas_afines():
    rng = np.random.default_rng(7)
    u = rng.normal(size=3)
    w, a, g = rng.normal(size=3), rng.normal(size=3), np.array([0, 0, -9.81])
    casos = [
        (se2, lambda X: X @ se2.hat(u)),
        (se2, lambda X: se2.hat(u) @ X),
        (se2, lambda X: X @ se2.hat(u) + se2.hat(-u[::-1]) @ X),
        (se23, f_imu(w, a, g)),
    ]
    for G, f in casos:
        for _ in range(3):
            X, Y = G.random(rng), G.random(rng)
            np.testing.assert_allclose(afin_defecto(f, X, Y), 0, atol=1e-9)
    # d) contraejemplo: velocidad de avance proporcional a la coordenada x
    f_no = lambda X: X @ se2.hat([X[0, 2], 0.0, 0.0])  # noqa: E731
    X, Y = se2.from_xytheta(1.0, 2.0, 0.3), se2.from_xytheta(-0.5, 1.0, 1.2)
    assert np.abs(afin_defecto(f_no, X, Y)).max() > 0.1


def test_ej5_error_imu():
    """g^R(η) = (0, (I − R_η) g, v_η) para la IMU."""
    rng = np.random.default_rng(8)
    w, a, g = rng.normal(size=3), rng.normal(size=3), np.array([0, 0, -9.81])
    f = f_imu(w, a, g)
    eta = rand_se23(rng)
    gR = f(eta) - eta @ f(np.eye(5))
    np.testing.assert_allclose(gR[:3, :3], 0, atol=1e-12)
    np.testing.assert_allclose(gR[:3, 3], (np.eye(3) - eta[:3, :3]) @ g, atol=1e-12)
    np.testing.assert_allclose(gR[:3, 4], eta[:3, 3], atol=1e-12)


# ---------------------------------------------------------------------------------------------
# Ejercicio 6 — equivalencia ESKF–RIEKF en localización
# ---------------------------------------------------------------------------------------------


def test_ej6_equivalencia_eskf_riekf():
    rng = np.random.default_rng(9)
    X = se2.random(rng)
    Pd = np.diag([0.2, 0.1, 0.3]) ** 2
    u, Q = np.array([0.4, 0.05, 0.3]), np.diag([0.02, 0.01, 0.03]) ** 2
    # a) predicción
    Xn, Pd2 = ek.eskf_predecir(X, Pd, u, Q)
    Xn2, Px2 = ek.riekf_predecir(X, se2.Ad(X) @ Pd @ se2.Ad(X).T, u, Q)
    np.testing.assert_allclose(Xn, Xn2, atol=1e-12)
    np.testing.assert_allclose(se2.Ad(Xn) @ Pd2 @ se2.Ad(Xn).T, Px2, atol=1e-12)
    # b) innovaciones y jacobianos: z_R = −R̂ z_E y H_R Ad_X̂ = −R̂ H_E
    l, y = np.array([2.0, 1.0]), np.array([0.7, -0.4])
    zE = y - ek.observar(Xn, l)
    zR = l - se2.act(Xn, y)
    Rh = se2.rotation(Xn)
    np.testing.assert_allclose(zR, -Rh @ zE, atol=1e-12)
    np.testing.assert_allclose(ek.riekf_H(l) @ se2.Ad(Xn), -Rh @ ek.eskf_H(Xn, l), atol=1e-12)
    # c) reset: J_l(Ad_X̂ δ̂) Ad_X̂ = Ad_{X̂ Exp δ̂} J_r(δ̂)
    dh = np.array([0.3, -0.4, 0.8])
    np.testing.assert_allclose(
        se2.Jl(se2.Ad(Xn) @ dh) @ se2.Ad(Xn), se2.Ad(Xn @ se2.Exp(dh)) @ se2.Jr(dh), atol=1e-12
    )
    # d) un ciclo completo, con reset en los dos
    R = np.eye(2) * 0.1**2
    Xe, Pe = ek.eskf_actualizar(Xn, Pd2, y, l, R, reset=True)
    Xr, Pr = ek.riekf_actualizar(Xn2, Px2, y, l, R, reset=True)
    np.testing.assert_allclose(Xe, Xr, atol=1e-12)
    np.testing.assert_allclose(se2.Ad(Xe) @ Pe @ se2.Ad(Xe).T, Pr, atol=1e-12)


# ---------------------------------------------------------------------------------------------
# Ejercicio 7 — dinámica discreta del error
# ---------------------------------------------------------------------------------------------


def test_ej7_dinamica_discreta_exacta():
    rng = np.random.default_rng(10)
    dt, g = 0.05, imu.G_ESTANDAR
    Xh = rand_se23(rng)
    xiR, xiL = 1.2 * rng.normal(size=9), 1.2 * rng.normal(size=9)  # errores grandes
    XR, XL = se23.Exp(xiR) @ Xh, Xh @ se23.Exp(xiL)
    F = imu.F_Phi(dt)
    for _ in range(20):
        w, a = rng.normal(size=3), rng.normal(size=3)
        Gm, U = imu.Gamma(dt, g), imu.Upsilon(w, a, dt)
        Xh, XR, XL = (imu.paso(Y, w, a, dt, g) for Y in (Xh, XR, XL))
        xiR = se23.Ad(Gm) @ F @ xiR
        xiL = se23.Ad(se23.inverse(U)) @ F @ xiL
    np.testing.assert_allclose(XR, se23.Exp(xiR) @ Xh, atol=1e-9)
    np.testing.assert_allclose(XL, Xh @ se23.Exp(xiL), atol=1e-9)


def test_ej7_odometria():
    rng = np.random.default_rng(11)
    X, u, xi = se2.random(rng), np.array([0.3, 0.1, 0.4]), 1.5 * rng.normal(size=3)
    Xt = X @ se2.Exp(xi)
    for _ in range(15):
        X, Xt = ek.mover(X, u), ek.mover(Xt, u)
        xi = se2.Ad(se2.Exp(-u)) @ xi
    np.testing.assert_allclose(se2.Log(se2.inverse(X) @ Xt), xi, atol=1e-9)


# ---------------------------------------------------------------------------------------------
# Ejercicio 8 — la propiedad log-lineal
# ---------------------------------------------------------------------------------------------


def test_ej8_derivacion_y_automorfismo():
    rng = np.random.default_rng(12)
    w, a, g = rng.normal(size=3), rng.normal(size=3), np.array([0, 0, -9.81])
    f = f_imu(w, a, g)
    gR = lambda eta: f(eta) - eta @ f(np.eye(5))  # noqa: E731
    e1, e2 = rand_se23(rng), rand_se23(rng)
    # a) g^R es una derivación
    np.testing.assert_allclose(gR(e1 @ e2), gR(e1) @ e2 + e1 @ gR(e2), atol=1e-9)

    # b) su flujo es un automorfismo (integración RK4 fina)
    def flujo(eta, T=1.0, n=2000):
        h = T / n
        for _ in range(n):
            k1 = gR(eta)
            k2 = gR(eta + h / 2 * k1)
            k3 = gR(eta + h / 2 * k2)
            k4 = gR(eta + h * k3)
            eta = eta + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return eta

    np.testing.assert_allclose(flujo(e1 @ e2), flujo(e1) @ flujo(e2), atol=1e-8)
    # c–d) Ψ_t(Exp ξ) = Exp(e^{tA} ξ), con A^R de la teoría (orden ρ, ν, θ)
    A = np.zeros((9, 9))
    A[0:3, 3:6] = np.eye(3)
    A[3:6, 6:9] = so3.hat(g)
    xi = rng.normal(size=9)
    np.testing.assert_allclose(flujo(se23.Exp(xi)), se23.Exp(expm(A) @ xi), atol=1e-8)


def test_ej8_uniciclo_y_contraejemplo():
    rng = np.random.default_rng(13)
    u = np.array([1.0, 0.0, 0.6])
    xi0 = np.array([0.8, -0.5, 1.2])
    t = 2.0
    # error por la izquierda del uniciclo: ξ(t) = Ad_{Exp(−tu)} ξ0, exacto
    Xh = se2.random(rng)
    X = Xh @ se2.Exp(xi0)
    Xh_t, X_t = Xh @ se2.Exp(t * u), X @ se2.Exp(t * u)
    np.testing.assert_allclose(se2.Log(se2.inverse(Xh_t) @ X_t), expm(-t * se2.ad(u)) @ xi0, atol=1e-10)
    np.testing.assert_allclose(expm(-t * se2.ad(u)), se2.Ad(se2.Exp(-t * u)), atol=1e-10)

    # sistema no afín (ejercicio 5d): el error ya no es log-lineal
    def integrar(X, T=1.0, n=400):
        h = T / n
        for _ in range(n):
            X = X @ se2.Exp(h * np.array([X[0, 2], 0.0, 0.3]))
        return X

    Xh = se2.from_xytheta(1.0, 0.0, 0.0)
    eps = 1e-5
    M = np.column_stack([se2.Log(se2.inverse(integrar(Xh)) @ integrar(Xh @ se2.Exp(eps * e))) / eps
                         for e in np.eye(3)])
    xi_big = np.array([0.5, 0.3, 0.4])
    real = se2.Log(se2.inverse(integrar(Xh)) @ integrar(Xh @ se2.Exp(xi_big)))
    assert np.linalg.norm(real - M @ xi_big) > 0.05


# ---------------------------------------------------------------------------------------------
# Ejercicio 9 — RIEKF-SLAM
# ---------------------------------------------------------------------------------------------


def test_ej9_riekf_slam_h_constante_y_no_observables():
    rng = np.random.default_rng(14)
    K = 3
    for _ in range(4):
        th = rng.normal()
        R, t, L = so3.Exp([0, 0, th])[:2, :2], rng.normal(size=2), rng.normal(size=(K, 2)) * 3
        Xh = (R, t, L)
        xi = 0.7 * rng.normal(size=2 + 2 * K + 1)
        Re, te, Le = sl.g_Exp(xi)
        X = sl.g_compose((Re, te, Le), Xh)
        for i in range(K):
            y = X[0].T @ (X[2][i] - X[1])  # medida sin ruido
            z = Xh[0] @ y + Xh[1] - Xh[2][i]
            # exacto: z = R_ηᵀ(ℓ_η,i − t_η)
            np.testing.assert_allclose(z, Re.T @ (Le[i] - te), atol=1e-12)
            H = np.zeros((2, xi.size))
            H[:, 0:2] = -np.eye(2)
            H[:, 2 + 2 * i:4 + 2 * i] = np.eye(2)
            num = numerical_jacobian(
                lambda x: Xh[0] @ (sl.g_compose(sl.g_Exp(x), Xh)[0].T
                                   @ (sl.g_compose(sl.g_Exp(x), Xh)[2][i] - sl.g_compose(sl.g_Exp(x), Xh)[1]))
                + Xh[1] - Xh[2][i],
                np.zeros(xi.size))
            np.testing.assert_allclose(num, H, atol=1e-7)
            a = rng.normal(size=2)
            uA = np.r_[np.tile(a, K + 1), 0.0]
            uB = np.r_[np.zeros(2 + 2 * K), 1.0]
            np.testing.assert_allclose(H @ uA, 0, atol=1e-12)
            np.testing.assert_allclose(H @ uB, 0, atol=1e-12)


def test_ej9_inicializacion_landmark():
    rng = np.random.default_rng(15)
    Xh = se2.random(rng)
    xi = 1e-4 * rng.normal(size=3)
    v = 1e-4 * rng.normal(size=2)
    X = se2.Exp(xi) @ Xh
    l = rng.normal(size=2) * 4
    y = ek.observar(X, l) + v
    lh = se2.act(Xh, y)
    # ℓ = R_η ℓ̂ + ℓ_η con ℓ_η = V(θ) ρ_ℓ
    Re = se2.rotation(se2.Exp(xi))
    rho_l = np.linalg.solve(se2.V(xi[2]), l - Re @ lh)
    np.testing.assert_allclose(rho_l, xi[:2] - se2.rotation(Xh) @ v, atol=1e-7)


# ---------------------------------------------------------------------------------------------
# Ejercicio 10 — el reset rompe la consistencia en SLAM
# ---------------------------------------------------------------------------------------------


def test_ej10_corchete_sale_del_subespacio():
    rng = np.random.default_rng(16)
    K = 2
    xi = rng.normal(size=3 + 2 * K)
    a = rng.normal(size=2)
    uA = np.r_[np.tile(a, K + 1), 0.0]
    uB = np.r_[np.zeros(2 + 2 * K), 1.0]
    adA, adB = sl.g_ad(xi) @ uA, sl.g_ad(xi) @ uB
    # [ξ̂, u_A] sigue en U (desplazamiento global girado); [ξ̂, u_B] = (−Eρ̂, −Eρ̂₁, …, 0) no
    np.testing.assert_allclose(adA[-1], 0, atol=1e-12)
    blocks = adA[:-1].reshape(-1, 2)
    np.testing.assert_allclose(blocks - blocks[0], 0, atol=1e-12)
    expected = np.r_[np.concatenate([-E @ xi[2 * k:2 * k + 2] for k in range(K + 1)]), 0.0]
    np.testing.assert_allclose(adB, expected, atol=1e-12)
    blocks = adB[:-1].reshape(-1, 2)
    assert np.abs(blocks - blocks[0]).max() > 0.1  # no es un desplazamiento global


def _slam_info_rumbo(reset, N=200, seed=17):
    rng = np.random.default_rng(seed)
    DT = 0.1
    us = np.tile([1.0 * DT, 0, 0.2 * DT], (N, 1))
    ang = np.linspace(0, 2 * np.pi, 9)[:-1]
    L = np.c_[4 * np.cos(ang), 4 * np.sin(ang) + 5]
    Q, Rm = np.diag([0.05, 0.05, 0.03]) ** 2, np.diag([0.1, 0.1]) ** 2
    _, med = ek.simular(rng, se2.identity(), us, Q, L, Rm)
    s = sl.Estado("riekf", se2.identity(), np.eye(3) * 1e-4)
    info = []
    for k, u in enumerate(us):
        sl.predecir(s, u, Q)
        for j, y in med[k + 1]:
            sl.actualizar(s, j, y, Rm, reset=reset)
        e = np.zeros(s.P.shape[0])
        e[-1] = 1.0
        info.append(e @ np.linalg.solve(s.P, e))
    return np.array(info)


def test_ej10_informacion_en_direccion_no_observable():
    sin = _slam_info_rumbo(False)
    con = _slam_info_rumbo(True)
    assert np.diff(sin).max() < 1e-6 * sin[0]  # nunca gana información
    assert con[-1] > 20 * sin[0]  # con reset, «aprende» un rumbo global inexistente


# ---------------------------------------------------------------------------------------------
# Ejercicio 11 — pose graph
# ---------------------------------------------------------------------------------------------


def test_ej11_jacobianos_dos_formas_y_gauge():
    rng = np.random.default_rng(18)
    for G, n in ((se2, 3), (se23, 9)):
        Xi, Xj, Z = G.random(rng), G.random(rng), G.random(rng)
        r, Ji, Jj = pg.jacobianos(G, Xi, Xj, Z)
        np.testing.assert_allclose(Ji, -G.Jr_inv(r) @ G.Ad(G.inverse(Xj) @ Xi), atol=1e-9)
        num_i = numerical_jacobian(lambda d: pg.residuo(G, G.plus(Xi, d), Xj, Z), np.zeros(n))
        num_j = numerical_jacobian(lambda d: pg.residuo(G, Xi, G.plus(Xj, d), Z), np.zeros(n))
        np.testing.assert_allclose(Ji, num_i, atol=1e-6)
        np.testing.assert_allclose(Jj, num_j, atol=1e-6)
    # c) gauge: núcleo de H = {(Ad_{X_k}⁻¹ w)_k}
    reales, ini, fs = pg.generar_se2(rng, se2, n_vueltas=1, lado=4, radio_lazo=0.5)
    poses = ini[:15]
    fs = [f for f in fs if f.i < 15 and f.j < 15]
    H, _, _ = pg.sistema_normal(se2, poses, fs)
    H = H.toarray()
    ev = np.linalg.eigvalsh(H)
    assert np.sum(ev < 1e-8 * ev.max()) == 3
    for w in np.eye(3):
        v = np.concatenate([np.linalg.solve(se2.Ad(X), w) for X in poses])
        np.testing.assert_allclose(H @ v, 0, atol=1e-6 * np.abs(H).max())


# ---------------------------------------------------------------------------------------------
# Ejercicio 12 — SE₂(3)
# ---------------------------------------------------------------------------------------------


def test_ej12_exp_y_ad_se23():
    rng = np.random.default_rng(19)
    tau = rng.normal(size=9)
    rho, nu, th = tau[0:3], tau[3:6], tau[6:9]
    X = se23.Exp(tau)
    np.testing.assert_allclose(X, expm(se23.hat(tau)), atol=1e-10)
    np.testing.assert_allclose(X[:3, :3], so3.Exp(th), atol=1e-12)
    np.testing.assert_allclose(X[:3, 3], so3.Jl(th) @ nu, atol=1e-12)
    np.testing.assert_allclose(X[:3, 4], so3.Jl(th) @ rho, atol=1e-12)
    Y = rand_se23(rng)
    R, v, p = Y[:3, :3], Y[:3, 3], Y[:3, 4]
    A = np.zeros((9, 9))
    A[0:3, 0:3] = A[3:6, 3:6] = A[6:9, 6:9] = R
    A[0:3, 6:9] = so3.hat(p) @ R
    A[3:6, 6:9] = so3.hat(v) @ R
    np.testing.assert_allclose(A, se23.Ad(Y), atol=1e-12)
    np.testing.assert_allclose(Y @ se23.Exp(tau) @ se23.inverse(Y), se23.Exp(A @ tau), atol=1e-10)


def test_ej12_phi_gamma_y_encadenado():
    rng = np.random.default_rng(20)
    s, t = 0.3, 0.7
    X1, X2 = rand_se23(rng), rand_se23(rng)
    np.testing.assert_allclose(imu.Phi(X1 @ X2, s), imu.Phi(X1, s) @ imu.Phi(X2, s), atol=1e-12)
    np.testing.assert_allclose(imu.Phi(imu.Phi(X1, s), t), imu.Phi(X1, s + t), atol=1e-12)
    np.testing.assert_allclose(imu.Gamma(s) @ imu.Phi(imu.Gamma(t), s), imu.Gamma(s + t), atol=1e-12)
    tau = 2 * rng.normal(size=9)
    np.testing.assert_allclose(imu.Phi(se23.Exp(tau), s), se23.Exp(imu.F_Phi(s) @ tau), atol=1e-10)
    # dos pasos encadenados: X₂ = Γ_{2Δt} Φ_{2Δt}(X₀) Φ_Δt(Υ₀) Υ₁
    dt = 0.1
    X0 = rand_se23(rng)
    (w0, a0), (w1, a1) = rng.normal(size=(2, 2, 3))
    X2 = imu.paso(imu.paso(X0, w0, a0, dt), w1, a1, dt)
    dX = imu.Phi(imu.Upsilon(w0, a0, dt), dt) @ imu.Upsilon(w1, a1, dt)
    np.testing.assert_allclose(X2, imu.Gamma(2 * dt) @ imu.Phi(X0, 2 * dt) @ dX, atol=1e-12)


# ---------------------------------------------------------------------------------------------
# Ejercicio 13 — preintegración
# ---------------------------------------------------------------------------------------------


def test_ej13_matriz_B_y_A():
    rng = np.random.default_rng(21)
    dt = 0.01
    w, a = rng.normal(size=3), rng.normal(size=3)
    U = imu.Upsilon(w, a, dt)
    B = numerical_jacobian(
        lambda e: se23.Log(se23.inverse(U) @ imu.Upsilon(w + e[3:], a + e[:3], dt)), np.zeros(6))
    np.testing.assert_allclose(B, imu.B_ruido(w, dt), atol=1e-8)
    X = rand_se23(rng)
    A = numerical_jacobian(
        lambda d: se23.Log(se23.inverse(imu.Phi(X, dt) @ U) @ imu.Phi(X @ se23.Exp(d), dt) @ U), np.zeros(9))
    np.testing.assert_allclose(A, se23.Ad(se23.inverse(U)) @ imu.F_Phi(dt), atol=1e-7)


def test_ej13_bloque_rotacion_forster():
    rng = np.random.default_rng(22)
    dt, n = 0.01, 50
    ws, accs = rng.normal(size=(n, 3)), rng.normal(size=(n, 3))
    pre = imu.preintegrar(ws, accs, dt, np.zeros((6, 6)))
    Rs = [so3.Exp(w * dt) for w in ws]
    J = np.zeros((3, 3))
    for k in range(n):
        dR = np.eye(3)
        for m in range(k + 1, n):
            dR = dR @ Rs[m]
        J -= dR.T @ so3.Jr(ws[k] * dt) * dt
    np.testing.assert_allclose(pre.Jb[se23.THETA, 3:6], J, atol=1e-12)
    np.testing.assert_allclose(pre.Jb[se23.THETA, 0:3], 0, atol=1e-12)
    # y el jacobiano completo por diferencias finitas
    num = numerical_jacobian(
        lambda b: se23.Log(se23.inverse(pre.dX) @ imu.preintegrar(ws, accs, dt, np.zeros((6, 6)),
                                                                 bias=(b[:3], b[3:])).dX), np.zeros(6))
    np.testing.assert_allclose(pre.Jb, num, atol=1e-6)


# ---------------------------------------------------------------------------------------------
# Ejercicio 14 — Lyapunov del filtro pasivo
# ---------------------------------------------------------------------------------------------


def test_ej14_identidades():
    a = sp.Matrix(sp.symbols("a1:4"))
    M = sp.Matrix(3, 3, sp.symbols("m1:10"))
    ah = sp.Matrix([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    Pa = (M - M.T) / 2
    vex = sp.Matrix([Pa[2, 1], Pa[0, 2], Pa[1, 0]])
    assert sp.simplify((ah * M).trace() + 2 * (a.T * vex)[0]) == 0
    # tr(R̃Ω^ − Ω^R̃) = 0 y v × v̂ = 2 vex(P_a(R̂ᵀ v₀v₀ᵀ R))
    rng = np.random.default_rng(23)
    Rt, Om = so3.random(rng), so3.hat(rng.normal(size=3))
    assert abs(np.trace(Rt @ Om - Om @ Rt)) < 1e-12
    R, Rh, v0 = so3.random(rng), so3.random(rng), rng.normal(size=3)
    v, vh = R.T @ v0, Rh.T @ v0
    np.testing.assert_allclose(np.cross(v, vh), 2 * so3.vee(ob.Pa(Rh.T @ np.outer(v0, v0) @ R)), atol=1e-12)
    np.testing.assert_allclose(ob.innovacion_explicita(Rh, [v], [v0], [1.0]),
                               2 * so3.vee(ob.Pa(Rh.T @ np.outer(v0, v0) @ R)), atol=1e-12)


def test_ej14_derivada_de_V():
    rng = np.random.default_rng(24)
    kP, kI, h = 1.3, 0.4, 1e-6
    for _ in range(5):
        R, Rh = so3.random(rng), so3.random(rng)
        b, bh = 0.1 * rng.normal(size=3), 0.1 * rng.normal(size=3)
        Om = rng.normal(size=3)
        w = ob.innovacion_pasiva(Rh, R)
        V0 = ob.lyapunov(Rh, R, bh, b, kI)
        R1 = R @ so3.Exp(Om * h)
        Rh1, bh1 = ob.paso(Rh, bh, Om + b, w, kP, kI, h)
        Vdot = (ob.lyapunov(Rh1, R1, bh1, b, kI) - V0) / h
        assert abs(Vdot + kP * w @ w) < 1e-4


# ---------------------------------------------------------------------------------------------
# Ejercicio 15 — puente: uniciclo
# ---------------------------------------------------------------------------------------------


def test_ej15_corchete_y_ad():
    x, y, th = sp.symbols("x y theta")
    q = sp.Matrix([x, y, th])
    g1 = sp.Matrix([sp.cos(th), sp.sin(th), 0])
    g2 = sp.Matrix([0, 0, 1])
    br = g2.jacobian(q) * g1 - g1.jacobian(q) * g2
    assert sp.simplify(br - sp.Matrix([sp.sin(th), -sp.cos(th), 0])) == sp.zeros(3, 1)
    assert sp.simplify(sp.Matrix.hstack(g1, g2, br).det()) != 0
    # en el álgebra: ad_{e1} e3 = (0, −1, 0), que en el mundo es R(θ)(0, −1) = (sin θ, −cos θ)
    e1, e3 = np.eye(3)[0], np.eye(3)[2]
    np.testing.assert_allclose(se2.ad(e1) @ e3, [0, -1, 0])
    t = 0.7
    np.testing.assert_allclose(se2.rotation(se2.Exp([0, 0, t])) @ [0, -1], [np.sin(t), -np.cos(t)], atol=1e-12)
    # −ad_u para u = (v, 0, ω)
    v, w = 1.3, 0.4
    np.testing.assert_allclose(-se2.ad([v, 0, w]), [[0, w, 0], [-w, 0, v], [0, 0, 0]], atol=1e-12)


def test_ej15_error_coordenadas_no_autonomo():
    """En (x, y, θ), la derivada del error depende de la estimación; en el grupo, no."""
    v, w = 1.0, 0.5

    def campo(x):
        return np.array([v * np.cos(x[2]), v * np.sin(x[2]), w])

    e = np.array([0.1, -0.2, 0.4])
    xh1, xh2 = np.array([0, 0, 0.0]), np.array([0, 0, 1.0])
    d1 = campo(xh1 + e) - campo(xh1)
    d2 = campo(xh2 + e) - campo(xh2)
    assert np.linalg.norm(d1 - d2) > 0.1
    # en el grupo: ξ̇ = −ad_u ξ para cualquier X̂
    u = np.array([v, 0, w])
    rng = np.random.default_rng(25)
    xi = np.array([0.1, -0.2, 0.4])
    for _ in range(3):
        Xh = se2.random(rng)
        h = 1e-6
        X = Xh @ se2.Exp(xi)
        xi_h = se2.Log(se2.inverse(Xh @ se2.Exp(h * u)) @ X @ se2.Exp(h * u))
        np.testing.assert_allclose((xi_h - xi) / h, -se2.ad(u) @ xi, atol=1e-5)


@pytest.mark.parametrize("n", [3])
def test_ej3_banda_varias_M(n):
    for M, (lo, hi) in ((50, (2.36, 3.72)), (100, (2.54, 3.50))):
        b = chi2.ppf([0.025, 0.975], M * n) / M
        np.testing.assert_allclose(b, [lo, hi], atol=0.01)
