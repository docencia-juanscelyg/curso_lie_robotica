"""Tests de la Fase 3: filtros en SE(2), EKF-SLAM, pose graphs, preintegración IMU y observadores SO(3).

Todos los jacobianos se comparan con diferencias finitas (``numerical_jacobian``).
"""

import numpy as np
import pytest

from lielib import ekf_se2 as ek
from lielib import imu, se2, se3, se23, so3
from lielib import observadores as ob
from lielib import pose_graph as pg
from lielib import slam_se2 as sl
from lielib.utils import numerical_jacobian

FD = 1e-7


def xyt_plus(x, d):
    return np.asarray(x, float) + d


# ---------------------------------------------------------------------------------------------
# EKF en SE(2): modelos y jacobianos
# ---------------------------------------------------------------------------------------------


def test_clasico_jacobianos(rng):
    for _ in range(10):
        x = np.r_[rng.normal(size=2), rng.uniform(-3, 3)]
        u = rng.normal(size=3) * 0.5
        l = rng.normal(size=2) * 3
        F, G = ek.clasico_F(x, u)
        assert np.allclose(F, numerical_jacobian(lambda z: ek.clasico_f(z, u), x, 3), atol=FD)
        assert np.allclose(G, numerical_jacobian(lambda w: ek.clasico_f(x, w), u, 3), atol=FD)
        assert np.allclose(ek.clasico_H(x, l), numerical_jacobian(lambda z: ek.clasico_h(z, l), x, 3), atol=FD)


def test_eskf_jacobianos(rng):
    for _ in range(10):
        X = se2.random(rng)
        u = rng.normal(size=3) * 0.5
        l = rng.normal(size=2) * 3
        F, G = se2.jac_plus(X, u)
        assert np.allclose(F, numerical_jacobian(lambda A: ek.mover(A, u), X, 3, se2.plus, se2.minus), atol=FD)
        assert np.allclose(G, numerical_jacobian(lambda w: ek.mover(X, w), u, 3, minus_out=se2.minus), atol=FD)
        H = numerical_jacobian(lambda A: ek.observar(A, l), X, 3, se2.plus)
        assert np.allclose(ek.eskf_H(X, l), H, atol=FD)


def test_riekf_jacobianos_independientes_del_estado(rng):
    l = np.array([2.0, -1.0])
    H0 = ek.riekf_H(l)
    for _ in range(10):
        X = se2.random(rng)
        X_real = X  # linealizamos en η = I
        # z(ξ) = ℓ − X̂·y con y = (Exp(ξ)X̂)⁻¹·ℓ
        z = lambda xi: l - se2.act(X, ek.observar(se2.lplus(X_real, xi), l))  # noqa: E731
        assert np.allclose(numerical_jacobian(z, np.zeros(3), 3), H0, atol=FD)
        # propagación: η' = η Exp(Ad_{X̂'} J_r(u) w)
        u = rng.normal(size=3) * 0.5
        Xn = ek.mover(X, u)
        G = se2.Ad(Xn) @ se2.Jr(u)
        Gn = numerical_jacobian(lambda w: se2.lminus(ek.mover(X, u + w), Xn), np.zeros(3), 3)
        assert np.allclose(G, Gn, atol=FD)


def test_eskf_y_riekf_equivalentes_en_localizacion(rng):
    """Con landmarks conocidos, ξ = Ad_{X̂} δ es exacto y los dos filtros coinciden (ejercicio 6).

    La equivalencia exige el reset de la covarianza en ambos: sin él, cada filtro deja su
    covarianza referida a la estimación anterior y difieren en segundo orden.
    """
    dt = 0.1
    us = np.tile([1.0 * dt, 0, 0.3 * dt], (60, 1))
    L = np.array([[2.0, 1], [-1, 4], [3, 5]])
    Q, R = np.diag([0.03, 0.02, 0.02]) ** 2, np.diag([0.1, 0.1]) ** 2
    P0 = np.diag([0.5, 0.5, 0.6]) ** 2
    X0 = se2.plus(se2.identity(), [0.3, -0.2, 0.5])
    Xs, med = ek.simular(rng, X0, us, Q, L, R)
    e1, P1 = ek.ejecutar("eskf", se2.identity(), P0, us, med, L, Q, R, reset=True)
    e2, P2 = ek.ejecutar("riekf", se2.identity(), P0, us, med, L, Q, R, reset=True)
    for A, B, Pa, Pb in zip(e1, e2, P1, P2):
        assert np.allclose(A, B, atol=1e-9)
        Ad = se2.Ad(A)
        assert np.allclose(Ad @ Pa @ Ad.T, Pb, atol=1e-9)
    e3, _ = ek.ejecutar("eskf", se2.identity(), P0, us, med, L, Q, R, reset=False)
    e4, _ = ek.ejecutar("riekf", se2.identity(), P0, us, med, L, Q, R, reset=False)
    assert max(np.abs(A - B).max() for A, B in zip(e3, e4)) > 1e-6


def test_nees_chi2_medio_con_ruido_pequeno(rng):
    dt = 0.1
    us = np.tile([1.0 * dt, 0, 0.3 * dt], (80, 1))
    L = np.array([[2.0, 1], [-1, 4], [3, 5], [0, 7]])
    Q, R = np.diag([0.01, 0.01, 0.005]) ** 2, np.diag([0.05, 0.05]) ** 2
    P0 = np.diag([0.1, 0.1, 0.05]) ** 2
    ns = {f: [] for f in ("clasico", "eskf", "riekf")}
    for _ in range(40):
        X0 = se2.plus(se2.identity(), np.sqrt(np.diag(P0)) * rng.normal(size=3))
        Xs, med = ek.simular(rng, X0, us, Q, L, R)
        for f in ns:
            est, covs = ek.ejecutar(f, se2.identity(), P0, us, med, L, Q, R)
            ns[f].append(ek.errores_y_nees(f, Xs, est, covs)[1].mean())
    for f, v in ns.items():
        assert 2.0 < np.mean(v) < 4.0, (f, np.mean(v))  # ≈ 3 = dim (χ²₃)


# ---------------------------------------------------------------------------------------------
# EKF-SLAM
# ---------------------------------------------------------------------------------------------


def _estado(rng, filtro, K=3):
    s = sl.Estado(filtro, se2.random(rng), np.eye(3) * 0.01)
    for j in range(K):
        sl._inicializar_landmark(s, j, rng.normal(size=2) * 2, np.eye(2) * 0.01)
    return s


def test_grupo_sek2_exp_ad(rng):
    s = _estado(rng, "riekf")
    X = s.grupo()
    xi = rng.normal(size=9)
    inv = (X[0].T, -X[0].T @ X[1], -X[2] @ X[0])
    A = sl.g_compose(sl.g_compose(X, sl.g_Exp(xi)), inv)
    B = sl.g_Exp(sl.g_Ad(X) @ xi)
    for a, b in zip(A, B):
        assert np.allclose(a, b)
    # J_l(ξ) por diferencias finitas: Exp(ξ + ε) Exp(−ξ) ≈ Exp(J_l ε)
    xi = rng.normal(size=9) * 0.5

    def f(e):
        R, t, L = sl.g_compose(sl.g_Exp(xi + e), sl.g_Exp(-xi))
        # Log en SE_{1+K}(2) a partir de (R, t, L)
        th = np.arctan2(R[1, 0], R[0, 0])
        Vi = se2.V_inv(th)
        return np.r_[Vi @ t, (L @ Vi.T).ravel(), th]

    assert np.allclose(numerical_jacobian(f, np.zeros(9), 9), sl.g_Jl(xi), atol=FD)


@pytest.mark.parametrize("filtro", ["clasico", "eskf", "riekf"])
def test_slam_jacobiano_de_observacion(rng, filtro):
    s = _estado(rng, filtro)
    n = s.P.shape[0]
    for i in range(3):
        yb, H = sl._jac_obs(s, i)

        def obs(d):
            c = sl.Estado(filtro, s.pose, np.eye(3))
            c.P, c.L, c.ids, c.theta = np.eye(n), s.L.copy(), list(s.ids), s.theta
            sl._inyectar(c, d, reset=False)
            R, t = se2.rotation(c.pose), se2.translation(c.pose)
            y = R.T @ (c.L[i] - t)
            if filtro == "riekf":  # innovación z = X̂·y − ℓ̂ con el estado nominal
                return se2.rotation(s.pose) @ y + se2.translation(s.pose) - s.L[i]
            return y

        assert np.allclose(numerical_jacobian(obs, np.zeros(n), n), H, atol=FD)


def test_riekf_slam_subespacio_no_observable(rng):
    """Giro y traslación globales: H u = 0 para cualquier estimación (sin depender del estado)."""
    s = _estado(rng, "riekf", K=4)
    n = s.P.shape[0]
    U = np.zeros((n, 3))
    U[:-1:2, 0] = 1.0  # traslación global en x
    U[1:-1:2, 1] = 1.0  # traslación global en y
    U[-1, 2] = 1.0  # giro global
    for i in range(4):
        _, H = sl._jac_obs(s, i)
        assert np.allclose(H @ U, 0)
    # el clásico solo lo cumple si se evalúa en el estado real; con otra estimación, no
    c = _estado(rng, "clasico", K=4)
    Uc = np.zeros((n, 1))
    t, L = se2.translation(c.pose), c.L
    Uc[0:2, 0] = ek.E @ t
    Uc[2, 0] = 1.0
    Uc[3:, 0] = (ek.E @ L.T).T.ravel()
    for i in range(4):
        _, H = sl._jac_obs(c, i)
        assert np.allclose(H @ Uc, 0)  # consistente consigo mismo en la estimación actual


def test_riekf_slam_reset_rompe_consistencia(rng):
    dt = 0.1
    N = 300
    us = np.tile([1.0 * dt, 0, 0.2 * dt], (N, 1))
    ang = np.linspace(0, 2 * np.pi, 9)[:-1]
    L = np.c_[4 * np.cos(ang), 4 * np.sin(ang) + 5]
    Q, R = np.diag([0.05, 0.05, 0.03]) ** 2, np.diag([0.1, 0.1]) ** 2
    P0 = np.eye(3) * 1e-8
    m = {True: [], False: []}
    for _ in range(8):
        Xs, med = ek.simular(rng, se2.identity(), us, Q, L, R)
        for reset in m:
            _, h = sl.ejecutar("riekf", se2.identity(), P0, us, med, Q, R, reset=reset)
            m[reset].append(np.mean([sl.nees_pose("riekf", Xr, p, P) for Xr, (p, P, _, _) in zip(Xs, h)][-50:]))
    assert np.mean(m[False]) < 6 < np.mean(m[True])


# ---------------------------------------------------------------------------------------------
# Pose graphs
# ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("G", [se2, se3], ids=["SE2", "SE3"])
def test_pose_graph_jacobianos(rng, G):
    for _ in range(10):
        Xi, Xj, Z = G.random(rng), G.random(rng), G.random(rng, scale=0.5)
        r, Ji, Jj = pg.jacobianos(G, Xi, Xj, Z)
        Jin = numerical_jacobian(lambda A: pg.residuo(G, A, Xj, Z), Xi, G.DOF, G.plus)
        Jjn = numerical_jacobian(lambda A: pg.residuo(G, Xi, A, Z), Xj, G.DOF, G.plus)
        assert np.allclose(Ji, Jin, atol=1e-6) and np.allclose(Jj, Jjn, atol=1e-6)
        assert np.allclose(Ji, -G.Jr_inv(r) @ G.Ad(G.between(Xj, Xi)))  # forma alternativa


@pytest.mark.parametrize("metodo", ["gn", "lm"])
def test_pose_graph_converge(rng, metodo):
    reales, ini, fs = pg.generar_se2(rng, se2, n_vueltas=2, lado=6, radio_lazo=0.5)
    res = pg.optimizar(se2, ini, fs, metodo=metodo)
    assert res.convergio
    assert np.all(np.diff(res.costes) <= 1e-9 * res.costes[0])
    assert pg.ate(se2, reales, res.poses) < 0.5 * pg.ate(se2, reales, ini)
    # en el óptimo el gradiente se anula en las variables libres
    H, b, _ = pg.sistema_normal(se2, res.poses, fs)
    assert np.abs(b[3:]).max() < 1e-6 * max(1, np.abs(H).max())


@pytest.mark.gtsam
def test_pose_graph_contra_gtsam(rng):
    gtsam = pytest.importorskip("gtsam")
    reales, ini, fs = pg.generar_se2(rng, se2, n_vueltas=2, lado=6, radio_lazo=0.5)
    res = pg.optimizar(se2, ini, fs, metodo="gn")
    grafo = gtsam.NonlinearFactorGraph()
    vals = gtsam.Values()
    grafo.add(gtsam.PriorFactorPose2(0, gtsam.Pose2(*se2.to_xytheta(ini[0])), gtsam.noiseModel.Isotropic.Sigma(3, 1e-9)))
    for f in fs:
        modelo = gtsam.noiseModel.Gaussian.Information(f.Omega)
        grafo.add(gtsam.BetweenFactorPose2(f.i, f.j, gtsam.Pose2(*se2.to_xytheta(f.Z)), modelo))
    for k, X in enumerate(ini):
        vals.insert(k, gtsam.Pose2(*se2.to_xytheta(X)))
    params = gtsam.GaussNewtonParams()
    params.setRelativeErrorTol(1e-15)
    params.setAbsoluteErrorTol(1e-15)
    params.setMaxIterations(100)
    sol = gtsam.GaussNewtonOptimizer(grafo, vals, params).optimize()
    for k, X in enumerate(res.poses):
        assert np.allclose(sol.atPose2(k).matrix(), X, atol=1e-6)


# ---------------------------------------------------------------------------------------------
# IMU y preintegración en SE₂(3)
# ---------------------------------------------------------------------------------------------


def test_phi_es_automorfismo_y_lineal_en_el_tangente(rng):
    dt = 0.37
    for _ in range(10):
        X, Y = se23.random(rng), se23.random(rng)
        assert np.allclose(imu.Phi(X @ Y, dt), imu.Phi(X, dt) @ imu.Phi(Y, dt))
        d = rng.normal(size=9)
        assert np.allclose(imu.Phi(se23.Exp(d), dt), se23.Exp(imu.F_Phi(dt) @ d))
    # Γ y Φ se combinan como en la integración de varios pasos
    assert np.allclose(imu.Gamma(dt) @ imu.Phi(imu.Gamma(dt), dt), imu.Gamma(2 * dt))


def test_jacobianos_de_un_paso_de_preintegracion(rng):
    dt = 0.01
    for _ in range(5):
        w, a = rng.normal(size=3), rng.normal(size=3) * 3
        dX = se23.random(rng)
        U = imu.Upsilon(w, a, dt)
        A = se23.Ad(se23.inverse(U)) @ imu.F_Phi(dt)
        f = lambda D: imu.Phi(D, dt) @ U  # noqa: E731
        assert np.allclose(A, numerical_jacobian(f, dX, 9, se23.plus, se23.minus), atol=FD)
        Un = lambda eta: imu.Upsilon(w + eta[3:], a + eta[:3], dt)  # noqa: E731
        Bn = numerical_jacobian(lambda e: se23.minus(Un(e), U), np.zeros(6), 6)
        assert np.allclose(imu.B_ruido(w, dt), Bn, atol=FD)


def test_preintegracion_igual_a_integracion_directa(rng):
    tr = imu.trayectoria_ejemplo()
    dt, n = 0.005, 200
    ws, accs = imu.simular_imu(rng, tr, 0.0, n, dt)
    X0 = tr.estado(0.0)
    pre = imu.preintegrar(ws, accs, dt, np.zeros((6, 6)))
    assert np.allclose(pre.predecir(X0), imu.integrar(X0, ws, accs, dt)[-1], atol=1e-10)
    # y la integración se acerca a la trayectoria real al reducir Δt (orden 1 por el esquema)
    e = []
    for k in (1, 2):
        ws2, accs2 = imu.simular_imu(rng, tr, 0.0, n * k, dt / k)
        e.append(np.linalg.norm(se23.minus(imu.integrar(X0, ws2, accs2, dt / k)[-1], tr.estado(n * dt))))
    assert e[1] < 0.6 * e[0]


def test_jacobiano_del_sesgo(rng):
    tr = imu.trayectoria_ejemplo()
    dt, n = 0.005, 100
    ws, accs = imu.simular_imu(rng, tr, 0.0, n, dt)
    b0 = (np.array([0.02, -0.01, 0.03]), np.array([0.005, -0.01, 0.002]))
    pre = imu.preintegrar(ws, accs, dt, np.zeros((6, 6)), bias=b0)

    def f(db):
        return imu.preintegrar(ws, accs, dt, np.zeros((6, 6)), bias=(b0[0] + db[:3], b0[1] + db[3:])).dX

    assert np.allclose(numerical_jacobian(f, np.zeros(6), 6, minus_out=se23.minus), pre.Jb, atol=1e-6)


def test_covarianza_preintegrada_monte_carlo(rng):
    tr = imu.trayectoria_ejemplo()
    dt, n = 0.01, 50
    ws, accs = imu.simular_imu(rng, tr, 0.0, n, dt)
    sa, sg = 0.05, 0.01
    S = np.diag([sa**2] * 3 + [sg**2] * 3)
    pre = imu.preintegrar(ws, accs, dt, S)
    ds = []
    for _ in range(600):
        w2 = ws + sg * rng.normal(size=ws.shape)
        a2 = accs + sa * rng.normal(size=accs.shape)
        ds.append(se23.minus(imu.preintegrar(w2, a2, dt, 0 * S).dX, pre.dX))
    C = np.cov(np.array(ds).T)
    ratio = np.diag(C) / np.diag(pre.P)
    assert np.all((ratio > 0.8) & (ratio < 1.25)), ratio


# ---------------------------------------------------------------------------------------------
# Observadores en SO(3)
# ---------------------------------------------------------------------------------------------


def test_triad(rng):
    for _ in range(10):
        R = so3.random(rng)
        v01, v02 = rng.normal(size=3), rng.normal(size=3)
        assert np.allclose(ob.triad(R.T @ v01, R.T @ v02, v01, v02), R)


@pytest.mark.parametrize("forma", ["explicito", "pasivo"])
def test_filtro_complementario_converge_y_lyapunov_decrece(rng, forma):
    tr = imu.trayectoria_ejemplo()
    dt, n = 0.01, 3000
    ts = (np.arange(n) + 0.5) * dt
    b = np.array([0.02, -0.03, 0.01])
    gy = np.array([tr.omega(t) for t in ts]) + b
    Rs = [so3.Exp(tr.theta(k * dt)) for k in range(n + 1)]
    v0 = np.array([[0, 0, 1.0], [0.6, 0, 0.8]])
    vs = np.array([[Rs[k].T @ v for v in v0] for k in range(n)])
    R0 = so3.Exp([2.0, 0.5, -0.3]) @ Rs[0]
    kI = 0.3
    Re, be = ob.filtrar(gy, vs, v0, dt, kP=1.0, kI=kI, R0=R0, forma=forma)
    assert ob.angulo_error(Re[-1], Rs[-1]) < 1e-2
    assert np.allclose(be[-1], b, atol=3e-3)
    if forma == "pasivo":
        V = [ob.lyapunov(a, c, bb, b, kI) for a, c, bb in zip(Re, Rs, be)]
        assert np.all(np.diff(V) < 1e-6)
