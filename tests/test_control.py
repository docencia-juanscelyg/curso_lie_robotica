"""Tests de la Fase 4: control geométrico (cuadrotor, no holónomos, uniciclo)."""

import numpy as np
import pytest
import sympy as sp

from lielib import cuadrotor as C
from lielib import noholonomos as N
from lielib import se2, so3
from lielib import uniciclo as U
from lielib.utils import numerical_jacobian

RNG = np.random.default_rng(20261219)


def _nj(f, x):
    x = np.asarray(x, float)
    return numerical_jacobian(f, x, x.size)


# --- funciones de error en SO(3) ----------------------------------------------------------------------------


@pytest.mark.parametrize("i", range(10))
def test_psi_y_eR_en_angulo_eje(i):
    Rd = so3.random(RNG)
    a = RNG.uniform(0, np.pi)
    n = RNG.normal(size=3); n /= np.linalg.norm(n)
    R = Rd @ so3.Exp(a * n)
    assert np.isclose(C.psi(R, Rd), 1 - np.cos(a))
    np.testing.assert_allclose(C.error_R(R, Rd), np.sin(a) * n, atol=1e-12)
    eR = C.error_R(R, Rd)
    psi = C.psi(R, Rd)
    assert 0.5 * eR @ eR <= psi + 1e-12
    if psi < 1.9:
        assert psi <= eR @ eR / (2 - 1.9) + 1e-12


@pytest.mark.parametrize("i", range(5))
def test_eR_es_gradiente_de_psi(i):
    """dΨ/dσ con R ⊕ σ (perturbación por la derecha) es e_R."""
    R, Rd = so3.random(RNG), so3.random(RNG)
    g = _nj(lambda s: np.array([C.psi(R @ so3.Exp(s), Rd)]), np.zeros(3))
    np.testing.assert_allclose(g.ravel(), C.error_R(R, Rd), atol=1e-8)


@pytest.mark.parametrize("i", range(5))
def test_derivadas_de_errores(i):
    """dΨ/dt = e_R·e_Ω y de_R/dt = C(R_dᵀR) e_Ω, con R, R_d moviéndose con Ω, Ω_d."""
    R, Rd = so3.random(RNG), so3.random(RNG)
    Om, Omd = RNG.normal(size=3), RNG.normal(size=3)
    eOm = C.error_Omega(R, Om, Rd, Omd)
    h = 1e-6
    Rt = lambda s: R @ so3.Exp(s * Om)
    Rdt = lambda s: Rd @ so3.Exp(s * Omd)
    dpsi = (C.psi(Rt(h), Rdt(h)) - C.psi(Rt(-h), Rdt(-h))) / (2 * h)
    assert np.isclose(dpsi, C.error_R(R, Rd) @ eOm, atol=1e-7)
    deR = (C.error_R(Rt(h), Rdt(h)) - C.error_R(Rt(-h), Rdt(-h))) / (2 * h)
    Mat = 0.5 * (np.trace(R.T @ Rd) * np.eye(3) - R.T @ Rd)
    np.testing.assert_allclose(deR, Mat @ eOm, atol=1e-7)


def test_control_actitud_lazo_cerrado():
    """Con el momento de Lee, J ė_Ω = −k_R e_R − k_Ω e_Ω."""
    J = np.diag([0.08, 0.085, 0.14])
    R, Rd = so3.random(RNG), so3.random(RNG)
    Om, Omd, dOmd = RNG.normal(size=3), RNG.normal(size=3), RNG.normal(size=3)
    kR, kOm = 3.0, 1.5
    M = C.control_actitud(R, Om, Rd, Omd, dOmd, J, kR, kOm)
    dOm = np.linalg.solve(J, M - np.cross(Om, J @ Om))
    h = 1e-6
    e = lambda s: C.error_Omega(R @ so3.Exp(s * Om), Om + s * dOm, Rd @ so3.Exp(s * Omd), Omd + s * dOmd)
    deOm = (e(h) - e(-h)) / (2 * h)
    np.testing.assert_allclose(J @ deOm, -kR * C.error_R(R, Rd) - kOm * C.error_Omega(R, Om, Rd, Omd), atol=1e-6)


def test_regulacion_actitud_casi_global():
    J = np.diag([0.08, 0.085, 0.14])
    Rd = so3.Exp([0.3, -0.2, 0.5])
    ley = lambda t, R, Om: C.control_actitud(R, Om, Rd, np.zeros(3), np.zeros(3), J, 1.0, 0.4)
    out = C.simular_actitud(Rd @ so3.Exp([0, 0, 0.99 * np.pi]), np.zeros(3), J, ley, T=15.0, dt=0.005)
    assert C.psi(out["R"][-1], Rd) < 1e-6
    assert np.abs(out["R"][-1].T @ out["R"][-1] - np.eye(3)).max() < 1e-12


# --- actitud deseada y cuadrotor -----------------------------------------------------------------------------


def test_normalizar_derivadas():
    u = lambda t: np.array([np.sin(t) + 2, t**2, np.cos(3 * t)])
    du = lambda t: np.array([np.cos(t), 2 * t, -3 * np.sin(3 * t)])
    ddu = lambda t: np.array([-np.sin(t), 2.0, -9 * np.cos(3 * t)])
    t, h = 0.7, 1e-5
    n = lambda s: C.normalizar(u(s), du(s), ddu(s))[0]
    _, dn, ddn = C.normalizar(u(t), du(t), ddu(t))
    np.testing.assert_allclose(dn, (n(t + h) - n(t - h)) / (2 * h), atol=1e-8)
    np.testing.assert_allclose(ddn, (n(t + h) - 2 * n(t) + n(t - h)) / h**2, atol=1e-4)


@pytest.mark.parametrize("ref", [C.helice(), C.lemniscata()], ids=["helice", "lemniscata"])
def test_Omega_d_analitica_frente_a_diferencias(ref):
    """Ω_d y Ω̇_d analíticas coinciden con la derivada numérica de R_d a lo largo del lazo cerrado."""
    par, k = C.Parametros(), C.Ganancias()
    x, v = np.array([0.3, -0.2, 0.5]), np.array([0.1, 0.2, -0.1])
    R, Om = so3.Exp([0.2, -0.1, 0.3]), np.array([0.1, -0.2, 0.3])
    t = 1.0
    f, M, info = C.controlador(t, x, v, R, Om, ref, par, k)
    dx, dv, dOm = C.dinamica(x, v, R, Om, f, M, par)
    h = 1e-6
    st = lambda s: (x + s * dx, v + s * dv, R @ so3.Exp(s * Om), Om + s * dOm)
    ip = C.controlador(t + h, *st(h), ref, par, k)[2]
    im = C.controlador(t - h, *st(-h), ref, par, k)[2]
    dRd = (ip["Rd"] - im["Rd"]) / (2 * h)
    np.testing.assert_allclose(info["Rd"].T @ dRd, so3.hat(info["Omd"]), atol=1e-7)
    np.testing.assert_allclose((ip["Omd"] - im["Omd"]) / (2 * h), info["dOmd"], atol=1e-6)
    assert so3.is_valid(info["Rd"])
    np.testing.assert_allclose(info["Rd"][:, 2], info["Fd"] / np.linalg.norm(info["Fd"]), atol=1e-14)


def test_cuadrotor_sigue_helice():
    par, k = C.Parametros(), C.Ganancias()
    out = C.simular(np.zeros(3), np.zeros(3), np.eye(3), np.zeros(3), C.helice(), par, k, T=8.0, dt=0.005)
    assert np.linalg.norm(out["ex"][-1]) < 1e-2
    assert out["psi"][-1] < 1e-5
    assert np.abs(np.einsum("nji,njk->nik", out["R"], out["R"]) - np.eye(3)).max() < 1e-12


def test_cuadrotor_z_arriba_hover():
    """En equilibrio, f = m g y R = I: el empuje apunta hacia +z."""
    par, k = C.Parametros(), C.Ganancias()
    f, M, info = C.controlador(0.0, np.array([0, 0, 1.0]), np.zeros(3), np.eye(3), np.zeros(3),
                               C.punto_fijo([0, 0, 1.0]), par, k)
    assert np.isclose(f, par.m * par.g)
    np.testing.assert_allclose(M, 0, atol=1e-12)
    np.testing.assert_allclose(info["Rd"], np.eye(3), atol=1e-12)


# --- no holónomos --------------------------------------------------------------------------------------------


def test_corchete_convenio_isidori():
    x = sp.symbols("x1:3")
    q = sp.Matrix(x)
    f, g = sp.Matrix([x[1], 0]), sp.Matrix([0, x[0]])
    assert N.corchete(f, g, q) == sp.Matrix([-x[0], x[1]])
    # antisimetría y Jacobi con los campos del coche
    s = N.coche()
    a, b = s.g
    c = N.corchete(a, b, s.q)
    jac = (N.corchete(a, N.corchete(b, c, s.q), s.q) + N.corchete(b, N.corchete(c, a, s.q), s.q)
           + N.corchete(c, N.corchete(a, b, s.q), s.q))
    assert sp.simplify(jac) == sp.zeros(4, 1)
    assert sp.simplify(N.corchete(a, b, s.q) + N.corchete(b, a, s.q)) == sp.zeros(4, 1)


def test_base_hall_y_witt():
    for m in (2, 3):
        base = N.base_hall(m, 5)
        for L in range(1, 6):
            assert sum(N.longitud(w) == L for w in base) == N.witt(m, L)
    assert [N.texto(w) for w in N.base_hall(2, 3)] == ["g1", "g2", "[g1,g2]", "[g1,[g1,g2]]", "[g2,[g1,g2]]"]


@pytest.mark.parametrize("sis, crecimiento", [
    (N.uniciclo(), (2, 3)), (N.heisenberg(), (2, 3)), (N.coche(), (2, 3, 4)),
    (N.coche_remolque(), (2, 3, 4, 5)), (N.encadenada(4), (2, 3, 4)), (N.encadenada(6), (2, 3, 4, 5, 6)),
], ids=lambda v: getattr(v, "nombre", str(v)))
def test_vector_de_crecimiento(sis, crecimiento):
    r = N.filtracion(sis)
    assert r["crecimiento"] == crecimiento
    assert r["grado"] == len(crecimiento)


def test_uniciclo_corchete_y_se2():
    """[g₁, g₂] = (sin θ, −cos θ, 0): es la traslación lateral del robot con signo −, igual que [e₁, e₃] en se(2)."""
    s = N.uniciclo()
    c = N.corchete(*s.g, s.q)
    th = s.q[2]
    assert sp.simplify(c - sp.Matrix([sp.sin(th), -sp.cos(th), 0])) == sp.zeros(3, 1)
    # se(2): [e1^, e3^] = (0, −1, 0)^ ; en el mundo, R(θ)·(0, −1) = (sin θ, −cos θ)
    E1, E3 = se2.hat([1, 0, 0]), se2.hat([0, 0, 1])
    np.testing.assert_allclose(se2.vee(E1 @ E3 - E3 @ E1), [0, -1, 0])
    assert not N.es_involutiva(s.g, s.q)


def test_distribucion_involutiva():
    """Frobenius: los campos del manipulador planar (coordenadas) son involutivos; los del uniciclo, no."""
    x, y = sp.symbols("x y")
    q = sp.Matrix([x, y, sp.Symbol("z")])
    assert N.es_involutiva([sp.Matrix([1, 0, y]), sp.Matrix([0, 1, x])], q)        # dz = y dx + x dy
    assert not N.es_involutiva(N.heisenberg().g, N.heisenberg().q)


def test_uniciclo_a_forma_encadenada():
    """z = (θ, x cos θ + y sin θ, x sin θ − y cos θ), u₁ = ω, u₂ = v − z₃ ω."""
    x, y, th, v, w = sp.symbols("x y theta v omega", real=True)
    z = sp.Matrix([th, x * sp.cos(th) + y * sp.sin(th), x * sp.sin(th) - y * sp.cos(th)])
    qd = sp.Matrix([v * sp.cos(th), v * sp.sin(th), w])
    zd = z.jacobian([x, y, th]) * qd
    u1, u2 = w, v - z[2] * w
    assert sp.simplify(zd - sp.Matrix([u1, u2, z[1] * u1])) == sp.zeros(3, 1)


def test_coche_a_forma_encadenada():
    """Murray y Sastry (1993): z = (x, sec³θ tan φ / l, tan θ, y) con u₁ = v cos θ."""
    s = N.coche()
    x, y, th, ph = s.q
    l = sp.Symbol("l", positive=True)
    v, w = sp.symbols("v w")
    z = sp.Matrix([x, sp.tan(ph) / (l * sp.cos(th) ** 3), sp.tan(th), y])
    zd = z.jacobian(s.q) * s.campo((v, w))
    u1 = v * sp.cos(th)
    assert sp.simplify(zd[0] - u1) == 0
    assert sp.simplify(zd[2] - z[1] * u1) == 0
    assert sp.simplify(zd[3] - z[2] * u1) == 0
    # ż₂ depende de w: es la segunda entrada (u₂ = ż₂)
    assert sp.diff(zd[1], w) != 0


# --- uniciclo: Kanayama --------------------------------------------------------------------------------------


@pytest.mark.parametrize("i", range(5))
def test_dinamica_del_error(i):
    tr = U.ocho()
    X = se2.random(RNG)
    t, u = RNG.uniform(0, 10), RNG.normal(size=2)
    h = 1e-6
    e = lambda s: U.error(X @ se2.Exp(np.array([u[0], 0, u[1]]) * s), tr.X(t + s))
    np.testing.assert_allclose((e(h) - e(-h)) / (2 * h), U.dinamica_error(e(0), u, tr.u(t)), atol=1e-7)


@pytest.mark.parametrize("i", range(5))
def test_lyapunov_kanayama(i):
    e, ud = RNG.uniform(-2, 2, size=3), np.array([RNG.uniform(0.2, 2), RNG.normal()])
    kx, ky, kth = 1.0, 4.0, 2.0
    u = U.kanayama(e, ud, kx, ky, kth)
    de = U.dinamica_error(e, u, ud)
    g = _nj(lambda z: np.array([U.lyapunov(z, ky)]), e).ravel()
    assert np.isclose(g @ de, -kx * e[0] ** 2 - ud[0] * kth * np.sin(e[2]) ** 2 / ky)


@pytest.mark.parametrize("tr", [U.circulo(), U.ocho(), U.recta()], ids=["circulo", "ocho", "recta"])
def test_referencia_factible_y_convergencia(tr):
    t, h = 1.3, 1e-5
    tau = se2.Log(se2.between(tr.X(t - h), tr.X(t + h))) / (2 * h)
    np.testing.assert_allclose(tau, [tr.u(t)[0], 0, tr.u(t)[1]], atol=1e-6)
    out = U.simular(se2.from_xytheta(-1, 1.5, 2.0), tr, 30.0)
    V = np.array([U.lyapunov(e) for e in out["e"]])
    assert np.all(np.diff(V) < 1e-6)
    assert np.linalg.norm(out["e"][-1]) < 5e-3


def test_linealizacion_del_error():
    """ξ̇ = −ad_{u_d} ξ − B w: coincide con el jacobiano de la dinámica del error y es controlable si u_d ≠ 0."""
    for ud in ([1.0, 0.5], [0.0, 0.7], [1.0, 0.0]):
        A, B = U.lineal_error(ud)
        Ae = _nj(lambda e: U.dinamica_error(e, ud, ud), np.zeros(3))
        Be = _nj(lambda w: U.dinamica_error(np.zeros(3), np.asarray(ud) + w, ud), np.zeros(2))
        np.testing.assert_allclose(A, Ae, atol=1e-8)
        np.testing.assert_allclose(B, Be, atol=1e-8)
        assert np.linalg.matrix_rank(np.hstack([B, A @ B, A @ A @ B])) == 3
    A, B = U.lineal_error([0.0, 0.0])
    assert np.linalg.matrix_rank(np.hstack([B, A @ B, A @ A @ B])) == 2
