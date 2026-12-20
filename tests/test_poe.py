"""Tests de lielib.poe (Fase 2): ejes de tornillo, PoE, DH, jacobianos, wrenches e IK.

Orden del curso: twists 𝒱 = (v, ω), wrenches ℱ = (f, m).
"""

import numpy as np
import pytest
from scipy.linalg import expm

from lielib import poe, se3
from lielib.utils import numerical_jacobian

M6, S6 = poe.screws_from_dh(poe.DH_6R)
B6 = poe.body_screws(M6, S6)
M3, S3 = poe.planar_3r()
B3 = poe.body_screws(M3, S3)
ROBOTS = {"6R": (M6, S6, B6), "3R": (M3, S3, B3)}


@pytest.fixture(params=list(ROBOTS))
def robot(request):
    return ROBOTS[request.param]


def configuraciones(rng, n, k=5):
    return [rng.uniform(-np.pi, np.pi, n) for _ in range(k)]


# --- Ejes de tornillo y teorema de Chasles ---------------------------------------------------------


def test_eje_revoluta_independiente_del_punto(rng):
    w = rng.normal(size=3)
    q = rng.normal(size=3)
    S1 = poe.screw_revolute(w, q)
    S2 = poe.screw_revolute(w, q + 2.7 * w)  # otro punto del mismo eje
    assert np.allclose(S1, S2)


def test_exp_de_revoluta_gira_alrededor_del_eje(rng):
    w, q = rng.normal(size=3), rng.normal(size=3)
    T = se3.Exp(poe.screw_revolute(w, q) * 0.8)
    assert np.allclose(se3.act(T, q), q)  # los puntos del eje quedan fijos
    assert np.allclose(se3.act(T, q + w), q + w)


def test_exp_de_tornillo_avanza_h_por_radian(rng):
    w, q, h = rng.normal(size=3), rng.normal(size=3), 0.3
    wu = w / np.linalg.norm(w)
    th = 1.1
    T = se3.Exp(poe.screw_revolute(w, q, h) * th)
    assert np.allclose(se3.act(T, q), q + h * th * wu)


def test_prismatica(rng):
    v = rng.normal(size=3)
    T = se3.Exp(poe.screw_prismatic(v) * 0.4)
    assert np.allclose(T[:3, :3], np.eye(3))
    assert np.allclose(T[:3, 3], 0.4 * v / np.linalg.norm(v))


@pytest.mark.parametrize("h", [0.0, 0.25, -0.7])
def test_screw_params_recupera_el_eje(rng, h):
    w, q = rng.normal(size=3), rng.normal(size=3)
    th = 1.3
    xi = poe.screw_revolute(w, q, h) * th
    p = poe.screw_params(xi)
    wu = w / np.linalg.norm(w)
    assert np.isclose(p["magnitud"], th)
    assert np.isclose(p["h"], h)
    assert np.allclose(p["omega"], wu)
    # el punto devuelto está en el eje y es el más cercano al origen
    assert np.allclose(np.cross(p["q"] - q, wu), 0, atol=1e-12)
    assert np.isclose(p["q"] @ wu, 0, atol=1e-12)


def test_chasles_todo_movimiento_es_un_tornillo(rng):
    """El Log de una pose cualquiera es un twist; Exp(s·Log T) recorre una hélice hasta T."""
    for _ in range(5):
        T = se3.random(rng)
        p = poe.screw_params(se3.Log(T))
        S = poe.screw_revolute(p["omega"], p["q"], p["h"])
        assert np.allclose(se3.Exp(S * p["magnitud"]), T)


def test_screw_params_traslacion_pura():
    p = poe.screw_params([0.0, 0.0, 2.0, 0, 0, 0])
    assert p["h"] == np.inf and np.isclose(p["magnitud"], 2.0)


# --- Conversión al orden de Lynch & Park ----------------------------------------------------------


def test_permutacion_lp(rng):
    x = rng.normal(size=6)
    assert np.allclose(poe.from_lp(poe.to_lp(x)), x)
    assert np.allclose(poe.to_lp(x)[:3], x[3:])
    X = se3.random(rng)
    A_lp = poe.ad_matrix_to_lp(se3.Ad(X))
    R, t = X[:3, :3], X[:3, 3]
    assert np.allclose(A_lp[:3, :3], R) and np.allclose(A_lp[:3, 3:], 0)
    assert np.allclose(A_lp[3:, :3], se3.so3.hat(t) @ R) and np.allclose(A_lp[3:, 3:], R)


# --- Twists espaciales y del cuerpo -------------------------------------------------------------


def test_twists_espacial_y_del_cuerpo(rng):
    """𝒱_b = (T⁻¹Ṫ)^∨, 𝒱_s = (ṪT⁻¹)^∨ y 𝒱_s = Ad_T 𝒱_b sobre una curva T(t)."""
    T0, a, b = se3.random(rng), rng.normal(size=6), rng.normal(size=6)

    def T(t):
        return T0 @ se3.Exp(t * a + t**2 * b)

    t, h = 0.4, 1e-6
    Tdot = (T(t + h) - T(t - h)) / (2 * h)
    Vb = se3.vee(se3.inverse(T(t)) @ Tdot)
    Vs = se3.vee(Tdot @ se3.inverse(T(t)))
    assert np.allclose(Vs, se3.Ad(T(t)) @ Vb, atol=1e-8)
    # v_s es la velocidad del punto del cuerpo que pasa por el origen del mundo
    p_mundo = np.zeros(3)
    p_cuerpo = se3.act(se3.inverse(T(t)), p_mundo)
    vel = (se3.act(T(t + h), p_cuerpo) - se3.act(T(t - h), p_cuerpo)) / (2 * h)
    assert np.allclose(Vs[:3], vel, atol=1e-8)


# --- Cinemática directa ----------------------------------------------------------------------------


def test_poe_espacial_igual_a_poe_del_cuerpo(rng, robot):
    M, S, B = robot
    for th in configuraciones(rng, len(S)):
        assert np.allclose(poe.fk_space(M, S, th), poe.fk_body(M, B, th))


def test_poe_en_referencia_es_M(robot):
    M, S, B = robot
    assert np.allclose(poe.fk_space(M, S, np.zeros(len(S))), M)


def test_poe_igual_a_dh(rng):
    for th in configuraciones(rng, 6):
        assert np.allclose(poe.fk_space(M6, S6, th), poe.fk_dh(poe.DH_6R, th))


def test_poe_con_expm(rng):
    th = rng.uniform(-np.pi, np.pi, 6)
    T = np.eye(4)
    for Si, ti in zip(S6, th):
        T = T @ expm(se3.hat(Si) * ti)
    assert np.allclose(T @ M6, poe.fk_space(M6, S6, th))


def test_planar_3r_coincide_con_trigonometria(rng):
    L = np.array([1.0, 0.8, 0.5])
    for th in configuraciones(rng, 3):
        T = poe.fk_space(M3, S3, th)
        pts = poe.planar_joint_points(L, th)
        assert np.allclose(T[:2, 3], pts[-1])
        assert np.isclose(np.arctan2(T[1, 0], T[0, 0]), np.angle(np.exp(1j * th.sum())))


# --- Jacobianos ----------------------------------------------------------------------------------


def test_jacobiano_del_cuerpo_es_jacobiano_derecho(rng, robot):
    M, S, B = robot
    f = lambda t: poe.fk_space(M, S, t)  # noqa: E731
    for th in configuraciones(rng, len(S), 3):
        Jn = numerical_jacobian(f, th, len(th), minus_out=se3.minus)
        assert np.allclose(poe.jacobian_body(B, th), Jn, atol=1e-8)


def test_jacobiano_espacial_es_jacobiano_izquierdo(rng, robot):
    M, S, B = robot
    f = lambda t: poe.fk_space(M, S, t)  # noqa: E731
    for th in configuraciones(rng, len(S), 3):
        Jn = numerical_jacobian(f, th, len(th), minus_out=se3.lminus)
        assert np.allclose(poe.jacobian_space(S, th), Jn, atol=1e-8)


def test_relacion_adjunta_entre_jacobianos(rng, robot):
    M, S, B = robot
    for th in configuraciones(rng, len(S)):
        T = poe.fk_space(M, S, th)
        assert np.allclose(poe.jacobian_space(S, th), se3.Ad(T) @ poe.jacobian_body(B, th))


def test_jacobiano_en_referencia(robot):
    M, S, B = robot
    z = np.zeros(len(S))
    assert np.allclose(poe.jacobian_space(S, z), S.T)
    assert np.allclose(poe.jacobian_body(B, z), B.T)


def test_twist_espacial_por_derivacion(rng):
    """𝒱_s = J_s θ̇ a lo largo de una trayectoria articular."""
    th0, thd = rng.normal(size=6), rng.normal(size=6)
    h = 1e-6
    T = lambda t: poe.fk_space(M6, S6, th0 + t * thd)  # noqa: E731
    Tdot = (T(h) - T(-h)) / (2 * h)
    Vs = se3.vee(Tdot @ se3.inverse(T(0)))
    assert np.allclose(Vs, poe.jacobian_space(S6, th0) @ thd, atol=1e-8)


def test_derivada_del_jacobiano_es_un_corchete(rng, robot):
    M, S, B = robot
    for th in configuraciones(rng, len(S), 3):
        H = poe.jacobian_space_derivative(S, th)
        for j in range(len(S)):
            Hn = numerical_jacobian(lambda t: poe.jacobian_space(S, t)[:, j], th, len(th))
            assert np.allclose(H[:, j, :], Hn, atol=1e-8)


def test_velocidad_del_punto_herramienta(rng):
    th, thd = rng.normal(size=6), rng.normal(size=6)
    h = 1e-6
    p = lambda t: poe.fk_space(M6, S6, th + t * thd)[:3, 3]  # noqa: E731
    pdot = (p(h) - p(-h)) / (2 * h)
    T = poe.fk_space(M6, S6, th)
    Jv = poe.tool_point_velocity_jacobian(poe.jacobian_body(B6, th), T)
    assert np.allclose(Jv @ thd, pdot, atol=1e-8)


# --- Wrenches y estática ------------------------------------------------------------------------------


def test_potencia_invariante(rng):
    T_ab = se3.random(rng)
    Vb, Fa = rng.normal(size=6), rng.normal(size=6)
    Va = se3.Ad(T_ab) @ Vb
    Fb = poe.wrench_transform(T_ab, Fa)
    assert np.isclose(Va @ Fa, Vb @ Fb)


def test_wrench_brazo_de_palanca(rng):
    T_ab = se3.random(rng)
    f, m = rng.normal(size=3), rng.normal(size=3)
    Fb = poe.wrench_transform(T_ab, np.concatenate([f, m]))
    R, t = T_ab[:3, :3], T_ab[:3, 3]
    assert np.allclose(Fb[:3], R.T @ f)
    assert np.allclose(Fb[3:], R.T @ (m - np.cross(t, f)))


def test_trabajo_virtual(rng, robot):
    """τᵀθ̇ = ℱᵀ𝒱 en los dos marcos, con τ = Jᵀℱ."""
    M, S, B = robot
    th, thd = rng.normal(size=len(S)), rng.normal(size=len(S))
    T = poe.fk_space(M, S, th)
    Fb = rng.normal(size=6)
    Fs = poe.wrench_transform(se3.inverse(T), Fb)
    tau_b = poe.joint_torques(poe.jacobian_body(B, th), Fb)
    tau_s = poe.joint_torques(poe.jacobian_space(S, th), Fs)
    assert np.allclose(tau_b, tau_s)
    assert np.isclose(tau_b @ thd, Fb @ (poe.jacobian_body(B, th) @ thd))


# --- Singularidades y manipulabilidad ---------------------------------------------------------------


def test_singularidad_brazo_estirado():
    th = np.zeros(3)  # brazo plano estirado: la herramienta no puede moverse en x
    Jv = poe.tool_point_velocity_jacobian(poe.jacobian_body(B3, th), M3)[:2]
    m = poe.manipulability(Jv)
    assert m["mu"] < 1e-12 and m["condicion"] == np.inf
    assert np.allclose(np.abs(m["direcciones"][:, -1]), [1, 0])


def test_manipulabilidad_invariante_a_rotaciones(rng):
    J = rng.normal(size=(3, 5))
    from scipy.spatial.transform import Rotation

    R = Rotation.random(random_state=1).as_matrix()
    a, b = poe.manipulability(J), poe.manipulability(R @ J)
    assert np.isclose(a["mu"], b["mu"]) and np.allclose(a["semiejes"], b["semiejes"])


# --- Cinemática inversa ---------------------------------------------------------------------------


@pytest.mark.parametrize("exacto", [False, True])
def test_ik_newton_converge(rng, exacto):
    for _ in range(5):
        th = rng.uniform(-2, 2, 6)
        Td = poe.fk_space(M6, S6, th)
        sol, hist, ok = poe.ik_newton(M6, B6, Td, th + 0.3 * rng.normal(size=6), exacto=exacto)
        assert ok, hist
        assert np.allclose(poe.fk_space(M6, S6, sol), Td, atol=1e-10)


def test_ik_newton_convergencia_cuadratica(rng):
    th = rng.uniform(-2, 2, 6)
    Td = poe.fk_space(M6, S6, th)
    _, hist, ok = poe.ik_newton(M6, B6, Td, th + 0.2 * rng.normal(size=6), tol=1e-15)
    assert ok
    e = np.array([x for x in hist if x > 1e-13])
    # e_{k+1} ≈ C e_k²: el cociente se mantiene acotado en las últimas iteraciones
    ratios = e[1:] / e[:-1] ** 2
    assert np.all(ratios[-2:] < 10)


def test_ik_amortiguado_cerca_de_singularidad(rng):
    Td = poe.fk_space(M3, S3, [0.05, -0.1, 0.05])
    sol, hist, ok = poe.ik_newton(M3, B3, Td, [0.4, 0.3, -0.2], amortiguamiento=1e-3, max_iter=200, tol=1e-9)
    # el 3R plano solo controla 3 de los 6 grados: el residuo de Log vive en el plano y se anula
    assert ok, hist[-5:]


def test_singularidad_de_muneca(rng):
    """Brazo 6R: con θ₅ = 0 los ejes 4 y 6 son colineales y J pierde rango."""
    th = rng.uniform(-2, 2, 6)
    th[4] = 0.0
    assert np.linalg.svd(poe.jacobian_space(S6, th), compute_uv=False)[-1] < 1e-12
    th[4] = 0.5
    assert np.linalg.svd(poe.jacobian_space(S6, th), compute_uv=False)[-1] > 1e-3


def test_singularidad_de_muneca_en_pi(rng):
    th = rng.uniform(-2, 2, 6)
    th[4] = np.pi
    assert np.linalg.svd(poe.jacobian_space(S6, th), compute_uv=False)[-1] < 1e-12


def test_singularidad_de_hombro():
    """Si el centro de la muñeca (origen del marco DH 4) cae sobre el eje 1, J pierde rango."""
    from scipy.optimize import minimize_scalar

    th = np.array([0.4, -0.3, 0.5, 0.7, 1.0, -0.2])

    def dist_eje1(t3):
        t = th.copy()
        t[2] = t3
        wc = poe.dh_frames(poe.DH_6R, t)[4][:3, 3]
        return np.hypot(wc[0], wc[1])

    r = minimize_scalar(dist_eje1, bounds=(1.8, 2.4), method="bounded", options={"xatol": 1e-12})
    assert r.fun < 1e-8
    th[2] = r.x
    assert np.linalg.svd(poe.jacobian_space(S6, th), compute_uv=False)[-1] < 1e-6


@pytest.mark.parametrize("signo", [1, -1])
def test_singularidad_de_codo(rng, signo):
    """Brazo 6R: el codo es singular en θ₃ = ±π/2 − atan2(a₃, d₄) (brazo y antebrazo alineados)."""
    th = rng.uniform(-2, 2, 6)
    th[4] = 1.0
    a3, d4 = poe.DH_6R[2, 0], poe.DH_6R[3, 2]
    th[2] = signo * np.pi / 2 - np.arctan2(a3, d4)
    assert np.linalg.svd(poe.jacobian_space(S6, th), compute_uv=False)[-1] < 1e-12


# --- Puente con los campos vectoriales -----------------------------------------------------------


def test_campo_de_velocidades_y_corchete(rng):
    """El twist ξ = (v, ω) define el campo afín X_ξ(p) = ω×p + v en ℝ³. Con la convención de Isidori,
    [X_a, X_b] = −X_{[a,b]}: el signo cambia, como para los campos invariantes por la derecha."""
    a, b, p = rng.normal(size=6), rng.normal(size=6), rng.normal(size=3)

    def X(xi, q):
        return np.cross(xi[3:], q) + xi[:3]

    A, Bm = se3.so3.hat(a[3:]), se3.so3.hat(b[3:])  # ∂X_a/∂p = ω_a^
    corchete = Bm @ X(a, p) - A @ X(b, p)
    assert np.allclose(corchete, -X(se3.ad(a) @ b, p))
