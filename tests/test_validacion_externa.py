"""Validación de lielib contra librerías externas: manif (manifpy), jaxlie y modern_robotics.

Si una librería no está instalada, sus tests se saltan (por ejemplo, con la instalación por pip,
manifpy no está disponible; ver README).
"""

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from lielib import poe, se2, se3, se23, so2, so3

ANGLES = [1e-7, 0.3, 1.5, 3.0]


def tangente(rng, dof, rot, angle):
    tau = rng.normal(size=dof)
    tau[rot] = tau[rot] / np.linalg.norm(tau[rot]) * angle
    return tau


# ---------------------------------------------------------------------------------------------
# manif
# ---------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def manif():
    return pytest.importorskip("manifpy")


CASOS_MANIF = [
    # (módulo lielib, nombre de la clase tangente en manif, índices de rotación, método matriz)
    (so2, "SO2Tangent", slice(0, 1), "rotation"),
    (se2, "SE2Tangent", slice(2, 3), "transform"),
    (so3, "SO3Tangent", slice(0, 3), "rotation"),
    (se3, "SE3Tangent", slice(3, 6), "transform"),
]


@pytest.mark.manif
@pytest.mark.parametrize("G,tname,rot,mat", CASOS_MANIF, ids=["SO2", "SE2", "SO3", "SE3"])
@pytest.mark.parametrize("angle", ANGLES)
def test_manif_exp_ad_jacobianos(manif, rng, G, tname, rot, mat, angle):
    tau = tangente(rng, G.DOF, rot, angle)
    t_m = getattr(manif, tname)(tau)
    X_m = t_m.exp()
    assert np.allclose(G.Exp(tau), getattr(X_m, mat)(), atol=1e-12)
    assert np.allclose(G.Ad(G.Exp(tau)), X_m.adj(), atol=1e-12)
    assert np.allclose(G.Jr(tau), t_m.rjac(), atol=1e-10)
    assert np.allclose(G.Jl(tau), t_m.ljac(), atol=1e-10)
    assert np.allclose(G.Log(G.Exp(tau)), X_m.log().coeffs(), atol=1e-10)


@pytest.mark.manif
def test_manif_log_desde_elementos(manif, rng):
    """Log de elementos construidos en lielib y pasados a manif por sus parámetros."""
    for _ in range(10):
        X = se2.random(rng)
        x, y, th = se2.to_xytheta(X)
        assert np.allclose(se2.Log(X), manif.SE2(x, y, th).log().coeffs(), atol=1e-12)

        T = se3.random(rng)
        q = Rotation.from_matrix(se3.rotation(T)).as_quat()  # (x, y, z, w), como Eigen/manif
        T_m = manif.SE3(se3.translation(T), q)
        assert np.allclose(se3.Log(T), T_m.log().coeffs(), atol=1e-10)
        assert np.allclose(se3.Ad(T), T_m.adj(), atol=1e-12)


@pytest.mark.manif
@pytest.mark.parametrize("angle", ANGLES)
def test_manif_se23(manif, rng, angle):
    """SE₂(3): manif ordena el tangente (ρ, θ, ν) y guarda (p, q, v); lielib usa (ρ, ν, θ)."""
    tau = tangente(rng, 9, se23.THETA, angle)
    P = se23.perm_matrix()
    t_m = manif.SE_2_3Tangent(se23.to_manif(tau))
    X_m = t_m.exp()
    X = se23.Exp(tau)
    c = X_m.coeffs()
    assert np.allclose(se23.position(X), c[:3], atol=1e-12)
    assert np.allclose(se23.rotation(X), Rotation.from_quat(c[3:7]).as_matrix(), atol=1e-12)
    assert np.allclose(se23.velocity(X), c[7:], atol=1e-12)
    assert np.allclose(P @ se23.Ad(X) @ P.T, X_m.adj(), atol=1e-12)
    assert np.allclose(P @ se23.Jr(tau) @ P.T, t_m.rjac(), atol=1e-10)
    assert np.allclose(P @ se23.Jl(tau) @ P.T, t_m.ljac(), atol=1e-10)
    Y = se23.random(rng)
    q = Rotation.from_matrix(se23.rotation(Y)).as_quat()
    Y_m = manif.SE_2_3(np.r_[se23.position(Y), q, se23.velocity(Y)])
    assert np.allclose(se23.to_manif(se23.minus(Y, X)), Y_m.rminus(X_m).coeffs(), atol=1e-10)


# ---------------------------------------------------------------------------------------------
# jaxlie
# ---------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def jl():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)  # jaxlie usa float32 por defecto
    jaxlie = pytest.importorskip("jaxlie")
    return jax, jaxlie


CASOS_JAXLIE = [
    (se2, "SE2", slice(2, 3)),
    (so3, "SO3", slice(0, 3)),
    (se3, "SE3", slice(3, 6)),
]


@pytest.mark.jaxlie
@pytest.mark.parametrize("G,cname,rot", CASOS_JAXLIE, ids=["SE2", "SO3", "SE3"])
@pytest.mark.parametrize("angle", ANGLES)
def test_jaxlie_exp_log_ad(jl, rng, G, cname, rot, angle):
    jax, jaxlie = jl
    cls = getattr(jaxlie, cname)
    tau = tangente(rng, G.DOF, rot, angle)
    X_j = cls.exp(jax.numpy.asarray(tau))
    assert np.allclose(G.Exp(tau), np.asarray(X_j.as_matrix()), atol=1e-12)
    assert np.allclose(G.Log(G.Exp(tau)), np.asarray(X_j.log()), atol=1e-9)
    assert np.allclose(G.Ad(G.Exp(tau)), np.asarray(X_j.adjoint()), atol=1e-12)


@pytest.mark.jaxlie
@pytest.mark.parametrize("G,cname,rot", CASOS_JAXLIE, ids=["SE2", "SO3", "SE3"])
@pytest.mark.parametrize("angle", [0.3, 1.5, 3.0])
def test_jaxlie_Jr_por_autodiff(jl, rng, G, cname, rot, angle):
    """J_r(τ) = ∂/∂δ Log(Exp(τ)⁻¹ Exp(τ + δ)) en δ = 0, calculado con diferenciación automática."""
    jax, jaxlie = jl
    cls = getattr(jaxlie, cname)
    tau = jax.numpy.asarray(tangente(rng, G.DOF, rot, angle))

    def f(d):
        return (cls.exp(tau).inverse() @ cls.exp(tau + d)).log()

    J_auto = np.asarray(jax.jacfwd(f)(jax.numpy.zeros(G.DOF)))
    assert np.allclose(G.Jr(np.asarray(tau)), J_auto, atol=1e-9)


@pytest.mark.jaxlie
def test_jaxlie_jacobiano_del_cuerpo_por_autodiff(jl, rng):
    """J_b = ∂/∂δ Log(T(θ)⁻¹ T(θ + δ)) con la cinemática PoE escrita en jaxlie."""
    jax, jaxlie = jl
    jnp = jax.numpy
    M, S = poe.screws_from_dh(poe.DH_6R)
    B = poe.body_screws(M, S)
    M_j = jaxlie.SE3.from_matrix(jnp.asarray(M))

    def fk(th):
        T = M_j
        for i in range(6):
            T = T @ jaxlie.SE3.exp(jnp.asarray(B[i]) * th[i])
        return T

    for _ in range(3):
        th = jnp.asarray(rng.uniform(-np.pi, np.pi, 6))
        J_auto = np.asarray(jax.jacfwd(lambda d: (fk(th).inverse() @ fk(th + d)).log())(jnp.zeros(6)))
        assert np.allclose(poe.jacobian_body(B, np.asarray(th)), J_auto, atol=1e-9)


# ---------------------------------------------------------------------------------------------
# modern_robotics (Lynch & Park). Orden (ω, v): se convierte con poe.to_lp / poe.from_lp.
# ---------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def mr():
    return pytest.importorskip("modern_robotics")


ROBOTS_MR = {"6R": poe.screws_from_dh(poe.DH_6R), "3R": poe.planar_3r()}


@pytest.mark.modern_robotics
@pytest.mark.parametrize("nombre", list(ROBOTS_MR))
def test_mr_cinematica_y_jacobianos(mr, rng, nombre):
    M, S = ROBOTS_MR[nombre]
    B = poe.body_screws(M, S)
    S_lp = np.array([poe.to_lp(x) for x in S]).T  # Modern Robotics: un eje por columna
    B_lp = np.array([poe.to_lp(x) for x in B]).T
    for _ in range(5):
        th = rng.uniform(-np.pi, np.pi, len(S))
        assert np.allclose(poe.fk_space(M, S, th), mr.FKinSpace(M, S_lp, th))
        assert np.allclose(poe.fk_body(M, B, th), mr.FKinBody(M, B_lp, th))
        assert np.allclose(poe.to_lp(poe.jacobian_space(S, th)), mr.JacobianSpace(S_lp, th))
        assert np.allclose(poe.to_lp(poe.jacobian_body(B, th)), mr.JacobianBody(B_lp, th))


@pytest.mark.modern_robotics
def test_mr_adjunta_exp_log(mr, rng):
    for _ in range(5):
        X = se3.random(rng)
        assert np.allclose(poe.ad_matrix_to_lp(se3.Ad(X)), mr.Adjoint(X))
        xi = rng.normal(size=6)
        assert np.allclose(se3.Exp(xi), mr.MatrixExp6(mr.VecTose3(poe.to_lp(xi))))
        assert np.allclose(se3.Log(X), poe.from_lp(mr.se3ToVec(mr.MatrixLog6(X))))


@pytest.mark.modern_robotics
def test_mr_ejes_de_tornillo(mr, rng):
    q, s, h = rng.normal(size=3), rng.normal(size=3), 0.4
    s = s / np.linalg.norm(s)
    assert np.allclose(poe.to_lp(poe.screw_revolute(s, q, h)), mr.ScrewToAxis(q, s, h))


@pytest.mark.modern_robotics
def test_mr_cinematica_inversa(mr, rng):
    M, S = ROBOTS_MR["6R"]
    B = poe.body_screws(M, S)
    B_lp = np.array([poe.to_lp(x) for x in B]).T
    th = rng.uniform(-2, 2, 6)
    Td = poe.fk_space(M, S, th)
    th0 = th + 0.2 * rng.normal(size=6)
    nuestro, _, ok = poe.ik_newton(M, B, Td, th0)
    suyo, ok_mr = mr.IKinBody(B_lp, M, Td, th0, 1e-10, 1e-10)
    assert ok and ok_mr
    # mismo algoritmo, mismo punto de partida: misma solución
    assert np.allclose(nuestro, suyo, atol=1e-8)
