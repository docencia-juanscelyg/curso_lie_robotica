"""Tests de lielib: propiedades de grupo, Exp/Log, adjunta y **todos** los jacobianos.

Cada jacobiano analítico se compara con diferencias finitas centradas en la variedad
(``lielib.utils.numerical_jacobian``), con perturbación por la derecha.
"""

import numpy as np
import pytest
from scipy.linalg import expm

from lielib import se2, se3, se23, so2, so3
from lielib.utils import jacobian_series, numerical_jacobian

GROUPS = [so2, se2, so3, se3, se23]
IDS = ["SO2", "SE2", "SO3", "SE3", "SE23"]

# Ángulos de prueba: cerca de 0 (ramas de Taylor), intermedios y cerca de π.
ANGLES = [0.0, 1e-9, 1e-6, 1e-3, 0.05, 0.7, 2.0, 3.0]

FD_TOL = 1e-7  # tolerancia para comparar con diferencias finitas


def rot_slice(G):
    """Índices de la parte de rotación del vector tangente."""
    return {so2: slice(0, 1), se2: slice(2, 3), so3: slice(0, 3), se3: slice(3, 6), se23: slice(6, 9)}[G]


def random_tangent(G, rng, angle):
    """Vector tangente aleatorio cuya parte de rotación tiene norma ``angle``."""
    tau = rng.normal(size=G.DOF)
    sl = rot_slice(G)
    w = tau[sl]
    tau[sl] = w / np.linalg.norm(w) * angle
    return tau


def gminus(G):
    return lambda Y, X: G.minus(Y, X)


def gplus(G):
    return lambda X, d: G.plus(X, d)


# ---------------------------------------------------------------------------------------------
# Álgebra
# ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_hat_vee_inversos(G, rng):
    tau = rng.normal(size=G.DOF)
    assert np.allclose(G.vee(G.hat(tau)), tau)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_ad_es_el_corchete(G, rng):
    """[a^, b^] = (ad_a b)^."""
    a, b = rng.normal(size=G.DOF), rng.normal(size=G.DOF)
    A, B = G.hat(a), G.hat(b)
    assert np.allclose(G.vee(A @ B - B @ A), G.ad(a) @ b)


# ---------------------------------------------------------------------------------------------
# Exp / Log
# ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
@pytest.mark.parametrize("angle", ANGLES)
def test_exp_coincide_con_expm(G, rng, angle):
    tau = random_tangent(G, rng, angle)
    assert np.allclose(G.Exp(tau), expm(G.hat(tau)), atol=1e-12)
    assert G.is_valid(G.Exp(tau))


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
@pytest.mark.parametrize("angle", ANGLES)
def test_log_exp(G, rng, angle):
    tau = random_tangent(G, rng, angle)
    assert np.allclose(G.Log(G.Exp(tau)), tau, atol=1e-10)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_exp_log(G, rng):
    for _ in range(20):
        X = G.random(rng)
        assert np.allclose(G.Exp(G.Log(X)), X, atol=1e-10)


@pytest.mark.parametrize("delta", [1e-3, 1e-6, 1e-9, 0.0])
def test_log_so3_cerca_de_pi(rng, delta):
    u = rng.normal(size=3)
    u /= np.linalg.norm(u)
    th = np.pi - delta
    R = so3.Exp(th * u)
    w = so3.Log(R)
    assert np.isclose(np.linalg.norm(w), th, atol=1e-8)
    assert np.allclose(so3.Exp(w), R, atol=1e-10)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_algebra_exp_log(G, rng):
    tau = random_tangent(G, rng, 0.8)
    assert np.allclose(G.log(G.exp(G.hat(tau))), G.hat(tau), atol=1e-10)


# ---------------------------------------------------------------------------------------------
# Axiomas de grupo y operadores ⊕ / ⊖
# ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_axiomas(G, rng):
    X, Y, Z = G.random(rng), G.random(rng), G.random(rng)
    E = G.identity()
    assert np.allclose(G.compose(G.compose(X, Y), Z), G.compose(X, G.compose(Y, Z)))
    assert np.allclose(G.compose(X, E), X) and np.allclose(G.compose(E, X), X)
    assert np.allclose(G.compose(X, G.inverse(X)), E)
    assert G.is_valid(G.compose(X, Y))


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_plus_minus(G, rng):
    X = G.random(rng)
    tau = random_tangent(G, rng, 1.0)
    Y = G.plus(X, tau)
    assert np.allclose(G.minus(Y, X), tau)
    assert np.allclose(G.plus(X, G.minus(Y, X)), Y)


# ---------------------------------------------------------------------------------------------
# Adjunta
# ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_adjunta_definicion(G, rng):
    """X Exp(τ) X⁻¹ = Exp(Ad_X τ)  y  X ⊕ τ = Exp(Ad_X τ) X  (ejercicios 6 y 7)."""
    X = G.random(rng)
    tau = random_tangent(G, rng, 0.9)
    assert np.allclose(X @ G.Exp(tau) @ G.inverse(X), G.Exp(G.Ad(X) @ tau))
    assert np.allclose(G.plus(X, tau), G.Exp(G.Ad(X) @ tau) @ X)
    # También a nivel del álgebra: X τ^ X⁻¹ = (Ad_X τ)^.
    assert np.allclose(X @ G.hat(tau) @ G.inverse(X), G.hat(G.Ad(X) @ tau))


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_adjunta_homomorfismo(G, rng):
    X, Y = G.random(rng), G.random(rng)
    assert np.allclose(G.Ad(G.compose(X, Y)), G.Ad(X) @ G.Ad(Y))
    assert np.allclose(G.Ad(G.inverse(X)), np.linalg.inv(G.Ad(X)))


# ---------------------------------------------------------------------------------------------
# Jacobianos derecho e izquierdo
# ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
@pytest.mark.parametrize("angle", ANGLES)
def test_Jr_diferencias_finitas(G, rng, angle):
    """J_r = d Exp(τ) / dτ con ⊖ por la derecha en el codominio."""
    tau = random_tangent(G, rng, angle)
    Jn = numerical_jacobian(G.Exp, tau, G.DOF, minus_out=gminus(G))
    assert np.allclose(G.Jr(tau), Jn, atol=FD_TOL)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
@pytest.mark.parametrize("angle", ANGLES)
def test_Jl_diferencias_finitas(G, rng, angle):
    """J_l = d Exp(τ) / dτ con ⊖ por la izquierda en el codominio."""
    tau = random_tangent(G, rng, angle)
    Jn = numerical_jacobian(G.Exp, tau, G.DOF, minus_out=lambda Y, X: G.Log(Y @ G.inverse(X)))
    assert np.allclose(G.Jl(tau), Jn, atol=FD_TOL)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
@pytest.mark.parametrize("angle", ANGLES)
def test_Jr_Jl_identidades(G, rng, angle):
    tau = random_tangent(G, rng, angle)
    Jr, Jl = G.Jr(tau), G.Jl(tau)
    assert np.allclose(Jl, G.Jr(-tau))  # J_l(τ) = J_r(-τ)
    assert np.allclose(Jl, G.Ad(G.Exp(tau)) @ Jr)  # J_l = Ad_{Exp τ} J_r
    assert np.allclose(G.Jr_inv(tau) @ Jr, np.eye(G.DOF), atol=1e-9)
    assert np.allclose(G.Jl_inv(tau) @ Jl, np.eye(G.DOF), atol=1e-9)
    assert np.allclose(Jr, jacobian_series(G.ad(tau), "right"), atol=1e-10)
    assert np.allclose(Jl, jacobian_series(G.ad(tau), "left"), atol=1e-10)


# ---------------------------------------------------------------------------------------------
# Jacobianos de los bloques elementales
# ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_jac_inverse(G, rng):
    X = G.random(rng)
    Jn = numerical_jacobian(G.inverse, X, G.DOF, plus_in=gplus(G), minus_out=gminus(G))
    assert np.allclose(G.jac_inverse(X), Jn, atol=FD_TOL)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_jac_compose(G, rng):
    X, Y = G.random(rng), G.random(rng)
    J_X, J_Y = G.jac_compose(X, Y)
    Jn_X = numerical_jacobian(lambda A: G.compose(A, Y), X, G.DOF, gplus(G), gminus(G))
    Jn_Y = numerical_jacobian(lambda B: G.compose(X, B), Y, G.DOF, gplus(G), gminus(G))
    assert np.allclose(J_X, Jn_X, atol=FD_TOL)
    assert np.allclose(J_Y, Jn_Y, atol=FD_TOL)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
def test_jac_act(G, rng):
    X = G.random(rng)
    p = rng.normal(size={so2: 2, so3: 3, se2: 2, se3: 3, se23: 3}[G])
    J_X, J_p = G.jac_act(X, p)
    Jn_X = numerical_jacobian(lambda A: G.act(A, p), X, G.DOF, plus_in=gplus(G))
    Jn_p = numerical_jacobian(lambda q: G.act(X, q), p, p.size)
    assert np.allclose(J_X, Jn_X, atol=FD_TOL)
    assert np.allclose(J_p, Jn_p, atol=FD_TOL)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
@pytest.mark.parametrize("angle", [1e-6, 0.4, 2.5])
def test_jac_plus(G, rng, angle):
    X = G.random(rng)
    tau = random_tangent(G, rng, angle)
    J_X, J_t = G.jac_plus(X, tau)
    Jn_X = numerical_jacobian(lambda A: G.plus(A, tau), X, G.DOF, gplus(G), gminus(G))
    Jn_t = numerical_jacobian(lambda t: G.plus(X, t), tau, G.DOF, minus_out=gminus(G))
    assert np.allclose(J_X, Jn_X, atol=FD_TOL)
    assert np.allclose(J_t, Jn_t, atol=FD_TOL)


@pytest.mark.parametrize("G", GROUPS, ids=IDS)
@pytest.mark.parametrize("angle", [1e-6, 0.4, 2.5])
def test_jac_minus(G, rng, angle):
    X = G.random(rng)
    Y = G.plus(X, random_tangent(G, rng, angle))
    J_Y, J_X = G.jac_minus(Y, X)
    Jn_Y = numerical_jacobian(lambda B: G.minus(B, X), Y, G.DOF, plus_in=gplus(G))
    Jn_X = numerical_jacobian(lambda A: G.minus(Y, A), X, G.DOF, plus_in=gplus(G))
    assert np.allclose(J_Y, Jn_Y, atol=FD_TOL)
    assert np.allclose(J_X, Jn_X, atol=FD_TOL)


# ---------------------------------------------------------------------------------------------
# Específicos
# ---------------------------------------------------------------------------------------------


def test_se2_coordenadas_no_son_tangente():
    """(x, y, θ) y Log(X) solo coinciden si θ = 0."""
    X = se2.from_xytheta(1.0, 2.0, 0.8)
    assert np.allclose(se2.to_xytheta(X), [1.0, 2.0, 0.8])
    assert not np.allclose(se2.Log(X), [1.0, 2.0, 0.8])
    X0 = se2.from_xytheta(1.0, 2.0, 0.0)
    assert np.allclose(se2.Log(X0), [1.0, 2.0, 0.0])


def test_se3_V_es_Jl_so3(rng):
    th = rng.normal(size=3)
    assert np.allclose(se3.V(th), so3.Jl(th))
