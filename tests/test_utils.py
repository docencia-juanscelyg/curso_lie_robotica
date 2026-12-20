"""Tests de las funciones escalares estables y de las diferencias finitas."""

import mpmath as mp
import numpy as np
import pytest

from lielib import utils

mp.mp.dps = 150  # (1 - θ²/2 - cos θ)/θ⁴ con θ = 1e-12 necesita > 50 dígitos

# Referencias en alta precisión (mpmath).
REFERENCIAS = {
    utils.sinc: lambda t: mp.sin(t) / t,
    utils.one_minus_cos_over_sq: lambda t: (1 - mp.cos(t)) / t**2,
    utils.theta_minus_sin_over_cube: lambda t: (t - mp.sin(t)) / t**3,
    utils.cos_taylor2_over_4th: lambda t: (1 - t**2 / 2 - mp.cos(t)) / t**4,
    utils.sin_taylor3_over_5th: lambda t: (t - mp.sin(t) - t**3 / 6) / t**5,
    utils.jr_inv_coeff: lambda t: 1 / t**2 - (1 + mp.cos(t)) / (2 * t * mp.sin(t)),
}

# Incluye valores a ambos lados de cada umbral de Taylor.
THETAS = [1e-12, 1e-8, 9.99e-5, 1.001e-4, 9.99e-3, 1.001e-2, 0.0999, 0.1001, 0.5, 1.5, 3.0]


@pytest.mark.parametrize("f", list(REFERENCIAS), ids=lambda f: f.__name__)
@pytest.mark.parametrize("theta", THETAS)
def test_funciones_escalares(f, theta):
    ref = float(REFERENCIAS[f](mp.mpf(theta)))
    assert f(theta) == pytest.approx(ref, rel=1e-12, abs=1e-15)
    assert f(-theta) == pytest.approx(ref, rel=1e-12, abs=1e-15)  # son pares


def test_valores_en_cero():
    assert utils.sinc(0.0) == 1.0
    assert utils.one_minus_cos_over_sq(0.0) == 0.5
    assert utils.theta_minus_sin_over_cube(0.0) == pytest.approx(1 / 6)
    assert utils.cos_taylor2_over_4th(0.0) == pytest.approx(-1 / 24)
    assert utils.sin_taylor3_over_5th(0.0) == pytest.approx(-1 / 120)
    assert utils.jr_inv_coeff(0.0) == pytest.approx(1 / 12)


def test_numerical_jacobian_lineal(rng):
    A = rng.normal(size=(4, 3))
    x = rng.normal(size=3)
    assert np.allclose(utils.numerical_jacobian(lambda v: A @ v, x, 3), A)


def test_covariance_ellipse():
    pts = utils.covariance_ellipse([1.0, 2.0], np.diag([4.0, 1.0]), nsigma=1.0)
    assert np.isclose(pts[:, 0].max(), 3.0, atol=1e-3)
    assert np.isclose(pts[:, 1].max(), 3.0, atol=1e-3)


def test_mass_region_2d(rng):
    """La región del 95 % estimada contiene ≈ 95 % de muestras nuevas de la misma distribución."""
    C = np.array([[1.0, 0.6], [0.6, 2.0]])
    lims = [[-7, 7], [-7, 7]]
    xc, yc, H, nivel = utils.mass_region_2d(rng.multivariate_normal([0, 0], C, 200_000), 0.95, lims)
    Q = rng.multivariate_normal([0, 0], C, 50_000)
    w = 14.0 / len(xc)  # anchura de celda
    ix = np.clip(((Q[:, 0] + 7.0) / w).astype(int), 0, len(xc) - 1)
    iy = np.clip(((Q[:, 1] + 7.0) / w).astype(int), 0, len(yc) - 1)
    assert abs(np.mean(H[iy, ix] >= nivel) - 0.95) < 0.01
