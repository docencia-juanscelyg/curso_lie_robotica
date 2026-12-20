"""Configuración común de pytest para lielib."""

import numpy as np
import pytest


@pytest.fixture
def rng() -> np.random.Generator:
    """Generador aleatorio con semilla fija, para tests reproducibles."""
    return np.random.default_rng(seed=20261219)
