"""lielib: librería mínima de grupos de Lie construida a lo largo del curso.

Convenciones (Solà et al., 2018):

- ``Exp``/``Log`` van entre el grupo y R^n; ``exp``/``log``, entre el grupo y el álgebra.
- ``hat`` (^): R^n -> álgebra; ``vee`` (∨): álgebra -> R^n.
- Perturbación por la derecha: ``X ⊕ τ = X · Exp(τ)``, ``Y ⊖ X = Log(X⁻¹ · Y)``.
- Orden del vector tangente (traslación primero, rotación al final):
  SE(2): τ = (ρx, ρy, θ); SE(3): τ = (ρ, θ); SE₂(3): τ = (ρ, ν, θ).

Los módulos ``so2``, ``se2``, ``so3``, ``se3`` y ``utils`` se escriben en la Fase 1; ``poe``
(cinemática por producto de exponenciales) en la Fase 2; ``se23`` (poses extendidas) y los
estimadores (``ekf_se2``, ``slam_se2``, ``pose_graph``, ``imu``, ``observadores``) en la Fase 3;
``cuadrotor``, ``noholonomos`` y ``uniciclo`` (control) en la Fase 4.
"""

from . import poe, se2, se3, se23, so2, so3, utils

__all__ = ["so2", "se2", "so3", "se3", "se23", "poe", "utils"]
__version__ = "0.1.0"
