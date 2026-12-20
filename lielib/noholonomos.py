"""Controlabilidad de sistemas no holónomos sin deriva con corchetes de Lie (Fase 4).

Sistemas afines sin deriva  q̇ = Σᵢ gᵢ(q) uᵢ,  con los campos gᵢ como matrices columna de SymPy.

Convenio del corchete (Isidori): [f, g] = (∂g/∂q) f − (∂f/∂q) g.
Con este convenio, para campos invariantes por la izquierda en un grupo matricial,
[X̃, Ỹ] corresponde a [X, Y] = XY − YX en el álgebra (ver Fase 1, §12).

Contenido:
- ``corchete``: corchete de campos vectoriales.
- ``base_hall``: base de Philip Hall (palabras formales) hasta una longitud dada.
- ``evaluar_palabra``: campo vectorial de una palabra de corchetes.
- ``filtracion``: rango de Δ₁ ⊂ Δ₂ ⊂ … en un punto (vector de crecimiento, grado de no holonomía).
- Modelos: uniciclo, integrador de Brockett (Heisenberg), coche, coche con remolque, forma encadenada.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Union

import sympy as sp

Palabra = Union[int, tuple]   # un generador (entero 0, 1, …) o un par (palabra, palabra)

__all__ = [
    "Sistema", "corchete", "longitud", "texto", "base_hall", "witt", "evaluar_palabra", "filtracion",
    "uniciclo", "heisenberg", "coche", "coche_remolque", "encadenada", "es_involutiva",
]


@dataclass
class Sistema:
    """Sistema sin deriva q̇ = Σ gᵢ uᵢ."""

    nombre: str
    q: sp.Matrix                 # coordenadas (n×1)
    g: list[sp.Matrix]           # campos de control (n×1 cada uno)
    u: tuple[str, ...] = ()      # nombres de las entradas

    @property
    def n(self) -> int:
        return self.q.shape[0]

    def campo(self, valores_u) -> sp.Matrix:
        return sum((gi * ui for gi, ui in zip(self.g, valores_u)), sp.zeros(self.n, 1))


def corchete(f: sp.Matrix, g: sp.Matrix, q: sp.Matrix, simplificar: bool = True) -> sp.Matrix:
    """[f, g] = (∂g/∂q) f − (∂f/∂q) g  (convenio de Isidori)."""
    r = g.jacobian(q) * f - f.jacobian(q) * g
    return sp.simplify(r) if simplificar else r


# --- base de Philip Hall ---------------------------------------------------------------------------------


def longitud(w: Palabra) -> int:
    return 1 if isinstance(w, int) else longitud(w[0]) + longitud(w[1])


def texto(w: Palabra, nombres: tuple[str, ...] | None = None) -> str:
    """Representación legible: 0 → g1, (0, 1) → [g1,g2]."""
    if isinstance(w, int):
        return nombres[w] if nombres else f"g{w + 1}"
    return f"[{texto(w[0], nombres)},{texto(w[1], nombres)}]"


def base_hall(m: int, k: int) -> list[Palabra]:
    """Base de Philip Hall de un álgebra de Lie libre con ``m`` generadores, hasta longitud ``k``.

    Reglas (Murray, Li y Sastry, 1994, §7.2; orden total que extiende el orden por longitud):
    1. Los generadores 0 < 1 < … < m−1 están en la base.
    2. Si long(A) < long(B), entonces A < B; dentro de una misma longitud, orden de generación.
    3. [A, B] está en la base si A, B están, A < B, y o bien B es un generador, o bien B = [C, D] con C ≤ A.
    """
    base: list[Palabra] = list(range(m))
    pos = {w: i for i, w in enumerate(base)}
    for L in range(2, k + 1):
        nuevos = []
        for A in base:
            for B in base:
                if longitud(A) + longitud(B) != L or not pos[A] < pos[B]:
                    continue
                if isinstance(B, tuple) and not pos[B[0]] <= pos[A]:
                    continue
                nuevos.append((A, B))
        for w in nuevos:
            pos[w] = len(base)
            base.append(w)
    return base


def witt(m: int, L: int) -> int:
    """Dimensión del subespacio de longitud L del álgebra de Lie libre con m generadores (fórmula de Witt)."""
    total = sum(sp.mobius(d) * m ** (L // d) for d in sp.divisors(L))
    return int(total // L)


def evaluar_palabra(w: Palabra, sis: Sistema, cache: dict | None = None) -> sp.Matrix:
    """Campo vectorial de la palabra ``w`` sobre los campos de ``sis``."""
    cache = {} if cache is None else cache
    if w in cache:
        return cache[w]
    if isinstance(w, int):
        r = sis.g[w]
    else:
        r = corchete(evaluar_palabra(w[0], sis, cache), evaluar_palabra(w[1], sis, cache), sis.q)
    cache[w] = r
    return r


def filtracion(sis: Sistema, punto: dict | None = None, k_max: int | None = None) -> dict:
    """Filtración Δ₁ ⊂ Δ₂ ⊂ … generada por la base de Hall, evaluada en ``punto``.

    Δ_k = span{palabras de longitud ≤ k}. Devuelve:
    - ``crecimiento``: rangos (r₁, r₂, …) hasta alcanzar n o estabilizarse;
    - ``grado``: grado de no holonomía (primer k con r_k = n), o None si no se alcanza n;
    - ``campos``: diccionario palabra → campo simbólico;
    - ``base``: las palabras usadas (escogidas en orden, sólo las que aumentan el rango).
    Si ``punto`` es None se usa un punto genérico con valores racionales.
    """
    n = sis.n
    k_max = k_max or n
    if punto is None:
        primos = [sp.Rational(p, 7) for p in (2, 3, 5, 11, 13, 17, 19, 23, 29, 31, 37, 41)]
        punto = {s: primos[i] for i, s in enumerate(sis.q)}
    cache: dict = {}
    base = base_hall(len(sis.g), k_max)
    crecimiento, elegidas = [], []
    M = sp.zeros(n, 0)
    for L in range(1, k_max + 1):
        for w in (w for w in base if longitud(w) == L):
            campo = evaluar_palabra(w, sis, cache)
            col = sp.nsimplify(campo.subs(punto))
            M2 = M.row_join(col)
            if M2.rank() > M.shape[1]:
                M = M2
                elegidas.append(w)
        crecimiento.append(M.shape[1])
        # Si Δ_{L} = Δ_{L−1}, la filtración se ha estabilizado (en un punto regular): no crece más.
        if M.shape[1] == n or (L > 1 and crecimiento[-1] == crecimiento[-2]):
            break
    grado = len(crecimiento) if crecimiento[-1] == n else None
    return {"crecimiento": tuple(crecimiento), "grado": grado, "campos": cache, "base": elegidas}


def es_involutiva(campos: list[sp.Matrix], q: sp.Matrix) -> bool:
    """¿La distribución generada por ``campos`` (de rango constante) es involutiva?"""
    M = sp.Matrix.hstack(*campos)
    r = M.rank(simplify=True)
    for i in range(len(campos)):
        for j in range(i + 1, len(campos)):
            if sp.Matrix.hstack(M, corchete(campos[i], campos[j], q)).rank(simplify=True) > r:
                return False
    return True


# --- modelos -----------------------------------------------------------------------------------------------


def uniciclo() -> Sistema:
    """q = (x, y, θ);  q̇ = g₁ v + g₂ ω,  g₁ = (cos θ, sin θ, 0),  g₂ = (0, 0, 1)."""
    x, y, th = sp.symbols("x y theta", real=True)
    q = sp.Matrix([x, y, th])
    return Sistema("uniciclo", q, [sp.Matrix([sp.cos(th), sp.sin(th), 0]), sp.Matrix([0, 0, 1])], ("v", "ω"))


def heisenberg() -> Sistema:
    """Integrador no holónomo de Brockett: ẋ = u₁, ẏ = u₂, ż = x u₂ − y u₁."""
    x, y, z = sp.symbols("x y z", real=True)
    q = sp.Matrix([x, y, z])
    return Sistema("heisenberg", q, [sp.Matrix([1, 0, -y]), sp.Matrix([0, 1, x])], ("u1", "u2"))


def coche(l: sp.Expr | float = sp.Symbol("l", positive=True)) -> Sistema:
    """Coche cinemático (tracción trasera): q = (x, y, θ, φ), φ = ángulo de dirección.

    ẋ = v cos θ, ẏ = v sin θ, θ̇ = v tan φ / l, φ̇ = w.
    """
    x, y, th, ph = sp.symbols("x y theta phi", real=True)
    q = sp.Matrix([x, y, th, ph])
    return Sistema("coche", q, [sp.Matrix([sp.cos(th), sp.sin(th), sp.tan(ph) / l, 0]), sp.Matrix([0, 0, 0, 1])],
                   ("v", "w"))


def coche_remolque(l: sp.Expr | float = sp.Symbol("l", positive=True),
                   d: sp.Expr | float = sp.Symbol("d", positive=True)) -> Sistema:
    """Coche con un remolque (Murray, Li y Sastry, §7.4): q = (x, y, φ, θ₀, θ₁).

    ẋ = v cos θ₀, ẏ = v sin θ₀, φ̇ = w, θ̇₀ = v tan φ / l, θ̇₁ = v sin(θ₀ − θ₁)/d.
    """
    x, y, ph, t0, t1 = sp.symbols("x y phi theta0 theta1", real=True)
    q = sp.Matrix([x, y, ph, t0, t1])
    g1 = sp.Matrix([sp.cos(t0), sp.sin(t0), 0, sp.tan(ph) / l, sp.sin(t0 - t1) / d])
    g2 = sp.Matrix([0, 0, 1, 0, 0])
    return Sistema("coche_remolque", q, [g1, g2], ("v", "w"))


def encadenada(n: int) -> Sistema:
    """Forma encadenada de dimensión n: ż₁ = u₁, ż₂ = u₂, ż_k = z_{k−1} u₁ (k = 3, …, n)."""
    z = sp.symbols(f"z1:{n + 1}", real=True)
    q = sp.Matrix(z)
    g1 = sp.Matrix([1, 0] + [z[k - 1] for k in range(2, n)])
    g2 = sp.Matrix([0, 1] + [0] * (n - 2))
    return Sistema(f"encadenada_{n}", q, [g1, g2], ("u1", "u2"))
