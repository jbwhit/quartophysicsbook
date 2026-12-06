"""Symbolic verification of quals-practice.qmd (UCSD qual, Fall 2001, Problem 3).

A gas-filled cylinder whose metal bottom and piston form a parallel-plate
capacitor. Charging it to a fixed voltage V pulls the piston down; the gas
(isothermal, Boyle's law) pushes back. Boxed result:

    f(1 - f) = (eps0 / 2 p0) (V / d0)^2,   f = (d0 - d) / d0

The tests derive this from the three Derivation equations, check each
limiting case listed in the Dimensions section, check dimensions with
sympy.physics.units, and document the slip in the faculty key's
intermediate line.
"""

from sympy import (
    Rational,
    diff,
    limit,
    oo,
    series,
    simplify,
    solve,
    sqrt,
    symbols,
)
from sympy.physics.units import farad, meter, pascal, volt
from sympy.physics.units.systems.si import SI, dimsys_SI

eps0, A, V, d, d0, p0, Q = symbols("epsilon_0 A V d d_0 p_0 Q", positive=True)
f = symbols("f")

# Right-hand side of the boxed relation
K = eps0 / (2 * p0) * (V / d0) ** 2
# Stable root (f < 1/2) and unstable root of f(1 - f) = K
f_minus = (1 - sqrt(1 - 2 * eps0 * V**2 / (p0 * d0**2))) / 2
f_plus = (1 + sqrt(1 - 2 * eps0 * V**2 / (p0 * d0**2))) / 2


def _dimensions(expr):
    """Return the SI base-dimension dependencies of a units expression."""
    return dimsys_SI.get_dimensional_dependencies(SI.get_dimensional_expr(expr))


# ── Derivation ──────────────────────────────────────────────


def test_qual_2001f_03_electric_pressure():
    """F_z = -dU/dd at fixed Q, with Q = eps0 A V/d, gives -A eps0 V^2/(2 d^2)."""
    U = Q**2 * d / (2 * eps0 * A)  # Q^2 / 2C with C = eps0 A / d
    F_z = -diff(U, d)
    F_z = F_z.subs(Q, eps0 * A * V / d)
    assert simplify(F_z + A * eps0 * V**2 / (2 * d**2)) == 0


def test_qual_2001f_03_fixed_V_trap():
    """-d/dd (C V^2/2) at fixed V has the right size but the wrong sign.

    Energy conservation with the battery, V dQ = dU + F_z dd, adds the
    battery's work V dQ/dd = V^2 dC/dd and restores the correct force.
    """
    C = eps0 * A / d
    F_naive = -diff(C * V**2 / 2, d)
    F_correct = -A * eps0 * V**2 / (2 * d**2)
    assert simplify(F_naive + F_correct) == 0
    F_with_battery = F_naive + V**2 * diff(C, d)
    assert simplify(F_with_battery - F_correct) == 0


def test_qual_2001f_03_boxed_relation():
    """Solve Boyle + force balance for d, then check every root obeys the box."""
    p = p0 * d0 / d  # Boyle (isothermal), volume A d
    balance = p - p0 - eps0 * V**2 / (2 * d**2)  # P_ext = p0
    roots_d = solve(balance, d)
    assert len(roots_d) == 2
    for d_root in roots_d:
        f_root = (d0 - d_root) / d0
        assert simplify(f_root * (1 - f_root) - K) == 0


def test_qual_2001f_03_determination_steps():
    """The balance in terms of f, times (1-f)^2/p0, is exactly f(1-f) - K."""
    balance_f = p0 / (1 - f) - p0 - eps0 * V**2 / (2 * d0**2 * (1 - f) ** 2)
    assert simplify(balance_f * (1 - f) ** 2 / p0 - (f * (1 - f) - K)) == 0


def test_qual_2001f_03_roots():
    """The quadratic f(1-f) = K has roots f_- and f_+ as written."""
    roots = solve(f * (1 - f) - K, f)
    assert {simplify(r) for r in roots} == {simplify(f_minus), simplify(f_plus)}


def test_qual_2001f_03_stability():
    """dPi/df at equilibrium is p0 (1 - 2f)/(1-f)^2: stable only for f < 1/2."""
    Pi = p0 * f / (1 - f) - eps0 * V**2 / (2 * d0**2 * (1 - f) ** 2)
    dPi = diff(Pi, f)
    # Impose equilibrium by eliminating V^2 via f(1-f) = K
    V2_eq = solve(f * (1 - f) - K, V**2)[0]
    dPi_eq = simplify(dPi.subs(V**2, V2_eq))
    assert simplify(dPi_eq - p0 * (1 - 2 * f) / (1 - f) ** 2) == 0
    assert dPi_eq.subs(f, Rational(1, 4)) > 0
    assert dPi_eq.subs(f, Rational(3, 4)) < 0


# ── Dimensions ──────────────────────────────────────────────


def test_qual_2001f_03_dimensions():
    """eps0 V^2 / (p0 d0^2) is dimensionless, matching the dimensionless f."""
    rhs = (farad / meter) * volt**2 / (pascal * meter**2)
    assert _dimensions(rhs) == {}
    # Negative control: drop one d0 and it is no longer dimensionless
    assert _dimensions((farad / meter) * volt**2 / (pascal * meter)) != {}


# ── Limiting cases ──────────────────────────────────────────


def test_qual_2001f_03_limit_V_to_zero():
    """V -> 0: stable root f -> 0 (piston stays put)."""
    assert f_minus.subs(V, 0) == 0


def test_qual_2001f_03_limit_small_V():
    """Small V: f ~ eps0 V^2 / (2 p0 d0^2), linear response with bulk modulus p0."""
    leading = series(f_minus, V, 0, 3).removeO()
    assert simplify(leading - eps0 * V**2 / (2 * p0 * d0**2)) == 0


def test_qual_2001f_03_limit_stiff_gas():
    """p0 -> infinity: f -> 0."""
    assert limit(f_minus, p0, oo) == 0


def test_qual_2001f_03_limit_far_plates():
    """d0 -> infinity: f -> 0."""
    assert limit(f_minus, d0, oo) == 0


def test_qual_2001f_03_limit_pull_in():
    """V = V_max = d0 sqrt(p0 / 2 eps0): roots merge at f = 1/2; above, none real."""
    V_max = d0 * sqrt(p0 / (2 * eps0))
    assert simplify(K.subs(V, V_max)) == Rational(1, 4)
    assert simplify(f_minus.subs(V, V_max)) == Rational(1, 2)
    assert simplify(f_plus.subs(V, V_max)) == Rational(1, 2)
    # Above V_max the discriminant 1 - 4K is negative: no equilibrium
    disc = 1 - 4 * K
    assert simplify(disc.subs(V, 2 * V_max)) < 0


# ── Faculty key ─────────────────────────────────────────────


def test_qual_2001f_03_key_intermediate_line():
    """The key writes f for d/d0 (g here; our f is the fractional decrease).

    Its line p0(1/g - g) is a slip for p0(1/g - 1).

    p0(1/g - 1) times g^2/p0 gives g(1-g) = K (the stated answer).
    p0(1/g - g) times g^2/p0 gives g(1-g^2) = K, which does not.
    Because f(1-f) is symmetric under f -> 1-f, the key's g = d/d0 and the
    statement's f = (d0-d)/d0 both satisfy the same boxed relation.
    """
    g = symbols("g")
    lhs = eps0 / 2 * (V / (g * d0)) ** 2
    correct = simplify((lhs - p0 * (1 / g - 1)) * g**2 / p0)
    assert simplify(correct - (K - g * (1 - g))) == 0
    as_printed = simplify((lhs - p0 * (1 / g - g)) * g**2 / p0)
    assert simplify(as_printed - (K - g * (1 - g))) != 0
    # Symmetry: the relation is unchanged by f -> 1 - f
    assert simplify((f * (1 - f)).subs(f, 1 - f) - f * (1 - f)) == 0
