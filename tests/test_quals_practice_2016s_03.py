"""Symbolic verification of the UCSD qual Spring 2016 Problem 3 worked example.

Charged ball a height d above a conducting water surface: the image-charge
field pulls the surface up until rho*g*h = (1/2) eps0 E^2.
"""

from sympy import Matrix, limit, oo, pi, simplify, solve, sqrt, symbols
from sympy.physics.units import (
    convert_to,
    coulomb,
    farad,
    kilogram,
    meter,
    second,
)
from sympy.physics.units.quantities import Quantity

Q = symbols("Q", real=True, nonzero=True)
d, eps0, rho, g, r, z, h = symbols("d epsilon_0 rho g r z h", positive=True)

H_P = Q**2 / (8 * pi**2 * eps0 * rho * g * d**4)
H_R = Q**2 * d**2 / (8 * pi**2 * eps0 * rho * g * (r**2 + d**2) ** 3)


def coulomb_field(q, source, point):
    """Field at `point` of point charge q at `source` (2D: r, z)."""
    sep = point - source
    dist = sqrt(sep.dot(sep))
    return q / (4 * pi * eps0) * sep / dist**3


def surface_field(rr):
    """Total field (ball + image) at the surface point (rr, 0)."""
    point = Matrix([rr, 0])
    ball = coulomb_field(Q, Matrix([0, d]), point)
    image = coulomb_field(-Q, Matrix([0, -d]), point)
    return ball + image


def rise(rr):
    """Solve rho g h = (1/2) eps0 E^2 at the surface point rr."""
    E = surface_field(rr)
    p_E = eps0 * E.dot(E) / 2
    (sol,) = solve(rho * g * h - p_E, h)
    return sol


def test_qual_2016s_03_image_makes_surface_equipotential():
    """Q at +d and -Q at -d give zero potential on the whole plane z = 0."""

    def phi(q, zq):
        return q / (4 * pi * eps0 * sqrt(r**2 + (z - zq) ** 2))

    V = phi(Q, d) + phi(-Q, -d)
    assert simplify(V.subs(z, 0)) == 0


def test_qual_2016s_03_field_is_normal_and_twice_ball_field():
    """At the surface E is purely vertical; at P it is 2 E_Q = Q/(2 pi eps0 d^2)."""
    E = surface_field(r)
    assert simplify(E[0]) == 0
    E_at_P = surface_field(0)
    E_Q = Q / (4 * pi * eps0 * d**2)
    assert simplify(E_at_P[1] + 2 * E_Q) == 0  # points down (-z) for Q > 0


def test_qual_2016s_03_pressure_two_routes_agree():
    """sigma^2/(2 eps0) equals the key's sigma * E_Q at P (flat surface).

    Signed z-components: sigma < 0 and E_Q,z < 0 for Q > 0, so the force
    per area sigma * E_Q,z is upward (+z) whatever the sign of Q.
    """
    E_z = surface_field(0)[1]
    sigma = eps0 * E_z  # Gauss pillbox, outward normal +z, E = 0 inside
    E_Q_z = coulomb_field(Q, Matrix([0, d]), Matrix([0, 0]))[1]
    assert simplify(sigma**2 / (2 * eps0) - sigma * E_Q_z) == 0
    assert simplify(sigma + Q / (2 * pi * d**2)) == 0


def test_qual_2016s_03_rise_at_P():
    """Boxed result: h = Q^2 / (8 pi^2 eps0 rho g d^4)."""
    assert simplify(rise(0) - H_P) == 0


def test_qual_2016s_03_hump_profile():
    """h(r) = Q^2 d^2 / (8 pi^2 eps0 rho g (r^2 + d^2)^3), and h(0) = boxed h."""
    assert simplify(rise(r) - H_R) == 0
    assert simplify(H_R.subs(r, 0) - H_P) == 0


def test_qual_2016s_03_dimensions():
    """The boxed h has dimensions of length."""
    si = {
        Q: coulomb,
        eps0: farad / meter,
        d: meter,
        rho: kilogram / meter**3,
        g: meter / second**2,
    }
    ratio = simplify(convert_to(H_P.subs(si), meter) / meter)
    assert not ratio.has(Quantity)
    assert ratio == 1 / (8 * pi**2)


def test_qual_2016s_03_limit_no_charge():
    """Q -> 0: h -> 0."""
    assert limit(H_P, Q, 0) == 0


def test_qual_2016s_03_limit_sign_of_charge():
    """Q -> -Q: h unchanged."""
    assert simplify(H_P.subs(Q, -Q) - H_P) == 0


def test_qual_2016s_03_limit_far_ball():
    """d -> oo: h -> 0."""
    assert limit(H_P, d, oo) == 0


def test_qual_2016s_03_limit_heavy_water():
    """rho g -> oo: h -> 0."""
    assert limit(H_P, rho, oo) == 0
    assert limit(H_P, g, oo) == 0


def test_qual_2016s_03_limit_far_from_P():
    """r -> oo: h(r) -> 0, falling off as r^-6."""
    assert limit(H_R, r, oo) == 0
    assert simplify(limit(H_R * r**6, r, oo) - H_P * d**6) == 0


def test_qual_2016s_03_small_rise_condition():
    """h/d = Q^2 / (8 pi^2 eps0 rho g d^5), which -> 0 as d grows."""
    ratio = H_P / d
    assert simplify(ratio - Q**2 / (8 * pi**2 * eps0 * rho * g * d**5)) == 0
    assert limit(ratio, d, oo) == 0
