"""Symbolic verification of quals-practice.qmd: force on the cap of a charged shell.

Gaussian units. The given tensor T^{ij} is the momentum flux, so the force on
the charge inside a closed surface S is F_i = -oint T^{ij} n_j dA.
"""

from sympy import (
    Matrix,
    Rational,
    acos,
    cos,
    eye,
    integrate,
    limit,
    oo,
    pi,
    series,
    simplify,
    sin,
    sqrt,
    symbols,
)

Q, R = symbols("Q R", positive=True)
d = symbols("d", real=True)

# Boxed result: z-component of the external force on the top cap.
F_EXT_Z = -(Q**2) / (8 * R**2) * (1 - d**2 / R**2)


def stress_tensor(E):
    """The exam's T^{ij} with B = 0, for a 3-component field E."""
    E2 = (E.T * E)[0, 0]
    return (Rational(1, 2) * E2 * eye(3) - E * E.T) / (4 * pi)


def force_on_cap_outer_sphere():
    """Integrate -T.n over the outer arc r = R+ of the closed surface.

    The inner arc (r = R-) has E = 0 and the rim band has vanishing area,
    so the outer arc is the whole surface integral.
    """
    theta, phi = symbols("theta phi", real=True)
    rhat = Matrix([sin(theta) * cos(phi), sin(theta) * sin(phi), cos(theta)])
    E = Q / R**2 * rhat
    dF = -stress_tensor(E) * rhat * R**2 * sin(theta)
    theta0 = acos(d / R)
    return Matrix(
        [
            simplify(integrate(integrate(dF[k], (phi, 0, 2 * pi)), (theta, 0, theta0)))
            for k in range(3)
        ]
    )


def test_qual_2017f_04_external_force_from_stress_tensor():
    """Outer-arc stress-tensor integral gives F = (0, 0, Q^2/8R^2 (1 - d^2/R^2))."""
    F = force_on_cap_outer_sphere()
    assert simplify(F[0]) == 0
    assert simplify(F[1]) == 0
    assert simplify(-F[2] - F_EXT_Z) == 0


def test_qual_2017f_04_inner_surface_contributes_nothing():
    """Inside the shell E = 0, so T^{ij} = 0 on the inner arc."""
    assert stress_tensor(Matrix([0, 0, 0])) == Matrix.zeros(3, 3)


def test_qual_2017f_04_stress_is_outward_pressure():
    """-T.rhat = (E^2/8pi) rhat = sigma * E_avg: pressure on a charged sheet."""
    E0 = Q / R**2
    rhat = Matrix([0, 0, 1])
    traction = -stress_tensor(E0 * rhat) * rhat
    sigma = Q / (4 * pi * R**2)
    E_avg = (E0 + 0) / 2
    assert simplify(traction[2] - E0**2 / (8 * pi)) == 0
    assert simplify(traction[2] - sigma * E_avg) == 0


def test_qual_2017f_04_cross_check_plane_surface():
    """Independent surface: the plane z = d closed at infinity.

    Normal -z (out of the cap region), so F_z = +integral of T^{zz}.
    E = 0 for rho < a; E = Q r/r^3 for rho > a = sqrt(R^2 - d^2).
    """
    rho = symbols("rho", positive=True)
    a = sqrt(R**2 - d**2)
    r = sqrt(rho**2 + d**2)
    E = Q * Matrix([rho, 0, d]) / r**3
    Tzz = simplify(stress_tensor(E)[2, 2])
    Fz = integrate(Tzz * 2 * pi * rho, (rho, a, oo))
    assert simplify(-Fz - F_EXT_Z) == 0


def test_qual_2017f_04_limit_d_to_R_point_cap():
    """d -> R: the cap vanishes, so the force vanishes."""
    assert F_EXT_Z.subs(d, R) == 0


def test_qual_2017f_04_limit_d_to_minus_R_whole_shell():
    """d -> -R: the cap is the whole shell; no net self-force."""
    assert F_EXT_Z.subs(d, -R) == 0


def test_qual_2017f_04_limit_hemisphere():
    """d = 0: hemisphere, |F| = Q^2/8R^2 (Griffiths' Q^2/32 pi eps0 R^2 in SI)."""
    assert simplify(F_EXT_Z.subs(d, 0) + Q**2 / (8 * R**2)) == 0
    eps0 = symbols("epsilon_0", positive=True)
    si = F_EXT_Z.subs(d, 0).subs(Q, Q / sqrt(4 * pi * eps0))
    assert simplify(si + Q**2 / (32 * pi * eps0 * R**2)) == 0


def test_qual_2017f_04_limit_mirror_symmetry():
    """d -> -d leaves the force unchanged (Newton's third law)."""
    assert simplify(F_EXT_Z.subs(d, -d) - F_EXT_Z) == 0


def test_qual_2017f_04_limit_small_cap():
    """d = R - h, h << R: |F| ~ (E^2/8pi) * 2 pi R h = Q^2 h / 4R^3."""
    h = symbols("h", positive=True)
    leading = series(-F_EXT_Z.subs(d, R - h), h, 0, 2).removeO()
    pressure_times_area = (Q / R**2) ** 2 / (8 * pi) * 2 * pi * R * h
    assert simplify(leading - pressure_times_area) == 0
    assert simplify(leading - Q**2 * h / (4 * R**3)) == 0
    assert limit(-F_EXT_Z.subs(d, R - h) / h, h, 0) == Q**2 / (4 * R**3)


def test_qual_2017f_04_dimensions():
    """Gaussian: [Q] = M^(1/2) L^(3/2) T^-1, so Q^2/R^2 is M L T^-2 (force)."""
    M, L, T, x = symbols("M L T x", positive=True)
    # d = x L with x a pure number, so d/R does not cancel to a constant.
    dims = F_EXT_Z.subs(
        {Q: M ** Rational(1, 2) * L ** Rational(3, 2) / T, R: L, d: x * L}
    )
    ratio = simplify(dims / (M * L / T**2))
    assert ratio.free_symbols == {x}
    assert simplify(ratio + (1 - x**2) / 8) == 0
