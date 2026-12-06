"""Symbolic verification of the UCSD Fall 2017 qual, Problem 8 (paper above coals).

A level paper at height z above the centre of a black coal disk (diameter D,
temperature T_c) ignites when its radiative steady state reaches T_p. The
bottom face sees coals (view factor F) and ground (1 - F); the top face sees
sky. Boxed results:

    z/D = (1/2) sqrt((T_c^4 - 2 T_p^4 + T_s^4) / (2 T_p^4 - T_g^4 - T_s^4))
    z ~ 1.4 D  for T_c = 1000 K, T_p = 500 K, T_g = 300 K, T_s = 200 K.

The faculty key weights the coals by the solid-angle fraction Omega/2pi; the
last test documents that this drops Lambert's cosine and halves the
small-angle coupling.
"""

from sympy import (
    Rational,
    cos,
    integrate,
    limit,
    oo,
    pi,
    series,
    simplify,
    sin,
    solve,
    sqrt,
    symbols,
)

D, z = symbols("D z", positive=True)
T_c, T_p, T_g, T_s = symbols("T_c T_p T_g T_s", positive=True)
F = symbols("F", positive=True)

NUMBERS = {T_c: 1000, T_p: 500, T_g: 300, T_s: 200}


def view_factor():
    """F = sin^2(theta_m), tan(theta_m) = D / 2z."""
    return D**2 / (D**2 + 4 * z**2)


def height_ratio():
    """Boxed result: z / D."""
    return Rational(1, 2) * sqrt(
        (T_c**4 - 2 * T_p**4 + T_s**4) / (2 * T_p**4 - T_g**4 - T_s**4)
    )


# ── Derivation ─────────────────────────────────────────────────────


def test_qual_2017f_08_view_factor_from_lambert_integral():
    """(1/pi) * integral of cos(theta) dOmega over the disk = sin^2 = D^2/(D^2+4z^2)."""
    theta, phi, theta_m = symbols("theta phi theta_m", positive=True)
    weight = integrate(
        integrate(cos(theta) * sin(theta), (theta, 0, theta_m)), (phi, 0, 2 * pi)
    )
    F_angle = simplify(weight / pi)
    assert simplify(F_angle - sin(theta_m) ** 2) == 0

    # sin^2 = tan^2 / (1 + tan^2), tan = D / 2z
    tan_m = D / (2 * z)
    F_geom = tan_m**2 / (1 + tan_m**2)
    assert simplify(F_geom - view_factor()) == 0

    # A full hemisphere of coal gives the black-body flux.
    assert F_angle.subs(theta_m, pi / 2) == 1


def test_qual_2017f_08_height_ratio_boxed():
    """Energy balance + geometry -> boxed z/D."""
    balance = F * T_c**4 + (1 - F) * T_g**4 + T_s**4 - 2 * T_p**4
    (F_sol,) = solve(balance, F)
    assert simplify(F_sol - (2 * T_p**4 - T_g**4 - T_s**4) / (T_c**4 - T_g**4)) == 0

    z_sols = solve(view_factor() - F_sol, z)
    assert len(z_sols) >= 1
    expected = D * height_ratio()
    values = {T_c: 1000, T_p: 500, T_g: 300, T_s: 200, D: 1}
    matches = [s for s in z_sols if abs(float((s - expected).subs(values))) < 1e-12]
    assert matches, z_sols
    # Symbolic identity: squares agree (both roots are positive at these values).
    assert simplify(matches[0] ** 2 - expected**2) == 0


def test_qual_2017f_08_numerical_value():
    """z/D = 0.5 sqrt(8766/1153) ~ 1.38 -> boxed z ~ 1.4 D."""
    val = height_ratio().subs(NUMBERS)
    assert simplify(val - Rational(1, 2) * sqrt(Rational(8766, 1153))) == 0
    assert abs(float(val) - 1.38) < 0.005
    assert round(float(val), 1) == 1.4

    F_val = ((2 * T_p**4 - T_g**4 - T_s**4) / (T_c**4 - T_g**4)).subs(NUMBERS)
    assert F_val == Rational(1153, 9919)
    sigma = 5.67e-8
    flux = float(F_val) * sigma * 1000**4
    assert abs(flux - 6.6e3) < 0.1e3


def test_qual_2017f_08_error_estimate():
    """Numbers quoted in the Substitution error estimate."""
    r = height_ratio()
    assert abs(float(r.subs({**NUMBERS, T_c: 900})) - 1.07) < 0.005
    assert abs(float(r.subs({**NUMBERS, T_c: 1100})) - 1.70) < 0.005

    dlnz_dlnTc = (T_c * r.diff(T_c) / r).subs(NUMBERS)
    dlnz_dlnTp = (T_p * r.diff(T_p) / r).subs(NUMBERS)
    assert abs(float(dlnz_dlnTc) - 2.3) < 0.05
    assert abs(float(dlnz_dlnTp) + 2.45) < 0.01

    # Grey coals, emissivity 0.9: ~6% lower.
    grey = Rational(1, 2) * sqrt(
        (Rational(9, 10) * T_c**4 - 2 * T_p**4 + T_s**4)
        / (2 * T_p**4 - T_g**4 - T_s**4)
    )
    drop = 1 - float(grey.subs(NUMBERS) / r.subs(NUMBERS))
    assert abs(drop - 0.06) < 0.01


def test_qual_2017f_08_convection_aside():
    """Adding 2h(T_p - 300 K)/sigma to the loss gives z/D ~ 0.85-1.0."""
    sigma = 5.67e-8
    rad_loss = sigma * float((2 * T_p**4 - T_g**4 - T_s**4).subs(NUMBERS))
    assert abs(rad_loss - 6.5e3) < 0.1e3
    for h, expected in ((10, 1.04), (20, 0.85)):
        conv = 2 * h * (500 - 300) / sigma
        need = float((2 * T_p**4 - T_g**4 - T_s**4).subs(NUMBERS)) + conv
        F_need = need / float((T_c**4 - T_g**4).subs(NUMBERS))
        ratio = 0.5 * (1 / F_need - 1) ** 0.5
        assert abs(ratio - expected) < 0.01


# ── Dimensions ─────────────────────────────────────────────────────


def test_qual_2017f_08_dimensions():
    """z/D is dimensionless: invariant under rescaling every temperature."""
    lam = symbols("lambda", positive=True)
    r = height_ratio()
    scaled = r.subs({T_c: lam * T_c, T_p: lam * T_p, T_g: lam * T_g, T_s: lam * T_s})
    assert simplify(scaled - r) == 0
    # F is dimensionless: invariant under rescaling lengths.
    assert simplify(view_factor().subs({D: lam * D, z: lam * z}) - view_factor()) == 0


# ── Limiting cases (one per bullet in the Dimensions section) ─────


def test_qual_2017f_08_limit_paper_on_coals():
    """z -> 0: F -> 1."""
    assert limit(view_factor(), z, 0) == 1


def test_qual_2017f_08_limit_far_field_inverse_square():
    """z >> D: F -> D^2 / 4z^2."""
    leading = series(view_factor(), D, 0, 3).removeO()
    assert simplify(leading - D**2 / (4 * z**2)) == 0


def test_qual_2017f_08_limit_hot_coals():
    """T_c -> oo: z/D -> oo, as T_c^2 / (2 sqrt(2T_p^4 - T_g^4 - T_s^4))."""
    # Fix the other temperatures (units of 100 K) so sympy knows the signs.
    r = height_ratio().subs({T_p: 5, T_g: 3, T_s: 2})
    assert limit(r, T_c, oo) == oo
    asymptote = T_c**2 / (2 * sqrt(2 * T_p**4 - T_g**4 - T_s**4))
    assert limit(r / asymptote.subs({T_p: 5, T_g: 3, T_s: 2}), T_c, oo) == 1


def test_qual_2017f_08_limit_coals_barely_hot_enough():
    """T_c^4 -> 2T_p^4 - T_s^4: z -> 0 (and the required F -> 1)."""
    r = height_ratio()
    threshold = (2 * T_p**4 - T_s**4) ** Rational(1, 4)
    assert simplify(r.subs(T_c, threshold)) == 0
    F_req = (2 * T_p**4 - T_g**4 - T_s**4) / (T_c**4 - T_g**4)
    assert simplify(F_req.subs(T_c, threshold)) == 1


def test_qual_2017f_08_limit_surroundings_at_ignition():
    """T_g, T_s -> T_p: z/D -> oo."""
    # Coals at 1000 K, paper at 500 K (units of 100 K); ground already at T_p.
    r = height_ratio().subs({T_c: 10, T_p: 5, T_g: 5})
    assert limit(r, T_s, 5, dir="-") == oo


# ── Disagreement with the faculty key ──────────────────────────────


def test_qual_2017f_08_key_solid_angle_halves_coupling():
    """Key uses Omega/2pi = 1 - cos(theta_m); the flat-plate view factor is
    sin^2(theta_m) = (1 - cos)(1 + cos) >= Omega/2pi. Small angle: ratio 1/2,
    so the key's z comes out ~sqrt(2) too small."""
    theta_m = symbols("theta_m", positive=True)
    omega_frac = 1 - cos(theta_m)
    F_true = sin(theta_m) ** 2
    assert simplify(F_true - omega_frac * (1 + cos(theta_m))) == 0
    assert limit(omega_frac / F_true, theta_m, 0) == Rational(1, 2)

    # Same required coupling 1153/9919, key's exact-solid-angle geometry:
    # 1 - cos = c  ->  tan = sqrt(1 - (1-c)^2)/(1-c),  z/D = 1/(2 tan).
    c = 1153 / 9919
    cos_m = 1 - c
    tan_m = (1 - cos_m**2) ** 0.5 / cos_m
    key_ratio = 1 / (2 * tan_m)
    ours = float(height_ratio().subs(NUMBERS))
    assert abs(key_ratio - 0.945) < 0.01
    assert 1.4 < ours / key_ratio < 1.5
