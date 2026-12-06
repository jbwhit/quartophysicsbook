"""Symbolic verification of the atmospheric lapse rate problem.

UCSD Physics PhD qualifying exam, Fall 2016, Problem 8 (quals-practice.qmd).

Boxed results checked:
  (a) p(z)   = p0 (1 - Λz/T0)^(mg/k_B Λ)  ≈ p0 exp(-mgz / k_B T0)
  (b) T_p(z) = T0 (1 - Λz/T0)^(Γ/Λ)       ≈ T0 - Γz,   Γ = mg/c_p
  (c) unstable  ⇔  Λ > Γ
(a) and (b) are integrated from their governing ODEs, not just restated.
"""

from sympy import (
    Rational,
    diff,
    exp,
    integrate,
    limit,
    log,
    oo,
    series,
    simplify,
    solve,
    symbols,
)
from sympy.physics.units import (
    acceleration,
    energy,
    length,
    mass,
    temperature,
)
from sympy.physics.units.systems.si import dimsys_SI

z = symbols("z", nonnegative=True)
T0, p0, m, g, k_B, c_p, Lam = symbols("T_0 p_0 m g k_B c_p Lambda", positive=True)
Gam = m * g / c_p


def T_env(lapse=Lam):
    """Atmosphere temperature T(z) = T0 - Λz."""
    return T0 - lapse * z


def p_exact(lapse=Lam):
    return p0 * (1 - lapse * z / T0) ** (m * g / (k_B * lapse))


def Tp_exact(lapse=Lam):
    return T0 * (1 - lapse * z / T0) ** (Gam / lapse)


def _same(a, b):
    """Compare via logs: both sides are positive powers, which simplify can stall on."""
    return simplify(log(a).expand(force=True) - log(b).expand(force=True)) == 0


# ── (a) Pressure profile ──────────────────────────────────────────


def test_qual_2016f_08_pressure_profile_from_hydrostatics():
    """dp/dz = -ρg with ρ = m p/(k_B T)  →  p = p0 (1 - Λz/T0)^(mg/k_B Λ)."""
    p = symbols("p", positive=True)
    rho = m * p / (k_B * T_env())  # ideal gas: p = n k_B T, ρ = n m
    dlnp_dz = simplify(-rho * g / p)  # (1/p) dp/dz
    sol = p0 * exp(integrate_lnf(dlnp_dz))
    assert _same(sol, p_exact())
    # and the boxed form really solves the ODE with p(0) = p0
    assert simplify(p_exact().diff(z) + m * p_exact() * g / (k_B * T_env())) == 0
    assert p_exact().subs(z, 0) == p0


def test_qual_2016f_08_pressure_small_lapse_is_exponential():
    """Λz ≪ T0: exponent → -mgz/(k_B T0), next term is a fractional Λz/2T0."""
    lnp = log(p_exact() / p0).expand(force=True)
    lead = series(lnp, Lam, 0, 2).removeO()
    expected = -m * g * z / (k_B * T0) * (1 + Lam * z / (2 * T0))
    assert simplify(lead - expected) == 0


# ── (b) Parcel temperature ────────────────────────────────────────


def test_qual_2016f_08_parcel_adiabat_from_first_law():
    """c_p dT_p = (k_B T_p / p) dp along the atmosphere's p(z)  →  T_p exact form."""
    Tp, p = symbols("T_p p", positive=True)
    dp_dz = -m * g * p / (k_B * T_env())  # hydrostatics + ideal gas, part (a)
    # ds = 0:  c_p dT_p = v dp,  v = k_B T_p / p  (parcel at ambient pressure)
    dTp_dz = k_B * Tp / (c_p * p) * dp_dz
    dlnTp_dz = simplify(dTp_dz / Tp)
    assert simplify(dlnTp_dz + Gam / T_env()) == 0  # = -Γ / T(z)
    sol = T0 * exp(integrate_lnf(dlnTp_dz))
    assert _same(sol, Tp_exact())
    assert simplify(Tp_exact().diff(z) + Gam * Tp_exact() / T_env()) == 0
    assert Tp_exact().subs(z, 0) == T0


def test_qual_2016f_08_adiabat_matches_gamma_form():
    """k_B/c_p = (γ-1)/γ when c_p - c_v = k_B."""
    c_v = c_p - k_B
    gamma = c_p / c_v
    assert simplify((gamma - 1) / gamma - k_B / c_p) == 0


def test_qual_2016f_08_parcel_linear_approx():
    """Γz ≪ T0: T_p ≈ T0 - Γz to first order in z."""
    approx = series(Tp_exact(), z, 0, 2).removeO()
    assert simplify(approx - (T0 - Gam * z)) == 0


# ── (c) Instability condition ─────────────────────────────────────


def test_qual_2016f_08_instability_first_order():
    """T_p - T ≈ (Λ - Γ) z, positive for z > 0 iff Λ > Γ."""
    diff = series(Tp_exact() - T_env(), z, 0, 2).removeO()
    assert simplify(diff - (Lam - Gam) * z) == 0
    # Threshold: the first-order difference vanishes exactly at Λ = Γ
    assert solve(diff.coeff(z), Lam) == [Gam]


def test_qual_2016f_08_instability_exact():
    """Exactly, d/dz ln(T_p/T) = (Λ - Γ)/T(z), for either sign of Λ; with T_p = T at
    z = 0 and T > 0, the parcel is warmer at every height iff Λ > Γ."""
    lam = symbols("lambda", real=True, nonzero=True)
    lhs = diff(log(Tp_exact(lam)) - log(T_env(lam)), z)
    assert simplify(lhs - (lam - Gam) / T_env(lam)) == 0
    assert simplify(Tp_exact(lam).subs(z, 0) - T_env(lam).subs(z, 0)) == 0
    # The closed form for Λ > 0, with spot checks either side of the threshold
    expected = (T_env() / T0) ** (Gam / Lam - 1)
    assert _same(Tp_exact() / T_env(), expected)
    half = {z: T0 / (2 * Lam)}
    assert expected.subs(half).subs(c_p, m * g / (Lam / 2)) > 1  # Γ = Λ/2
    assert expected.subs(half).subs(c_p, m * g / (2 * Lam)) < 1  # Γ = 2Λ


# ── Dimensions ────────────────────────────────────────────────────


def _dims_equal(a, b):
    return dimsys_SI.equivalent_dims(a, b)


heat_capacity = energy / temperature
lapse_rate = temperature / length


def test_qual_2016f_08_dimensions_gamma_is_lapse_rate():
    """[mg/c_p] = K/m = [Λ]."""
    assert _dims_equal(mass * acceleration / heat_capacity, lapse_rate)


def test_qual_2016f_08_dimensions_pressure_exponents():
    """mg/(k_B Λ), mgz/(k_B T0), Λz/T0 all dimensionless, so p has units of p0."""
    one = mass / mass
    assert _dims_equal(mass * acceleration / (heat_capacity * lapse_rate), one)
    assert _dims_equal(
        mass * acceleration * length / (heat_capacity * temperature), one
    )
    assert _dims_equal(lapse_rate * length / temperature, one)


def test_qual_2016f_08_dimensions_parcel_temperature():
    """Γ/Λ dimensionless; Γz is a temperature."""
    gam_dim = mass * acceleration / heat_capacity
    assert _dims_equal(gam_dim / lapse_rate, mass / mass)
    assert _dims_equal(gam_dim * length, temperature)


# ── Limiting cases ────────────────────────────────────────────────


def test_qual_2016f_08_limit_ground():
    """z → 0: p → p0, T_p → T0."""
    assert p_exact().subs(z, 0) == p0
    assert Tp_exact().subs(z, 0) == T0


def test_qual_2016f_08_limit_isothermal_atmosphere():
    """Λ → 0: exact barometric formula; parcel cools to T0 e^(-Γz/T0) < T0."""
    assert simplify(limit(p_exact(), Lam, 0) - p0 * exp(-m * g * z / (k_B * T0))) == 0
    Tp_iso = limit(Tp_exact(), Lam, 0)
    assert simplify(Tp_iso - T0 * exp(-Gam * z / T0)) == 0
    # stable: T_p below T = T0 for z > 0
    assert (Tp_iso - T0).subs({z: 1, T0: 1, m: 1, g: 1, c_p: 1}) < 0


def test_qual_2016f_08_limit_neutral():
    """Λ = Γ: parcel tracks the atmosphere exactly, T_p = T."""
    assert simplify(Tp_exact(Gam) - T_env(Gam)) == 0


def test_qual_2016f_08_limit_inversion():
    """Λ < 0 (inversion): T_p - T ≈ (Λ - Γ) z < 0, stable."""
    a = symbols("a", positive=True)  # Λ = -a
    diff = series(Tp_exact(-a) - T_env(-a), z, 0, 2).removeO()
    assert simplify(diff - (-a - Gam) * z) == 0
    assert (diff / z).is_negative


def test_qual_2016f_08_limit_huge_heat_capacity():
    """c_p → ∞: Γ → 0, T_p → T0, so any Λ > 0 leaves the parcel warmer."""
    assert limit(Gam, c_p, oo) == 0
    assert limit(Tp_exact(), c_p, oo) == T0
    assert simplify(limit(Tp_exact() - T_env(), c_p, oo) - Lam * z) == 0  # > 0


def test_qual_2016f_08_earth_sanity():
    """Diatomic air, m = 29 u, c_p = 7/2 k_B: Γ ≈ 9.8 K/km > observed 6.5 K/km."""
    u = 1.66054e-27
    kB = 1.380649e-23
    Gamma_num = (29 * u) * 9.81 / (Rational(7, 2) * kB)
    assert abs(float(Gamma_num) * 1000 - 9.8) < 0.05
    assert float(Gamma_num) * 1000 > 6.5


# ── helpers ───────────────────────────────────────────────────────


def integrate_lnf(dlnf_dz):
    """Integrate (1/f) df/dz = -k / T(z) from 0 to z, returning ln(f(z)/f(0)).

    Change variable to u = T(z') = T0 - Λz' (dz' = -du/Λ) so every log has a
    positive argument and sympy picks no complex branch.
    """
    u, zp = symbols("u z_prime", positive=True)
    integrand = dlnf_dz.subs(z, zp).subs(zp, (T0 - u) / Lam) * (-1 / Lam)
    return integrate(integrand, (u, T0, T_env()))
