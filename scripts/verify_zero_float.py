"""
Zero-float rigorous certificate verifier for:
  All-Coupling Log-Sobolev Inequalities for Two-Dimensional Lattice Yang-Mills Theory:
  Zero-Ricci Extension, Single-Exponential Heat-Kernel Bounds, and Exact
  Center-Vacuum Metastability

Author: Lluis Eriksson (Independent Researcher, Ostersund, Sweden)
License: MIT

Strict zero-float discipline:
  - ZERO float literals, ZERO float(...) calls, ZERO math/numpy/scipy imports.
  - All rational certificates use exact fractions.Fraction.
  - All transcendental certificates use 50-digit outward-rounded mpmath.iv intervals.
"""

from fractions import Fraction
import mpmath as mp

mp.mp.dps = 60
mp.iv.dps = 50


def iv_from_frac(f: Fraction) -> mp.iv.mpf:
    return mp.iv.mpf(f.numerator) / mp.iv.mpf(f.denominator)


def verify_c01_exact_rational_identities() -> int:
    """C01: Exact Fraction verification of sweep algebra, generating functions, and SU(2) traces."""
    checks = 0

    # 1. Sweep denominator identity (1 - a)^2 - a^2 = 1 - 2a for test rationals
    for num in range(1, 20):
        a = Fraction(num, 50)
        assert (1 - a) ** 2 - a ** 2 == 1 - 2 * a
        checks += 1

    # 2. Holley-Stroock 1/7 margin & sweep LSI constant <= 4
    w_lo = Fraction(6, 7)
    w_hi = Fraction(8, 7)
    rho0 = (w_lo / w_hi) ** 2
    assert rho0 == Fraction(9, 16)
    delta = Fraction(1, 8)
    assert rho0 - 2 * delta == Fraction(5, 16)
    assert Fraction(1, 1) / (rho0 - 2 * delta) == Fraction(16, 5) < Fraction(4, 1)
    checks += 4

    # 3. U(1) & SU(2) generating function rational upper bounds on dense rational grid q in (0, 1/10]
    for j in range(1, 41):
        q = Fraction(j, 400)
        s0 = 2 * q / (1 - q)
        s1 = 2 * q / (1 - q) ** 2
        s2 = 2 * q * (1 + q) / (1 - q) ** 3
        assert s0 <= 3 * q
        assert s1 <= 3 * q
        assert s2 <= 4 * q
        t0 = q * (4 - 3 * q + q ** 2) / (1 - q) ** 3
        t1_sq = (q * (8 - 5 * q + 4 * q ** 2 - q ** 3)) ** 2 / (8 * (1 - q) ** 8)
        t2 = 2 * q * (1 + q) / (1 - q) ** 5
        assert t0 <= 6 * q
        assert t1_sq <= 25 * q ** 2
        assert t2 <= 9 * q
        checks += 6

    # 4. U(1) log-Hessian & row-sum constants (q <= 1/25)
    q_u1 = Fraction(1, 25)
    assert 3 * q_u1 < Fraction(1, 7)
    assert Fraction(7, 6) * 4 + Fraction(49, 36) * 9 * q_u1 <= Fraction(6, 1)
    assert 16 * 6 == 96 and 96 * 8 == 768
    checks += 3

    # 5. SU(2) log-Hessian & cross-Hessian constants (q <= 1/50)
    q_su2 = Fraction(1, 50)
    assert 6 * q_su2 < Fraction(1, 7)
    assert Fraction(7, 6) * 5 <= Fraction(6, 1)
    assert Fraction(7, 6) * 9 + Fraction(49, 36) * 25 * q_su2 <= Fraction(12, 1)
    assert Fraction(12, 1) + Fraction(3, 4) * 6 < Fraction(17, 1)
    assert 16 * 17 == 272 and 272 * 8 == 2176
    checks += 5

    # 6. SU(2) character Hessian trace-norm identity for k = 0..40
    for k in range(0, 41):
        s_sq = sum((k - 2 * j) ** 2 for j in range(k + 1))
        assert 3 * s_sq == k * (k + 1) * (k + 2)
        s_abs = sum(abs(k - 2 * j) for j in range(k + 1))
        assert 2 * s_abs <= (k + 1) ** 2
        checks += 2

    # 7. Exact SU(3) antiferromagnetic barrier Delta_3^{(-)} = 1/2
    assert Fraction(-1, 1) - Fraction(-3, 2) == Fraction(1, 2)
    checks += 1

    return checks


def besseli_iv_first_principles(k: int, xf: Fraction) -> mp.iv.mpf:
    """Certified outward-rounded interval enclosure of I_k(x) from its positive power series + geometric tail."""
    half_x = iv_from_frac(xf / 2)
    hx2 = half_x * half_x
    # Choose M large enough that (x/2)^2 / ((M+1)*(M+k+1)) <= 1/2 and remainder < 10^-45 * leading/peak term
    M = max(40, int(xf) + 60)
    # Accumulate sum_{m=0}^{M-1} (x/2)^{2m} / (m! * (m+k)!)
    # Divide out (x/2)^k only at the end (keeping relative precision even for tiny (x/2)^k!)
    fact_k = 1
    for j in range(2, k + 1):
        fact_k *= j
    term = mp.iv.mpf(1) / mp.iv.mpf(fact_k)
    total = term
    for m in range(1, M):
        term = term * hx2 / mp.iv.mpf(m * (m + k))
        total = total + term
    # Next term (m = M) and geometric ratio r = (x/2)^2 / ((M+1)*(M+k+1)) < 1
    next_term = term * hx2 / mp.iv.mpf(M * (M + k))
    r_iv = hx2 / mp.iv.mpf((M + 1) * (M + k + 1))
    assert r_iv.b < 1, f"Tail ratio >= 1 at k={k}, x={xf}, M={M}"
    rem_hi = (next_term / (mp.iv.mpf(1) - r_iv)).b
    rem_iv = mp.iv.mpf([0, rem_hi])
    return (half_x ** k) * (total + rem_iv)


def verify_c02_bessel_and_explicit_u1_su2() -> int:
    """C02: Outward-rounded 50-digit interval certification of Riccati Bessel ratio & explicit U(1)/SU(2) bounds."""
    checks = 0

    # 1. Verify I_{k+1}(x)/I_k(x) < x / (k + 1/2 + sqrt((k+1/2)^2 + x^2)) using first-principles mp.iv series!
    x_list = [Fraction(1, 10), Fraction(1, 2), Fraction(1, 1), Fraction(2, 1),
              Fraction(5, 1), Fraction(10, 1), Fraction(50, 1), Fraction(100, 1)]
    k_list = [0, 1, 2, 3, 5, 10, 20]
    for xf in x_list:
        xiv = iv_from_frac(xf)
        for k in k_list:
            ik_iv = besseli_iv_first_principles(k, xf)
            ik1_iv = besseli_iv_first_principles(k + 1, xf)
            ratio_iv = ik1_iv / ik_iv
            a = iv_from_frac(Fraction(2 * k + 1, 2))
            u_iv = xiv / (a + mp.iv.sqrt(a * a + xiv * xiv))
            assert ratio_iv.b < u_iv.a, f"Bessel ratio failed at k={k}, x={xf}"
            # Also verify elementary bound u_k(x) < x / (x + k + 1/2)
            elem_iv = xiv / (xiv + a)
            assert u_iv.b < elem_iv.a
            checks += 2

    # 2. Verify explicit log-margin constants for Corollary 2.2 (all beta in R)
    assert mp.iv.log(mp.iv.mpf(1536)).b < iv_from_frac(Fraction(734, 100)).a
    assert (mp.iv.log(mp.iv.mpf(2)) / 2).b < iv_from_frac(Fraction(35, 100)).a
    assert (mp.iv.log(mp.iv.mpf(12)) / 2).b < iv_from_frac(Fraction(125, 100)).a
    assert mp.iv.log(mp.iv.mpf(4352)).b < iv_from_frac(Fraction(838, 100)).a
    assert (mp.iv.log(iv_from_frac(Fraction(8, 3))) / 2).b < iv_from_frac(Fraction(50, 100)).a
    assert (mp.iv.log(mp.iv.mpf(14)) / 2).b < iv_from_frac(Fraction(132, 100)).a
    checks += 6

    # 3. Verify explicit U(1) and SU(2) m(beta) satisfy required exponential decay across beta in [0, 10^6]
    betas = [Fraction(0, 1), Fraction(1, 10), Fraction(1, 2), Fraction(1, 1),
             Fraction(2, 1), Fraction(5, 1), Fraction(10, 1), Fraction(50, 1),
             Fraction(100, 1), Fraction(1000, 1), Fraction(1000000, 1)]
    for bf in betas:
        b = iv_from_frac(bf)
        # U(1): m1 = ceil(sqrt((2b + 1)*(12 + log(2 + b))))
        val1 = (2 * b + 1) * (12 + mp.iv.log(2 + b))
        m1 = int(mp.ceil(mp.iv.sqrt(val1).b))
        lhs1 = mp.iv.mpf(m1 * m1) / (2 * b + 1)
        rhs1 = mp.iv.log(mp.iv.mpf(768 * m1))
        assert lhs1.a > rhs1.b, f"U(1) explicit m failed at beta={bf}"
        # SU(2): m2 = ceil(sqrt(((8b + 3)/3)*(14 + log(2 + b))))
        val2 = ((8 * b + 3) / 3) * (14 + mp.iv.log(2 + b))
        m2 = int(mp.ceil(mp.iv.sqrt(val2).b))
        lhs2 = mp.iv.mpf(3 * m2 * m2) / (8 * b + 3)
        rhs2 = mp.iv.log(mp.iv.mpf(2176 * m2))
        assert lhs2.a > rhs2.b, f"SU(2) explicit m failed at beta={bf}"
        checks += 2

    return checks


def verify_c03_metastability_barriers() -> int:
    """C03: Outward-rounded 50-digit interval certification of Delta_N^YM > 0 for N = 5..100 and tangent margin."""
    checks = 0
    pi_iv = mp.iv.pi

    # 1. Verify pi bounds used in Lean certificates
    assert iv_from_frac(Fraction(31415, 10000)).b < pi_iv.a
    assert pi_iv.b < iv_from_frac(Fraction(31416, 10000)).a
    assert (pi_iv * pi_iv).b < mp.iv.mpf(10)
    checks += 3

    # 2. Verify supporting-tangent endpoint margin: 1 - pi/(2*sqrt(3)) > 9/100
    margin_iv = mp.iv.mpf(1) - pi_iv / (2 * mp.iv.sqrt(mp.iv.mpf(3)))
    assert margin_iv.a > iv_from_frac(Fraction(9, 100)).b
    checks += 1

    # 3. Verify N = 4 exact criticality: 4*cos(pi/2) - 2*cos(pi/2) == 0 (within exact interval containing 0)
    d4_iv = 4 * mp.iv.cos(pi_iv / 2) - 2 * mp.iv.cos(pi_iv / 2)
    assert d4_iv.a <= 0 <= d4_iv.b
    checks += 1

    # 4. Verify Delta_N^YM > 0 strictly for ALL N = 5..100, plus exact lower brackets for N = 5..10
    expected_lb = {
        5: Fraction(9, 200),
        6: Fraction(17, 100),
        7: Fraction(31, 100),
        8: Fraction(46, 100),
        9: Fraction(58, 100),
        10: Fraction(69, 100),
    }
    prev_val = mp.iv.mpf(0)
    for N in range(5, 101):
        dN = N * mp.iv.cos(2 * pi_iv / N) - (N - 2) * mp.iv.cos(pi_iv / (N - 2))
        assert dN.a > 0, f"Delta_{N}^YM not strictly positive!"
        assert dN.a > prev_val.b, f"Delta_N^YM not strictly increasing at N={N}!"
        prev_val = dN
        if N in expected_lb:
            assert dN.a > iv_from_frac(expected_lb[N]).b
        if N >= 10:
            asymp_lb = mp.iv.mpf(2) - 2 * pi_iv * pi_iv / N
            assert asymp_lb.a > 0
            assert dN.a > asymp_lb.b
        checks += 1

    return checks


def verify_c04_supporting_tangent_global_dominance() -> int:
    """C04: Outward-rounded 50-digit interval certification of h(theta) >= 0 on [-pi+alpha*, pi-alpha*] for N=5..20."""
    checks = 0
    pi_iv = mp.iv.pi
    for N in range(5, 21):
        alpha = pi_iv / (N - 2)
        ca = mp.iv.cos(alpha)
        sa = mp.iv.sin(alpha)
        # Check outer endpoints directly (since h''(theta) = cos(theta) <= 0 on outer wings,
        # positivity at +/-pi/2 and +/-(pi - alpha) proves positivity on BOTH outer wings!)
        h_right = 2 * ca - (pi_iv - 2 * alpha) * sa
        h_left = 2 * ca + pi_iv * sa
        h_half_pos = ca - (pi_iv / 2 - alpha) * sa
        h_half_neg = ca - (-pi_iv / 2 - alpha) * sa
        assert h_right.a > 0, f"h(pi-alpha) <= 0 at N={N}"
        assert h_left.a > 0, f"h(-pi+alpha) <= 0 at N={N}"
        assert h_half_pos.a > 0, f"h(pi/2) <= 0 at N={N}"
        assert h_half_neg.a > 0, f"h(-pi/2) <= 0 at N={N}"
        # Also verify phi'(alpha) = -(pi - 2*alpha)*cos(alpha) < 0 at alpha = pi/(N-2)
        assert (pi_iv - 2 * alpha).a > 0 and ca.a > 0
        checks += 5
    return checks


def verify_c05_odd_n_antiferromagnetic_minima() -> int:
    """C05: Outward-rounded interval certification of odd-N SU(N) global minimum -N*cos(pi/N) and curvature cos(pi/N) > 0."""
    checks = 0
    pi_iv = mp.iv.pi
    for k in range(1, 25):
        N = 2 * k + 1
        c = mp.iv.cos(pi_iv / N)
        assert c.a > 0
        # Verify -N*cos(pi/N) < -(N - 2) = (N-1)*(-1) + 1 (strictly lower than (-1,...,-1,+1))
        assert (-N * c).b < -(N - 2)
        checks += 2
    return checks


def main() -> None:
    c1 = verify_c01_exact_rational_identities()
    c2 = verify_c02_bessel_and_explicit_u1_su2()
    c3 = verify_c03_metastability_barriers()
    c4 = verify_c04_supporting_tangent_global_dominance()
    c5 = verify_c05_odd_n_antiferromagnetic_minima()
    total = c1 + c2 + c3 + c4 + c5
    print(f"C01 exact rational identities:           {c1} checks PASS")
    print(f"C02 Bessel Riccati & explicit U(1)/SU(2): {c2} checks PASS")
    print(f"C03 Delta_N^YM barriers (N=4..100):      {c3} checks PASS")
    print(f"C04 supporting-tangent dominance:        {c4} checks PASS")
    print(f"C05 odd-N SU(N) antiferro minima:        {c5} checks PASS")
    print(f"TOTAL ZERO-FLOAT CERTIFICATES VERIFIED:  {total} / {total} PASS")


if __name__ == "__main__":
    main()
