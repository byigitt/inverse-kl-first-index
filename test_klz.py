"""Checks of klz.py against closed formulas: uniform matroids (Gao–Ruan–Xie Thm 1.1 for Y, Boolean
lattice P = Q = 1) and the published Z coefficients of T(G_{4,27} + G_{4,27}) (guoriyue/z123)."""
from math import comb, factorial

import families
from klz import P, Q, Y, Z, evaluate


def multinomial_chain_count(n, S):
    """Chains of subsets of [n] with sizes S (all sizes < n): n! / (s1! (s2-s1)! ... (n-sk)!)."""
    out, prev = factorial(n), 0
    for s in S:
        out //= factorial(s - prev)
        prev = s
    return out // factorial(n - prev)


def uniform_alpha(k, n):
    return lambda S: multinomial_chain_count(n, S)  # flats of U_{k,n}: subsets of size < k, and E


def y_uniform(k, n):
    c = [0] * (k + 1)
    for i in range(k // 2 + 1):
        c[i] += comb(n, i) * comb(n - i - 1, n - k)
    for i in range((k - 1) // 2 + 1):
        c[k - i] += comb(n, i) * comb(n - i - 1, n - k)
    return c


def test_uniform():
    for k in range(1, 8):
        for n in range(k, k + 6):
            got = evaluate(Y(k), uniform_alpha(k, n))
            assert got == y_uniform(k, n), (k, n, got, y_uniform(k, n))
        # Boolean lattice (U_{k,k}): P = Q = 1, Z = (1+t)^k
        assert evaluate(P(k), uniform_alpha(k, k)) == [1]
        assert evaluate(Q(k), uniform_alpha(k, k)) == [1]
        assert evaluate(Z(k), uniform_alpha(k, k)) == [comb(k, i) for i in range(k + 1)]


def test_published_z123():
    """Values printed by guoriyue/z123 (z123.py 27)."""
    z = evaluate(Z(7), families.truncated_double(27))
    assert z[1:4] == [8431544402365682340068164569237, 514110463898890370094084334091774,
                      34980380235456818779149506079944992], z[:4]
    assert z == z[::-1] and len(z) == 8  # palindromic of degree 7


def multichain_defect(alpha, r):
    """D = Z(3)^2 - Z(2) Z(4) from zeta values Z(k) (multichain counts), BCEL eq. (28)."""
    from itertools import combinations
    c = [sum(alpha(S) for S in combinations(range(1, r), j)) for j in range(4)]
    z2, z3, z4 = 2 + c[1], 3 + 3 * c[1] + c[2], 4 + 6 * c[1] + 4 * c[2] + c[3]
    return z3 * z3 - z2 * z4


def test_bcel_thresholds():
    """Sign changes of D(q) reported in BCEL Section 4.4 (a)-(d)."""
    aff = lambda q, m: families.from_table(families.affine_flags(q, m))
    gab = lambda q: families.from_table(families.g4_flags(q))
    assert multichain_defect(aff(89, (89 * 89 + 1) // 2), 4) > 0 > multichain_defect(aff(97, (97 * 97 + 1) // 2), 4)
    assert multichain_defect(aff(79, 79 * 79 + 80), 4) > 0 > multichain_defect(aff(81, 81 * 81 + 82), 4)
    assert multichain_defect(gab(79), 4) > 0 > multichain_defect(gab(81), 4)
    proj = lambda q: families.projective_family(q, q**3)
    assert multichain_defect(proj(139), 7) > 0 > multichain_defect(proj(149), 7)


def test_q_two_definitions():
    """Q from P-inversion equals Q from Gao–Xie Thm 1.2 (iii'), as universal linear forms:
    t^r (-1)^r Q(1/t) = sum_F (-1)^{rk F} Q_{M|F}(t) t^{r - rk F} chi_{M/F}(1/t), deg Q < r/2."""
    from functools import lru_cache
    from klz import UNIT, add, chi, conv, scale

    def rev_chi(k):  # t^k chi_k(1/t)
        return {(k - d, S): v for (d, S), v in chi(k).items()}

    @lru_cache(None)
    def q_alt(r):
        if r == 0:
            return UNIT
        rhs = add(*[scale(conv(q_alt(f), rev_chi(r - f), f, r), (-1) ** f) for f in range(r)])
        return {(d, S): (-1) ** (r + 1) * v for (d, S), v in rhs.items() if 2 * d < r}

    for r in range(1, 10):
        assert q_alt(r) == Q(r), r


def test_q_uniform_gao_xie():
    """Q of uniform matroids against Gao–Xie's closed formula (arXiv:2007.15349, Thm 3.3):
    for U_{m,d} (rank d on m + d elements), c_j = m(d-2j) / ((m+j)(m+d-j)) * C(m+d, d) C(d, j)."""
    from fractions import Fraction
    for d in range(1, 9):
        for m in range(1, 8):
            want = [int(Fraction(m * (d - 2 * j), (m + j) * (m + d - j)) * comb(m + d, d) * comb(d, j))
                    for j in range((d - 1) // 2 + 1)]
            assert evaluate(Q(d), uniform_alpha(d, m + d)) == want, (d, m)


if __name__ == "__main__":
    test_uniform()
    test_published_z123()
    test_bcel_thresholds()
    test_q_two_definitions()
    test_q_uniform_gao_xie()
    print("all checks passed")
