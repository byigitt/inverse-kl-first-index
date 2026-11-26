"""Certificate: the first-index inequality c1^2 >= c0 c2 fails for ordinary inverse Kazhdan–Lusztig
polynomials of matroids (open per Badalov, arXiv:2609.13417, Section 8).

Prior work: the same failure, for the same matroids and every prime power q >= 17, was first documented
in 1337isnot1337/solved-conjectures (issue #299, research/gao-xie-first-index, 2026-11-24). This script
is an independent recomputation that extends the range to q = 16.

Matroid: M_q, the simple rank-5 hyperplane-coalescence matroid built from PG(7, q) (truncated to rank 5,
m = q^4 free points, b = q^16 coalesced Gabidulin graph blocks; q parametrizes the construction, M_q is
not F_q-representable), constructed for every prime power q in 1337isnot1337/solved-conjectures,
results/caiolo-ferroni-hoster/PROOF.md.

This script is self-contained apart from klz.Q (the universal linear forms of Q in the flag f-vector,
checked against two independent definitions in test_klz.py). The flag vector is recomputed here
symbolically in q, independently of families.py. It prints Delta1(q) = c1^2 - c0 c2 as a polynomial,
proves Delta1(q) < 0 for all real q >= 16 (all coefficients of Delta1(16 + s) negative), checks
Delta1 > 0 at every prime power below 16, and evaluates the exact integers at q = 16.
"""
from itertools import combinations

import sympy as sp

from klz import Q, evaluate, mu

q = sp.Symbol("q", positive=True)
m, b = q**4, q**16


def gauss(n, k):
    if k < 0 or k > n:
        return sp.Integer(0)
    return sp.cancel(sp.prod([(q ** (n - i) - 1) / (q ** (i + 1) - 1) for i in range(k)]))


def binom_m(j):  # C(m, j) as a polynomial in q
    return sp.expand(sp.prod([m - i for i in range(j)]) / sp.factorial(j))


A_cache = {}


def A(d, t, S):  # flags in the subspace lattice of F_q^d times the Boolean lattice on t points
    key = (d, t, S)
    if key not in A_cache:
        if not S:
            A_cache[key] = sp.Integer(1)
        else:
            s = S[-1]
            A_cache[key] = sp.expand(sum((gauss(d, i) * sp.binomial(t, s - i) * A(i, s - i, S[:-1])
                                          for i in range(max(0, s - t), min(d, s) + 1)), sp.Integer(0)))
    return A_cache[key]


N = [gauss(8, i) for i in range(5)]
L = gauss(4, 3)
HYPERPLANES = [(4, 0, N[4] - b), (4, 1, b), (3, 1, N[3] * m - b * L),
               (2, 2, N[2] * binom_m(2)), (1, 3, N[1] * binom_m(3)), (0, 4, binom_m(4))]

alpha_cache = {}


def alpha(S):
    S = tuple(S)
    if S not in alpha_cache:
        if not S:
            v = sp.Integer(1)
        elif S[-1] < 4:
            v = sum((N[i] * binom_m(S[-1] - i) * A(i, S[-1] - i, S[:-1]) for i in range(S[-1] + 1)), sp.Integer(0))
        else:
            v = sum((c * A(d, t, S[:-1]) for d, t, c in HYPERPLANES), sp.Integer(0))
        alpha_cache[S] = sp.expand(v)
    return alpha_cache[S]


def main():
    c0, c1, c2 = (sp.expand(x) for x in evaluate(Q(5), alpha))
    delta = sp.Poly(sp.expand(c1**2 - c0 * c2), q)
    print("deg Q = 2;  Delta1(q) = c1^2 - c0 c2 has degree", delta.degree(), "in q")
    shifted = sp.Poly(delta.as_expr().subs(q, q + 16), q)
    coeffs = shifted.all_coeffs()
    assert all(c < 0 for c in coeffs if c != 0), "sign certificate failed"
    print(f"Delta1(16 + s): all {sum(1 for c in coeffs if c)} nonzero coefficients negative "
          "=> Delta1(q) < 0 for every real q >= 16")
    for qq in (13, 16):
        vals = [int(x.subs(q, qq)) for x in (c0, c1, c2)]
        d = vals[1] ** 2 - vals[0] * vals[2]
        print(f"q = {qq}: Q = {vals[0]} + {vals[1]} t + {vals[2]} t^2;  Delta1 = {d}")
    small = [2, 3, 4, 5, 7, 8, 9, 11, 13]  # every prime power below 16
    assert all(int(delta.as_expr().subs(q, qq)) > 0 for qq in small)
    print("check: Delta1 > 0 at every prime power q < 16, so q = 16 is the smallest failure in this family")
    # sanity checks: positive coefficients (BHMPW nonnegativity), and c0 = |mu(M)|, the constant
    # term of Q being the absolute Moebius invariant (independent of the Q recursion)
    assert all(int(x.subs(q, 16)) > 0 for x in (c0, c1, c2))
    m = sp.expand(evaluate(mu(5), alpha)[0])
    assert sp.expand(c0 + m) == 0, "c0 != |mu(M)|"
    print("check: c0(q) = -mu(M_q) = |mu(M_q)| identically in q")
    print("first-index inequality fails for M_q, q a prime power >= 16 (smallest: q = 16)")


if __name__ == "__main__":
    main()
