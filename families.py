"""Flag f-vectors (alpha(S)) of explicit matroid families.

G_{4,q}: the rank-4 matroid of Bérczi–Coron–Eur–Li (arXiv:2610.17135, Def. 4.12, Prop. 4.13 with
n = 6, m = q^3, b = q^9), flag numbers as transcribed in guoriyue/z123. Operations: direct sum and
truncation act on chains of flats, so flag vectors of the results follow from the parts.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb


def q_multinomial(n, S, q):
    """Number of chains of subspaces U_1 < ... < U_k of F_q^n with dims S (all < n)."""
    out, prev = 1, 0
    for s in S:
        out *= gaussian_binomial(n - prev, s - prev, q)
        prev = s
    return out


def bose_burton(n, w, q):
    """PG(n-1, q) minus the points of a w-dimensional subspace W (w < n), rank n.

    Flats are {0} and the subspaces U not contained in W (U minus W spans U), so a chain of flats
    U_1 < ... < U_k is a chain of subspaces whose bottom U_1 avoids being inside W.
    """

    @lru_cache(None)
    def alpha(S):
        if not S:
            return 1
        inside = gaussian_binomial(w, S[0], q) * q_multinomial(n - S[0], tuple(s - S[0] for s in S[1:]), q)
        return q_multinomial(n, S, q) - inside

    return alpha


def gaussian_binomial(n, k, q):
    if k < 0 or k > n:
        return 0
    num = den = 1
    for i in range(k):
        num *= q ** (n - i) - 1
        den *= q ** (i + 1) - 1
    return num // den


@lru_cache(None)
def gabidulin_flags(q, m, b, n=6):
    """Rank-4 Gabidulin-type family of BCEL (Def. 4.12, Cor. 4.14): PG(n-1, q) truncated to rank 4,
    m auxiliary points, b selected planes in total. Realizable for n = 6, m <= q^3 and b <= m q^6
    (sub-families of the Gabidulin code families keep the intersection condition (27))."""
    N1, N2, N3 = (gaussian_binomial(n, k, q) for k in (1, 2, 3))
    t = q * q + q + 1
    NU = m * N2 - b * t
    if NU < 0 or b > N3:
        raise ValueError("infeasible (m, b)")
    hyper = [  # (number, points on it, lines in it, point<line flags in it)
        (N1 * comb(m, 2) + comb(m, 3), 3, 3, 6),
        (b, t + 1, 2 * t, (q + 3) * t),
        (NU, q + 2, q + 2, 3 * (q + 1)),
        (N3 - b, t, t, (q + 1) * t),
    ]
    return {
        (): 1,
        (1,): N1 + m,
        (2,): N2 + N1 * m + comb(m, 2),
        (3,): sum(h[0] for h in hyper),
        (1, 2): (q + 1) * N2 + 2 * (N1 * m + comb(m, 2)),
        (1, 3): sum(n_ * p for n_, p, _, _ in hyper),
        (2, 3): sum(n_ * l for n_, _, l, _ in hyper),
        (1, 2, 3): sum(n_ * f for n_, _, _, f in hyper),
    }


def g4_flags(q):
    """G_{4,q} of BCEL (n = 6, m = q^3, b = q^9), the base matroid of guoriyue/z123."""
    return gabidulin_flags(q, q**3, q**9)


def coalescence_flags(q, n, k, m, b):
    """Rank-k generalization of the BCEL Gabidulin construction: PG(n-1, q) truncated to rank k, m
    auxiliary points, b selected (k-1)-spaces coalesced with their family's point (k = 4, n = 6 is
    Cor. 4.14; k = 5, n = 8, m = q^4, b = q^16 is the rank-5 dual Chow counterexample of
    1337isnot1337/solved-conjectures). Realizability needs families as in BCEL (27); the flag
    vector itself only uses the counts."""
    N = [gaussian_binomial(n, i, q) for i in range(k)]
    L = gaussian_binomial(k - 1, k - 2, q)  # (k-2)-spaces inside a selected (k-1)-space
    if b > N[k - 1] or N[k - 2] * m - b * L < 0:
        raise ValueError("infeasible (m, b)")

    @lru_cache(None)
    def a(d, t, S):  # flags of proper flats in P_d(q) ⊕ U_{t,t}
        if not S:
            return 1
        v = S[-1]
        return sum(gaussian_binomial(d, i, q) * comb(t, v - i) * a(i, v - i, S[:-1])
                   for i in range(max(0, v - t), min(d, v) + 1))

    hyper = [(k - 1, 0, N[k - 1] - b), (k - 1, 1, b), (k - 2, 1, N[k - 2] * m - b * L)]
    hyper += [(k - 1 - j, j, N[k - 1 - j] * comb(m, j)) for j in range(2, k)]

    @lru_cache(None)
    def alpha(S):
        if not S:
            return 1
        v = S[-1]
        if v < k - 1:
            return sum(N[i] * comb(m, v - i) * a(i, v - i, S[:-1]) for i in range(v + 1))
        return sum(c * a(d, t, S[:-1]) for d, t, c in hyper)

    return alpha


@lru_cache(None)
def affine_flags(q, m):
    """Rank-4 affine family of BCEL (Cor. 4.11): AG(4, q) truncated, m spreads with auxiliary points.
    m = (q^2+1)/2 (odd q) and m = q^2+q+1 are the paper's realizations; fewer spreads also work."""
    N1, N2, N3 = q**4, q**3 * (q**3 + q * q + q + 1), q * q * (q * q + 1) * (q * q + q + 1)
    A = m * q * q * (q * q + 1)  # enlarged planes
    if A > N3:
        raise ValueError("infeasible m")
    return {
        (): 1,
        (1,): N1 + m,
        (2,): N2 + N1 * m + comb(m, 2),
        (3,): N3 + N1 * comb(m, 2) + comb(m, 3),
        (1, 2): q * N2 + 2 * N1 * m + 2 * comb(m, 2),
        (1, 3): q * q * N3 + m * q * q * (q * q + 1) + 3 * N1 * comb(m, 2) + 3 * comb(m, 3),
        (2, 3): (q * q + q) * N3 + m * q**4 * (q * q + 1) + 3 * N1 * comb(m, 2) + 3 * comb(m, 3),
        (1, 2, 3): q * (q * q + q) * N3 + 2 * m * q**4 * (q * q + 1) + 6 * N1 * comb(m, 2) + 6 * comb(m, 3),
    }


def projective_family(q, N):
    """Rank-7 projective family C(q, N) of BCEL (Def. 4.15, Prop. 4.16), 4 <= N <= q^3."""

    @lru_cache(None)
    def a(d, n, S):  # flags of proper flats in P_d(q) ⊕ U_{n,n}
        if not S:
            return 1
        s = S[-1]
        return sum(gaussian_binomial(d, x, q) * comb(n, s - x) * a(x, s - x, S[:-1])
                   for x in range(max(0, s - n), min(d, s) + 1))

    c = q**6 * comb(N, 4)

    @lru_cache(None)
    def alpha(S):
        if S and S[-1] == 6:
            T = S[:-1]
            return a(6, N, S) + c * (a(3, 4, T) - a(3, 4, S))
        return a(6, N, S)

    return alpha


def from_table(flags):
    return lambda S: flags[tuple(S)]


def direct_sum(alpha1, r1, alpha2, r2):
    """Flag vector of M1 ⊕ M2 (rank r1 + r2): a chain of flats F'_j ⊔ F''_j is a pair of multichains
    (equal ranks in a multichain mean equal flats, so each is counted by alpha of its distinct ranks)."""
    r = r1 + r2

    @lru_cache(None)
    def alpha(S):
        total = 0
        for left in combinations_with_replacement(range(r1 + 1), len(S)):
            right = tuple(s - i for s, i in zip(S, left))
            if any(x < 0 or x > r2 for x in right) or any(right[j] > right[j + 1] for j in range(len(right) - 1)):
                continue
            a = tuple(sorted({x for x in left if 0 < x < r1}))
            b = tuple(sorted({x for x in right if 0 < x < r2}))
            total += alpha1(a) * alpha2(b)
        return total

    return alpha, r


def truncation(alpha, r, k=1):
    """Flag vector of the k-fold truncation: drop flats of rank r-k .. r-1."""
    return (lambda S: alpha(S) if all(s < r - k for s in S) else 0), r - k


def truncated_double(q):
    """M_q = T(G_{4,q} ⊕ G_{4,q}), rank 7 (the matroid of guoriyue/z123)."""
    g = from_table(g4_flags(q))
    alpha, r = direct_sum(g, 4, g, 4)
    alpha, r = truncation(alpha, r)
    return alpha
