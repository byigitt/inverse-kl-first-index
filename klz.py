"""Kazhdan–Lusztig-type polynomials of a matroid from its flag f-vector.

For a rank-r matroid M let alpha(S), S ⊆ {1..r-1}, count chains of flats with rank set S.
P_M (Kazhdan–Lusztig), Q_M (inverse KL), Z_M and Y_M (inverse Z) are sums over chains of flats,
so each coefficient is a fixed integer linear form in alpha. This module builds those forms by
recursion on the rank ("poly-forms": dict (degree, S) -> int, S a sorted tuple of ranks) and
evaluates them on any alpha.

    t^r P(1/t) = sum_F chi_{M|F}(t) P_{M/F}(t),         deg P < r/2
    sum_F (-1)^{rk F} P_{M|F}(t) Q_{M/F}(t) = 0          (r >= 1)
    Z(t) = sum_F t^{rk F} P_{M/F}(t)
    Y(t) = (-1)^r sum_F (-1)^{rk F} Q_{M|F}(t) t^{r - rk F} mu_{M/F}

A sum over flats F of rank f of X(M|F) * W(M/F) is the "convolution" of the forms: a chain below
F, the rank f, and a chain above F (ranks shifted by f) concatenate into one chain of M.
"""
from functools import lru_cache
from itertools import combinations


def conv(X, W, f, r):
    """sum over flats F of rank f of X(M|F) * W(M/F), for X of rank f and W of rank r - f."""
    out = {}
    for (d1, A), x in X.items():
        for (d2, T), w in W.items():
            S = A + ((f,) if 0 < f < r else ()) + tuple(f + s for s in T)
            key = (d1 + d2, S)
            out[key] = out.get(key, 0) + x * w
    return {k: v for k, v in out.items() if v}


def add(*forms, sign=1):
    out = {}
    for i, F in enumerate(forms):
        s = sign if i else 1
        for k, v in F.items():
            out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v}


def scale(F, c=1, shift=0):
    return {(d + shift, S): c * v for (d, S), v in F.items()}


UNIT = {(0, ()): 1}  # the constant 1 on an interval of any rank (counts each flat once)


@lru_cache(None)
def mu(k):
    """Moebius invariant mu(bottom, top) of a rank-k lattice: sum over chains of (-1)^length."""
    if k == 0:
        return UNIT
    out = {}
    for j in range(k):
        for A in combinations(range(1, k), j):
            out[(0, A)] = (-1) ** (j + 1)
    return out


@lru_cache(None)
def chi(k):
    """Characteristic polynomial: sum_G mu(0, G) t^{k - rk G}."""
    return add(*[conv(mu(g), scale(UNIT, shift=k - g), g, k) for g in range(k + 1)])


@lru_cache(None)
def P(r):
    if r == 0:
        return UNIT
    rhs = add(*[conv(chi(f), P(r - f), f, r) for f in range(1, r + 1)])
    return {(d, S): -v for (d, S), v in rhs.items() if 2 * d < r}


@lru_cache(None)
def Q(r):
    if r == 0:
        return UNIT
    return scale(add(*[scale(conv(P(f), Q(r - f), f, r), (-1) ** f) for f in range(1, r + 1)]), -1)


@lru_cache(None)
def Z(r):
    return add(*[conv(scale(UNIT, shift=f), P(r - f), f, r) for f in range(r + 1)])


@lru_cache(None)
def Y(r):
    terms = [scale(conv(Q(f), scale(mu(r - f), shift=r - f), f, r), (-1) ** f) for f in range(r + 1)]
    return scale(add(*terms), (-1) ** r)


def evaluate(form, alpha):
    """Coefficient list of the polynomial form on a lattice with flag numbers alpha(S)."""
    coeffs = {}
    for (d, S), v in form.items():
        coeffs[d] = coeffs.get(d, 0) + v * alpha(S)
    out = [coeffs.get(i, 0) for i in range(max(coeffs, default=0) + 1)]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def log_concavity_failures(c):
    """Indices i with c_i^2 < c_{i-1} c_{i+1} (on the support, nonnegative coefficients)."""
    return [i for i in range(1, len(c) - 1) if c[i] * c[i] < c[i - 1] * c[i + 1]]


def is_unimodal(c):
    i = 0
    while i + 1 < len(c) and c[i] <= c[i + 1]:
        i += 1
    while i + 1 < len(c) and c[i] >= c[i + 1]:
        i += 1
    return i == len(c) - 1
