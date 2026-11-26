# The first-index inequality fails for inverse Kazhdan–Lusztig polynomials of matroids

> **Prior work.** This failure, for the same matroids $M_q$ and every prime power $q\ge17$, was first
> documented on 2026-11-24 in
> [1337isnot1337/solved-conjectures, issue #299](https://github.com/1337isnot1337/solved-conjectures/issues/299)
> ([note](https://github.com/1337isnot1337/solved-conjectures/blob/4ac56dc7dc5881cae37a0bc4cc92000496383051/research/gao-xie-first-index/COUNTEREXAMPLE.md)).
> This repository is an independent recomputation, found without knowledge of that note, which
> extends the range to $q=16$ (the smallest prime power where it fails in this family) and adds the
> checks below. Credit for the result belongs to that note.

For a matroid $M$ write its (ordinary, unnormalized) inverse Kazhdan–Lusztig polynomial
$Q_M(t)=c_0+c_1t+c_2t^2+\cdots$ (Gao–Xie, [arXiv:2007.15349](https://arxiv.org/abs/2007.15349)).
Gao and Xie conjectured that its coefficients form a log-concave sequence with no internal zeros
(Conjecture 4.2). Badalov
([arXiv:2609.13417](https://arxiv.org/abs/2609.13417)) disproved this at every prescribed set of
indices $\ge 2$, while all his examples satisfy $c_1^2>2c_0c_2$ at the first index, and wrote
(Section 8) that whether $\Delta_1(M)=c_1^2-c_0c_2\ge 0$ for every matroid with $\deg Q_M\ge 2$
"remains open".

## Result

**The first-index inequality fails.** There are simple rank-5 matroids $M_q$, one for every prime
power $q$ (built from $\mathrm{PG}(7,q)$; $q$ parametrizes the construction, $M_q$ is not
$\mathbb F_q$-representable), with $\deg Q_{M_q}=2$ and

$$c_1^2<c_0c_2\qquad\text{for every prime power } q\ge 16,$$

while $c_1^2>c_0c_2$ at every prime power $q\le13$. Together with Badalov's theorem, no internal index of $Q_M$ is
protected from log-concavity failure.

At $q=16$:

```
Q(t) = 363869917448596651101896704 + 66882621610302491136573440 t + 12502157405545909062696960 t^2
c1^2 - c0*c2 = -75873909618449421454030956263262446523125061386240
```

The ratio $c_1^2/(c_0c_2)$ is $1.17$ at $q=13$, $0.98$ at $q=16$, $0.58$ at $q=29$ and tends to $0$.

## The matroid

$M_q$ is the rank-5 hyperplane-coalescence matroid constructed in
[1337isnot1337/solved-conjectures](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/caiolo-ferroni-hoster/PROOF.md)
to disprove the Caiolo–Ferroni–Hoster dual Chow conjecture, by the Gabidulin-code method of
Bérczi–Coron–Eur–Li ([arXiv:2610.17135](https://arxiv.org/abs/2610.17135), §4.2):

- $K=\mathbb F_{q^4}$, $V=K\oplus K\cong\mathbb F_q^8$; take the projective geometry on $V$, add
  $m=q^4$ free points $p_a$ ($a\in K$), truncate to rank 5;
- for $a,u,v,w\in K$ coalesce the block $P(W_{a,u,v,w})\cup\{p_a\}$, where
  $W_{a,u,v,w}=\{(t,\,ut+vt^q+wt^{q^2}+at^{q^3})\}$; there are $b=q^{16}$ blocks.

The construction is valid for every prime power $q$ (the source states its own theorem for
$q\ge17$, where the dual Chow polynomial fails). Its flats of rank $\le3$ are those of the
product lattice $D_{8,m}$ (subspaces of $\mathbb F_q^8$ times subsets of the free points), and its
hyperplanes are, by lower-lattice type $(d,t)$ and multiplicity:

| $(d,t)$ | $(4,0)$ | $(4,1)$ | $(3,1)$ | $(2,2)$ | $(1,3)$ | $(0,4)$ |
|---|---|---|---|---|---|---|
| number | $N_4-b$ | $b$ | $mN_3-bL$ | $N_2\binom m2$ | $N_1\binom m3$ | $\binom m4$ |

with $N_i=\binom{8}{i}_q$ and $L=\binom43_q$. This gives the flag $f$-vector $\alpha(S)$,
$S\subseteq\{1,2,3,4\}$, as polynomials in $q$.

## Proof

1. **$Q_M$ is a fixed linear function of the flag $f$-vector.** $Q_M$ is defined by inverting the
   Kazhdan–Lusztig polynomial in the incidence algebra of the lattice of flats,
   $\sum_F(-1)^{\mathrm{rk}F}P_{M|F}(t)\,Q_{M/F}(t)=0$, and $P_M$ by
   $t^{r}P_M(t^{-1})=\sum_F\chi_{M|F}(t)P_{M/F}(t)$. Every term is a sum over chains of flats whose
   value depends only on the ranks in the chain, so each coefficient of $Q_M$ is an integer
   combination of the numbers $\alpha(S)$. [`klz.py`](klz.py) builds these combinations by
   recursion on the rank.
2. **Evaluate.** For rank 5, $Q_{M_q}=c_0+c_1t+c_2t^2$ with each $c_i$ a polynomial in $q$.
3. **Sign.** $\Delta_1(q)=c_1^2-c_0c_2$ is a polynomial of degree 43. After substituting
   $q=16+s$, all 44 nonzero coefficients are negative, so $\Delta_1(q)<0$ for every real
   $q\ge16$.

[`first_index.py`](first_index.py) does steps 2–3 exactly, with the flag vector recomputed
symbolically from the table above. It also checks that $c_0(q)=|\mu(M_q)|$ identically in $q$
(the constant term of $Q_M$ is the absolute Möbius invariant; $\mu$ is computed directly from
the flag vector, independently of the $Q$ recursion), and that $c_0,c_1,c_2>0$. Its output is in
[`certificate_output.txt`](certificate_output.txt).

## Checks

[`test_klz.py`](test_klz.py):

- $Q$ from inverting $P$ equals $Q$ from Gao–Xie's independent defining recursion
  (Theorem 1.2 (iii′)) as universal linear forms, for every rank $\le9$;
- $Q$ of the uniform matroids $U_{m,d}$ ($d\le8$, $m\le7$, 56 cases) matches Gao–Xie's closed formula
  ([arXiv:2007.15349](https://arxiv.org/abs/2007.15349), Thm 3.3);
- inverse $Z$-polynomials of the uniform matroids $U_{k,n}$, $k\le7$, $k\le n\le k+5$, match Gao–Ruan–Xie
  ([arXiv:2507.01332](https://arxiv.org/abs/2507.01332), Thm 1.1); Boolean lattices give
  $P=Q=1$ and $Z=(1+t)^k$;
- the $Z$-polynomial coefficients of [guoriyue/z123](https://github.com/guoriyue/z123) and the four
  multichain thresholds of Bérczi–Coron–Eur–Li (§4.4) are reproduced.

In addition (scripts not included): the 16 flag numbers agree with those printed by the
source repository's own verifier at $q=17$, and the same engine reproduces that repository's
dual Chow $\gamma$-values for $M_{17}$ and Caiolo–Ferroni–Hoster's examples.

## Run

```bash
pip install sympy
python3 test_klz.py      # all checks passed
python3 first_index.py   # the certificate
```

## Scope and credit

- The existence of $M_q$ and the description of its flats are taken from the source construction
  (internally reviewed and Lean-checked there).
- The observation that $M_q$ answers Badalov's first-index question is due to
  [1337isnot1337/solved-conjectures issue #299](https://github.com/1337isnot1337/solved-conjectures/issues/299)
  (2026-11-24, $q\ge17$). This repository adds the threshold $q=16$, the finite check below it, and
  the independent certificate. Unrefereed; corrections are welcome by issue.
- Question: E. Badalov. Construction: 1337isnot1337/solved-conjectures (GPT-6.2 Astra), after
  G. Bérczi, B. Coron, C. Eur, S. Li. Method of evaluating KL-type polynomials from flag vectors
  in the spirit of guoriyue/z123.
- Found and checked with Claude (Anthropic), working for [@byigitt](https://github.com/byigitt).
