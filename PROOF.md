# Erdős problem 1131: the unique optimal nodes for n = 8, 9, 10, and a short proof for n = 5, 6, 7

**Problem.** For distinct x_1,…,x_n ∈ [−1,1] let l_k(t) = ∏_{i≠k}(t−x_i)/(x_k−x_i). What is the minimal value of
I(x_1,…,x_n) = ∫_{−1}^{1} ∑_k l_k(t)² dt? (The second part of the problem, whether min I = 2 − (1+o(1))/n, has been answered in the negative by others, see below; it is not treated here.)

**What is new.** To our knowledge, as of 27 December 2026: the cases n = 8 (without assuming symmetry), n = 9 and n = 10. The cases n = 5, 6, 7, and n = 8 among symmetric systems, are due to S. Schubr (December 2026, see below); for them this is an
independent and shorter proof by another method.

**Theorem.** Let 5 ≤ n ≤ 10. Up to order, exactly one system x* of n distinct nodes in [−1,1] minimises I. It contains −1 and 1 and is symmetric
about 0. Its positive interior nodes and the value I* = I(x*) are, truncated to the digits shown (0 is also a node for odd n):

| n | positive interior nodes of x* | I* | n(2−I*) |
|---|---|---|---|
| 5 | 0.63632601644723 | 1.772609339953721 | 1.13695 |
| 6 | 0.27651864657281, 0.74857483216980 | 1.812367304686622 | 1.12579 |
| 7 | 0.45686603528986, 0.81612671863654 | 1.840164792315455 | 1.11884 |
| 8 | 0.20406229544089, 0.57901451011065, 0.85980693661518 | 1.860727826822341 | 1.11417 |
| 9 | 0.35514962402944, 0.66490232759339, 0.88963272219559 | 1.876570775568593 | 1.11086 |
| 10 | 0.16180520903463, 0.46873165269893, 0.72732216446096, 0.91088418769135 | 1.889159042758883 | 1.10840 |

For n = 5 the nodes are 0, ±√y, ±1, where y is the only root in (0,1) of 3y⁴ + 33y³ − 39y² + 25y − 6 = 0, and I* is a root of
8751645 L⁴ − 50407623 L³ + 107959446 L² − 102007584 L + 35949952 = 0. For n = 6 the number a² + b² (a, b the positive interior nodes) has degree 20
over ℚ.

The proof is computer-assisted. Sections 1–2 are by hand; Section 3 is an interval computation; Section 4 is a finite list of inequalities between
rational numbers (99 polynomial kernels in all), checked exactly.

**Known before.**
- n = 2, 3: Howe, Huffman, Kohlmeyer, Kruer ([repository and paper](https://github.com/Ghuffy1/erdos-1131-exact-minimum), Section 8). The same paper proves, for every n, that min I is
  a specified root of a polynomial built from a rational matrix of order (2n(n−1)+1)^{n−1} (41⁴ for n = 5). It prints no value for n ≥ 4 and makes no statement on uniqueness or symmetry of the minimiser for n ≥ 4.
- n = 4, with uniqueness: P. White ([certificate](https://raw.githubusercontent.com/pw/erdosproblemaday-verification/fc14c82ce5ab736fefe3cb6c79bebc54cde77e1c/1131/n4-exact/README.md), [text](https://erdosproblemaday.com/day/1131-exact-four-node-minimum)). Used here as a test case.
- **n = 5, 6, 7, with uniqueness:** S. Schubr, "Exact five-, six- and seven-node minimizers, and symmetric eight-node minimizers, in Erdős's interpolation problem 1131", [doi:10.5281/zenodo.24800873](https://doi.org/10.5281/zenodo.24800873) (first edition, n = 5, 6: 3 December 2026; n = 7 and symmetric n = 8 added
  on 16–17 December). For n = 8 that paper proves that the minimiser among symmetric systems is unique, gives its value, and shows that it is a strict local minimum among all systems. Its values agree with the table. Its method is different: Bernstein subdivision of the
  condition I ≤ T and an interval Hessian. Our proof was found without knowing that paper, which we located afterwards; we read the statements of edition 4 and did not check its proofs.
- Numerics: Brutman and Toledano (1997, doi:10.1016/S0898-1221(97)00232-0, paper not opened by us) computed the minima for n = 3,…,100. According to the [review](https://portal.mardi4nfdi.de/wiki/Item:Q1130408) their results
  "suggest that the solution of the problem (1) is unique, the optimal nodes are symmetric on [-1,1], and include the end points". This is now proved for n ≤ 10: n ≤ 4 and n = 5, 6, 7 by the authors above, n = 8, 9, 10 here. The [README of plasma-ai/erdos-1131](https://github.com/plasma-ai/erdos-1131) mentions
  a forum post by mzn (14 August 2026), not opened by us. According to Schubr it gives certified brackets for min I, n ≤ 5, and upper bounds from explicit rational nodes up to n = 10.
- A. Henriksson, "An algebraic formula for the minimum integrated sum of squared cardinal polynomials", [doi:10.5281/zenodo.24967692](https://doi.org/10.5281/zenodo.24967692) (8 December 2026, marked as an AI-generated draft): min I for every n expressed through the real roots of three univariate polynomials, by a finite procedure with matrices of order up to (2n−1)^n. It gives numerical values for n ≤ 4, and no value and no uniqueness statement for n ≥ 5. Read by us (statements and small cases, not the proof) after this result had been submitted.
- Asymptotics: min I = 2 − (c+o(1))/n with c = Γ(1/4)⁴/(16π²) = 1.0942…, Yi, Gill, Bu, [arXiv:2612.04889](https://arxiv.org/abs/2612.04889), and other 2026 work listed in the README above.
  That paper also evaluates I exactly at explicit Jacobi–Lobatto nodes for n = 3,…,8 (for n = 5: 718/405 = 1.77283…), which are upper bounds, slightly above the minima for n ≥ 4.
- Lemma 2 and most of Lemma 3 are not new. The inequality of Lemma 2 is the Cauchy–Schwarz step in the proof of Lemma 7.1 of arXiv:2612.04889; its Proposition 8.1 has the kernel Z° built from a system x° (their h is our H°), the identities (i) and (ii), and I(x) ≥ 2I(x°) − ∑h(x_k), which contains the inequality in (iii).
  Their Lemma 8.5(b) also gives the exact remainder, from which TTᵀ = 1 follows in the equality case. What we did not find there is the conclusion that the two systems are then equal, the region N of Section 3 and the covering of the rest by finitely many kernels. That a minimiser exists and contains ±1 was proved by Howe et al. for all n (White for n = 4); a short proof is included.

## 1. Existence and end points

Let p = (p_0,…,p_{n−1}) be the Legendre polynomials normalised in L²(−1,1), V = (p_j(x_k))_{k,j}, G = VᵀV. The coefficient vectors of the l_k are the columns of V⁻¹, so I(x) = tr G(x)⁻¹.

**Lemma 1.** For n ≥ 2 a minimiser exists. If min I < 2, every minimiser contains −1 and 1.
*Proof.* G is continuous on [−1,1]ⁿ and singular exactly when two nodes coincide, so I → ∞ there and the minimum is attained. Let x be a minimiser with smallest node a, largest node b, and suppose L = b − a < 2. Put S = ∑l_k²,
A = ∫_a^b S. For t > b all factors (t−x_i)/(b−x_i) of the last fundamental polynomial are > 1, so S(t) > 1; likewise for t < a. Hence I(x) > A + (2 − L). The affine image y of x with extreme nodes ±1 has I(y) = 2A/L. As I(x) ≤ I(y),
2 − L < A(2 − L)/L, so A > L and I(x) > 2, a contradiction. ∎

The values I* < 2 of the table show that the hypothesis holds. From now on −1 = x_1 < x_2 < … < x_n = 1.

## 2. Kernels

**Lemma 2.** Let Z(t,s) be a real polynomial of degree < n in each variable, H(t) = ∫_{−1}^1 Z(t,s)² ds, τ = ∫_{−1}^1 Z(s,s) ds. For all distinct real nodes x_1,…,x_n: τ² ≤ I(x)·∑_k H(x_k).
*Proof.* Interpolation in t gives Z(t,s) = ∑_k l_k(t) Z(x_k,s). Put t = s, integrate, and apply Cauchy–Schwarz to ∑_k∫ l_k(s) Z(x_k,s) ds. ∎

**Lemma 3.** Let x° be a system of n ≥ 2 distinct nodes with fundamental polynomials l°_k, and let Z°(t,s) = ∑_k l°_k(t) l°_k(s), H°(t) = ∫Z°(t,s)² ds. Then
 (i) τ = I(x°), H°(x°_k) = ∫(l°_k)², so ∑_k H°(x°_k) = I(x°);
 (ii) ∂I/∂x_k (x°) = −H°′(x°_k);
 (iii) if ∑_k H°(x_k) ≤ I(x°), then I(x) ≥ I(x°), with equality only if x and x° are the same set.
*Proof.* (i) is clear since l°_j(x°_k) = δ_jk. By Lemma 2, I(x) − I(x°)²/∑H°(x_k) ≥ 0 for all x, with equality at x°; the gradient at x° is therefore 0, which is (ii), and the inequality in (iii) follows. Let equality hold in (iii). Then equality holds in
Cauchy–Schwarz, so Z°(x_k,·) = c·l_k for all k, and τ = c·I(x) gives c = 1. Evaluating ∑_j l°_j(x_k) l°_j(s) = l_k(s) at s = x_m shows that T = (l°_j(x_k))_{k,j} satisfies TTᵀ = 1, hence TᵀT = 1. For polynomials p, q of degree < n, p = ∑p(x°_i) l°_i
gives ∑_k p(x_k)q(x_k) = ∑_i p(x°_i)q(x°_i). So the power sums of orders 1,…,2n−2 of the two systems agree; as n ≤ 2n−2, Newton's identities show that the systems are equal. ∎

## 3. The region around the candidate

Let h = ⌈n/2⌉. For rational numbers r_2 < … < r_{h−1} < 0 and r_h = 1 let
N = { x : x_k ≤ r_k and x_{n+1−k} ≥ −r_k for 2 ≤ k ≤ h }.

| n | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|
| r_2,…,r_{h−1} (rounded) | −0.3511 | −0.6215 | −0.7551, −0.1884 | −0.8299, −0.4176 | −0.8755, −0.5634, −0.1217 | −0.9052, −0.6616, −0.3086 |

**Proposition 4 (interval computation).** For 4 ≤ n ≤ 10 there is a symmetric system x* with x*_1 = −1, x*_n = 1, whose interior nodes agree with the table (for n = 4: ±0.43066471…, White's value) and satisfy ∂I/∂x_k(x*) = 0. Its H* satisfies
H*(t) ≤ H*(x*_k) for −1 ≤ t ≤ r_k, 2 ≤ k ≤ h. Consequently I(x) ≥ I(x*) for all x ∈ N, with equality only for x = x*.
*Proof.* `code/verify.py`, part A, in 60-digit interval arithmetic (mpmath `iv`). A Krawczyk test proves that the equations ∂I/∂x_k = 0 for the negative interior nodes, restricted to symmetric systems, have a solution in a box of radius 10⁻¹⁵; the box is then
shrunk. By symmetry the other components of the gradient vanish too (∂I/∂x_{n+1−k} = −∂I/∂x_k on symmetric systems). Let 2 ≤ k ≤ h. The interval [−1, r_k] ([−1,0] for k = h, since H* is even) is cut into pieces T until on each T
either sup H* < H*(x*_k), or H*″ < 0 on the convex hull of T and x*_k; in the second case H* ≤ H*(x*_k) on T because H*′(x*_k) = 0 by Lemma 3 (ii).
For x ∈ N the inequality and its mirror image give H*(x_k) ≤ H*(x*_k) for all k, so ∑H*(x_k) ≤ I(x*), and Lemma 3 (iii) applies. ∎

N is not small: in the coordinates x_2 ≤ … ≤ x_{n−1} it contains every system with x_k ≤ r_k for the left half and the mirrored condition for the right half. For n = 4 it is everything, so Proposition 4 alone reproves the known case n = 4.

## 4. Outside the region

**Proposition 5 (exact computation).** Let 5 ≤ n ≤ 10 and let U be the rational number in `certs/n<n>.json`; I(x*) < U. Every ordered system x ∉ N with x_1 = −1, x_n = 1 has I(x) > U.
*Proof.* The file contains a binary tree. The root is the box [−1,1]^{n−2} for (x_2,…,x_{n−1}); an inner vertex cuts one coordinate at a rational point. Because the nodes are ordered, each box may be replaced by the smaller one with lower ends max_{j≤k} lo_j and upper ends min_{j≥k} hi_j.
Every leaf is contained in N, or is empty, or carries an integer symmetric matrix (z_ij), standing for Z(t,s) = 2^{−30}∑ z_ij P_i(t)P_j(s) with the Legendre polynomials P_i, and rational numbers c_2,…,c_{n−1}. For the last kind `verify.py`, part B, checks in rational arithmetic that c_k − H ≥ 0 on the k-th side
of the box (non-negative Bernstein coefficients after bisection) and that τ² > U·(H(−1) + H(1) + ∑c_k). Lemma 2 gives I > U on the box. The numbers of kernels are 2, 3, 4, 16, 28, 46 for n = 5,…,10. ∎

**Proof of the theorem.** By Lemma 1 a minimiser exists and, ordered, has x_1 = −1, x_n = 1 (I(x*) < U < 2). By Proposition 5 it lies in N, by Proposition 4 it is x*. The equations for n = 5 and the degree for n = 6 come from `code/exact.py`: for n = 5,
I = 8(63y⁴ − 123y³ + 78y² − 13y + 3)/(315y²(1−y)²), whose derivative vanishes in (0,1) only at the stated root; the other two statements are resultants, where the factor vanishing at x* is chosen with 60-digit values of x*. ∎

The kernels were found by minimising tr M(ξ)⁻¹ over designs ξ with mass 1 at −1, at 1 and in each side of the box; the optimal ξ gives Z = M(ξ)⁻¹. This search is floating point and plays no role in the proof.

## 5. The case n = 5 with small numbers

If x ∉ N, then, after a reflection, x_2 < x_3 < x_4 ≤ 0.3512. Take Z(t,s) = ∑ a_ij P_i(t)P_j(s), 0 ≤ i,j ≤ 4, with

    A = [ 2  1  0  0 -2 ]
        [ 1  4  2 -3 -2 ]
        [ 0  2  5 -1 -5 ]
        [ 0 -3 -1  5  1 ]
        [-2 -2 -5  1  8 ]

Then τ = ∑ 2a_ii/(2i+1) = 748/63, H(−1) = 1396/315, H(1) = 652/105, and H ≤ 20.78 on [−1, 0.3512], so I(x) ≥ τ²/(H(−1)+H(1)+62.34) > 1.93 > I*. (`code/exact.py` checks these numbers.)

## 6. Checks

`./run_all.sh` runs everything in one to two minutes (8 processes). It includes:
- `independent/check2.py`: a second checker of the same certificate files, sharing no code with `verify.py`: H by exact moments, bounds c_k by Sturm sequences, coverage by exact volumes, about 4000 random systems per n (systems with very close nodes are skipped) followed to a leaf and compared with I computed from its definition. Its check of Proposition 4 uses
  60-digit arithmetic and Sturm sequences, not intervals, so for that step it is a cross-check and not a second proof.
- `independent/prop4.py` and `independent/prop5.py`: rigorous checks of Propositions 4 and 5 for all n, written by the referee agent from the statements before reading `verify.py` (one line of `prop4.py` was corrected later). `prop4.py` has its own interval arithmetic on integers and another argument:
  it divides H*(x*_k) − H*(t) by (t − x*_k)² and proves that the quotient is positive. `prop5.py` ignores the constants c_k of the files and recomputes the maxima of H in rational arithmetic.
- `independent/crit.cpp`: a different method for n = 4,…,7, with no kernels and no certificate file: interval subdivision of all ordered systems shows that a critical point with I ≤ U can only lie in a cube of radius 0.0004–0.008 around the tabulated nodes, and that ∇I is injective on that cube.
- `code/controls.py`: seven damaged certificates, all rejected by both `verify.py` and `check2.py`. The known case n = 4 is accepted and reproduces both of White's cubic equations.

## 7. Limits

- This settles the values of n listed, not the general problem.
- Lemma 3 (iii) needs H* to have local maxima at the interior nodes of x*. Numerically (not proved) this holds for n ≤ 11 and fails at x*_2 for n = 12, where H*″(x*_2) > 0. For n = 12,…,16 the sign is also wrong numerically, so there a second-order correction near x* would be needed. For n = 11 a 10-minute search was stopped without a complete tree.
- Nothing here is formalised, and no human mathematician has read it.
