**Statement.** For distinct x_1,…,x_n in [−1,1] let l_k be the Lagrange fundamental polynomials and I = ∫_{−1}^{1} ∑_k l_k(t)² dt. The problem asks for the minimal value of I. (Its second question, whether min I = 2 − (1+o(1))/n, was already answered in the negative by others and is not treated here.)

**Known.**
- n ≤ 3: Howe, Huffman, Kohlmeyer, Kruer, who also give for every n a finite algebraic procedure for min I. n = 4 with uniqueness: P. White (this site).
- n = 5, 6, 7 with uniqueness, and n = 8 among symmetric systems: S. Schubr, December 2026, doi:10.5281/zenodo.24800873.
- Numerics for n = 3,…,100: Brutman and Toledano (1997); a review says they "suggest" that the minimiser is unique, symmetric and contains ±1. According to Schubr, a forum post by mzn (14 Aug 2026) has certified brackets for n ≤ 5 and upper bounds up to n = 10. We did not open these two.

**Result (partial: three finite cases).** For n = 8, 9 and 10, among all systems of n distinct nodes in [−1,1], the minimiser is unique up to order, symmetric about 0 and contains ±1. Positive interior nodes (0 is also a node for n = 9) and minimum, truncated:
- n=8: 0.20406229544089, 0.57901451011065, 0.85980693661518; I = 1.860727826822341
- n=9: 0.35514962402944, 0.66490232759339, 0.88963272219559; I = 1.876570775568593
- n=10: 0.16180520903463, 0.46873165269893, 0.72732216446096, 0.91088418769135; I = 1.889159042758883

For n = 8 the value is already in Schubr's paper; the new part is that symmetry is proved, not assumed. We found no earlier proof for these three cases (arXiv, DataCite, OpenAlex, web, 27 December 2026). The same method gives an independent, shorter proof for n = 5, 6, 7.

**Method.** (1) For any polynomial Z(t,s) of degree < n in each variable, with H(t) = ∫Z(t,s)²ds and τ = ∫Z(s,s)ds, interpolation and Cauchy–Schwarz give τ² ≤ I(x)·∑H(x_k) for every node system. (2) Take Z = ∑ l*_k(t) l*_k(s) from the candidate x*. Then ∑H*(x*_k) = I(x*), and I(x) ≥ I(x*) for every system with ∑H*(x_k) ≤ ∑H*(x*_k), with equality only at x*. An interval computation shows that this covers a large explicit region N: the systems whose left-half nodes satisfy x_k ≤ r_k, with rational r_k > x*_k, and whose right-half nodes satisfy the mirrored condition. (3) The ordered systems outside N are covered by 16, 28, 46 boxes for n = 8, 9, 10. On each box one integer matrix Z gives I > I* by (1), checked in exact rational arithmetic.

**How to check.** `./run_all.sh`, one to two minutes. Steps (2) and (3) each have two rigorous checkers written separately, for every n: `code/verify.py`, and `independent/prop4.py` (step 2, own interval arithmetic and another argument) with `independent/prop5.py` (step 3, exact). `independent/crit.cpp` confirms n ≤ 7 without certificates. Seven damaged certificates are rejected, and the known case n = 4 is reproduced.

**What is not ours.** The inequality in (1) and most of (2) are in arXiv:2612.04889 (Yi, Gill, Bu): the proof of Lemma 7.1, and Proposition 8.1, which has this kernel, its identities and the lower bound. We add the last step of the equality case (the systems coincide), the region N and the finite covering. The end-point lemma was known. The numerical values were probably in the 1997 tables.

**Status.** Partial result. Computer-assisted, not formalised. Written by Claude Opus 5.6 in Claude Code at the request of Daniel Seijo; a separate Claude agent refereed it. No human mathematician has checked it.
