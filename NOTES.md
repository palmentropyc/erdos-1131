# 1131 - notes

## Sources opened
- Site page for problem 1131, the write-up on n = 4 (11 Aug 2026), README of White's certificate.
- arXiv:2612.04889v3 (text searched for small n: only remarks on n = 3 and n = 4, and "n = 3,...,8" in a test).
- README of plasma-ai/erdos-1131 (history of 2026 work); README and TeX of Ghuffy1/erdos-1131-exact-minimum; issues 1410 (We-Solve/research) and 7545 (goldbach-proofs).
- MaRDI/Zentralblatt review of Brutman-Toledano. The paper itself was not opened. preprints.org 202601.0875 was blocked.
- Not read: erdosproblems.com (robots file). A post there by mzn (14 Aug 2026) is said to give certified brackets for n = 2..5; it may contain n = 5 nodes.
- Searches for the numerical values, for "unique", "symmetric", "n = 5", "n = 6" with the problem: nothing.

## What did not work
- Convexity of I in the nodes: false (negative Hessian eigenvalues at random ordered systems for n >= 4), so no short proof of uniqueness for all n.
- For n >= 12 the kernel of the optimum has H*''(x_2) > 0 (numerical), so it does not certify even local optimality.
- n = 11: H*''(x_2) < 0 but tiny; the region N ends about 0.001 from x*_2 and the search for a tree was stopped unfinished after 10 minutes on one thread.
- First prototype took maxima of H on a 17-point grid and "proved" impossible bounds; fixed by a fine grid in the search and exact checks in the verifier.

## Doubts
- The weakest step for a sceptical reader is Part A of verify.py (interval arithmetic through mpmath). check2.py repeats it with 60 digits but without intervals; prop4.py (added later) is a second rigorous check for every n; crit.cpp covers n <= 7.
- A referee may value the three new cases as one finite partial result.

## Ideas
- Uniqueness for all n would follow (mountain pass) if every critical point were a strict local minimum.
- n = 11, 12,...: add a quadratic term, or prove Hessian > 0 on a cube around x* and subdivide outside.

## After the first referee report (27 Dec 2026)
- The search above had missed S. Schubr's paper on Zenodo (doi:10.5281/zenodo.24800873): n = 5, 6, 7 with uniqueness and symmetric n = 8. The claims were cut down to n = 8 (all systems), 9, 10; the rest is presented as an independent proof.
- DataCite queries of 27 Dec (OpenAlex refused every request that day, HTTP 429) ("1131" with Erdős; the four authors; interpolation, nodes, minimiser): nothing for general n = 8, 9 or 10. A record titled only "1131" (doi:10.5281/zenodo.24967691, A. Henriksson) has no description. Zenodo answered later the same day and we read it: a formula for min I for every n through a finite but very large elimination, with values for n ≤ 4 only. It does not contain n = 8, 9 or 10; it is now listed in PROOF.md.
- `prop4.py` and `prop5.py` of the referee were added.
