# Erdős problem 1131: the unique optimal interpolation nodes for n = 8, 9, 10 (and a short proof for n = 5, 6, 7)

For distinct nodes x_1,…,x_n in [−1,1] with Lagrange fundamental polynomials l_k, let I = ∫_{−1}^1 ∑ l_k². For each n from 5 to 10 this folder proves that
I has exactly one minimiser (up to order), that it is symmetric and contains ±1, and gives the nodes and the minimum with rigorous enclosures. 

**What is new:** n = 8 without assuming symmetry, n = 9 and n = 10, as far as we know. The cases n = 5, 6, 7 and symmetric n = 8 were proved first by Scott Schubr (December 2026, [doi:10.5281/zenodo.24800873](https://doi.org/10.5281/zenodo.24800873)), n = 4 by P. White, n ≤ 3 by Howe, Huffman, Kohlmeyer and Kruer.
This is a finite partial result, not a solution of the whole problem.

- `PROOF.md`: statement, earlier work, proof, limits.
- `certs/`: the certificates (integer matrices and rational cut points), 60 kB in total.
- `code/verify.py`: the rigorous checker (interval arithmetic for the optimum, exact rational arithmetic for the rest). `code/generate.py` finds the certificates and need not be trusted.
- `independent/check2.py`, `independent/crit.cpp`: a second checker, and a certificate-free check for n ≤ 7. `independent/prop4.py`, `independent/prop5.py`: rigorous checkers for all n written by a separate referee agent.
- `code/controls.py`: damaged certificates that must be rejected. `code/exact.py`: algebraic equations for n = 5, 6.
- `logs/`: output of the last run.

Run `./run_all.sh` (Python 3 with mpmath, numpy, sympy; a C++17 compiler; one to two minutes with 8 processes; set JOBS to change it). It exits non-zero if any check fails.
`./run_all.sh regenerate` also recomputes the certificates.

**Use of AI.** Claude Opus 5.6 in Claude Code wrote the proof, the code and the text at the request of Daniel Seijo. No human mathematician has checked it.
