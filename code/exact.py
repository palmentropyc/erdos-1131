"""Exact equations for the optimum, n = 5, 6 (sympy).  Uses the 60-digit nodes of verify.py to pick the right factor."""
import json, os, sys
import sympy as sp
from mpmath import mp, mpf
from verify import solve_exact_point
mp.dps = 60
t, a, b, y, s, m, L = sp.symbols('t a b y s m L')
here = os.path.dirname(os.path.abspath(__file__))


def functional(nodes):
    r = 0
    for k, x in enumerate(nodes):
        p, q = sp.Integer(1), sp.Integer(1)
        for i, z in enumerate(nodes):
            if i != k:
                p *= t - z
                q *= x - z
        r += sum(c * sp.Rational(2, d[0] + 1) for d, c in sp.Poly(sp.expand(p**2), t).terms() if d[0] % 2 == 0) / q**2
    return sp.factor(sp.together(r))


def nodes(n):
    x = json.load(open(os.path.join(here, '..', 'certs', f'n{n}.json')))['x']
    return [-(mpf(q.a) + mpf(q.b)) / 2 for q in solve_exact_point(n, x)][::-1]


def pick(poly, var, val):
    """the irreducible factor that vanishes at val; all others must be clearly non-zero there"""
    good = []
    for f, _ in sp.factor_list(poly)[1]:
        P = sp.Poly(f, var)
        c = [mpf(int(q)) for q in P.all_coeffs()]
        r = abs(mp.polyval(c, val)) / max(map(abs, c))
        if r < mpf(10)**-40:
            good.append(P)
        else:
            assert r > mpf(10)**-15
    assert len(good) == 1
    return good[0]


# n = 5: nodes 0, +-sqrt(y), +-1
E = sp.factor(functional([-1, -a, 0, a, 1]).subs(a, sp.sqrt(y)))
E = sp.factor(sp.simplify(E))
N, D = sp.fraction(sp.together(E))
D = sp.expand(D)
z = nodes(5)[0]
q = pick(sp.numer(sp.together(sp.diff(N / D, y))), y, z**2)
print('n=5  I(y) =', sp.factor(N), '/', sp.factor(D))
print('n=5  y=a^2 is a root of', q.as_expr(), '; real roots in (0,1):', q.count_roots(0, 1))
val = mpf(8) * (63 * z**8 - 123 * z**6 + 78 * z**4 - 13 * z**2 + 3) / (315 * z**4 * (1 - z**2)**2)
print('n=5  minimum is a root of', pick(sp.resultant(sp.expand(N - L * D), q.as_expr(), y), L, val).as_expr(), ' value', mp.nstr(val, 25))

# n = 6: nodes +-a, +-b, +-1 ; s = a^2+b^2, m = a^2 b^2
F = sp.together(functional([-1, -b, -a, a, b, 1]))
N, D = sp.fraction(F)
from sympy.polys.polyfuncs import symmetrize
u, v = sp.symbols('u v')


def sym(p):
    p = sp.expand(sp.expand(p).subs({a: sp.sqrt(u), b: sp.sqrt(v)}))
    q, r, defs = symmetrize(p, [u, v], formal=True)
    assert r == 0
    return sp.expand(q.subs({defs[0][0]: s, defs[1][0]: m}))


N, D = sym(N), sp.factor(sym(D))
z = nodes(6)
sv, mv = z[0]**2 + z[1]**2, (z[0] * z[1])**2
P, Q = (sp.numer(sp.together(sp.diff(N / D, w))) for w in (s, m))


def pick2(p):
    g = [f for f, _ in sp.factor_list(p)[1] if abs(mpf(sp.lambdify((s, m), f, 'mpmath')(sv, mv))) < mpf(10)**-35]
    assert len(g) == 1
    return g[0]


P, Q = pick2(P), pick2(Q)
for keep, elim, w in ((s, m, sv), (m, s, mv)):
    f = pick(sp.resultant(P, Q, elim), keep, w)
    print(f'n=6  {"a^2+b^2" if keep == s else "a^2 b^2"} = {mp.nstr(w, 20)} has degree {f.degree()} over Q (irreducible: {f.is_irreducible}); minimal polynomial {f.as_expr()}')

# n = 5, small kernel used in Section 5 of PROOF.md: any system -1 = x_1 < x_2 < x_3 < x_4 <= 0.3512, x_5 = 1 has I > 1.93
A = sp.Matrix([[2, 1, 0, 0, -2], [1, 4, 2, -3, -2], [0, 2, 5, -1, -5], [0, -3, -1, 5, 1], [-2, -2, -5, 1, 8]])
pl = sp.Matrix([sp.legendre(i, t) for i in range(5)])
row = A * pl
H = sp.Poly(sum(sp.Rational(2, 2 * j + 1) * row[j]**2 for j in range(5)), t)
tau = sum(sp.Rational(2, 2 * i + 1) * A[i, i] for i in range(5))
c = sp.Rational(2078, 100)
gap = sp.Poly(c - H.as_expr(), t)
assert A == A.T and gap.count_roots(-1, sp.Rational(439, 1250)) == 0 and gap.eval(0) > 0
low = tau**2 / (H.eval(-1) + H.eval(1) + 3 * c)
print('n=5  small kernel: tau =', tau, ' H(-1) =', H.eval(-1), ' H(1) =', H.eval(1), ' bound', sp.N(low, 8))
assert low > sp.Rational(193, 100)
