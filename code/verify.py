"""Rigorous check of a certificate ../certs/n<k>.json.   usage: verify.py n [file]
 Part A (interval arithmetic, 60 digits): the symmetric critical point x* exists in a tiny box, I(x*) < U, and the kernel
        of x* satisfies H*(t) <= H*(x*_k) on J_k (Proposition 4 of PROOF.md).
 Part B (exact rational arithmetic): the tree covers all ordered node systems, each 'N' leaf lies in the region of Part A, and each
        kernel leaf gives I > U on its box (Proposition 5 of PROOF.md).
Exits non-zero if anything is not verified."""
import json, os, sys, time
from fractions import Fraction as Fr
from mpmath import iv, mp, mpf

iv.dps = 60
mp.dps = 60


def need(cond, msg):
    if not cond:
        print('NOT VERIFIED:', msg)
        sys.exit(1)


# ---------------------------------------------------------------- polynomials with coefficients in any ring
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = r[i + j] + x * y
    return r


def peval(p, t):
    r = p[-1]
    for c in reversed(p[:-1]):
        r = r * t + c
    return r


def pder(p):
    return [i * p[i] for i in range(1, len(p))] or [0]


def pint(p, one):
    """integral over [-1,1]"""
    s = 0
    for i in range(0, len(p), 2):
        s = s + p[i] * (one * 2 / (i + 1))
    return s


# ---------------------------------------------------------------- Part A
def cardinal(x, one):
    n = len(x)
    out = []
    for k in range(n):
        p = [one]
        for i in range(n):
            if i != k:
                d = one / (x[k] - x[i])
                p = pmul(p, [-x[i] * d, d])
        out.append(p)
    return out


def data(x, one):
    n = len(x)
    l = cardinal(x, one)
    B = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            B[i][j] = B[j][i] = pint(pmul(l[i], l[j]), one)
    return l, B


def grad_hess(x, one):
    """gradient and Hessian of I at the node system x (all n coordinates)"""
    n = len(x)
    l, B = data(x, one)
    d1 = [pder(p) for p in l]
    d2 = [pder(p) for p in d1]
    D1 = [[peval(d1[k], x[i]) for k in range(n)] for i in range(n)]
    g = [-2 * sum(D1[i][k] * B[i][k] for k in range(n)) for i in range(n)]
    S = [[sum(B[i][k] * D1[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
    H = [[2 * (D1[i][j] * S[i][j] + D1[j][i] * S[j][i] + B[i][j] * sum(D1[i][k] * D1[j][k] for k in range(n)))
          for j in range(n)] for i in range(n)]
    for i in range(n):
        H[i][i] = H[i][i] - 2 * sum(peval(d2[k], x[i]) * B[i][k] for k in range(n))
    return g, H


def full(z, n, one):
    """z: the m negative interior nodes, increasing"""
    mid = [0 * one] if n % 2 else []
    return [-one] + list(z) + mid + [-q for q in reversed(z)] + [one]


def reduced(z, n, one):
    m = len(z)
    g, H = grad_hess(full(z, n, one), one)
    return g[1:m + 1], [[H[1 + i][1 + j] - H[1 + i][n - 2 - j] for j in range(m)] for i in range(m)]


def solve_exact_point(n, x0):
    m = (n - 2) // 2
    z = mp.matrix([mpf(q) for q in x0[1:m + 1]])
    for _ in range(8):
        g, J = reduced(list(z), n, mpf(1))
        z = z - mp.lu_solve(mp.matrix(J), mp.matrix(g))
    g, J = reduced(list(z), n, mpf(1))
    R = mp.matrix(J) ** -1
    c = [iv.mpf(q) for q in z]
    rad = mpf(10) ** -15
    for step in range(3):                              # Krawczyk; each pass uses the box proved by the previous one
        Z = [iv.mpf([q.a - rad, q.b + rad]) if step == 0 else q for q in (c if step == 0 else box)]
        need(all(q.a <= p.a and p.b <= q.b for p, q in zip(c, Z)), 'centre outside the box')   # needed by the mean value form
        g, _ = reduced(c, n, iv.mpf(1))
        _, J = reduced(Z, n, iv.mpf(1))
        new = []
        for i in range(m):
            s = c[i]
            for j in range(m):
                s = s - iv.mpf(R[i, j]) * g[j]
                e = (1 if i == j else 0) - sum(iv.mpf(R[i, k]) * J[k][j] for k in range(m))
                s = s + e * (Z[j] - c[j])
            new.append(s)
        need(all(a.a > b.a and a.b < b.b for a, b in zip(new, Z)) or step > 0, f'Krawczyk step {step}')
        if step > 0:                                   # intersect with the proved box
            new = [iv.mpf([max(a.a, b.a), min(a.b, b.b)]) for a, b in zip(new, Z)]
        box = new
    return box


def frac(q):
    q = Fr(q)
    return iv.mpf(q.numerator) / q.denominator


def part_a(n, cert, U):
    x0 = cert['x']
    m = (n - 2) // 2
    z = solve_exact_point(n, x0)
    x = full(z, n, iv.mpf(1))
    need(all(x[i].b < x[i + 1].a for i in range(n - 1)), 'nodes are not ordered')
    l, B = data(x, iv.mpf(1))
    val = sum(B[k][k] for k in range(n))
    need(val.b < frac(U).a, 'I(x*) < U')
    H = [iv.mpf(0)] * (2 * n - 1)
    for i in range(n):
        for j in range(n):
            for d, q in enumerate(pmul(l[i], l[j])):
                H[d] = H[d] + B[i][j] * q
    H1 = pder(H)
    H2 = pder(H1)
    r = [Fr(q) for q in cert['r']]
    half = n // 2 - 1 + n % 2                          # left-half interior nodes, plus the middle one for odd n
    need(len(r) == half, 'length of r')
    need(all(a < b for a, b in zip(r, r[1:])) and all(a < 0 for a in r[:-1]), 'r_2 < ... < r_{h-1} < 0')
    pieces = 0
    for k in range(1, half + 1):
        middle = (k == half)
        if middle:
            need(r[k - 1] == 1, 'middle region must be [-1,1]')
            end = Fr(0)                                # H* is even, so [-1,0] suffices
        else:
            end = r[k - 1]
            need(frac(end).a > x[k].b, 'r_k > x*_k')
        low = B[k][k].a                                # H*(x*_k) = int l_k^2
        stack = [(Fr(-1), end, 0)]
        while stack:
            a, b, dep = stack.pop()
            pieces += 1
            T = iv.mpf([frac(a).a, frac(b).b])
            mid = frac((a + b) / 2)
            sup = min(peval(H, T).b, (peval(H, mid) + peval(H1, T) * (T - mid)).b)
            if sup < low:
                continue
            hull = iv.mpf([min(T.a, x[k].a), max(T.b, x[k].b)])
            hm = (hull.a + hull.b) / 2
            hm = iv.mpf(hm)
            if hull.b - hull.a < 1 and peval(H2, hull).b < 0:
                continue                               # H* concave on the hull and H*'(x*_k) = 0
            need(dep < 40, f'H* <= H*(x_k) near t={float(a)} for k={k + 1}')
            c = (a + b) / 2
            stack += [(a, c, dep + 1), (c, b, dep + 1)]
    return x, val, r, pieces


# ---------------------------------------------------------------- Part B
def legendre(n):
    P = [[Fr(1)], [Fr(0), Fr(1)]]
    for k in range(1, n):
        a = [Fr(0)] + [Fr(2 * k + 1, k + 1) * c for c in P[k]]
        for i, c in enumerate(P[k - 1]):
            a[i] -= Fr(k, k + 1) * c
        P.append(a)
    return P[:n]


def nonneg(p, a, b, maxdepth=60):
    """p >= 0 on [a,b], by exact Bernstein coefficients and bisection"""
    if a == b:
        return peval(p, a) >= 0
    d = len(p) - 1
    q = [Fr(0)]                                        # p(a + (b-a)u)
    for c in reversed(p):
        q = pmul(q, [a, b - a])
        q[0] += c
    q = q[:d + 1]
    binom = [[1]]
    for i in range(1, d + 1):
        binom.append([1] + [binom[-1][j - 1] + binom[-1][j] for j in range(1, i)] + [1])
    ber = [sum(Fr(binom[i][j], binom[d][j]) * q[j] for j in range(i + 1)) for i in range(d + 1)]
    lcm = 1
    from math import gcd
    for c in ber:
        lcm = lcm * c.denominator // gcd(lcm, c.denominator)
    stack = [([int(c * lcm) for c in ber], 0)]
    while stack:
        c, dep = stack.pop()
        if min(c) >= 0:
            continue
        if c[0] < 0 or c[-1] < 0 or dep > maxdepth:
            return False
        left, right, row = [], [], c                   # de Casteljau at 1/2, scaled by 2^d to stay in the integers
        for i in range(d + 1):
            left.append(row[0] << (d - i))
            right.append(row[-1] << (d - i))
            row = [row[j] + row[j + 1] for j in range(len(row) - 1)]
        stack += [(left, dep + 1), (right[::-1], dep + 1)]
    return True


def part_b(n, cert, U, r):
    K = n - 2
    up = r + [Fr(1)] * (K - len(r))                    # x_{k} <= up, x_k >= low, interior nodes
    low = [-q for q in reversed(up)]
    P = legendre(n)
    scale = Fr(1, 2 ** cert['bits'])
    count = dict(N=0, Z=0, E=0, split=0)
    worst = [None]

    def leaf(node, lo, hi):
        need(all(type(v) is int for row in node['Z'] for v in row) and all(type(v) is int for v in node['c']), 'integer entries')
        Z = [[Fr(0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                Z[i][j] = Z[j][i] = node['Z'][i][j - i] * scale
        tau = sum(Z[i][i] * Fr(2, 2 * i + 1) for i in range(n))        # int Z(s,s) ds
        H = [Fr(0)] * (2 * n - 1)                                      # int Z(t,s)^2 ds
        for j in range(n):
            col = [Fr(0)] * n
            for i in range(n):
                for d, c in enumerate(P[i]):
                    col[d] += Z[i][j] * c
            for d, c in enumerate(pmul(col, col)):
                H[d] += Fr(2, 2 * j + 1) * c
        total = peval(H, Fr(-1)) + peval(H, Fr(1))
        for k in range(K):
            c = node['c'][k] * scale
            p = [-q for q in H]
            p[0] += c
            need(nonneg(p, lo[k], hi[k]), f'bound c_{k + 2} of a kernel leaf')
            total += c
        need(tau * tau > U * total, 'kernel leaf does not reach U')
        q = float(tau * tau / total / U)
        worst[0] = q if worst[0] is None else min(worst[0], q)

    def walk(node, lo, hi):
        lo, hi = list(lo), list(hi)
        for k in range(1, K):
            lo[k] = max(lo[k], lo[k - 1])              # nodes are increasing
        for k in range(K - 2, -1, -1):
            hi[k] = min(hi[k], hi[k + 1])
        if any(a > b for a, b in zip(lo, hi)):
            count['E'] += 1
            return
        need(node != 'E', 'box marked empty is not empty')
        if node == 'N':
            need(all(a >= q for a, q in zip(lo, low)) and all(a <= q for a, q in zip(hi, up)), "'N' leaf outside region")
            count['N'] += 1
        elif 'Z' in node:
            leaf(node, lo, hi)
            count['Z'] += 1
        else:
            k, m = node['k'], Fr(node['m'])
            need(0 <= k < K and lo[k] <= m <= hi[k], 'split point')
            count['split'] += 1
            h1, l2 = list(hi), list(lo)
            h1[k] = m
            l2[k] = m
            walk(node['L'], lo, h1)
            walk(node['R'], l2, hi)

    walk(cert['tree'], [Fr(-1)] * K, [Fr(1)] * K)
    return count, worst[0]


if __name__ == '__main__':
    n = int(sys.argv[1])
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, '..', 'certs', f'n{n}.json')
    cert = json.load(open(path))
    need(cert['n'] == n and n >= 3, 'n')
    U = Fr(cert['U'])
    need(type(cert['U']) is str and U < 2 and type(cert['bits']) is int, 'U < 2 and exact data')
    T = time.time()
    x, val, r, pieces = part_a(n, cert, U)
    count, worst = part_b(n, cert, U, r)
    need(count['N'] >= 1, 'no N leaf')
    print(f'n={n}: VERIFIED  I* = {mp.nstr(mpf(val.a), 25)}  (width {mp.nstr(mpf(val.b) - mpf(val.a), 2)})')
    print('   positive interior nodes:', ', '.join(mp.nstr(-mpf(q.b), 25) for q in reversed(x[1:(n - 2) // 2 + 1])))
    print(f'   leaves {count}, smallest kernel bound / U = {worst}, Part A pieces {pieces}, {time.time() - T:.1f} s')
