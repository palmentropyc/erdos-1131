"""Second check of the certificates (written separately from ../code/verify.py; shares no code with it).
usage: check2.py n [file]
 1. every kernel leaf: H(t) = int Z(t,s)^2 ds is rebuilt by exact moment integration in the monomial basis, and c_k - H > 0 on the interval is
    shown by a Sturm sequence (integer polynomials);
 2. coverage: box volumes add up to 2^(n-2) (exact), and random ordered systems are followed down the tree to a leaf; there I(x) is computed
    from the definition (Gauss quadrature, floating point) and compared with the claimed lower bound;
 3. region of the 'N' leaves: with 60-digit nodes, (H*(x_k) - H*(t))/(t - x_k)^2 (for even n and the middle pair: /(t^2 - x_k^2)^2) is
    positive on J_k by a Sturm sequence on the rounded polynomial.  This step is high precision, not interval arithmetic."""
import json, os, random, sys
from fractions import Fraction as F
from math import gcd
import numpy as np
from mpmath import mp, mpf

mp.dps = 60


def die(msg):
    print('REJECTED:', msg)
    sys.exit(1)


def prim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    if not p:
        return p
    L = 1
    for c in p:
        L = L * F(c).denominator // gcd(L, F(c).denominator)
    q = [int(F(c) * L) for c in p]
    g = 0
    for c in q:
        g = gcd(g, c)
    return [c // g for c in q]


def rem(a, b):
    """positive multiple of the remainder of a by b"""
    a = a[:]
    lb = abs(b[-1])
    sb = 1 if b[-1] > 0 else -1
    while len(a) >= len(b):
        la, sh = a[-1] * sb, len(a) - len(b)
        a = [lb * c for c in a]
        for i, c in enumerate(b):
            a[i + sh] -= la * c
        a.pop()
        while a and a[-1] == 0:
            a.pop()
    return a


def sturm(p):
    s = [prim(p), prim([i * c for i, c in enumerate(p)][1:])]
    while len(s[-1]) > 1:
        r = rem(s[-2], s[-1])
        if not r:
            break
        s.append(prim([-c for c in r]))
    return s


def ev(p, t):
    v = F(0)
    for c in reversed(p):
        v = v * t + c
    return v


def changes(s, t):
    v = [x for x in (ev(p, t) for p in s) if x != 0]
    return sum(1 for a, b in zip(v, v[1:]) if (a > 0) != (b > 0))


def positive(p, a, b):
    """p > 0 on [a,b]"""
    if ev(p, a) <= 0 or ev(p, b) <= 0:
        return False
    if a == b:
        return True
    s = sturm(p)
    return changes(s, a) == changes(s, b)


def mono_legendre(n):
    """coefficients of P_0..P_{n-1} from Rodrigues' formula"""
    from math import comb, factorial
    out = []
    for m in range(n):
        c = [F(0)] * (m + 1)
        for k in range(m // 2 + 1):
            c[m - 2 * k] = F((-1) ** k * comb(m, k) * comb(2 * m - 2 * k, m), 2 ** m)
        out.append(c)
    return out


def mom(d):
    return F(0) if d % 2 else F(2, d + 1)


n = int(sys.argv[1])
here = os.path.dirname(os.path.abspath(__file__))
path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, '..', 'certs', f'n{n}.json')
C = json.load(open(path))
U, K, bits = F(C['U']), n - 2, C['bits']
R = [F(q) for q in C['r']] + [F(1)] * (K - len(C['r']))
Lw = [-q for q in R[::-1]]
PL = mono_legendre(n)
leaves, vol = [], [F(0)]
low = []


def kernel_leaf(node, lo, hi):
    z = [[node['Z'][min(i, j)][abs(i - j)] for j in range(n)] for i in range(n)]
    A = [[sum(F(z[i][j], 1 << bits) * PL[i][a] * PL[j][b] for i in range(a, n) for j in range(b, n)) for b in range(n)]
         for a in range(n)]                                            # Z(t,s) = sum A[a][b] t^a s^b
    tau = sum(A[a][b] * mom(a + b) for a in range(n) for b in range(n))
    H = [F(0)] * (2 * n - 1)
    for a in range(n):
        for a2 in range(n):
            H[a + a2] += sum(A[a][b] * A[a2][b2] * mom(b + b2) for b in range(n) for b2 in range(n) if (b + b2) % 2 == 0)
    tot = ev(H, F(-1)) + ev(H, F(1))
    for k in range(K):
        c = F(node['c'][k], 1 << bits)
        if not positive([c - H[0]] + [-q for q in H[1:]], lo[k], hi[k]):
            die('c_k is not an upper bound')
        tot += c
    if not tau > 0 or not tau ** 2 > U * tot:
        die('bound does not exceed U')
    low.append(float(tau ** 2 / tot))
    return low[-1]


def rec(node, lo, hi, raw):
    """lo, hi: box cut by the ordering; raw: uncut box, for the volume"""
    lo = [max(lo[:k + 1]) for k in range(K)]
    hi = [min(hi[k:]) for k in range(K)]
    if any(a > b for a, b in zip(lo, hi)) or node in ('E', 'N'):
        ok = any(a > b for a, b in zip(lo, hi)) or (
            node == 'N' and all(a >= b for a, b in zip(lo, Lw)) and all(a <= b for a, b in zip(hi, R)))
        if not ok:
            die('bad leaf ' + node)
        node = {'tag': 'N' if node == 'N' else 'E'}
    if 'm' in node:
        k, m = node['k'], F(node['m'])
        a, b = raw[k]
        if not (a <= m <= b):
            die('split point outside the box')
        rec(node['L'], lo, hi[:k] + [m] + hi[k + 1:], raw[:k] + [(a, m)] + raw[k + 1:])
        rec(node['R'], lo[:k] + [m] + lo[k + 1:], hi, raw[:k] + [(m, b)] + raw[k + 1:])
        return
    v = F(1)
    for a, b in raw:
        v *= b - a
    vol[0] += v
    leaves.append((raw, node.get('tag') or kernel_leaf(node, lo, hi)))


rec(C['tree'], [F(-1)] * K, [F(1)] * K, [(F(-1), F(1))] * K)
if vol[0] != 2 ** K:
    die('leaves do not fill the cube')
g, w = np.polynomial.legendre.leggauss(n + 2)


def I_def(x):
    s = 0
    for k in range(n):
        o = np.delete(x, k)
        s += (w * np.prod((g[:, None] - o) / (x[k] - o), axis=1) ** 2).sum()
    return s


random.seed(1131)
fl = [([(float(a), float(b)) for a, b in raw], tag) for raw, tag in leaves]
hits = 0
for _ in range(4000):
    y = sorted(random.uniform(-1, 1) for _ in range(K)) if _ % 2 else sorted(
        min(1, max(-1, float(q) + random.gauss(0, .5 / n))) for q in C['x'][1:-1])
    x = np.array([-1.] + y + [1.])
    if np.diff(x).min() < 1e-4:
        continue
    where = [tag for raw, tag in fl if all(a <= q <= b for (a, b), q in zip(raw, y))]
    if not where or 'E' in where:
        die('uncovered system')
    v = I_def(x)
    for tag in where:
        if v < (float(U) - 2e-7 if tag == 'N' else tag) - 1e-7:
            die('numerical counterexample to a leaf bound')
    hits += 1

# --- region N, 60 digits
x = [mpf(q) for q in C['x']]


def cards(x):
    out = []
    for k in range(n):
        p = [mpf(1)]
        for i in range(n):
            if i != k:
                p = [(p[j - 1] if j else 0) - x[i] * (p[j] if j < len(p) else 0) for j in range(len(p) + 1)]
        q = mp.polyval(p[::-1], x[k])
        out.append([c / q for c in p])
    return out


def Hstar(x):
    l = cards(x)
    G = [[sum(l[i][a] * l[j][b] * mpf(2) / (a + b + 1) for a in range(n) for b in range(n) if (a + b) % 2 == 0) for j in range(n)]
         for i in range(n)]
    H = [mpf(0)] * (2 * n - 1)
    for i in range(n):
        for j in range(n):
            for a in range(n):
                for b in range(n):
                    H[a + b] += G[i][j] * l[i][a] * l[j][b]
    return H, sum(G[i][i] for i in range(n))


def crit(*z):
    X = [mpf(-1)] + [-q for q in z[::-1]] + ([mpf(0)] if n % 2 else []) + list(z) + [mpf(1)]
    H, _ = Hstar(X)
    d = [i * c for i, c in enumerate(H)][1:]
    return [mp.polyval(d[::-1], q) for q in z]


m = K // 2
z = mp.findroot(crit, [x[n - 1 - m + i] for i in range(m)], tol=1e-45) if m else []
z = list(z)
X = [mpf(-1)] + [-q for q in z[::-1]] + ([mpf(0)] if n % 2 else []) + z + [mpf(1)]
H, val = Hstar(X)
if not val < mpf(U.numerator) / U.denominator:
    die('U is not above the value at x*')
small = mpf(0)
for k in range(1, len(C['r']) + 1):
    D = [-c for c in H]
    D[0] += mp.polyval(H[::-1], X[k])
    pair = n % 2 == 0 and k == n // 2 - 1
    for root in [X[k]] * 2 + ([-X[k]] * 2 if pair else []):
        q = [mpf(0)] * (len(D) - 1)
        c = mpf(0)
        for i in range(len(D) - 1, 0, -1):
            c = D[i] + c * root
            q[i - 1] = c
        small = max(small, abs(D[0] + c * root))
        D = q
    Q = [F(int(mp.nint(c * mpf(2) ** 120)), 2 ** 120) for c in D]
    Q[0] -= F(1, 10 ** 9)                              # margin, far above the rounding errors
    if not positive(Q, F(-1), R[k - 1]):
        die(f'H* <= H*(x_{k + 1}) fails on J_{k + 1}')
if small > mpf(10) ** -35:
    die('division remainder is not small')
extra = ''
if n == 4:                                             # known case: White's certificate
    y0 = z[0] ** 2
    a = abs(21 * y0 ** 3 + 9 * y0 ** 2 + 3 * y0 - 1)
    b = abs(165375 * val ** 3 - 519750 * val ** 2 + 491040 * val - 146912)
    if a > 1e-30 or b > 1e-30:
        die('n = 4 does not match the known exact answer')
    extra = ', matches the published n = 4 cubics'
print(f'n={n}: ACCEPTED  value {mp.nstr(val, 20)}, {len(low)} kernel leaves, least bound {min(low) if low else None}, '
      f'{hits} random systems ok, division remainder {mp.nstr(small, 2)}{extra}')
