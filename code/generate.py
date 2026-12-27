"""Search (floating point, no rigour needed) for a certificate for n nodes; writes ../certs/n<k>.json.

usage: generate.py n
The tree splits the ordered interior nodes -1 <= x_2 <= ... <= x_{n-1} <= 1.  A leaf is either 'N' (the box lies in
the region handled by the kernel of the optimum itself) or a rational symmetric kernel Z together with upper bounds c_k."""
import json, os, sys, time
from fractions import Fraction as Fr
import numpy as np
from optimum import basis, symmetric_optimum

n = int(sys.argv[1])
K = n - 2
BITS = 30          # kernels are rounded to multiples of 2^-BITS
GRID = 20          # box end points are multiples of 2^-GRID
xs, val = symmetric_optimum(n)
U = Fr(int(np.ceil(val * 10**7)) + 1, 10**7)          # rational upper bound for the optimum (checked by verify.py)
Uf = float(U)

Vs = basis(xs, n)
Ys = np.linalg.inv(Vs.T @ Vs)
hs = lambda t: ((basis(t, n) @ Ys) ** 2).sum(1)
t = np.linspace(-1, 1, 400001)
ht = hs(t)
r = [Fr(1)] * n                                       # x_k <= r_k for the left half, mirrored for the right half
for k in range(1, (n - 1) // 2):
    v = hs(xs[k:k + 1])[0]
    bad = np.where((ht > v) & (t > xs[k] + .002 * (xs[k + 1] - xs[k])))[0]
    if len(bad):
        # 2 per cent back from the crossing towards x_k: leaves a margin for the rigorous check
        r[k] = Fr(int(np.floor((t[bad[0]] - .02 * (t[bad[0]] - xs[k])) * 2**GRID)), 2**GRID)
l = [-q for q in r[::-1]]

G5 = np.cos(np.pi * np.arange(5) / 4)[::-1]
FG = np.linspace(-1, 1, 401)
e = basis([-1., 1.], n)
M0 = e.T @ e + 1e-7 * np.eye(n)


def relax(lo, hi, rounds=60, inner=40):
    """Minimise tr M^-1 over designs with one unit of mass at -1, at 1 and in each [lo_k,hi_k]."""
    lo = np.array(lo, float); hi = np.array(hi, float)
    pts = [np.unique((a + b) / 2 + (b - a) / 2 * G5) for a, b in zip(lo, hi)]
    w = [np.ones(len(p)) / len(p) for p in pts]
    fine = [(a + b) / 2 + (b - a) / 2 * FG for a, b in zip(lo, hi)]
    FP = basis(np.concatenate(fine), n)
    best, bY = -1, None
    for _ in range(rounds):
        A = basis(np.concatenate(pts), n)
        idx = np.concatenate([[k] * len(p) for k, p in enumerate(pts)])
        W = np.concatenate(w)
        for _ in range(inner):
            Y = np.linalg.inv(M0 + (A * W[:, None]).T @ A)
            h = ((A @ Y) ** 2).sum(1)
            W = W * np.sqrt(h / np.bincount(idx, W * h, K)[idx])
            W /= np.bincount(idx, W, K)[idx]
        Y = np.linalg.inv(M0 + (A * W[:, None]).T @ A)
        hf = ((FP @ Y) ** 2).sum(1).reshape(K, -1)
        lb = np.trace(Y) ** 2 / (((e @ Y) ** 2).sum() + hf.max(1).sum())
        if lb > best:
            best, bY = lb, Y
        spread = [((W[idx == k] * pts[k] ** 2).sum() - (W[idx == k] * pts[k]).sum() ** 2,
                   (W[idx == k] * pts[k]).sum()) for k in range(K)]
        if best > Uf * (1 + 2e-5) or np.trace(Y) < Uf * (1 - 1e-7):
            break
        am = hf.argmax(1)
        npts, nw = [], []
        for k in range(K):
            p, ww = pts[k], W[idx == k]
            keep = ww > 1e-4
            p, ww = p[keep], ww[keep]
            x = fine[k][am[k]]
            if np.min(np.abs(p - x)) > 1e-9:
                p, ww = np.append(p, x), np.append(ww * .9, .1)
            npts.append(p); nw.append(ww / ww.sum())
        pts, w = npts, nw
    return best, bY, spread


def pack(Y, lo, hi):
    s = np.sqrt((2 * np.arange(n) + 1) / 2)
    Z = Y * np.outer(s, s)                            # kernel in the basis P_i(t) P_j(s)
    Z = Z / np.abs(Z).max()
    Zi = np.rint(Z * 2**BITS).astype(object)
    Zi = [[int(Zi[min(i, j)][max(i, j)]) for j in range(n)] for i in range(n)]
    Zf = np.array(Zi, float) / 2**BITS
    S = 2 / (2 * np.arange(n) + 1.)
    from numpy.polynomial import legendre as L
    h = lambda q: ((L.legvander(np.asarray(q, float), n - 1) @ Zf) ** 2 * S).sum(1)
    c = []
    for a, b in zip(lo, hi):
        a, b = float(a), float(b)
        g = np.linspace(a, b, 20001)
        c.append(int(np.ceil(h(g).max() * (1 + 1e-6) * 2**BITS)) + 1)
    return dict(Z=[Zi[i][i:] for i in range(n)], c=c)


def tighten(lo, hi):
    lo, hi = list(lo), list(hi)
    for k in range(1, K):
        lo[k] = max(lo[k], lo[k - 1])
    for k in range(K - 2, -1, -1):
        hi[k] = min(hi[k], hi[k + 1])
    return lo, hi


count = dict(N=0, Z=0, empty=0, split=0)
T0 = time.time()


def build(lo, hi, depth):
    lo, hi = tighten(lo, hi)
    if any(a > b for a, b in zip(lo, hi)):
        count['empty'] += 1
        return 'E'
    if all(a >= q for a, q in zip(lo, l[1:-1])) and all(b <= q for b, q in zip(hi, r[1:-1])):
        count['N'] += 1
        return 'N'
    best, Y, spread = relax(lo, hi)
    if best > Uf * (1 + 1e-5):
        count['Z'] += 1
        return pack(Y, lo, hi)
    count['split'] += 1
    if depth > 80 or time.time() - T0 > float(os.environ.get('TL', '600')):
        sys.exit(f'n={n}: gave up at depth {depth}: {count}')
    k = int(np.argmax([s for s, _ in spread]))
    a, b = lo[k], hi[k]
    if a < r[k + 1] < b and r[k + 1] < 1:
        m = r[k + 1]
    elif a < l[k + 1] < b and l[k + 1] > -1:
        m = l[k + 1]
    else:
        m = min(max(spread[k][1], float(a + (b - a) / 10)), float(b - (b - a) / 10))
        m = Fr(int(round(m * 2**GRID)), 2**GRID)
    hi1, lo2 = list(hi), list(lo)
    hi1[k] = m
    lo2[k] = m
    return dict(k=k, m=str(m), L=build(lo, hi1, depth + 1), R=build(lo2, hi, depth + 1))


tree = build([Fr(-1)] * K, [Fr(1)] * K, 0)
os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'certs'), exist_ok=True)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'certs', f'n{n}.json')
json.dump(dict(n=n, U=str(U), bits=BITS, r=[str(q) for q in r[1:(n + 1) // 2]],
               x=[repr(float(q)) for q in xs], tree=tree), open(out, 'w'), separators=(',', ':'))
print(f'n={n} U={U} ({val:.12f}) leaves={count} time={time.time()-T0:.2f}s')
