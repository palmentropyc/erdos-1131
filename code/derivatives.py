"""Test (not proof): the gradient and Hessian formulas used in verify.py against finite differences of I computed from its definition."""
import random
from mpmath import mp, mpf
from verify import cardinal, grad_hess, pint, pmul
mp.dps = 60
random.seed(5)
worst = 0
for n in (4, 6, 9):
    x = sorted(mpf(random.uniform(-1, 1)) for _ in range(n))
    f = lambda y: sum(pint(pmul(p, p), mpf(1)) for p in cardinal(y, mpf(1)))
    g, H = grad_hess(x, mpf(1))
    h = mpf(10) ** -12
    def sh(*k):
        y = list(x)
        for i, s in k:
            y[i] += s * h
        return y
    for i in range(n):
        worst = max(worst, abs((f(sh((i, 1))) - f(sh((i, -1)))) / (2 * h) - g[i]) / (1 + abs(g[i])))
        for j in range(n):
            q = (f(sh((i, 1), (j, 1))) - f(sh((i, 1), (j, -1))) - f(sh((i, -1), (j, 1))) + f(sh((i, -1), (j, -1)))) / (4 * h * h)
            worst = max(worst, abs(q - H[i][j]) / (1 + abs(H[i][j])))
print('largest relative deviation', mp.nstr(worst, 3))
assert worst < 1e-12
