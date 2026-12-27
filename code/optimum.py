"""Floating-point helpers: orthonormal Legendre basis, I(x), its gradient and Hessian, and a
damped Newton search for the symmetric critical point.  Nothing here is part of the proof."""
import numpy as np
from numpy.polynomial import legendre as L


def basis(x, n):
    return L.legvander(np.asarray(x, float), n - 1) * np.sqrt((2 * np.arange(n) + 1) / 2)


def value_grad_hess(x):
    n = len(x)
    c = np.diag(np.sqrt((2 * np.arange(n) + 1) / 2))
    V = basis(x, n)
    V1 = L.legvander(x, n - 2) @ L.legder(c)
    V2 = L.legvander(x, n - 3) @ L.legder(c, 2)
    A = np.linalg.inv(V)                      # columns: coefficients of l_k
    B = A.T @ A                               # B_jk = int l_j l_k
    D1, D2 = V1 @ A, V2 @ A                   # D1[i,k] = l_k'(x_i)
    g = -2 * np.einsum('ik,ik->i', D1, B)
    S = B @ D1.T
    H = 2 * (D1 * S + (D1 * S).T + B * (D1 @ D1.T))
    H[np.diag_indices(n)] -= 2 * np.einsum('ik,ik->i', D2, B)
    return (A * A).sum(), g, H


def symmetric_optimum(n):
    x = np.cos(np.pi * np.arange(n) / (n - 1))[::-1].copy()
    f, g, H = value_grad_hess(x)
    for _ in range(200):
        s = np.zeros(n)
        s[1:-1] = -np.linalg.solve(H[1:-1, 1:-1], g[1:-1])
        t = 1.0
        while True:
            y = x + t * s
            y = (y - y[::-1]) / 2
            if np.all(np.diff(y) > 0) and value_grad_hess(y)[0] <= f + 1e-13:
                break
            t /= 2
            if t < 1e-10:
                break
        x = y
        f, g, H = value_grad_hess(x)
        if np.abs(s).max() < 1e-12:
            break
    return x, f
