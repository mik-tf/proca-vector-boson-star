#!/usr/bin/env python3
"""Lowest eigenvalues of the pulsation operator, for Figure 3(b). Numerical, NOT certified.

Usage: python3 lowest_mode.py > ../results/lowest_mode.txt     (a few seconds)

The background is integrated from the seed polynomial with (2.3) and one-parameter shooting.
The weak form of (3.2) with the potential (3.3),
  int v'.phi' + (phi.Bv' - phi'.Bv)/2 + phi.Vv = Omega^2 int H^2 phi.v,
is discretised with C0 elements of degree 4 on 0.001 < x < 13, x = sqrt(eps) r, and zero
boundary values. Omega is measured with the proper time at infinity. Two meshes and two
outer radii are compared.
"""
import os, re
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = [float.fromhex(s) for s in re.findall(r"-?0x1[0-9a-f.]*p[+-]\d+", open(os.path.join(HERE, "proca_seed.h")).read())]
assert len(SEED) == 19
EPS = (.05, .10, .15, .20, .22, .25, .255, .265, .27, .30)
X0, DEG = 1e-3, 4

def rhs(x, s, ep, g):
    mu, d, p, y, h = s
    A = 1 / (1 - ep * mu / x); w = g - d * (1 + ep * g) + mu / x; q = A * w; W = 1 + ep * q; S = p * p / x ** 2
    G = mu / x ** 2 - S / x
    return np.array([(W + 1) * S + ep / A * x * x * y * y, 2 * (1 - ep * d) * (A * W * S / x + ep * x * y * y),
                     x * x * y, -ep * A * G * y - A * q * p / x ** 2, -A * G * (1 + ep * h)])

def background(ep, X, t):
    """r, p, eta, A, H, wH at the points t, gauge N(0)=1, and H at X."""
    g = np.polynomial.chebyshev.chebval(ep / .31 - 1, SEED)
    def shoot(g, t=None):
        s0 = np.array([ep * X0 ** 3 / 3, ep * X0 ** 2, X0 ** 3 / 3, 1, g / (1 + np.sqrt(1 + ep * g))], dtype=complex)
        return solve_ivp(rhs, (X0, X), s0, args=(ep, g), rtol=1e-12, atol=1e-14, method="DOP853", t_eval=t).y
    for _ in range(4):
        s = shoot(g + 1e-20j)[:, -1]
        k = np.sqrt(-(g - s[1].real * (1 + ep * g) + s[0].real / X))
        F = X * X * s[3] + k * s[2]
        g -= F.real / (F.imag / 1e-20)
    mu, d, p, y, h = shoot(g, t).real
    A = 1 / (1 - ep * mu / t); wH = 1 + ep * h; w = np.sqrt(1 + ep * g)      # H(0) = 1
    return t / ep ** .5, p, ep ** 1.5 * y, A, wH / w, wH, (1 + ep * s[4].real) / w

def potential(r, p, e, A, wH):
    W = wH ** 2; s = A ** 2 * (-p ** 4 / (4 * r ** 6) + p ** 2 / (2 * r ** 4) - 1 / (4 * r ** 2))
    V11 = (s + 3 * A * p ** 2 * e ** 2 / (2 * r ** 2) + 5 * A * p ** 2 / (2 * r ** 4) + 3 * A * p * e / r - 1.5 * A * e ** 2
           + A - 1.5 * A / r ** 2 + 15 / (4 * r ** 2) + W * (3 - A * p ** 4 / (2 * r ** 6) + A * p ** 2 / (2 * r ** 4)))
    V12 = 2 * wH * (r ** 2 * e / p - 1 / r + A * p * e / r ** 2 - A * p ** 2 / r ** 3 - A * p ** 3 * e / r ** 4)
    V22 = (s - A * p ** 2 * e ** 2 / (2 * r ** 2) + A * p ** 2 / (2 * r ** 4) - A * p * e / r + A * e ** 2 / 2 - A
           + A / (2 * r ** 2) - 1 / (4 * r ** 2) - 4 * r * e / p + 2 * r ** 4 * e ** 2 / p ** 2
           + W * (1 + 3 * A * p ** 4 / (2 * r ** 6) - 3 * A * p ** 2 / (2 * r ** 4)))
    return V11, V12, V22

def spectrum(ep, X, ne):
    node = np.cos(np.pi * np.arange(DEG, -1, -1) / DEG)
    C = np.linalg.inv(np.vander(node, increasing=True))          # columns: Lagrange basis
    q, wt = np.polynomial.legendre.leggauss(DEG + 3)
    L = np.vander(q, DEG + 1, increasing=True) @ C
    D = np.array([[j * a ** (j - 1) if j else 0. for j in range(DEG + 1)] for a in q]) @ C
    ed = np.linspace(X0, X, ne + 1); hh = np.diff(ed) / 2
    t = (ed[:-1, None] + hh[:, None] * (1 + q)).ravel()
    r, p, e, A, H, wH, Hinf = background(ep, X, t)
    V11, V12, V22 = (v / ep for v in potential(r, p, e, A, wH)); b = 2 * wH / ep ** .5
    n = ne * DEG + 1; K = np.zeros((2 * n, 2 * n)); M = np.zeros_like(K); nq = len(q)
    for i in range(ne):
        s = slice(i * nq, (i + 1) * nq); I = np.arange(i * DEG, (i + 1) * DEG + 1); J = I + n; w = wt * hh[i]; d = D / hh[i]
        m = lambda c, a, z: a.T @ ((c * w)[:, None] * z)
        st = m(np.ones(nq), d, d)
        K[np.ix_(I, I)] += st + m(V11[s], L, L); K[np.ix_(J, J)] += st + m(V22[s], L, L)
        c = m(V12[s], L, L) + .5 * (m(b[s], L, d) - m(b[s], d, L))   # row phi_1, column v_2
        K[np.ix_(I, J)] += c; K[np.ix_(J, I)] += c.T
        g = m(H[s] ** 2, L, L); M[np.ix_(I, I)] += g; M[np.ix_(J, J)] += g
    keep = np.r_[1:n - 1, n + 1:2 * n - 1]
    return ep * Hinf ** 2 * eigh(K[np.ix_(keep, keep)], M[np.ix_(keep, keep)], eigvals_only=True, subset_by_index=[0, 1])

if __name__ == "__main__":
    print("# numerical, not certified: lowest two eigenvalues Omega^2/mu^2 (proper time at infinity)")
    print("# columns: eps, Omega_0^2, Omega_1^2, |change| of Omega_0^2 with a finer mesh, with outer radius 12")
    for ep in EPS:
        a, c, x = spectrum(ep, 13., 40), spectrum(ep, 13., 60), spectrum(ep, 12., 40)
        print("%.3f % .4e % .4e %.0e %.0e" % (ep, c[0], c[1], abs(a[0] - c[0]), abs(x[0] - c[0])))
