#!/usr/bin/env python3
"""Counterexample search at the edges of the hypotheses of every statement of the paper.

Usage: python3 boundary_scan.py > ../results/boundary_scan.txt      (about one minute, 2 processes)

Numerical, NOT certified, and not part of any proof. Nothing is shared with proca_cert.c: the
background is integrated here by an adaptive Runge-Kutta method, the algebraic statements are tested
with mpmath at 40 digits, and the index is also counted from the operator (3.2)-(3.3) itself.
A point counts as a counterexample if any of its tests fails. The exit code is 0 only if none does.
"""
import sys
from multiprocessing import Pool
import numpy as np
from scipy.integrate import solve_ivp
from mpmath import mp, mpf, mpc, sqrt, exp, matrix, eigh

mp.dps = 40
EMAX = 39 / 64
EC = (0.259822579698, 0.259855137506)          # certified interval for the critical epsilon
SLAB = [k / 64 for k in range(1, 39)]          # slab boundaries

def rhs(x, s, e, g):
    m, d, p, y = s[:4]
    n = 1 - e * m / x; A = 1 / n; q = A * (g - d * (1 + e * g) + m / x); W = 1 + e * q; u = p * p / x**2
    return [(W + 1) * u + e * n * x * x * y * y, 2 * (1 - e * d) * A * (W * u / x + e * n * x * y * y),
            x * x * y, -e * A * (m / x**2 - u / x) * y - A * q * p / x**2]

def start(x, e, g):
    p = x**3 / 3 - (e * e + g) * x**5 / 30
    return [e * x**3 / 3 - 2 * (3 * e**3 + e * g - 1) * x**5 / 45, 0.0 + (e + 1 / 9.) * x * x * e / (e + 1 / 9.),
            p, 1 - (e * e + g) * x * x / 6]

def flow(e, g, X=14.0, xs=None):
    # start close to the origin; the O(x0^4) start error is below the tolerance
    return solve_ivp(rhs, (2e-3, X), start(2e-3, e, g), args=(e, g), method="DOP853", rtol=1e-12, atol=1e-15, t_eval=xs)

def miss(e, g, X=14.0):
    s = flow(e, g, X); m, d, p, y = s.y[:, -1]
    if s.t[-1] < X or not np.isfinite(p): return np.nan
    A = 1 / (1 - e * m / X); q = A * (g - d * (1 + e * g) + m / X)
    k = np.sqrt(max(-A * q + 2 / X**2, 1e-3))
    return X * X * y + (k - 1 / X) * p                 # p'+(k-1/x)p : growing part

def solve(e, g0, X=14.0):
    a, b = g0, g0 + 1e-7; fa, fb = miss(e, a, X), miss(e, b, X)
    for _ in range(12):
        if fb == fa: break
        a, b, fa = b, b - fb * (b - a) / (fb - fa), fb
        fb = miss(e, b, X)
        if abs(b - a) < 2e-15: break
    return b

def staged(e, g):
    """A rough guess is improved on short intervals first: the unwanted solution grows like exp(x)."""
    for X in (6.0, 7.0, 8.0, 10.0, 12.0, 14.0): g = solve(e, g, X)
    return g

def table():
    """Continuation in epsilon from the Newtonian limit, independent of the archived records."""
    # the lowest state: smallest gamma with a decaying solution; first on a short interval, where
    # trial solutions stay bounded, then refined out to x = 14
    gs = np.linspace(0.9, 1.9, 101); f = [miss(1e-9, g, 6.0) for g in gs]; g = None
    for i in range(100):
        if f[i] * f[i + 1] < 0:
            g = gs[i] - f[i] * (gs[i + 1] - gs[i]) / (f[i + 1] - f[i]); break
    g = staged(1e-9, g)
    y = flow(1e-9, g, xs=np.linspace(.01, 12, 400)).y
    if not ((y[2] > 0).all() and (np.diff(np.sign(y[3])) != 0).sum() == 1): sys.exit("no nodeless start")
    es = [1e-9]; G = [g]
    for e in np.linspace(0, EMAX, 79)[1:]:
        p = G[-1] if len(G) < 3 else np.polyval(np.polyfit(es[-4:], G[-4:], len(G[-4:]) - 1), e)
        es.append(e); G.append(staged(e, p))
    return es, G

def guess(e):
    j = min(max(int(np.searchsorted(TE, e)) - 3, 0), len(TE) - 6)
    return np.polyval(np.polyfit(np.array(TE[j:j + 6]) - e, TG[j:j + 6], 5), 0.0)

def mass2(e, g=None):
    g = solve(e, guess(e)) if g is None else g
    return e * flow(e, g).y[0, -1]**2 / 4, g

def star(job):
    kind, e = job; bad = []
    g = solve(e, guess(e)); xs = np.linspace(.02, 14, 700); s = flow(e, g, xs=xs); m, d, p, y = s.y
    if kind == "branch":
        if not (p > 0).all(): bad.append("p has a zero")
        z = np.nonzero(y[:-1] * y[1:] < 0)[0]
        if len(z) != 1 or abs(y[z[0]] - y[z[0] + 1]) < 1e-9: bad.append("nodes of f: %d" % len(z))
        om2 = (1 + e * g) * (1 - e * d[-1])
        if not 0 < om2 < 1: bad.append("omega")
        if not (1 - e * m / xs > 0).all(): bad.append("horizon")
        n = 1 - e * m / xs; sg = 1 / np.sqrt(1 - e * d)
        # M and Q by quadrature in the areal radius: Q = int w H p^2 / r^2 dr
        wH = np.sqrt(1 + e * g) / n / sg; f = wH * p * p / xs**2
        Q = np.sqrt(e) * np.sum((f[1:] + f[:-1]) / 2 * np.diff(xs)); M = np.sqrt(e) * m[-1] / 2
        if e > 5e-3 and not M < Q: bad.append("M<Q")
        # local uniqueness: the matching function changes sign once across the excluded strip
        dl = .038 * 2.**-20; a, b = miss(e, g - dl), miss(e, g + dl); c1, c2 = miss(e, g - dl / 2), miss(e, g + dl / 2)
        if not (a * b < 0 and a * c1 > 0 and b * c2 > 0 and abs(a) > abs(c1) and abs(b) > abs(c2)): bad.append("uniqueness")
    if kind == "mass":
        h = min(1e-4, e / 4); D = (mass2(e + h)[0] - mass2(e - h)[0]) / (2 * h)
        if e < EC[0] and not D > 0: bad.append("dM/df0 sign %g" % D)
        if e > EC[1] and not D < 0: bad.append("dM/df0 sign %g" % D)
        if not mass2(e, g)[0] <= 1.11960908737 + 1e-9: bad.append("M above M_max")
    if kind == "index":
        # J = U_eps z_gamma - Z_eps p_gamma with exact tangents (complex step 1e-30 through the flow);
        # adding a multiple of the gamma tangent to the eps tangent does not change J.
        X = 16.0; xs = np.linspace(.4, X, 781); h = 1e-30j
        dg = flow(e, g + h, X, xs).y.imag / 1e-30; de = flow(e + h, g, X, xs).y.imag / 1e-30
        s = flow(e, g, X, xs).y; r = np.array([rhs(x, s[:, i], e, g) for i, x in enumerate(xs)]).T
        U = 2 * e * de[2] + xs * r[2]; Z = 2 * e * de[0] + s[0] + xs * r[0]
        J = U * dg[0] - Z * dg[2]; T = xs >= 14; want = 0 if e < EC[0] else 1
        if (np.sign(J[:-1]) != np.sign(J[1:])).sum() != want: bad.append("zeros of J")
        zt = -dg[2] / xs
        if not (zt[T] > 0).all() or not (np.diff(zt[T]) > 0).all(): bad.append("tail: zeta")
        if not (np.sign(J[T]) == 1 - 2 * want).all(): bad.append("tail: sign of J against sign of dM/deps")
        if not J[0] > 0: bad.append("origin: sign of J")
    if kind == "operator":
        want = 0 if e < EC[0] else 1
        n0 = frame(e, g, 0.0); n1 = frame(e, g, -50.0, min(14.0, 300 / np.sqrt(50 / e)))   # shorter: growth exp(sqrt(50/e) x)
        if n0 != want: bad.append("L has %d negative directions" % n0)
        if n1 != 0: bad.append("eigenvalue below -50")
    return kind, e, bad

def frame(e, g, O2, X=14.0):
    """zeros of the regular frame determinant of L v = O2 H^2 v, from (3.2) and (3.3), in x."""
    w2 = 1 + e * g; w = np.sqrt(w2); se = np.sqrt(e)
    def f(x, s):
        b = rhs(x, s[:4], e, g); m, d, p, y = s[:4]; r = x / se
        A = 1 / (1 - e * m / x); H = A * np.sqrt(1 - e * d); eta = b[2] * se / r**2; q = 2 * w * H
        # B' = 2w H' J, H' = H (A'/A - sigma'/sigma) / 2-type terms from (2.2)
        dA = A * A * e * (b[0] / x - m / x**2) * se; dH = np.sqrt(1 - e * d) * dA - A * e * b[1] * se / (2 * np.sqrt(1 - e * d))
        w2H2 = w2 * H * H; P2 = p * p
        V11 = -A*A*P2*P2/(4*r**6) + A*A*P2/(2*r**4) - A*A/(4*r*r) + 3*A*P2*eta**2/(2*r*r) + 5*A*P2/(2*r**4) + 3*A*p*eta/r - 1.5*A*eta**2 + A - 1.5*A/r**2 + 3.75/r**2 + w2H2*(3 - A*P2*P2/(2*r**6) + A*P2/(2*r**4))
        V12 = 2*w*H*(r*r*eta/p - 1/r + A*p*eta/r**2 - A*P2/r**3 - A*P2*p*eta/r**4)
        V22 = -A*A*P2*P2/(4*r**6) + A*A*P2/(2*r**4) - A*A/(4*r*r) - A*P2*eta**2/(2*r*r) + A*P2/(2*r**4) - A*p*eta/r + A*eta**2/2 - A + A/(2*r*r) - .25/r**2 - 4*r*eta/p + 2*r**4*eta**2/P2 + w2H2*(1 + 1.5*A*P2*P2/r**6 - 1.5*A*P2/r**4)
        out = list(b)
        for j in (4, 8):
            v1, v2, z1, z2 = s[j:j + 4]                     # z = dv/dx
            c = w * dH                                      # half of B' off the diagonal
            out += [z1, z2, (q * z2 * se + V11 * v1 + (V12 + c) * v2 - O2 * H * H * v1) / e,
                    (-q * z1 * se + (V12 - c) * v1 + V22 * v2 - O2 * H * H * v2) / e]
        return out
    x0 = 2e-3; s0 = start(x0, e, g) + [1, 0, 2 / x0, 0, 0, 1, 0, 3 / x0]
    s = solve_ivp(f, (x0, X), s0, method="DOP853", rtol=1e-10, atol=1e-13, t_eval=np.linspace(.01, X, 1400)).y
    D = s[4] * s[9] - s[5] * s[8]
    if not np.isfinite(D).all(): return -1
    return int((np.sign(D[:-1]) != np.sign(D[1:])).sum())

# ---------------------------------------------------------------- algebraic statements, 40 digits
def algebra():
    R = {}
    def put(name, ok, what):
        a = R.setdefault(name, [0, []]); a[0] += 1
        if not ok: a[1].append(what)
    tol = mpf(10)**-30
    # Lemma sa: symbol, at omega -> 0, omega -> 1, k -> 0 and k -> infinity
    ws = [mpf(10)**-j for j in (12, 8, 4, 2, 1)] + [1 - mpf(10)**-j for j in (12, 8, 4, 2, 1)] + [mpf(1) / 2, mpf("0.8735"), mpf("0.8736")]
    ks = [mpf(0)] + [mpf(10)**j for j in (-12, -6, -3, -1, 0, 1, 3, 6)] + [-mpf(1), -mpf(10)**-6]
    for w in ws:
        ka = sqrt(1 - w * w)
        for k in ks:
            c = k * k + ka * ka
            E = sorted(eigh(matrix([[c + 4 * w * w, 2 * w * mpc(-ka, k)], [2 * w * mpc(-ka, -k), c]]), eigvals_only=True))
            u = sqrt(1 + k * k); sc = 1 + k * k
            ok = abs(E[0] - (u - w)**2) < tol * sc and abs(E[1] - (u + w)**2) < tol * sc and E[0] >= (1 - w)**2 - tol * sc and E[0] > 0
            put("Lemma sa (symbol)", ok, (w, k))
    # Lemma tail: extremal forcing E = +-E0 exp(-k'(x-X)), also switched on or off at a point
    for k0 in (mpf(1) / 7, mpf(1) / 7 + mpf(10)**-10, mpf(1) / 2, mpf(1), mpf(3)):
        kp = k0 / 2; E0 = mpf(1); g = k0 * k0 - kp * kp
        for zX in (mpf(0), mpf(10)**-20, mpf(1), -mpf(1), mpf(10)**6):
            for sg in (1, -1):
                for a in (mpf(0), mpf(1) / 1000, mpf(1), mpf(10)):      # forcing lives on t >= a, or on t <= a
                    for side in (0, 1):
                        def I(lo, hi, c): return (exp(c * hi) - exp(c * lo)) / c     # int exp(c t)
                        inf = mpf(4000)
                        L, H = (a, inf) if side == 0 else (mpf(0), a)
                        if L == H: continue
                        good = True
                        for t in (mpf(0), mpf(10)**-8, mpf(1) / 100, a, a + mpf(1) / 10, mpf(5), mpf(40)):
                            m1 = min(max(t, L), H)
                            z = zX * exp(-k0 * t) - sg * E0 / (2 * k0) * (exp(-k0 * t) * I(L, m1, k0 - kp) + exp(k0 * t) * I(m1, H, -k0 - kp) - exp(-k0 * t) * I(L, H, -k0 - kp))
                            good &= abs(z) <= (abs(zX) + E0 / g) * exp(-kp * t) * (1 + tol) + tol
                        good &= abs(E0 * I(L, H, -k0 - kp)) <= E0 / (k0 + kp) * (1 + tol)
                        put("Lemma tail (kernel bounds)", good, (k0, zX, sg, a, side))
    # Lemma jtail: k'X >= 1 makes x exp(-k'(x-X)) decrease; Cauchy factor 4/3 < 3/2 at |s| = 1/2
    X = mpf(14)
    for ex in [mpf(0)] + [mpf(10)**-j for j in range(1, 21)]:
        kp = (1 + ex) / X
        for n in (1, 2):
            for t in (mpf(10)**-10, mpf(10)**-3, mpf(1), mpf(30)):
                put("Lemma jtail (k'X at 1)", (X + t) * exp(-n * kp * t) < X, (ex, n, t))
    for r in (mpf(1) / 2, mpf(1) / 2 - mpf(10)**-12, mpf(0), mpf(1) / 4):
        for j in range(24):
            a = mpf(j) / 24
            for sgn in (1, -1):
                s = sgn * r                       # Blaschke factor, the extremal function
                d = (1 - a * a) / (1 - a * s)**2
                put("Lemma jtail (derivative factor)", d <= mpf(4) / 3 + tol, (r, a, sgn))
    # Lemma origin: x^-8 J by series in x with exact parameter derivatives
    h = mpf(10)**-12
    for e in [mpf(10)**-j for j in (12, 9, 6, 4, 3, 2, 1)] + [mpf(39) / 64, mpf("0.25984")]:
        for g in (mpf(-3), mpf(-2), mpf(-1), mpf(-1) / 10**9, mpf(0), mpf(1), -e * e, -e * e + mpf(10)**-15, mpf(10), mpf(-10)):
            def ser(e, g):                         # coefficients of the solution of (2.3) through x^5
                p5 = -(e * e + g) / 30; m3 = e / 3
                # m' = (W+1) p^2/x^2 + e n x^2 y^2 with W=1+e q, y=p'/x^2=1+5 p5 x^2, n=1-e m3 x^2, q=g+O(x^2)
                m5 = ((2 + e * g) / 9 + e * (10 * p5 - e * m3)) / 5
                return p5, m3, m5
            P = ser(e, g); dgP = [(u - v) / (2 * h) for u, v in zip(ser(e, g + h), ser(e, g - h))]
            deP = [(u - v) / (2 * h) for u, v in zip(ser(e + h, g), ser(e - h, g))]
            U3 = mpf(1); Z3 = 2 * e * deP[1] + P[1] + 3 * P[1]
            c8 = U3 * dgP[2] - Z3 * dgP[0]
            ok = abs(P[2] + 2 * (3 * e**3 + e * g - 1) / 45) < tol * 100 and abs(c8 - e / 45) < mpf(10)**-20 and c8 > 0
            put("Lemma origin", ok, (e, g))
    return R

def init(a, b):
    global TE, TG
    TE, TG = a, b

def main():
    R = algebra(); te, tg = table()
    init(te, tg)
    J = []
    near = [mpf(10)**-j for j in range(1, 6)]
    lo = list(np.geomspace(1e-7, 1e-2, 30)); hi = [0.4756**(2 / 3.) * (1 - d) for d in (0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3)] + [EMAX]
    sl = [t + s * d for t in SLAB for d in (0, 1e-9) for s in (1, -1)]
    J += [("branch", e) for e in lo + hi + sl]
    dd = np.geomspace(1e-5, 1e-2, 45)
    J += [("mass", e) for e in [EC[0] - d for d in dd] + [EC[1] + d for d in dd] + lo[::3] + hi[:-1] + SLAB[::4]]
    di = np.linspace(.012, .06, 20)
    J += [("index", e) for e in [EC[0] - d for d in di] + [EC[1] + d for d in di] + list(np.geomspace(1e-4, 1e-2, 8)) + [.45, .52, .58, .6]]
    J += [("operator", e) for e in [EC[0] - d for d in di] + [EC[1] + d for d in di] + [.01, .02, .05, .45, .52, .58, .6]]
    name = dict(branch="Theorem branch (1)-(4)", mass="Theorem mass", index="Lemmas jac, origin, index, jtail (zeros of J)",
                operator="Theorem stab, Lemmas index, zero (operator L)")
    with Pool(2, init, (te, tg)) as P:
        for k, e, bad in P.imap(star, J, chunksize=4):
            a = R.setdefault(name[k], [0, []]); a[0] += 1
            if bad: a[1].append(("eps=%.12g" % e, bad))
    tot = cex = 0
    for k, (n, b) in R.items():
        print("%-52s points %4d counterexamples %d" % (k, n, len(b))); tot += n; cex += len(b)
        for x in b[:4]: print("   ", x)
    print("TOTAL points %d counterexamples %d" % (tot, cex))
    return 0 if cex == 0 and tot >= 1000 else 1

if __name__ == "__main__":
    sys.exit(main())
