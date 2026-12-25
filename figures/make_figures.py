#!/usr/bin/env python3
"""Figures. Usage: python3 make_figures.py   (writes PNGs beside this file and in ../intro)

Marked points and bars are read from the certificate outputs in ../results. The profile curves and
the eigenvalue points (../results/lowest_mode.txt) are ordinary double precision numerics and are
labelled as such.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BLUE, ORANGE, AQUA, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": .8, "axes.axisbelow": True, "lines.linewidth": 2,
    "mathtext.fontset": "cm"})
EC = .5 * (float.fromhex("0x1.0a0eee2a432p-2") + float.fromhex("0x1.0a17771521901p-2"))
FC, MC = EC ** 1.5, 1.0581155

def records():
    pts, zer = [], []
    for part in "ab":
        for ln in open(os.path.join(ROOT, "results", "certificate_part_%s.txt" % part)):
            if ln.startswith("POINT"):
                t = ln.split()
                v = lambda k: .5 * (float.fromhex(t[t.index(k) + 1]) + float.fromhex(t[t.index(k) + 2]))
                pts.append((float(t[1]), v("M2") ** .5, v("Q2") ** .5, v("om2") ** .5))
            m = re.match(r"slab\s+(\d+) eps\[([\d.]+),([\d.]+)\].* z\[([\d.]+),([\d.]+)\] INDEX (-?\d+)", ln)
            if m and m.group(6) == "1":
                zer.append([float(m.group(k)) for k in (2, 3, 4, 5)])
    return np.array(sorted(set(pts))), np.array(zer)

seed = [float.fromhex(s) for s in re.findall(r"-?0x1[0-9a-f.]*p[+-]\d+",
        open(os.path.join(ROOT, "code", "proca_seed.h")).read())]
assert len(seed) == 19

def rhs(x, s, ep, g):
    mu, d, p, y, h = s
    A = 1 / (1 - ep * mu / x); w = g - d * (1 + ep * g) + mu / x; q = A * w; W = 1 + ep * q; S = p * p / x ** 2
    G = mu / x ** 2 - S / x
    return np.array([(W + 1) * S + ep / A * x * x * y * y, 2 * (1 - ep * d) * (A * W * S / x + ep * x * y * y),
                     x * x * y, -ep * A * G * y - A * q * p / x ** 2, -A * G * (1 + ep * h)])

def profile(ep, X=13.):
    """Physical radius r, f/f0 and g/f0 in the gauge N(0)=1."""
    g, x0 = np.polynomial.chebyshev.chebval(ep / .31 - 1, seed), 1e-3
    def shoot(g, t=None):
        s0 = np.array([ep * x0 ** 3 / 3, ep * x0 ** 2, x0 ** 3 / 3, 1, g / (1 + np.sqrt(1 + ep * g))], dtype=complex)
        return solve_ivp(rhs, (x0, X), s0, args=(ep, g), rtol=1e-11, atol=1e-13, method="DOP853", t_eval=t).y
    for _ in range(3):
        s = shoot(g + 1e-20j)[:, -1]
        k = np.sqrt(-(g - s[1].real * (1 + ep * g) + s[0].real / X))
        F = X * X * s[3] + k * s[2]
        g -= F.real / (F.imag / 1e-20)
    t = np.linspace(x0, X, 700); mu, d, p, y, h = shoot(g, t).real
    return t / ep ** .5, y * np.sqrt(1 + ep * g) / (1 + ep * h), (1 + ep * h) * p / t ** 2 / ep ** .5

def save(fig, *names):
    for n in names:
        fig.savefig(os.path.join(ROOT, n), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)

pts, zer = records()
f0 = pts[:, 0] ** 1.5

def shade(ax, y, l1="stable", l2="one unstable mode"):
    ax.axvline(FC, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.text(FC - .006, y, l1, ha="right", color=INK2); ax.text(FC + .006, y, l2, ha="left", color=INK2)

# Figure 1: mass, charge, binding
fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 4.1), gridspec_kw={"width_ratios": [1.35, 1]})
a.plot(f0, pts[:, 1], color=BLUE, marker="o", ms=4, label=r"mass $M$")
a.plot(f0, pts[:, 2], color=ORANGE, marker="s", ms=4, label=r"charge $\mu Q$")
a.plot([FC], [MC], "o", ms=9, mfc="white", mec=INK, mew=1.6, zorder=5)
a.annotate(r"$M_{\max}\approx 1.05812$", (FC, MC), (.2, .93), arrowprops=dict(arrowstyle="-", color=INK2))
shade(a, .2); a.set(xlabel=r"central amplitude $f_0$", ylabel=r"units of $M_{\rm Pl}^2/\mu$ and $M_{\rm Pl}^2/\mu^2$", ylim=(0, 1.2), xlim=(0, .48))
a.set_ylabel(r"in units of $M_{\rm Pl}^2/\mu$"); a.legend(frameon=False, loc="lower right"); a.set_title("(a) mass and charge", loc="left", fontsize=11)
b.plot(f0, 1 - pts[:, 1] / pts[:, 2], color=AQUA, marker="o", ms=4)
b.axvline(FC, color=INK2, lw=1, ls=(0, (4, 3)))
b.set(xlabel=r"central amplitude $f_0$", ylabel=r"$1-M/(\mu Q)$", ylim=(0, None), xlim=(0, .48)); b.set_title("(b) fractional binding energy", loc="left", fontsize=11)
fig.tight_layout(); save(fig, "figures/fig1_mass_charge.png")

# Figure 2: profiles
fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.0))
for e, c, st, lab in ((.1, BLUE, "-", "below"), (EC, ORANGE, "--", "critical"), (.5, AQUA, "-.", "above")):
    r, f, g = profile(e)
    for A_, u in zip(ax, (f, g)):
        A_.plot(r, u, color=c, ls=st, label=r"$f_0=%.4f$ (%s)" % (e ** 1.5, lab))
for A_, t, l in zip(ax, ("(a) time component: one node", "(b) radial component: no node"), (r"$f(r)/f_0$", r"$|g(r)|/f_0$")):
    A_.axhline(0, color=INK2, lw=1); A_.set(xlim=(0, 28), xlabel=r"$\mu r$", ylabel=l); A_.set_title(t, loc="left", fontsize=11)
ax[0].legend(frameon=False); fig.tight_layout(); save(fig, "figures/fig2_profiles.png")

# Figure 3: conjugate point (certified) and lowest eigenvalue (numerical)
fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 4.0))
xm = .5 * (zer[:, 0] + zer[:, 1])
a.errorbar(xm, .5 * (zer[:, 2] + zer[:, 3]), xerr=.5 * (zer[:, 1] - zer[:, 0]), yerr=.5 * (zer[:, 3] - zer[:, 2]), fmt="none", ecolor=BLUE, elinewidth=2)
a.axvline(EC, color=INK2, lw=1, ls=(0, (4, 3)))
a.text(EC - .012, 7.2, "no zero\n(index 0)", ha="right", color=INK2); a.text(.42, 7.2, "one zero\n(index 1)", color=INK2)
a.set(xlim=(0, .62), ylim=(4.5, 9.8), xlabel=r"$\varepsilon=f_0^{2/3}$", ylabel=r"position $x$ of the zero of $J$"); a.set_title("(a) certified zero of the Jacobian", loc="left", fontsize=11)
E, O = np.loadtxt(os.path.join(ROOT, "results", "lowest_mode.txt"), usecols=(0, 1), unpack=True)
b.plot(E, 1e4 * O, color=ORANGE, marker="o", ms=6); b.axhline(0, color=INK2, lw=1); b.axvline(EC, color=INK2, lw=1, ls=(0, (4, 3)))
b.set(xlim=(0, .32), xlabel=r"$\varepsilon=f_0^{2/3}$", ylabel=r"$10^4\,\Omega_0^2/\mu^2$"); b.set_title("(b) lowest eigenvalue (numerical, not certified)", loc="left", fontsize=11)
fig.tight_layout(); save(fig, "figures/fig3_index.png")

# Intro figure
fig, a = plt.subplots(figsize=(7.6, 4.2)); m = f0 < FC
F = np.r_[f0[m], FC]; a.plot(F, np.r_[pts[m, 1], MC], color=BLUE); a.plot(np.r_[FC, f0[~m]], np.r_[MC, pts[~m, 1]], color=ORANGE, ls="--")
a.plot([FC], [MC], "o", ms=9, mfc="white", mec=INK, mew=1.6, zorder=5)
a.text(FC, MC + .05, "tipping point: heaviest star", ha="center"); a.text(.075, .7, "stable", color=INK); a.text(.31, .86, "unstable", color=INK)
a.set(xlim=(0, .48), ylim=(0, 1.2), xlabel="how strong the field is at the centre", ylabel="mass of the star")
save(fig, "intro/fig_tipping_point.png")
