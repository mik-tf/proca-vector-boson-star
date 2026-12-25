"""Exact outward-rounding audit of every certified decimal bound in the paper, its introduction and the certificate.

All comparisons use exact rational arithmetic (fractions.Fraction): a decimal is read as the exact
rational it denotes and a hexadecimal value as the exact dyadic number.  Square roots and 3/2 powers
are compared through exact squares.  No rounding occurs in any test.
A lower bound must be <= the certified lower end and an upper bound >= the certified upper end.
Usage: python3 audit_bounds.py certificate_part_a.txt certificate_part_b.txt paper.md intro.md
Exit status 0 only if no bound is rounded inward and every expected bound was found.
"""
import re, sys
from fractions import Fraction as Fr
D = Fr
H = lambda s: Fr(float.fromhex(s))
A, B, paper, intro = [open(f).read() for f in sys.argv[1:5]]
n = 0; bad = 0
def t(ok, what):
    global n, bad
    n += 1
    if not ok: bad += 1; print('INWARD OR MISSING:', what)
def rng(lo, hi, L, U, what, p=1):
    """lo^p <= L and U <= hi^p, all ends positive when p > 1 (exact)."""
    t(D(lo)**p <= L, '%s lower %s' % (what, lo)); t(U <= D(hi)**p, '%s upper %s' % (what, hi))
def find(pat, txt, what):
    m = re.search(pat, txt)
    t(m is not None, what + ' (text not found)')
    return m.groups() if m else None
num = r'(-?[0-9.]+)'
# --- critical block of the certificate: decimals against the hexadecimal ends on the same line
crit = {}
for name in ('eps_c', 'f0c^2', 'Mmax^2', 'omega_c^2', 'mu_c', 'b_c'):
    m = re.search(re.escape(name) + r' in \[([^,]+),([^\]]+)\]\s+hex \[([^,]+),([^\]]+)\]', A)
    if not m: t(False, 'certificate line ' + name); continue
    L, U = H(m[3]), H(m[4]); crit[name] = (L, U); rng(m[1], m[2], L, U, 'certificate ' + name)
eL, eU = crit['eps_c']; ML, MU = crit['Mmax^2']; oL, oU = crit['omega_c^2']; fL, fU = crit['f0c^2']
t(fL <= eL**3 and eU**3 <= fU, 'f0c^2 contains eps_c^3')
# --- slab lines
S = {}; P = None
for l in (A + B).splitlines():
    if l.startswith('POINT'): P = l.split()
    m = re.match(r'slab +(\d+) eps\[([0-9.]+),([0-9.]+)\] T (\S+) TU (\S+) .*? bmax (\S+) prof .*?z\[([0-9.]+),([0-9.]+)\] INDEX (-?\d+)', l)
    if m:
        i = int(m[1]); S[i] = dict(P=P, T=D(m[4]), TU=D(m[5]), b=D(m[6]), z=(m[7], m[8]), idx=int(m[9]))
        t(D(m[2]) == Fr(i, 64) and D(m[3]) == Fr(i+1, 64), 'slab range')
    m = re.match(r'CLASS (\d+) halfwidth (\S+)', l)
    if m: S.setdefault(int(m[1]), {})['hw'] = H(m[2])
t(sorted(S) == list(range(39)) and all('hw' in s and 'P' in s for s in S.values()), '39 slabs')
# --- printed theorem bounds
for txt, nm in ((paper, 'paper'),):
    g = find(r'f_0\^\{\\mathrm c\}\\in\[' + num + r',\\,' + num + r'\]', txt, 'f0c'); g and rng(*g, eL**3, eU**3, nm + ' f0c', 2)
    g = find(r'\\omega_\{\\mathrm c\}\\in\[' + num + r',\\,' + num + r'\]', txt, 'omega_c'); g and rng(*g, oL, oU, nm + ' omega_c', 2)
    g = find(r'M_\{\\max\}=M\(f_0\^\{\\mathrm c\}\)\\in\[' + num + r',\\,' + num + r'\]', txt, 'Mmax'); g and rng(*g, ML, MU, nm + ' Mmax', 2)
    g = find(r'\\varepsilon_\{\\mathrm c\}\\in\[' + num + r',\\;' + num + r'\]', txt, 'eps_c'); g and rng(*g, eL, eU, nm + ' eps_c')
    g = find(r'M_\{\\max\}\^2\\in\[' + num + r',\\;' + num + r'\]', txt, 'Mmax^2'); g and rng(*g, ML, MU, nm + ' Mmax^2')
g = find(r'between \$([0-9.]+)\$ and \$([0-9.]+)\$', intro, 'intro Mmax'); g and rng(*g, ML, MU, 'intro Mmax', 2)
# every other "[a, b]" written with the leading digits of the critical mass or amplitude, wherever it occurs
for txt, nm in ((paper, 'paper'), (intro, 'intro')):
    for a in re.findall(r'1\.058[0-9]{4}', txt): t(D(a)**2 <= ML or D(a)**2 >= MU, nm + ' stray ' + a)
# amplitude range: 0.4756 lies inside (39/64)^(3/2) = 0.47569...
c = Fr(39, 64)**3
t(D('0.4756')**2 < c and D('0.47569')**2 <= c < D('0.47570')**2, 'range 0.4756')
t(sum(1 for _ in re.finditer(r'0\.4756', paper)) > 0, '0.4756 present')
# --- Table 1
rows = re.findall(r'^\| ([0-9.]+) \| ([0-9.]+) \| \[([0-9.]+), ([0-9.]+)\] \| \[([0-9.]+), ([0-9.]+)\] \| \[([0-9.]+), ([0-9.]+)\] \|', paper, re.M)
t(len(rows) == 11, 'Table 1 has 11 rows')
by = {Fr(s['P'][1]): s['P'] for s in S.values()}
for r in rows:
    p = by.get(D(r[0])); t(p is not None, 'Table 1 centre ' + r[0])
    if not p: continue
    rng(r[2], r[3], H(p[6]), H(p[7]), 'Table 1 M ' + r[0], 2)
    rng(r[4], r[5], H(p[9]), H(p[10]), 'Table 1 muQ ' + r[0], 2)
    rng(r[6], r[7], H(p[12]), H(p[13]), 'Table 1 omega ' + r[0], 2)
    u = Fr(1, 2*10**5); t((D(r[1])-u)**2 <= D(r[0])**3 <= (D(r[1])+u)**2, 'Table 1 f0 nearest ' + r[0])
# --- constants quoted in the text (T and T_U are printed outward, halfwidth = 2^-20 T_U exactly)
t(all(s['hw']*2**20 > D('0.038') for s in S.values()), 'T_U > 0.038 on every slab')
t(all(D('0.004') <= s['T'] <= D('0.047') for s in S.values()), 'T between 4e-3 and 4.7e-2')
t(all(D('0.038') <= s['hw']*2**20 and s['TU'] <= D('0.42') for s in S.values()), 'T_U between 3.8e-2 and 0.42')
t(all(s['T'] < s['TU'] for s in S.values()), 'T < T_U')
g = find(r'upper bound ranges from \$(-[0-9.]+)\$ on the first slab to \$(-[0-9.]+)\$', paper, 'binding')
if g: t(S[0]['b'] <= D(g[0]), 'binding first slab'); t(S[38]['b'] <= D(g[1]), 'binding last slab %s against %s' % (g[1], float(S[38]['b'])))
t(all(s['b'] <= S[38]['b'] < 0 for s in S.values()), 'binding maximal on last slab')
t([S[i]['idx'] for i in range(39)] == [0]*16 + [S[16]['idx']] + [1]*22, 'index column')
print('audit: %d exact comparisons, %d inward or missing' % (n, bad))
sys.exit(1 if bad else 0)
