#!/usr/bin/env python3
"""The collapsed collinear lens with M = 3 in closed form (field Q(sqrt 13)).

    gamma = (4 + sqrt13)/12,   unit mass at 0,   masses m = (10 + 4 sqrt13)/27 at +-x,  x^2 = (16 + 4 sqrt13)/9,
    source w = 0.

Checks (sympy, exact arithmetic unless marked):
 1. the closed forms agree with the numerical base in data/collapsed_bases.json (25 digits);
 2. r'(z) has numerator (up to a constant) (z^2 - 4(4+sqrt13)/3) * (z^4 + (8 sqrt13 - 32)/3 z^2 + 16/9): exact;
 3. the two real stationary points c = +-2 sqrt((4+sqrt13)/3) are images, r(c) = c: exact;
 4. the four complex stationary points are images, |r(c) - conj(c)| < 1e-90 (100-digit numerics);
 5. the fixed-point polynomial of r∘r (degree 16) factors over Q(sqrt13, i) into factors of degree 2,2,2,2,4,4;
    the 14 roots of five of them are images, the 2 real roots of the remaining quadratic (+-1.5784...) are a
    2-cycle of r, not images (numerics, 30 digits). Hence exactly 14 = 5*3 - 1 images.
Usage: python3 code/exact_trinary.py
"""
import json, os, sys
import sympy as sp
import mpmath as mp

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
z = sp.symbols('z'); t = sp.sqrt(13)
g = (4 + t)/12; m = (10 + 4*t)/27; X2 = (16 + 4*t)/9


def r(w):
    return g*w + 1/w + 2*m*w/(w**2 - X2)


ok = True
base = [sp.Float(s, 30) for s in json.load(open(os.path.join(root, 'data', 'collapsed_bases.json')))['3']]
d = [abs(sp.N(g, 30) - base[0]), abs(sp.N(m, 30) - base[1]), abs(sp.N(sp.sqrt(X2), 30) - base[2])]
print('1. closed form vs numerical base: max difference %s' % sp.N(max(d), 3)); ok &= max(d) < 1e-22

num = sp.numer(sp.together(sp.diff(r(z), z)))
target = (z**2 - 4*(4 + t)/3)*(z**4 + (8*t - 32)/3*z**2 + sp.Rational(16, 9))
Pn = sp.Poly(sp.expand(num), z, extension=t); Pt = sp.Poly(sp.expand(target), z, extension=t)
qq, rem = sp.div(Pn, Pt)
print('2. r\' numerator = (%s) * claimed factorisation, remainder %s' % (qq.as_expr(), rem.as_expr()))
ok &= rem.is_zero and qq.degree() == 0

c = 2*sp.sqrt((4 + t)/3)
e = sp.radsimp(sp.simplify(r(c) - c))
print('3. real stationary point c = 2 sqrt((4+sqrt13)/3): r(c) - c simplifies to %s' % e); ok &= (e == 0)

mp.mp.dps = 100
P4 = sp.Poly(z**4 + (8*t - 32)/3*z**2 + sp.Rational(16, 9), z)
rts = [complex(x) for x in P4.nroots(n=100)]
rr = lambda w: mp.mpf(sp.N(g, 110))*w + 1/w + 2*mp.mpf(sp.N(m, 110))*w/(w**2 - mp.mpf(sp.N(X2, 110)))
res = []
for x0 in P4.nroots(n=100):
    w = mp.mpc(str(sp.re(x0)), str(sp.im(x0)))
    res.append(abs(rr(w) - mp.conj(w)))
print('4. complex stationary points: max |r(c) - conj c| = %s' % mp.nstr(max(res), 3)); ok &= max(res) < mp.mpf(10)**-90

num2 = sp.numer(sp.together(r(r(z)) - z))
F = sp.factor_list(sp.expand(num2), extension=[t, sp.I])
degs = []; n_img = 0; n_non = 0
for f, mult in F[1]:
    pf = sp.Poly(f, z); degs.append(pf.degree())
    for x0 in pf.nroots(n=30):
        w = complex(x0)
        is_img = abs(complex(r(sp.nsimplify(0) + x0).evalf(30)) - w.conjugate()) < 1e-15
        n_img += is_img; n_non += (not is_img)
print('5. r∘r fixed-point polynomial: factor degrees %s; roots that are images %d, roots that are not %d'
      % (sorted(degs), n_img, n_non)); ok &= (n_img == 14 and n_non == 2 and sum(degs) == 16)
print('EXACT M=3 LENS: OK (14 images)' if ok else 'EXACT M=3 LENS: FAILED')
sys.exit(0 if ok else 1)
