#!/usr/bin/env python3
"""The collapsed collinear lens with M = 3 in closed form (field Q(sqrt 13)), with an exact proof that it has
exactly 14 = 5*3 - 1 images.

    gamma = (4 + sqrt13)/12,  unit mass at 0,  masses m = (10 + 4 sqrt13)/27 at +-x,  x^2 = (16 + 4 sqrt13)/9,
    source w = 0;   r(z) = gamma z + 1/z + 2 m z/(z^2 - x^2),  images: conj(z) = r(z).

Exact checks (sympy over Q(sqrt13)):
 1. r'(z) has numerator const * (z^2 - 4(4+sqrt13)/3) * q(z),  q(z) = z^4 + (8 sqrt13 - 32)/3 z^2 + 16/9, and the
    six roots are distinct (the numerator is squarefree): r has 6 = 2*deg(r) - 2 simple critical points, all finite;
 2. the real critical points c = +-2 sqrt((4+sqrt13)/3) satisfy r(c) = c (= conj c);
 3. the quadratic w^2 + (8 sqrt13 - 32)/3 w + 16/9 (w = z^2) has negative discriminant, so its roots are complex
    conjugates with product 16/9: every root c of q has |c|^2 = 4/3, i.e. conj(c) = 4/(3c);
    and r(z) - 4/(3z) = K q(z) / (z (z^2 - x^2)) with K constant, so r(c) = 4/(3c) = conj(c);
 so every critical point of f(z) = conj(r(z)) is fixed (f is critically fixed).
Conclusion (written argument, the hypotheses of which are the exact checks above): f is a postcritically finite,
hyperbolic anti-rational map of degree d = 4. Its fixed points are non-degenerate: the 6 critical points are
superattracting, and any other attracting or neutral fixed point would need a critical point of its own. An
orientation-reversing map of the sphere of degree d has Lefschetz number 1 - d, and a fixed point of f with
multiplier a has index sign(1 - |a|^2); so 6 - n_rep = 1 - 4, n_rep = 9, and f has 15 fixed points on the sphere.
One of them is infinity (r(inf) = inf, a simple pole of r); none is a pole of r. Hence exactly 14 images.
Cross-check (informative, 30-digit numerics): the 16 roots of the fixed-point polynomial of r∘r split as 14 images
and 2 non-images (a real 2-cycle of r).
Usage: python3 code/exact_trinary.py      (exit 0 iff every check passes)
"""
import json, os, sys
import sympy as sp

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
z, w = sp.symbols('z w'); t = sp.sqrt(13)
g = (4 + t)/12; m = (10 + 4*t)/27; X2 = (16 + 4*t)/9


def r(u):
    return g*u + 1/u + 2*m*u/(u**2 - X2)


def P(e):
    return sp.Poly(sp.expand(e), z, extension=t)


ok = True
base = [sp.Float(s, 30) for s in json.load(open(os.path.join(root, 'data', 'collapsed_bases.json')))['3']]
d = max(abs(sp.N(g, 30) - base[0]), abs(sp.N(m, 30) - base[1]), abs(sp.N(sp.sqrt(X2), 30) - base[2]))
print('0. closed form vs numerical base in data/: max difference %s' % sp.N(d, 3)); ok &= d < 1e-22

q = z**4 + (8*t - 32)/3*z**2 + sp.Rational(16, 9)
num = sp.numer(sp.together(sp.diff(r(z), z)))
qq, rem = sp.div(P(num), P((z**2 - 4*(4 + t)/3)*q))
sqf = sp.degree(sp.gcd(P(num), P(sp.diff(num, z))).as_expr(), z) == 0
print('1. r\' numerator = (%s) * (z^2 - 4(4+sqrt13)/3) * q(z), remainder %s; squarefree: %s; degree %d'
      % (qq.as_expr(), rem.as_expr(), sqf, P(num).degree()))
ok &= rem.is_zero and qq.degree() == 0 and sqf and P(num).degree() == 6

c = 2*sp.sqrt((4 + t)/3)
e = sp.radsimp(sp.simplify(r(c) - c))
print('2. real critical points: r(c) - c = %s' % e); ok &= (e == 0)

b = (8*t - 32)/3; disc = sp.simplify(b**2 - 4*sp.Rational(16, 9))
neg = bool(sp.N(disc, 50) < 0) and sp.simplify(disc - (sp.Rational(1792, 9) - 512*t/9)) == 0
qq2, rem2 = sp.div(P(sp.numer(sp.together(r(z) - sp.Rational(4, 3)/z))), P(q))
den = sp.factor(sp.denom(sp.together(r(z) - sp.Rational(4, 3)/z)), extension=t)
print('3. discriminant of the w-quadratic = %s (negative: %s); numerator of r(z) - 4/(3z) = (%s) * q(z), remainder %s;'
      ' denominator %s' % (disc, neg, qq2.as_expr(), rem2.as_expr(), den))
ok &= neg and rem2.is_zero and qq2.degree() == 0
print('   => all 6 critical points of conj(r) are fixed; by the Lefschetz count above: exactly 14 images')

num2 = sp.numer(sp.together(r(r(z)) - z))
F = sp.factor_list(sp.expand(num2), extension=[t, sp.I])
n_img = n_non = 0; degs = []
for f, mult in F[1]:
    pf = sp.Poly(f, z); degs.append(pf.degree())
    for x0 in pf.nroots(n=30):
        is_img = abs(complex(r(x0).evalf(30)) - complex(x0).conjugate()) < 1e-15
        n_img += is_img; n_non += (not is_img)
print('4. cross-check: r∘r fixed-point polynomial factors of degree %s; images %d, non-images %d'
      % (sorted(degs), n_img, n_non)); ok &= (n_img == 14 and n_non == 2)
print('EXACT M=3 LENS: OK (exactly 14 images)' if ok else 'EXACT M=3 LENS: FAILED')
sys.exit(0 if ok else 1)
