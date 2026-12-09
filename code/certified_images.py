#!/usr/bin/env python3
"""Certified, complete image sets and magnifications for point-mass lenses (with or without external shear).

Lens (Einstein-radius units):  w = z - g*conj(z) - sum_j m_j / (conj(z) - conj(z_j)),  all data exact rationals.
Images are the solutions z. With r(z) = conj(w) + g z + sum_j m_j/(z - z_j), every image is a fixed point of
conj(r)∘r, i.e. a root of the polynomial P(z) = numerator of rbar(r(z)) - z, built here with exact Gaussian-rational
coefficients (sympy).

Certificate for one lens and source:
 1. P has exact degree D (leading coefficient checked to be non-zero in exact arithmetic);
 2. D pairwise-disjoint complex boxes each provably contain exactly one root of P (complex interval Krawczyk test),
    so these are ALL the roots of P, each simple;
 3. in each box, either the interval Krawczyk test for the lens map (as a map R^2 -> R^2) proves a unique image —
    which is then the root of P in that box — or an interval evaluation proves the lens map has no zero in the box;
 so the images are exactly the certified ones: the image count is exact (not a lower bound) and complete;
 4. for each image, det J of the lens map is enclosed on its box (non-zero), giving its parity and an enclosure of the
    signed magnification mu = 1/det J; the total magnification sum |mu| is enclosed by interval addition.
Outward-rounded interval arithmetic: mpmath.iv. A case where step 3 decides neither way is reported as UNDECIDED,
never guessed.

Usage: python3 code/certified_images.py LENS.json     (LENS.json: {"masses": [...], "positions": [[x, y], ...],
       "gamma": "...", "source": ["wx", "wy"]}, decimal or fraction strings); prints the certificate summary.
"""
import json, sys
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp
from mpmath import iv

DPS = 80
mp.mp.dps = DPS; iv.dps = DPS


def Q(s):
    return Fr(str(s))


def Ival(q):
    q = Fr(q); return iv.mpf(q.numerator)/iv.mpf(q.denominator)


# ---- exact polynomial ----------------------------------------------------------------------------------------
def lens_polynomial(ms, ps, g, w):
    z = sp.symbols('z')
    R = lambda q: sp.Rational(q.numerator, q.denominator)
    zj = [R(x) + sp.I*R(y) for x, y in ps]; mj = [R(m) for m in ms]; gg = R(g); ww = R(w[0]) + sp.I*R(w[1])
    r = sp.conjugate(ww) + gg*z + sum(m/(z - p) for m, p in zip(mj, zj))
    u = sp.symbols('u')
    rbar = ww + gg*u + sum(m/(u - sp.conjugate(p)) for m, p in zip(mj, zj))
    expr = sp.together(rbar.subs(u, r) - z)
    num = sp.expand(sp.numer(expr))
    P = sp.Poly(num, z)
    coeffs = [sp.nsimplify(c) for c in P.all_coeffs()]
    out = []
    for c in coeffs:
        re, im = sp.re(c), sp.im(c)
        out.append((Fr(int(sp.fraction(re)[0]), int(sp.fraction(re)[1])), Fr(int(sp.fraction(im)[0]), int(sp.fraction(im)[1]))))
    while out and out[0] == (0, 0):
        out = out[1:]
    return out                         # highest degree first, exact Gaussian rationals


# ---- complex interval helpers (rectangles) -------------------------------------------------------------------
def cmul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def cadd(a, b): return (a[0] + b[0], a[1] + b[1])
def csub(a, b): return (a[0] - b[0], a[1] - b[1])


def horner(coef, X):
    """P(X) and P'(X) for a complex interval X = (re, im)."""
    p = (iv.mpf(0), iv.mpf(0)); dp = (iv.mpf(0), iv.mpf(0))
    for c in coef:
        dp = cadd(cmul(dp, X), p)
        p = cadd(cmul(p, X), (Ival(c[0]), Ival(c[1])))
    return p, dp


def inside(A, B): return A.a > B.a and A.b < B.b


def outward(I, digits=25):
    """Decimal strings [lo, hi] that enclose the interval I (widened by a relative 1e-20 before rounding)."""
    lo, hi = mp.mpf(I.a), mp.mpf(I.b)
    lo -= abs(lo)*mp.mpf('1e-20') + mp.mpf('1e-60'); hi += abs(hi)*mp.mpf('1e-20') + mp.mpf('1e-60')
    return [mp.nstr(lo, digits), mp.nstr(hi, digits)]


def poly_krawczyk(coef, z0, R):
    x0, y0 = mp.mpf(z0.real), mp.mpf(z0.imag)
    X = (iv.mpf([x0 - R, x0 + R]), iv.mpf([y0 - R, y0 + R])); m = (iv.mpf(x0), iv.mpf(y0))
    pm, _ = horner(coef, m); _, dpX = horner(coef, X)
    _, dpm = horner(coef, m); d = mp.mpc(dpm[0].mid, dpm[1].mid)
    if d == 0:
        return False, X
    Y = 1/d; Yi = (iv.mpf(Y.real), iv.mpf(Y.imag))
    one_minus = csub((iv.mpf(1), iv.mpf(0)), cmul(Yi, dpX))
    K = cadd(csub(m, cmul(Yi, pm)), cmul(one_minus, csub(X, m)))
    return inside(K[0], X[0]) and inside(K[1], X[1]), X


# ---- lens map on a real box ----------------------------------------------------------------------------------
def lens_FJ(X, Y, ms, ps, g, w):
    gI = Ival(g); fr = X - gI*X - Ival(w[0]); fi = Y + gI*Y - Ival(w[1])
    j11 = 1 - gI; j22 = 1 + gI; j12 = iv.mpf(0); j21 = iv.mpf(0)
    for m, (a, b) in zip(ms, ps):
        mI = Ival(m); u = X - Ival(a); v = Y - Ival(b); d = u*u + v*v
        fr -= mI*u/d; fi -= mI*v/d; d2 = d*d
        j11 -= mI*(v*v - u*u)/d2; j12 -= mI*(-2*u*v)/d2; j21 -= mI*(-2*u*v)/d2; j22 -= mI*(u*u - v*v)/d2
    return (fr, fi), (j11, j12, j21, j22)


def lens_decide(box, ms, ps, g, w):
    X, Y = box
    for (a, b) in ps:                  # a box touching a mass position is undecidable here
        if X.a <= Ival(a).b and Ival(a).a <= X.b and Y.a <= Ival(b).b and Ival(b).a <= Y.b:
            return 'UNDECIDED', None
    (FX, FY), (A, B, C, D) = lens_FJ(X, Y, ms, ps, g, w)
    if FX.a > 0 or FX.b < 0 or FY.a > 0 or FY.b < 0:
        return 'NOT_IMAGE', None
    mx, my = iv.mpf(X.mid), iv.mpf(Y.mid)
    (f1, f2), (a, b, c, d) = lens_FJ(mx, my, ms, ps, g, w)
    a, b, c, d = [mp.mpf(t.mid) for t in (a, b, c, d)]; det = a*d - b*c
    if det == 0:
        return 'UNDECIDED', None
    Yi = [[iv.mpf(d/det), iv.mpf(-b/det)], [iv.mpf(-c/det), iv.mpf(a/det)]]
    Jm = [[A, B], [C, D]]
    Cm = [[iv.mpf(1 if i == k else 0) - (Yi[i][0]*Jm[0][k] + Yi[i][1]*Jm[1][k]) for k in range(2)] for i in range(2)]
    dx, dy = X - mx, Y - my
    Kx = mx - (Yi[0][0]*f1 + Yi[0][1]*f2) + Cm[0][0]*dx + Cm[0][1]*dy
    Ky = my - (Yi[1][0]*f1 + Yi[1][1]*f2) + Cm[1][0]*dx + Cm[1][1]*dy
    if not (inside(Kx, X) and inside(Ky, Y)):
        return 'UNDECIDED', None
    detJ = A*D - B*C
    if detJ.a <= 0 <= detJ.b:
        return 'UNDECIDED', None
    return 'IMAGE', detJ


def certify(lens):
    ms = [Q(m) for m in lens['masses']]; ps = [(Q(x), Q(y)) for x, y in lens['positions']]
    g = Q(lens.get('gamma', '0')); w = (Q(lens['source'][0]), Q(lens['source'][1]))
    coef = lens_polynomial(ms, ps, g, w)
    D = len(coef) - 1
    cm = [mp.mpc(mp.mpf(c[0].numerator)/c[0].denominator, mp.mpf(c[1].numerator)/c[1].denominator) for c in coef]
    roots = mp.polyroots(cm, maxsteps=4000, extraprec=8*DPS)
    sep = min(abs(a - b) for i, a in enumerate(roots) for b in roots[i+1:]) if D > 1 else mp.mpf(1)
    R = min(mp.mpf(10)**(-DPS//2), sep/8)
    boxes = []; ok_roots = True
    for z0 in roots:
        ok, X = poly_krawczyk(coef, z0, R); ok_roots &= ok; boxes.append((ok, X, z0))
    disjoint = all(boxes[i][1][0].b < boxes[j][1][0].a or boxes[j][1][0].b < boxes[i][1][0].a or
                   boxes[i][1][1].b < boxes[j][1][1].a or boxes[j][1][1].b < boxes[i][1][1].a
                   for i in range(D) for j in range(i + 1, D))
    imgs = []; mus = []; undecided = 0; nonimg = 0
    for ok, X, z0 in boxes:
        verdict, detJ = lens_decide(X, ms, ps, g, w)
        if verdict == 'IMAGE':
            mu = 1/detJ; mus.append(mu)
            imgs.append(dict(x=mp.nstr(z0.real, 30), y=mp.nstr(z0.imag, 30), box_radius=mp.nstr(R, 3),
                             parity='+' if detJ.a > 0 else '-', mu=outward(mu)))
        elif verdict == 'NOT_IMAGE':
            nonimg += 1
        else:
            undecided += 1
    tot = iv.mpf(0)
    for mu in mus:
        tot += abs(mu)
    complete = ok_roots and disjoint and undecided == 0 and cm[0] != 0
    return dict(poly_degree=D, all_roots_certified=bool(ok_roots and disjoint), n_images=len(imgs),
                n_spurious_roots=nonimg, n_undecided=undecided, complete=bool(complete),
                n_positive=sum(i['parity'] == '+' for i in imgs), n_negative=sum(i['parity'] == '-' for i in imgs),
                total_magnification=outward(tot), images=imgs)


if __name__ == '__main__':
    lens = json.load(open(sys.argv[1]))
    res = certify(lens)
    print(json.dumps({k: v for k, v in res.items() if k != 'images'}, indent=1))
    sys.exit(0 if res['complete'] else 1)
