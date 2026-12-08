"""Lens primitives, Newton refinement, Krawczyk test (search side) and simultaneous small-mass insertion.

Lens equation  eta(z) = z - g*conj(z) - sum_j m_j/(conj(z) - conj(p_j)) - w = 0.
The Krawczyk test here works on floating-point data and is used during the search only; the certificate that
counts is `verify_certificates.py`, which reads the published data as exact rationals.
"""
import os, sys
import mpmath as mp
from mpmath import iv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lensimg import images as poly_images, pmul, padd  # noqa: E402,F401


def eta(z, ms, ps, g, w=0):
    zb = mp.conj(z)
    return z - g*zb - sum(m/(zb - mp.conj(p)) for m, p in zip(ms, ps)) - w


def rprime(z, ms, ps, g):
    return g - sum(m/(z - p)**2 for m, p in zip(ms, ps))


def rsecond(z, ms, ps, g):
    return sum(2*m/(z - p)**3 for m, p in zip(ms, ps))


def crit(ms, ps, g):
    """Stationary points of r (zeros of r')."""
    Q = [mp.mpc(1)]
    for p in ps:
        Q = pmul(Q, pmul([1, -p], [1, -p]))
    num = [g*c for c in Q]
    for i, (m, p) in enumerate(zip(ms, ps)):
        Qi = [mp.mpc(1)]
        for j, q in enumerate(ps):
            if j != i:
                Qi = pmul(Qi, pmul([1, -q], [1, -q]))
        num = padd(num, [-m*c for c in Qi])
    return mp.polyroots(num, maxsteps=500, extraprec=150)


def _newton2_raw(z0, ms, ps, g, w=0, it=80):
    z = mp.mpc(z0)
    for _ in range(it):
        f = eta(z, ms, ps, g, w); fr, fi = f.real, f.imag
        zb = mp.conj(z); s = -g + sum(m/(zb - mp.conj(p))**2 for m, p in zip(ms, ps))   # d eta / d zbar
        a, b = 1 + s.real, s.imag; c, d = s.imag, 1 - s.real                           # real Jacobian
        det = a*d - b*c
        if det == 0:
            return None
        dx = (d*fr - b*fi)/det; dy = (-c*fr + a*fi)/det
        z = z - mp.mpc(dx, dy)
        if abs(dx) + abs(dy) < mp.mpf(10)**(-mp.mp.dps + 8):
            break
    if abs(eta(z, ms, ps, g, w)) < mp.mpf(10)**(-mp.mp.dps//2):
        return z
    return None


def newton2(z0, ms, ps, g, w=0, it=80):
    try:
        return _newton2_raw(z0, ms, ps, g, w, it)
    except (ZeroDivisionError, ValueError):
        return None


def krawczyk(z0, ms, ps, g, w=0, rad=None):
    x0, y0 = z0.real, z0.imag
    R = rad or mp.mpf(10)**(-mp.mp.dps//3)
    X = iv.mpf([x0 - R, x0 + R]); Y = iv.mpf([y0 - R, y0 + R]); xi, yi = iv.mpf(x0), iv.mpf(y0)

    def F(x, y):
        fr = x - iv.mpf(g)*x - iv.mpf(mp.re(w)); fi = y + iv.mpf(g)*y - iv.mpf(mp.im(w))
        for m, p in zip(ms, ps):
            u = x - iv.mpf(mp.re(p)); v = y - iv.mpf(mp.im(p)); dd = u*u + v*v
            fr -= iv.mpf(m)*u/dd; fi -= iv.mpf(m)*v/dd
        return fr, fi

    def J(x, y):
        j11 = 1 - iv.mpf(g); j12 = iv.mpf(0); j21 = iv.mpf(0); j22 = 1 + iv.mpf(g)
        for m, p in zip(ms, ps):
            u = x - iv.mpf(mp.re(p)); v = y - iv.mpf(mp.im(p)); dd = u*u + v*v
            j11 -= iv.mpf(m)*(v*v - u*u)/(dd*dd); j12 -= iv.mpf(m)*(-2*u*v)/(dd*dd)
            j21 -= iv.mpf(m)*(-2*u*v)/(dd*dd); j22 -= iv.mpf(m)*(u*u - v*v)/(dd*dd)
        return j11, j12, j21, j22

    zb = mp.conj(z0); s = -g + sum(m/(zb - mp.conj(p))**2 for m, p in zip(ms, ps))
    a, b, c, d = 1 + s.real, s.imag, s.imag, 1 - s.real; det = a*d - b*c
    Yi = [[iv.mpf(d/det), iv.mpf(-b/det)], [iv.mpf(-c/det), iv.mpf(a/det)]]
    f1, f2 = F(xi, yi); A = J(X, Y); Jm = [[A[0], A[1]], [A[2], A[3]]]
    C = [[iv.mpf(1 if i == k else 0) - (Yi[i][0]*Jm[0][k] + Yi[i][1]*Jm[1][k]) for k in range(2)] for i in range(2)]
    dx, dy = X - xi, Y - yi
    Kx = xi - (Yi[0][0]*f1 + Yi[0][1]*f2) + C[0][0]*dx + C[0][1]*dy
    Ky = yi - (Yi[1][0]*f1 + Yi[1][1]*f2) + C[1][0]*dx + C[1][1]*dy
    return (Kx.a > X.a and Kx.b < X.b and Ky.a > Y.a and Ky.b < Y.b), R, 1 - abs(s)**2


def insert(ms, ps, g, cs, eps, frac=mp.mpf('0.25'), phase=None, iters=30):
    """Add a mass eps near each stationary image c in cs (Lemma C). Each position p_i is solved so that the
    source offset seen by mass i from the rest of the lens is frac*eps*|r''|/2 * e^{i phase_i}; all k positions
    are solved jointly by fixed-point iteration."""
    k = len(cs); P = [mp.mpc(c) for c in cs]
    for _ in range(iters):
        newP = []
        for i in range(k):
            ms_r = ms + [eps]*k; ps_r = ps + P
            ms_o = ms_r[:len(ms)+i] + ms_r[len(ms)+i+1:]; ps_o = ps_r[:len(ps)+i] + ps_r[len(ps)+i+1:]
            r2 = rsecond(P[i], ms_o, ps_o, g)
            ph = phase[i] if phase else mp.mpf(0)
            target = frac*eps*abs(r2)/2*mp.expj(ph)
            p = newton2(P[i], ms_o, ps_o, g, w=target)
            newP.append(p if p is not None else P[i])
        if max(abs(a - b) for a, b in zip(newP, P)) < mp.mpf(10)**(-mp.mp.dps//2):
            P = newP; break
        P = newP
    return ms + [eps]*k, ps + P


def find_images(ms, ps, g, base_imgs, eps, newpos, w=0, nang=36):
    seeds = list(base_imgs)
    for p in newpos:
        for k in range(nang):
            for rho in (mp.mpf('0.6'), 1, mp.mpf('1.6')):
                seeds.append(p + rho*mp.sqrt(eps)*mp.expj(2*mp.pi*k/nang))
    found = []
    for s in seeds:
        z = newton2(s, ms, ps, g, w)
        if z is None:
            continue
        if all(abs(z - p) > mp.mpf(10)**(-10) for p in ps) and \
           all(abs(z - q) > mp.mpf(10)**(-mp.mp.dps//2) for q in found):
            found.append(z)
    return found


def certify_all(ms, ps, g, imgs, w=0):
    res = [krawczyk(z, ms, ps, g, w) for z in imgs]
    R = max(r[1] for r in res)
    sep = min(abs(a - b) for i, a in enumerate(imgs) for b in imgs[i+1:])
    return all(r[0] for r in res) and sep > 4*R, sep, min(abs(r[2]) for r in res), sum(1 for r in res if r[2] > 0)
