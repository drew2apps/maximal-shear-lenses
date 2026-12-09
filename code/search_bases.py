#!/usr/bin/env python3
"""Seeded search for collapsed collinear symmetric base lenses (every stationary point of r is an image):
Levenberg–Marquardt on the residual vector (eta(c) at every stationary point c), from random starts.
This is the search that produced the bases M = 9..12 in data/collapsed_bases.json (seed 7); it is untrusted:
bases are re-checked by code/bases_check.py and the lenses built from them are certified by
code/verify_certificates.py.
Usage: python3 code/search_bases.py M_FROM M_TO [--seed 7] [--trials 30]
       prints, for each M, the trial that succeeds (5M - 1 images) and its parameter vector (see data/README.md);
       a base is accepted when the collapse residual is below 1e-40 and the base has 5M - 1 images.
"""
import os, sys, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp  # noqa: E402
import lensinsert as L  # noqa: E402
from sweep import build, base_images  # noqa: E402

mp.mp.dps = 40


def resvec(x, M):
    ms, ps, g = build(x, M); cs = L.crit(ms, ps, g)
    cs = sorted(cs, key=lambda c: (round(float(c.real), 6), round(float(c.imag), 6)))
    v = []
    for c in cs:
        e = L.eta(c, ms, ps, g); v += [e.real, e.imag]
    return v


def lm(x, M, iters=80):
    lam = mp.mpf('1e-3'); r = resvec(x, M); f = sum(t*t for t in r); n = len(x)
    for it in range(iters):
        h = mp.mpf('1e-20'); Jc = []
        for i in range(n):
            y = list(x); d = h*max(1, abs(x[i])); y[i] += d; ri = resvec(y, M)
            Jc.append([(a - b)/d for a, b in zip(ri, r)])
        JTJ = mp.matrix(n, n); JTr = mp.matrix(n, 1)
        for i in range(n):
            JTr[i] = sum(Jc[i][k]*r[k] for k in range(len(r)))
            for j in range(n):
                JTJ[i, j] = sum(Jc[i][k]*Jc[j][k] for k in range(len(r)))
        while True:
            A = JTJ + lam*mp.diag([JTJ[i, i] for i in range(n)])
            try:
                dx = mp.lu_solve(A, -JTr)
            except Exception:
                lam *= 10; continue
            y = [x[i] + dx[i] for i in range(n)]
            if (0 < y[0] < 1) and all(v > 0 for v in y[1:]):
                ry = resvec(y, M); fy = sum(t*t for t in ry)
                if fy < f:
                    x, r, f = y, ry, fy; lam /= 3; break
            lam *= 10
            if lam > 1e14:
                return x, f
        if f < mp.mpf(10)**-60:
            break
    return x, f


def main():
    a = [s for s in sys.argv[1:] if not s.startswith('--')]
    M0, M1 = int(a[0]), int(a[1])
    seed = int(sys.argv[sys.argv.index('--seed') + 1]) if '--seed' in sys.argv else 7
    trials = int(sys.argv[sys.argv.index('--trials') + 1]) if '--trials' in sys.argv else 30
    random.seed(seed)
    for M in range(M0, M1 + 1):
        t0 = time.time(); got = None
        for trial in range(trials):
            x = [mp.mpf(random.uniform(0.75, 0.85))]; nd = (1 + (M//2)*2 - (0 if M % 2 else 1)) - 1
            vals = [mp.mpf(10**random.uniform(-0.3, 0.15)) if i % 2 == 0 else mp.mpf((i//2 + 1)*random.uniform(0.8, 1.3))
                    for i in range(nd)]
            if M % 2 == 0:
                vals = [mp.mpf(random.uniform(0.6, 1.1))] + vals[:nd - 1]
            x += vals
            try:
                x, f = lm(x, M)
            except Exception:
                continue
            if f < mp.mpf(10)**-40:
                ms, ps, g = build(x, M); bi = base_images(ms, ps, g)
                print('M=%d trial %d collapse residual %s base images %d/%d gamma %s (%.0fs)'
                      % (M, trial, mp.nstr(f, 3), len(bi), 5*M - 1, mp.nstr(g, 12), time.time() - t0), flush=True)
                if len(bi) == 5*M - 1:
                    got = x; break
        print('M=%d %s' % (M, [str(v) for v in got] if got else 'NOT FOUND'), flush=True)


if __name__ == '__main__':
    main()
