#!/usr/bin/env python3
"""Checks on the collapsed base lenses in data/collapsed_bases.json (floating point, informative):

1. collapse: every stationary point c of r (r'(c) = 0) is an image, |r(c) - conj(c)| small;
2. maximality: the base has 5M - 1 images (Khavinson–Neumann polynomial, lensimg.py);
3. Tischler graph: from every stationary point the 3 fixed internal rays (preimage branches of f(z) = conj(r(z))
   tangent to the directions where r''(c)/2 (z-c)^2 is real) are followed to their landing points; the graph
   whose vertices are the stationary points and whose edges are the landing points must be the "ladder"
   (E- -- E+, E- -- T1, E- -- B1, E+ -- T_{M-1}, E+ -- B_{M-1}, T_i -- T_{i+1}, B_i -- B_{i+1}, T_i -- B_i),
   i.e. the planar dual of Gamma_M = path P_M plus two adjacent apexes joined to every path vertex.
   (T_i: stationary points in the upper half plane by real part, B_i: lower, E-/E+: the two real ones.)

Usage: python3 code/bases_check.py [Mmax]      (default Mmax = 10; prints one line per M)
"""
import cmath, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp  # noqa: E402
from lensimg import images  # noqa: E402
from sweep import build  # noqa: E402

mp.mp.dps = 30


def tischler(ms, ps, g, crit, rep):
    r = lambda z: g*z + sum(m/(z - p) for m, p in zip(ms, ps))
    r1 = lambda z: g - sum(m/(z - p)**2 for m, p in zip(ms, ps))
    r2 = lambda z: sum(2*m/(z - p)**3 for m, p in zip(ms, ps))

    def pre(t, z):                      # Newton for r(z) = conj(t): the branch of f^{-1} near z
        for _ in range(60):
            dz = (r(z) - t.conjugate())/r1(z); z -= dz
            if abs(dz) < 1e-15*(1 + abs(z)):
                break
        return z
    inc = {}
    for ci, c in enumerate(crit):
        b = r2(c)/2
        for k in range(3):
            th = -cmath.phase(b)/3 + 2*math.pi*k/3
            z = c + 1e-3*cmath.exp(1j*th); prev = c; land = None
            for n in range(6000):
                zn = pre(z, z + (z - prev)*0.5 if n > 0 else z); prev, z = z, zn
                if abs(z) > 1e7:
                    land = 'INF'; break
                if abs(z - prev) < 1e-12:
                    land = min(range(len(rep)), key=lambda i: abs(z - rep[i])); break
            inc.setdefault(land, []).append(ci)
    return inc


def ladder(M, crit):
    re = sorted([k for k, c in enumerate(crit) if abs(c.imag) < 1e-9], key=lambda k: crit[k].real)
    Em, Ep = re
    T = sorted([k for k, c in enumerate(crit) if c.imag > 1e-9], key=lambda k: crit[k].real)
    B = sorted([k for k, c in enumerate(crit) if c.imag < -1e-9], key=lambda k: crit[k].real)
    if M == 1:
        return sorted([tuple(sorted((Em, Ep)))]*3)
    E = [(Em, Ep), (Em, T[0]), (Em, B[0]), (Ep, T[-1]), (Ep, B[-1])]
    E += [(T[i], T[i+1]) for i in range(M - 2)] + [(B[i], B[i+1]) for i in range(M - 2)]
    E += [(T[i], B[i]) for i in range(M - 1)]
    return sorted(tuple(sorted(e)) for e in E)


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    Mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    bases = {int(k): [mp.mpf(s) for s in v]
             for k, v in json.load(open(os.path.join(root, 'data', 'collapsed_bases.json'))).items()}
    allok = True
    for M in sorted(bases):
        if M > Mmax:
            break
        msm, psm, gm = build(bases[M], M)
        im, J = images(msm, psm, gm, 0, dps=60, full=True)
        ms = [float(m) for m in msm]; ps = [complex(p) for p in psm]; g = float(gm)
        im = [complex(z) for z in im]; J = [float(j) for j in J]
        crit = [z for z, j in zip(im, J) if j > 0]; rep = [z for z, j in zip(im, J) if j < 0]
        r = lambda z: gm*z + sum(m/(z - p) for m, p in zip(msm, psm))
        import lensinsert as L
        stat = L.crit(msm, psm, gm)
        resid = max(abs(r(c) - mp.conj(c)) for c in stat)
        inc = tischler(ms, ps, g, crit, rep)
        got = sorted(tuple(sorted(v)) for v in inc.values())
        ok = len(im) == 5*M - 1 and len(crit) == 2*M and resid < mp.mpf(10)**-20 and got == ladder(M, crit)
        allok &= ok
        print('M=%2d gamma=%s images=%d (+%d) collapse residual=%s  Tischler graph = ladder: %s  ==> %s'
              % (M, mp.nstr(gm, 12), len(im), len(crit), mp.nstr(resid, 3), got == ladder(M, crit),
                 'OK' if ok else 'FAILED'), flush=True)
    print('ALL OK' if allok else 'SOME FAILED')
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
