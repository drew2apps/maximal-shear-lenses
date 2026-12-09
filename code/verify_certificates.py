#!/usr/bin/env python3
"""Standalone verifier for the maximal lenses in data/maximal_lenses.json.

Independent of the search code: it trusts nothing but the data file and mpmath's interval arithmetic.

Input  : per N: gamma, masses, positions, source, approximate image centres. All numbers are decimal strings
         and are read as EXACT rationals: the lens certified is the one with exactly these rational parameters.
Lens   : w = z - gamma*conj(z) - sum_j m_j / (conj(z) - conj(z_j)),  gamma, m_j > 0 rational.
Checks : 0 < gamma < 1, every m_j > 0, as many positions as masses, no two masses at one point (else refused).
Claim  : the source w has at least 5N-1 distinct images, 2N of positive and 3N-1 of negative parity.
         With the upper bound 5N-1 (An & Evans 2006, Sec. 8) it has exactly 5N-1.
Method : for each approximate image c, the box X = c +/- R (R = 10^-13, rational) is enclosed in an
         outward-rounded interval box; the Krawczyk operator
             K(X) = m - Y F(m) + (I - Y J(X)) (X - m)
         (m = midpoint, Y = floating-point inverse of J(m); any Y is admissible) is evaluated in interval
         arithmetic; K(X) inside int(X) proves a unique zero of F in X. Then: the boxes are pairwise disjoint,
         no box contains a mass, and det J(X) has constant sign on X (parity certified).
Rounding: mpmath.iv (outward rounding of every operation) at 60 digits.
Usage  : python3 code/verify_certificates.py [data/maximal_lenses.json] [--write]
         --write also writes data/certificates.json (per image: box, K(X), det-J enclosure, parity).
Exit   : status 0 iff every lens is certified.
"""
import json, os, sys
from fractions import Fraction as Fr
import mpmath as mp
from mpmath import iv
iv.dps = 60; mp.mp.dps = 60


def Ival(q):            # exact rational q -> enclosing interval
    q = Fr(q); return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def F_and_J(X, Y, g, wre, wim, ms):
    fr = X - g*X - wre; fi = Y + g*Y - wim
    j11 = 1 - g; j22 = 1 + g; j12 = iv.mpf(0); j21 = iv.mpf(0)
    for m, a, b in ms:
        u = X - a; v = Y - b; d = u*u + v*v
        fr -= m*u/d; fi -= m*v/d
        d2 = d*d
        j11 -= m*(v*v - u*u)/d2; j12 -= m*(-2*u*v)/d2
        j21 -= m*(-2*u*v)/d2;    j22 -= m*(u*u - v*v)/d2
    return (fr, fi), (j11, j12, j21, j22)


def strictly_inside(A, B): return A.a > B.a and A.b < B.b
def disjoint(A, B): return A.b < B.a or B.b < A.a


def certify_lens(rec, R=Fr(1, 10**13)):
    g = Ival(rec['gamma']); wre = Ival(rec['source'][0]); wim = Ival(rec['source'][1])
    # hypotheses of the claim, enforced here rather than assumed of the data
    reason = None
    if not (0 < Fr(rec['gamma']) < 1):
        reason = 'shear not in (0, 1)'
    elif len(rec['masses']) != len(rec['positions']) or len(rec['masses']) == 0:
        reason = 'masses and positions differ in number, or no mass'
    elif not all(Fr(m) > 0 for m in rec['masses']):
        reason = 'a mass is not positive'
    elif len({(Fr(p[0]), Fr(p[1])) for p in rec['positions']}) != len(rec['positions']):
        reason = 'two masses at the same position'
    elif any(len(p) != 2 for p in rec['positions']) or len(rec['source']) != 2:
        reason = 'malformed position or source'
    if reason:
        return False, dict(N=len(rec['masses']), certified=False, reason=reason), []
    ms = [(Ival(m), Ival(p[0]), Ival(p[1])) for m, p in zip(rec['masses'], rec['positions'])]
    out = []; boxes = []
    for cx, cy in rec['images']:
        cx, cy = Fr(cx), Fr(cy)
        lo_x, hi_x, lo_y, hi_y = Ival(cx - R), Ival(cx + R), Ival(cy - R), Ival(cy + R)
        X = iv.mpf([lo_x.a, hi_x.b]); Y = iv.mpf([lo_y.a, hi_y.b])
        mx = iv.mpf(X.mid); my = iv.mpf(Y.mid)                 # exact binary point inside X
        (f1, f2), (a, b, c, d) = F_and_J(mx, my, g, wre, wim, ms)
        a, b, c, d = [mp.mpf(t.mid) for t in (a, b, c, d)]; det = a*d - b*c
        Yi = [[iv.mpf(d/det), iv.mpf(-b/det)], [iv.mpf(-c/det), iv.mpf(a/det)]]   # floating preconditioner
        _, (A11, A12, A21, A22) = F_and_J(X, Y, g, wre, wim, ms)
        Jm = [[A11, A12], [A21, A22]]
        C = [[iv.mpf(1 if i == k else 0) - (Yi[i][0]*Jm[0][k] + Yi[i][1]*Jm[1][k]) for k in range(2)] for i in range(2)]
        dx, dy = X - mx, Y - my
        Kx = mx - (Yi[0][0]*f1 + Yi[0][1]*f2) + C[0][0]*dx + C[0][1]*dy
        Ky = my - (Yi[1][0]*f1 + Yi[1][1]*f2) + C[1][0]*dx + C[1][1]*dy
        detJ = A11*A22 - A12*A21
        par = '+' if detJ.a > 0 else ('-' if detJ.b < 0 else '?')
        fx = mp.mpf(cx.numerator)/cx.denominator; fy = mp.mpf(cy.numerator)/cy.denominator
        dmin = min(mp.sqrt((fx - p.mid)**2 + (fy - q.mid)**2) for (m, p, q) in ms)   # informative
        S2 = a*a + b*b + c*c + d*d                                                    # informative: smallest
        sv = [mp.sqrt(max(mp.mpf(0), (S2 - mp.sqrt(max(mp.mpf(0), S2*S2 - 4*det*det)))/2))]  # singular value of J
        boxes.append((X, Y))
        out.append(dict(X=str(X), Y=str(Y), K=[str(Kx), str(Ky)],
                        unique=bool(strictly_inside(Kx, X) and strictly_inside(Ky, Y)),
                        detJ=[mp.nstr(detJ.a, 8), mp.nstr(detJ.b, 8)], parity=par,
                        mass_clear=bool(all(not ((X.a <= p.b and p.a <= X.b) and (Y.a <= q.b and q.a <= Y.b))
                                            for (m, p, q) in ms)),
                        dist_to_nearest_mass=mp.nstr(dmin, 6), min_singular_value=mp.nstr(min(sv), 6)))
    disj = all(disjoint(boxes[i][0], boxes[j][0]) or disjoint(boxes[i][1], boxes[j][1])
               for i in range(len(boxes)) for j in range(i + 1, len(boxes)))
    N = len(rec['masses']); npos = sum(o['parity'] == '+' for o in out); nneg = sum(o['parity'] == '-' for o in out)
    ok = all(o['unique'] and o['mass_clear'] for o in out) and disj and len(out) == 5*N - 1 \
        and npos == 2*N and nneg == 3*N - 1
    return ok, dict(N=N, n_images=len(out), n_plus=npos, n_minus=nneg, pairwise_disjoint=disj,
                    all_unique=all(o['unique'] for o in out), all_mass_clear=all(o['mass_clear'] for o in out),
                    min_singular_value=str(min(mp.mpf(o['min_singular_value']) for o in out)),
                    min_dist_to_mass=str(min(mp.mpf(o['dist_to_nearest_mass']) for o in out)),
                    certified=ok), out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    path = args[0] if args else os.path.join(root, 'data', 'maximal_lenses.json')
    data = json.load(open(path)); certs = {}; allok = True
    for N in sorted(data, key=int):
        ok, summ, out = certify_lens(data[N]); allok &= ok
        certs[N] = dict(summary=summ, images=out)
        if 'reason' in summ:
            print('N=%3s FAILED: %s' % (N, summ['reason'])); continue
        print('N=%3s images=%3d (+%d/-%d)  unique=%s disjoint=%s mass_clear=%s  min_sv=%s  min_dist=%s  ==> %s' % (
            N, summ['n_images'], summ['n_plus'], summ['n_minus'], summ['all_unique'], summ['pairwise_disjoint'],
            summ['all_mass_clear'], mp.nstr(mp.mpf(summ['min_singular_value']), 3),
            mp.nstr(mp.mpf(summ['min_dist_to_mass']), 3), 'CERTIFIED 5N-1' if ok else 'FAILED'), flush=True)
    if '--write' in sys.argv:
        json.dump(certs, open(os.path.join(root, 'data', 'certificates.json'), 'w'))
    print('ALL CERTIFIED' if allok else 'SOME FAILED')
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
