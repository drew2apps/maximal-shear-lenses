"""Image finder for point lenses with external shear (Khavinson–Neumann polynomial of r̄∘r).

Lens equation  w = z - g*conj(z) - sum_j m_j / (conj(z) - conj(p_j)),  i.e.  conj(z) = r(z),
r(z) = conj(w) + g z + sum_j m_j/(z - p_j).  Images are among the roots of the polynomial obtained by clearing
denominators in z = conj(r)(r(z)); each root is kept if it satisfies the lens equation.
Floating point (mpmath, `dps` digits): used for exploration, never for a certificate.
"""
import mpmath as mp


def padd(a, b):
    n = max(len(a), len(b)); a = [0]*(n-len(a)) + a; b = [0]*(n-len(b)) + b
    return [x + y for x, y in zip(a, b)]


def pmul(a, b):
    out = [mp.mpc(0)]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def images(ms, ps, g, w, dps=100, full=False):
    with mp.workdps(dps):
        ms = [mp.mpf(m) for m in ms]; ps = [mp.mpc(p) for p in ps]; g = mp.mpf(g); w = mp.mpc(w)
        B = [mp.mpc(1)]
        for p in ps:
            B = pmul(B, [1, -p])
        A = pmul(B, [g, mp.conj(w)])
        for i, (m, p) in enumerate(zip(ms, ps)):
            Bi = [mp.mpc(1)]
            for j, q in enumerate(ps):
                if j != i:
                    Bi = pmul(Bi, [1, -q])
            A = padd(A, [m*c for c in Bi])
        Ac = [mp.conj(c) for c in A]; Bc = [mp.conj(c) for c in B]
        dA = len(A) - 1; dB = len(B) - 1; D = max(dA, dB)
        PA = [[mp.mpc(1)]]; PB = [[mp.mpc(1)]]
        for _ in range(D):
            PA.append(pmul(PA[-1], A)); PB.append(pmul(PB[-1], B))
        num = [mp.mpc(0)]; den = [mp.mpc(0)]
        for k, c in enumerate(Ac):
            e = dA - k; num = padd(num, [c*x for x in pmul(PA[e], PB[D-e])])
        for k, c in enumerate(Bc):
            e = dB - k; den = padd(den, [c*x for x in pmul(PA[e], PB[D-e])])
        Pz = padd(num, [-x for x in pmul([1, 0], den)])
        while abs(Pz[0]) == 0:
            Pz = Pz[1:]
        rts = mp.polyroots(Pz, maxsteps=2000, extraprec=4*dps)
        imgs = []
        for z_ in rts:
            rz = mp.conj(w) + g*z_ + sum(m/(z_ - p) for m, p in zip(ms, ps))
            if abs(rz - mp.conj(z_)) < mp.mpf(10)**(-dps//3)*(1 + abs(z_)) and \
               all(abs(z_ - q) > mp.mpf(10)**(-dps//3) for q in imgs):
                imgs.append(z_)
        if full:
            J = [1 - abs(-g + sum(m/(mp.conj(z_) - mp.conj(p))**2 for m, p in zip(ms, ps)))**2 for z_ in imgs]
            return imgs, J
        return len(imgs)
