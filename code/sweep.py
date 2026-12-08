#!/usr/bin/env python3
"""Explicit maximal lenses (5N-1 images, N positive point masses, external shear 0<g<1, source 0) for
N = 1 .. 3*Mmax, built from the collapsed collinear base lenses in data/collapsed_bases.json:
take the base with M = ceil(N/3) masses and insert k = N - M masses eps = 1e-8 simultaneously at k of its
stationary images (Lemma C), then locate and pre-check all images.

This is the untrusted search; the certificate is code/verify_certificates.py.
Usage (from the repository root):
    python3 code/sweep.py            # dry run: prints the log only
    python3 code/sweep.py --write    # also writes data/maximal_lenses.json and logs/sweep_run.log
"""
import os, sys, math, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lensinsert as L  # noqa: E402
import mpmath as mp  # noqa: E402
from mpmath import iv  # noqa: E402

mp.mp.dps = 40; iv.dps = 50
WRITE = '--write' in sys.argv
LOGLINES = []


def log(s):
    print(s, flush=True); LOGLINES.append(s)


def build(x, M):
    """Base lens from its parameter vector: x = [g, (m_1, x_1), (m_2, x_2), ...]; odd M has a unit mass at 0,
    even M has the innermost pair's mass fixed to 1 (so its x-vector starts with that pair's position)."""
    g = x[0]; ms = []; ps = []; rest = list(x[1:])
    if M % 2:
        ms.append(mp.mpf(1)); ps.append(mp.mpc(0))
    else:
        rest = [mp.mpf(1)] + rest
    for k in range(M//2):
        m, xx = rest[2*k], rest[2*k+1]; ms += [m, m]; ps += [mp.mpc(xx), mp.mpc(-xx)]
    return ms, ps, g


def base_images(ms, ps, g):
    seeds = list(L.crit(ms, ps, g)); R = max(abs(p) for p in ps) + 3
    for i in range(-40, 41):
        for j in range(-16, 17):
            seeds.append(mp.mpc(R*(i + 0.37)/40, R*(j + 0.29)/24))
    for p in ps:
        for k in range(16):
            seeds.append(p + mp.mpf('0.3')*mp.expj(2*mp.pi*k/16 + 0.1))
    found = []
    for s in seeds:
        z = L.newton2(s, ms, ps, g)
        if z is None:
            continue
        if all(abs(z - p) > 1e-12 for p in ps) and all(abs(z - q) > mp.mpf(10)**-20 for q in found):
            found.append(z)
    return found


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    bases = {int(k): [mp.mpf(s) for s in v]
             for k, v in json.load(open(os.path.join(root, 'data', 'collapsed_bases.json'))).items()}
    log('bases available: %s' % sorted(bases))
    log('gamma_M: ' + ', '.join('%d:%s' % (M, mp.nstr(bases[M][0], 10)) for M in sorted(bases)))
    Mmax = max(bases); out = {}
    for N in range(1, 3*Mmax + 1):
        t0 = time.time(); M = max(1, math.ceil(N/3))
        while M not in bases:
            M += 1
        k = N - M; ms, ps, g = build(bases[M], M)
        cs = sorted(L.crit(ms, ps, g), key=lambda c: (-abs(c.imag), float(c.real)))[:k]
        eps = mp.mpf('1e-8'); bi = base_images(ms, ps, g)
        if k > 0:
            ms2, ps2 = L.insert(ms, ps, g, cs, eps)
            imgs = L.find_images(ms2, ps2, g, [z for z in bi if min(abs(z - c) for c in cs) > 1e-6], eps, ps2[M:])
        else:
            ms2, ps2, imgs = ms, ps, bi
        ok, sep, minJ, npos = L.certify_all(ms2, ps2, g, imgs)
        good = ok and len(imgs) == 5*N - 1
        out[N] = {'gamma': str(g), 'masses': [str(m) for m in ms2],
                  'positions': [[str(p.real), str(p.imag)] for p in ps2], 'source': [0, 0],
                  'images': [[str(z.real), str(z.imag)] for z in imgs], 'all_boxes_certified': bool(ok),
                  'n_images': len(imgs), 'target': 5*N - 1, 'min_separation': str(sep),
                  'krawczyk_box_radius': str(mp.mpf(10)**(-mp.mp.dps//3)), 'min_absJ': str(minJ), 'n_positive': npos}
        log('N=%2d base M=%2d +%2d tiny: images %3d target %3d maximal_certified=%s  min|J|=%s  (%.0fs)'
            % (N, M, k, len(imgs), 5*N - 1, good, mp.nstr(minJ, 3), time.time() - t0))
    log('SWEEP DONE')
    if WRITE:
        json.dump(out, open(os.path.join(root, 'data', 'maximal_lenses.json'), 'w'), indent=1)
        open(os.path.join(root, 'logs', 'sweep_run.log'), 'w').write(
            '\n'.join(LOGLINES) + '\n')


if __name__ == '__main__':
    main()
