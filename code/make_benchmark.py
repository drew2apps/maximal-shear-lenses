#!/usr/bin/env python3
"""Build the certified benchmark: lenses of 2-4 point masses (planetary, planet+moon, two planets, binary star +
planet with shear, and two maximal lenses), each with sources far from and very close to a caustic (offsets 1e-6 and
1e-10), and for each case the certified complete image set and magnifications from code/certified_images.py.

Caustic points are located in floating point (they only choose where to put the source); every number that matters
is then certified for the exact rational source written to the file.
Usage: python3 code/make_benchmark.py            (dry run: prints the summary)
       python3 code/make_benchmark.py --write    (writes data/benchmark/benchmark.json and logs/benchmark.log)
"""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp  # noqa: E402
from certified_images import certify  # noqa: E402

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WRITE = '--write' in sys.argv

LENSES = {
    'planet_resonant': dict(masses=['0.999', '0.001'], positions=[['0', '0'], ['1', '0']], gamma='0',
                            note='star + planet, mass ratio 1e-3, separation 1 Einstein radius (resonant caustic)'),
    'planet_moon': dict(masses=['0.998999', '0.001', '0.000001'], positions=[['0', '0'], ['1.1', '0'], ['1.102', '0']],
                        gamma='0', note='star + planet (1e-3) + moon (1e-6) 0.002 Einstein radii from the planet'),
    'two_planets': dict(masses=['0.9987', '0.001', '0.0003'],
                        positions=[['0', '0'], ['1.05', '0'], ['0.425', '0.7361215932167728']], gamma='0',
                        note='star + two planets (1e-3 at 1.05, 3e-4 at 0.85 and 60 degrees)'),
    'binary_planet_shear': dict(masses=['0.6', '0.3999', '0.0001'], positions=[['0.5', '0'], ['-0.5', '0'], ['1.3', '0.2']],
                                gamma='0.1', note='binary star (0.6, 0.3999) + planet 1e-4, external shear 0.1'),
}


def lens_w(z, ms, ps, g):
    zb = mp.conj(z)
    return z - g*zb - sum(m/(zb - mp.conj(p)) for m, p in zip(ms, ps))


def caustic_point(ms, ps, g, phi):
    """A point of the caustic: a root z of r'(z) = e^{i phi} (critical curve), mapped by the lens map."""
    z = mp.mpf(1.2)*mp.expj(phi/3)          # rough start; refine r'(z) = e^{i phi} by Newton
    for start in [z, mp.mpc(0.3, 0.3), mp.mpc(-0.8, 0.5), mp.mpc(1.0, 0.05)]:
        z = start
        try:
            for _ in range(200):
                f = g - sum(m/(z - p)**2 for m, p in zip(ms, ps)) - mp.expj(phi)
                df = sum(2*m/(z - p)**3 for m, p in zip(ms, ps))
                z -= f/df
            if abs(g - sum(m/(z - p)**2 for m, p in zip(ms, ps)) - mp.expj(phi)) < mp.mpf(10)**-40:
                return z, lens_w(z, ms, ps, g)
        except ZeroDivisionError:
            continue
    return None, None


def sources_for(lens):
    with mp.workdps(60):
        ms = [mp.mpf(m) for m in lens['masses']]; ps = [mp.mpc(mp.mpf(x), mp.mpf(y)) for x, y in lens['positions']]
        g = mp.mpf(lens['gamma'])
        out = [('far from caustics', mp.mpc('0.6', '0.45'))]
        for phi in (mp.mpf('0.7'), mp.mpf('2.3')):
            zc, wc = caustic_point(ms, ps, g, phi)
            if wc is None:
                continue
            for d in ('1e-6', '1e-10'):
                for sgn, tag in ((1, '+'), (-1, '-')):
                    out.append(('caustic(phi=%s) %s%s' % (mp.nstr(phi, 3), tag, d),
                                wc + sgn*mp.mpf(d)*mp.expj(mp.mpf('0.4'))))
        return [(tag, [mp.nstr(w.real, 30), mp.nstr(w.imag, 30)]) for tag, w in out]


def main():
    cases = []
    for name, lens in LENSES.items():
        for tag, src in sources_for(lens):
            cases.append(dict(lens=name, source_note=tag, **{k: v for k, v in lens.items() if k != 'note'},
                              source=src))
    data = json.load(open(os.path.join(root, 'data', 'maximal_lenses.json')))
    for N in ('2', '3'):
        rec = data[N]
        cases.append(dict(lens='maximal_N%s' % N, source_note='maximal lens of data/maximal_lenses.json (near-degenerate '
                          'image pairs ~1e-4 apart)', masses=rec['masses'], positions=rec['positions'],
                          gamma=rec['gamma'], source=['0', '0']))
    out = []; allok = True
    for c in cases:
        t0 = time.time(); res = certify(c); allok &= res['complete']
        out.append(dict(case=c, result=res))
        print('%-20s %-28s deg %2d  images %2d (+%d/-%d)  complete %s  total |mu| in [%s, %s]  (%.0fs)' % (
            c['lens'], c['source_note'][:28], res['poly_degree'], res['n_images'], res['n_positive'],
            res['n_negative'], res['complete'], res['total_magnification'][0][:14], res['total_magnification'][1][:14],
            time.time() - t0), flush=True)
    print('ALL CASES COMPLETE AND CERTIFIED' if allok else 'SOME CASES NOT CERTIFIED')
    if WRITE:
        os.makedirs(os.path.join(root, 'data', 'benchmark'), exist_ok=True)
        json.dump(dict(description='Certified complete image sets of point-mass lenses; see data/benchmark/README.md',
                       lenses={k: v['note'] for k, v in LENSES.items()}, cases=out),
                  open(os.path.join(root, 'data', 'benchmark', 'benchmark.json'), 'w'), indent=1)
    sys.exit(0 if allok else 1)


if __name__ == '__main__':
    main()
