#!/usr/bin/env python3
"""Compare VBMicrolensing (Bozza et al.; point-source MultiMag0) with the certified solver of code/certified_images.py.

Part 1: every shear-free case of data/benchmark/benchmark.json.
Part 2: a seeded stress test: 300 sources at distance 10^-k (k in 4,6,8,10,12) from random caustic points of six
shear-free lenses (the four benchmark lenses without shear, a tiny moon 1e-7, a wide binary + planet).
For each case: certified total magnification (enclosure midpoint) vs VBMicrolensing, relative difference, and whether
VBMicrolensing could have missed an image (a relative error of order 1 would show it).
Requires the optional package VBMicrolensing (not in requirements.txt; tested with 5.7).
Usage: python3 code/compare_vbm.py            (prints the log; > logs/vbm_comparison.log to keep it)
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp  # noqa: E402
import VBMicrolensing  # noqa: E402
import certified_images as CI  # noqa: E402
import make_benchmark as MB  # noqa: E402

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VBM = VBMicrolensing.VBMicrolensing()
print('VBMicrolensing', getattr(VBMicrolensing, '__version__', '(version not exposed)'))


def vbm_mag(lens, src):
    geo = []
    for m, (x, y) in zip(lens['masses'], lens['positions']):
        geo += [float(x), float(y), float(m)]
    VBM.SetLensGeometry(geo)
    return VBM.MultiMag0(float(src[0]), float(src[1]))


def mid(res):
    return (float(res['total_magnification'][0]) + float(res['total_magnification'][1]))/2


print('Part 1: benchmark cases without shear')
B = json.load(open(os.path.join(root, 'data', 'benchmark', 'benchmark.json')))
worst1 = 0
for c in B['cases']:
    cs, res = c['case'], c['result']
    if float(cs['gamma']) != 0:
        continue
    A = vbm_mag(cs, cs['source']); m = mid(res); e = (A - m)/m; worst1 = max(worst1, abs(e))
    print('  %-18s %-26s n=%2d certified %.12g  VBM %.12g  rel.diff %+.2e'
          % (cs['lens'], cs['source_note'], res['n_images'], m, A, e))

print('Part 2: seeded stress test near caustics')
lenses = {k: v for k, v in MB.LENSES.items() if v['gamma'] == '0'}
lenses['tiny_moon'] = dict(masses=['0.9989999', '0.001', '0.0000001'], positions=[['0', '0'], ['1.0', '0'], ['1.0005', '0.0003']], gamma='0')
lenses['wide_binary_planet'] = dict(masses=['0.7', '0.2999', '0.0001'], positions=[['0', '0'], ['2.5', '0'], ['0.6', '0.8']], gamma='0')
random.seed(1)
rows = []
for name, L in lenses.items():
    ms = [mp.mpf(m) for m in L['masses']]; ps = [mp.mpc(mp.mpf(x), mp.mpf(y)) for x, y in L['positions']]
    for trial in range(60):
        phi = mp.mpf(random.uniform(0, 6.283))
        with mp.workdps(60):
            zc, wc = MB.caustic_point(ms, ps, mp.mpf(0), phi)
            if wc is None:
                continue
            k = random.choice([4, 6, 8, 10, 12]); th = random.uniform(0, 6.283)
            w = wc + mp.mpf(10)**(-k)*mp.expj(th)
            src = [mp.nstr(w.real, 30), mp.nstr(w.imag, 30)]
        res = CI.certify(dict(masses=L['masses'], positions=L['positions'], gamma='0', source=src))
        if not res['complete']:
            rows.append((name, k, None, None, None)); continue
        A = vbm_mag(L, src); m = mid(res)
        rows.append((name, k, res['n_images'], m, (A - m)/m))
done = [r for r in rows if r[2] is not None]
print('  %d cases, %d certified complete' % (len(rows), len(done)))
for k in (4, 6, 8, 10, 12):
    sel = [r for r in done if r[1] == k]
    if sel:
        print('  offset 1e-%-2d: %3d cases, max |rel.diff| %.1e, max certified magnification %.2e'
              % (k, len(sel), max(abs(r[4]) for r in sel), max(r[3] for r in sel)))
gross = [r for r in done if abs(r[4]) > 1e-2]
print('  cases with |rel.diff| > 1e-2 (a missed or spurious image would show here): %d' % len(gross))
print('worst relative difference: part 1 %.1e, part 2 %.1e' % (worst1, max(abs(r[4]) for r in done)))
