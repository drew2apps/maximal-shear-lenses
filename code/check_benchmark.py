#!/usr/bin/env python3
"""Re-certify every case of data/benchmark/benchmark.json from its exact rational data (code/certified_images.py)
and check that the committed results agree: completeness, image count, parities, and overlapping magnification
enclosures. Exit 0 iff all cases pass.
Usage: python3 code/check_benchmark.py"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr  # noqa: E402
from certified_images import certify  # noqa: E402

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B = json.load(open(os.path.join(root, 'data', 'benchmark', 'benchmark.json')))
ok_all = True
for k, c in enumerate(B['cases']):
    res = certify(c['case']); old = c['result']
    tot_ok = Fr(res['total_magnification'][0]) <= Fr(old['total_magnification'][1]) and \
        Fr(old['total_magnification'][0]) <= Fr(res['total_magnification'][1])
    ok = (res['complete'] and old['complete'] and res['n_images'] == old['n_images'] and
          (res['n_positive'], res['n_negative']) == (old['n_positive'], old['n_negative']) and tot_ok)
    ok_all &= ok
    print('case %2d %-20s images %2d  %s' % (k, c['case']['lens'], res['n_images'], 'OK' if ok else 'MISMATCH'))
print('BENCHMARK RE-CERTIFIED' if ok_all else 'BENCHMARK CHECK FAILED')
sys.exit(0 if ok_all else 1)
