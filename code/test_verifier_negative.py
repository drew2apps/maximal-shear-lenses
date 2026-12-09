#!/usr/bin/env python3
"""Negative tests for code/verify_certificates.py: forged or damaged certificates must be refused, and the
untouched records must still pass (positive control). Exit status 0 iff every test behaves as expected.
Usage: python3 code/test_verifier_negative.py
"""
import copy, json, os, sys
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_certificates import certify_lens  # noqa: E402

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
data = json.load(open(os.path.join(root, 'data', 'maximal_lenses.json')))


def shift(s, d):
    return str(Fr(s) + Fr(d))


def forgeries(rec):
    out = []
    r = copy.deepcopy(rec); r['images'] = r['images'][:-1]; out.append(('one image dropped', r))
    r = copy.deepcopy(rec); r['images'].append(r['images'][0]); out.append(('one image duplicated', r))
    r = copy.deepcopy(rec); r['images'][0] = [shift(r['images'][0][0], '1e-6'), r['images'][0][1]]
    out.append(('image centre moved by 1e-6', r))
    r = copy.deepcopy(rec); r['gamma'] = shift(r['gamma'], '1e-3'); out.append(('shear changed by 1e-3', r))
    r = copy.deepcopy(rec); r['masses'][0] = str(-Fr(r['masses'][0])); out.append(('a mass made negative', r))
    r = copy.deepcopy(rec); r['source'] = ['0.01', '0']; out.append(('source moved to 0.01', r))
    r = copy.deepcopy(rec); r['gamma'] = '1.5'; out.append(('shear set to 1.5 (outside (0,1))', r))
    r = copy.deepcopy(rec); r['positions'] = r['positions'][:-1]; out.append(('a position dropped', r))
    r = copy.deepcopy(rec); r['positions'][-1] = r['positions'][0]; out.append(('two masses at one point', r))
    r = copy.deepcopy(rec); r['images'][-1] = [r['positions'][0][0], r['positions'][0][1]]
    out.append(('an image replaced by a mass position', r))
    return out


ok_all = True
for N in ('2', '7'):
    rec = data[N]
    good, summ, _ = certify_lens(rec)
    print('N=%s untouched record certified: %s (expected True)' % (N, good)); ok_all &= good
    for name, r in forgeries(rec):
        try:
            res = certify_lens(r)[0]
        except (ZeroDivisionError, ValueError, RuntimeError, OverflowError) as e:     # a refusal by exception also counts as refused
            res = False; name += ' [raised %s]' % type(e).__name__
        print('N=%s forged (%s) certified: %s (expected False)' % (N, name, res)); ok_all &= not res
print('NEGATIVE TESTS PASSED' if ok_all else 'NEGATIVE TESTS FAILED')
sys.exit(0 if ok_all else 1)
