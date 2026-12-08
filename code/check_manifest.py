#!/usr/bin/env python3
"""Check (default) or rewrite (--write) MANIFEST.sha256: the SHA-256 of every tracked file in the repository,
excluding MANIFEST.sha256 itself, .git/ and lean/.lake/. Check mode fails on a changed, missing or unlisted file."""
import hashlib, os, sys
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SKIP_DIRS = {'.git', '.lake', '__pycache__'}


def files():
    out = []
    for d, dirs, fs in os.walk(root):
        dirs[:] = sorted(x for x in dirs if x not in SKIP_DIRS)
        for f in sorted(fs):
            p = os.path.relpath(os.path.join(d, f), root)
            if p != 'MANIFEST.sha256' and not p.endswith('.pyc'):
                out.append(p)
    return sorted(out)


def digest(p):
    return hashlib.sha256(open(os.path.join(root, p), 'rb').read()).hexdigest()


man = os.path.join(root, 'MANIFEST.sha256')
if '--write' in sys.argv:
    open(man, 'w').write(''.join('%s  %s\n' % (digest(p), p) for p in files()))
    print('wrote MANIFEST.sha256 (%d files)' % len(files())); sys.exit(0)
listed = dict(reversed(l.rstrip('\n').split('  ', 1)) for l in open(man))
bad = [p for p in files() if p not in listed or listed[p] != digest(p)]
missing = [p for p in listed if not os.path.exists(os.path.join(root, p))]
print('%d files listed; changed or unlisted: %s; missing: %s' % (len(listed), bad or 'none', missing or 'none'))
sys.exit(0 if not bad and not missing else 1)
