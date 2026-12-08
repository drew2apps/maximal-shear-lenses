#!/usr/bin/env python3
"""Check an axiom-audit log: every `depends on axioms` line uses only propext, Classical.choice, Quot.sound,
there is no `sorryAx`, and the number of lines equals the number of `#print axioms` in scripts/Audit.lean."""
import re, sys
log = open(sys.argv[1]).read()
want = open('scripts/Audit.lean').read().count('#print axioms')
lines = re.findall(r"'([^']+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)", log)
ok_ax = {'propext', 'Classical.choice', 'Quot.sound'}
bad = [n for n, ax in lines if ax and not set(a.strip() for a in ax.split(',')) <= ok_ax]
print('audited %d of %d declarations; non-standard axioms in: %s' % (len(lines), want, bad or 'none'))
sys.exit(0 if len(lines) == want and not bad and 'sorryAx' not in log else 1)
