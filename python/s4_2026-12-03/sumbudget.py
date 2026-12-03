#!/usr/bin/env python3
"""Sum ATM_MOIST_BUDGET's per-part water changes over every printed call of a run log. python3 sumbudget.py LOG"""
import sys, re, collections
tot = collections.OrderedDict(); per = []
for l in open(sys.argv[1], errors="replace"):
    m = re.match(r'\s*\[moist budget\] (.+?)\s+([-+][0-9.]+)\s+([-+][0-9.]+)\s+([-+][0-9.]+)\s+([-+][0-9.]+)\s+([-+][0-9.]+)(\s|$)', l)
    if not m: continue
    name = m.group(1).strip()
    if name.startswith('post-RK4') or name.startswith('post-moist'): continue
    v = [float(m.group(i)) for i in range(2, 7)]
    t = tot.setdefault(name, [0.0] * 5)
    for i in range(5): t[i] += v[i]
    if name.startswith('TOTAL'): per.append(v[4])
print('%-34s %10s %10s %10s %10s %10s' % ('part (sum over calls, %)', 'c', 'cloud', 'ice', 'gr', 'sum'))
for k, v in tot.items(): print('%-34s' % k[:34] + ''.join('%11.6f' % x for x in v))
print('calls', len(per), 'per call TOTAL:', ' '.join('%.5f' % x for x in per))
