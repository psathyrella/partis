#!/usr/bin/env python
# compact F1/F6/F4/R5 table for two variants from score.json files: table.py <rep subdir> <variant>
# entry per cell: "<variant A missed>/<spurious>  <variant B missed>/<spurious>" as runs with >= 1 missing / >= 1 spurious allele, out of n runs
from __future__ import print_function
import sys, json, glob, collections, re
sub, var = sys.argv[1], sys.argv[2]
cells = collections.defaultdict(list)
for f in glob.glob('/tmp/dralph/alrm/af/rep/%s/**/score.json' % sub, recursive=True):
    d = json.load(open(f))
    if var not in d:
        continue
    rel = f.split('/rep/%s/' % sub)[1]
    mm = re.search(r'mm-([0-9.]+)', rel).group(1)
    if rel.startswith('F1'):
        nsnp = re.search(r'nsnp-(\d+)', rel).group(1)
        prev = 'absent' if 'template-absent' in rel else re.search(r'new-([0-9.]+)', rel).group(1)
        row = 'F1 %s snp, %s' % (nsnp, 'template absent' if prev == 'absent' else 'prevalence ' + prev)
    else:
        row = re.sub(r'/mm-.*', '', rel)
    cells[(row, mm)].append(d)
mms = ['0.15', '0.35', '1', '2']
rows = sorted(set(r for r, _ in cells), key=lambda r: (r[:2], r))
print('%-34s %s' % ('', ''.join('%-24s' % ('mm ' + m) for m in mms)))
print('%-34s %s' % ('', ''.join('%-24s' % ('main    ' + var) for m in mms)))
tot = {'main' : [0, 0], var : [0, 0], 'n' : 0}
for r in rows:
    strs = []
    for m in mms:
        ds = cells.get((r, m), [])
        if len(ds) == 0:
            strs.append('%-24s' % '-')
            continue
        s = []
        for v in ['main', var]:
            nm = sum(1 for d in ds if len(d[v]['missing']) > 0)
            ns = sum(1 for d in ds if len(d[v]['spurious']) > 0)
            tot[v][0] += nm; tot[v][1] += ns
            s.append('%d/%d' % (nm, ns))
        tot['n'] += len(ds)
        strs.append('%-24s' % ('%-7s %-5s (%d)' % (s[0], s[1], len(ds))))
    print('%-34s %s' % (r, ''.join(strs)))
print('total over %d runs: main %d missed / %d spurious, %s %d / %d' % (tot['n'], tot['main'][0], tot['main'][1], var, tot[var][0], tot[var][1]))
