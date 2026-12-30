#!/usr/bin/env python
# per-cell table of main vs prototype variants from score.json files: summarize.py <rep subdir, e.g. af1> [variant ...]
# entry: runs with >=1 missing allele / runs with >=1 spurious allele, out of the cell's runs (normally 3 seeds); total missing and spurious alleles in parentheses
from __future__ import print_function
import sys, json, glob, collections, re
sub = sys.argv[1]
variants = ['main'] + (sys.argv[2:] if len(sys.argv) > 2 else ['lf'])
cells = collections.OrderedDict()
for f in sorted(glob.glob('/tmp/dralph/alrm/af/rep/%s/**/score.json' % sub, recursive=True)):
    d = json.load(open(f))
    rel = f.split('/rep/%s/' % sub)[1].replace('/score.json', '')
    cell = re.sub('/seed-[0-9]+$', '', rel)
    cells.setdefault(cell, []).append(d)
def cellkey(c):
    nums = [float(x) for x in re.findall(r'[0-9.]+', c.replace('IGHV4-39_01', ''))]
    return (c.split('/')[0], 'absent' in c, nums)
print('%-60s %s' % ('cell', '   '.join('%-20s' % v for v in variants)))
tot = {v : [0, 0, 0, 0] for v in variants}
for cell in sorted(cells, key=cellkey):
    ds = cells[cell]
    strs = []
    for v in variants:
        if not all(v in d for d in ds):
            strs.append('%-20s' % '-')
            continue
        nm = sum(1 for d in ds if len(d[v]['missing']) > 0)
        ns = sum(1 for d in ds if len(d[v]['spurious']) > 0)
        am = sum(len(d[v]['missing']) for d in ds)
        aspur = sum(len(d[v]['spurious']) for d in ds)
        for i, x in enumerate([nm, ns, am, aspur]):
            tot[v][i] += x
        strs.append('%-20s' % ('%d/%d of %d (%d, %d)' % (nm, ns, len(ds), am, aspur)))
    print('%-60s %s' % (cell, '   '.join(strs)))
print('%-60s %s' % ('total runs with missing / with spurious (alleles)', '   '.join('%-20s' % ('%d/%d (%d, %d)' % tuple(tot[v])) for v in variants)))
