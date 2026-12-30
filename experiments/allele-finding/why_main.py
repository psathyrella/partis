#!/usr/bin/env python
# why main misses: for every run where main misses a simulated new allele, the recorder's result at each true snp position for istart = Nsnp,
# and the candidate-level result for the group containing them. Tallies by cell type: why_main.py <rep subdir>
from __future__ import print_function
import sys, json, glob, collections, re
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
sub = sys.argv[1]
pos_reasons = collections.Counter()
cand_reasons = collections.Counter()
by_cell = collections.defaultdict(collections.Counter)
n_missed = 0
def short(label):
    label = re.sub(r'-?[0-9]+(\.[0-9]+)?(e[-+]?[0-9]+)?', '#', label)
    return label[:70]
for f in sorted(glob.glob('/tmp/dralph/alrm/af/rep/%s/**/score.json' % sub, recursive=True)):
    d = json.load(open(f))
    rdir = f.replace('/score.json', '')
    run = d['run']
    sim = glutils.read_glfo(run + '/germlines/simulation', 'igh')['seqs']['v']
    inf = glutils.read_glfo(run + '/germlines/inference', 'igh')['seqs']['v']
    rec = json.load(open(rdir + '/afrec.json'))
    for g in d['main']['missing']:
        if g in inf:  # a missing template, not a missing new allele
            continue
        template = sorted(inf, key=lambda t: sum(a != b for a, b in zip(inf[t], sim[g])) if len(inf[t]) == len(sim[g]) else 999)[0]
        tseq, nseq = inf[template], sim[g]
        if len(tseq) != len(nseq):
            continue
        snps = [p for p in range(len(tseq)) if tseq[p] != nseq[p]]
        n_missed += 1
        cell = re.sub('/seed-[0-9]+$', '', rdir.split('/rep/%s/' % sub)[1])
        cell = re.sub('IGHV[^/]*/', '', cell)
        res = {}
        for pr in rec['positions']:
            if pr['gene'] == template and pr['istart'] == len(snps) and pr['pos'] in snps:
                res[pr['pos']] = pr['result']
        for p in snps:
            r = short(res.get(p, 'not fit (too few counts, or excluded end)'))
            pos_reasons[r] += 1
            by_cell[cell][r] += 1
        cands = [c for c in rec['candidates'] if c['istart'] == len(snps) and set(c['positions']) & set(snps)]
        for c in cands:
            cand_reasons['%s (%d of %d snps in it)' % (c['result'], len(set(c['positions']) & set(snps)), len(snps))] += 1
        if len(cands) == 0:
            cand_reasons['no candidate containing a snp'] += 1
print('%d missed new alleles' % n_missed)
print('\nresult at each true snp position for istart = Nsnp (first failed check):')
for r, c in pos_reasons.most_common():
    print('  %4d  %s' % (c, r))
print('\ncandidate-level results:')
for r, c in cand_reasons.most_common():
    print('  %4d  %s' % (c, r))
print('\nby cell:')
for cell in sorted(by_cell):
    print('  %s: %s' % (cell, '; '.join('%s %d' % (r, c) for r, c in by_cell[cell].most_common(3))))
