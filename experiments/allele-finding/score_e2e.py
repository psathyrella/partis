#!/usr/bin/env python
# score an end-to-end replay (whole repertoire): main's final set (harness's own final germline set) and each prototype output, applied to
# the replay's post-removal set, against the simulated V set. Sequences are compared without their last 12 bases (3' exclusions, P6).
# score_e2e.py <run dir> <replay dir> <proto json> ...
from __future__ import print_function
import sys, json, os, glob
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
rdir, pdir = sys.argv[1], sys.argv[2]
sim = glutils.read_glfo(rdir + '/germlines/simulation', 'igh')['seqs']['v']
def same(a, b):  # identical over the shorter length less 12 (new alleles take their template's length, and 3' ends are excluded)
    n = min(len(a), len(b)) - 12
    return abs(len(a) - len(b)) <= 12 and a[:n] == b[:n]
def score(seqs):  # seqs: {name : seq}
    missing = sorted(g for g, s in sim.items() if not any(same(s, t) for t in seqs.values()))
    spurious = sorted(g for g, t in seqs.items() if not any(same(s, t) for s in sim.values()))
    return {'missing' : missing, 'spurious' : spurious, 'n_inf' : len(seqs)}
out = {'run' : rdir, 'n_sim' : len(sim)}
mainfinal = glob.glob(rdir + '/partis/sw/germline-sets') or glob.glob(rdir + '/partis/hmm/germline-sets') or glob.glob(pdir + '/partis/sw/germline-sets')  # runs simulated without inference: the replay's own final set
out['main'] = score(glutils.read_glfo(mainfinal[0], 'igh')['seqs']['v'])
rmdir = pdir + '/allele-removal' if os.path.isdir(pdir + '/allele-removal/igh') else pdir + '/allele-removal/germline-sets'
removal = glutils.read_glfo(rmdir, 'igh')['seqs']['v']  # the replay's own post-removal set (same code and seed as the run)
out['removal'] = score(removal)
for pf in sys.argv[3:]:
    pr = json.load(open(pf))
    seqs = dict(removal)
    for g, gfo in pr['genes'].items():
        if not gfo['keep_template'] and g in seqs:
            del seqs[g]
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []):  # re-added by the link, then found absent by I1
                continue
            seqs[g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])] = na['seq']
    for g in pr.get('i1_remove', []):  # kept alleles that I1 found absent
        seqs.pop(g, None)
    out[os.path.basename(pf).replace('.json', '')] = score(seqs)
print(json.dumps(out))
