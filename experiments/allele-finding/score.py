#!/usr/bin/env python
# score main's calls (from afrec.json) and the prototype's (levelfree.py output) against the simulated V set, by sequence over
# [5' exclusion, length - max(3, 3' exclusion)) of the template (exclusions from afrec.json, or $SCORE_AFREC): score.py <run dir> <replay dir> [<proto json> ...]
from __future__ import print_function
import sys, json
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils

rdir, pdir = sys.argv[1], sys.argv[2]
protos = sys.argv[3:]
sim = glutils.read_glfo(rdir + '/germlines/simulation', 'igh')['seqs']['v']
import os
inf = glutils.read_glfo(rdir + '/germlines/inference' if os.path.isdir(rdir + '/germlines/inference/igh') else '/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']  # runs with --inf-full-default-set have no inference dir
rec = json.load(open(os.environ.get('SCORE_AFREC', pdir + '/afrec.json')))  # $SCORE_AFREC: another recording of the same run (e.g. the af1-rec one, for the same scoring window as earlier runs)

def window(gene):
    ex = rec['counts'].get(gene, {}).get('n_bases_to_exclude', {'5p' : 0, '3p' : 0})
    return ex['5p'] or 0, max(3, ex['3p'] or 0)

def key(seq, lo, n3):
    return seq[lo : len(seq) - n3]

def score(inferred):  # inferred: list of (name, seq, template)
    wins = [window(g) for g in rec['counts']] or [(0, 3)]
    lo, n3 = max(w[0] for w in wins), max(w[1] for w in wins)  # widest exclusions over the genes allele finding saw
    simkeys = {key(s, lo, n3) : g for g, s in sim.items()}
    infkeys = {key(s, lo, n3) : g for g, s, _ in inferred}
    missing = sorted(simkeys[k] for k in simkeys if k not in infkeys)
    spurious = sorted(infkeys[k] for k in infkeys if k not in simkeys)
    return missing, spurious

# main
main_inf = []
removed = set(c['template'] for c in rec['calls'] if c['remove_template'])
for g, s in inf.items():
    if g not in removed and g in rec['counts']:
        main_inf.append((g, s, g))
main_inf += [(c['gene'], c['seq'], c['template']) for c in rec['calls']]
out = {'run' : rdir, 'sim' : sorted(sim), 'main' : dict(zip(['missing', 'spurious'], score(main_inf)))}
for pf in protos:
    pr = json.load(open(pf))
    pinf = []
    for g, gfo in pr['genes'].items():
        if gfo['keep_template'] and g not in pr.get('i1_remove', []):  # i1_remove: kept alleles that I1 found absent
            pinf.append((g, inf[g], g))
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []):  # re-added by the link, then found absent by I1
                continue
            pinf.append((g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps']), na['seq'], g))
    out[pf.split('/')[-1].replace('.json', '')] = dict(zip(['missing', 'spurious'], score(pinf)))
print(json.dumps(out))
