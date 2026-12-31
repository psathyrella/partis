# P17 on real data: for each --spans option (p17one.sh, with the 3+ genes rule) the prototype's new V alleles (no default-set allele has the sequence,
# ignoring the last 12 bases, as compare.py does): Briney 326780, the number of the 6 replicates that have each one; Gidoni, the total over its 10
# samples; Tang, per donor, new alleles found in both the naive and the other file, and in only one of them. p17_real.py
import sys, json, os, glob, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/real2'
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
def key(s): return s[:-12]
dkeys = set(key(s) for s in default.values())
import os as _os
OPTS = _os.environ.get('OPTS', 'q99 q95 q90 c10 c15 c20 c30 m0 m3 m5 m10').split()
def newset(O, tag):
    f = O + '/f8i1-%s-t0.1.json' % tag
    if not os.path.exists(f): return None
    pr = json.load(open(f)); removal = glutils.read_glfo(O + '/allele-removal-s', 'igh')['seqs']['v']
    seqs = dict(removal)
    for g, gfo in pr['genes'].items():
        if not gfo['keep_template'] and g in seqs: del seqs[g]
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []): continue
            seqs[g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])] = na['seq']
    for g in pr.get('i1_remove', []): seqs.pop(g, None)
    return set(key(s) for s in seqs.values()) - dkeys
br = ['%s/briney-326780-%d' % (B, i) for i in range(1, 7)]
gi = sorted(glob.glob(B + '/gidoni/S*'))
donors = sorted(set(os.path.basename(d).rsplit('-', 1)[0] for d in glob.glob(B + '/tang/*-naive')))
print('| option | Briney new alleles in 1, 2, ..., 6 replicates | Briney distinct | Gidoni summed | Tang summed | Tang in one file only / in both |')
print('|---|---|---|---|---|---|')
TAGS = os.environ.get('TAGS')  # full tags instead (e.g. 'curevr m4evr')
for o in (TAGS.split() if TAGS else OPTS):
    t = o if TAGS else 'p17%sr' % o
    bs = [newset(O, t) for O in br]
    bs = [x if x is not None else set() for x in bs]; c = collections.Counter(k for x in bs for k in x); h = collections.Counter(c.values())
    gs = [newset(O, t) or set() for O in gi]
    one = both = tsum = 0
    for d in donors:
        a, b = newset('%s/tang/%s-naive' % (B, d), t) or set(), newset('%s/tang/%s-pass' % (B, d), t) or set()
        one += len(a ^ b); both += len(a & b); tsum += len(a) + len(b)
    print('| %s | %s | %d | %d | %d | %d / %d |' % (o, ' '.join(str(h[i]) for i in range(1, 7)), len(c), sum(len(x) for x in gs), tsum, one, both))
