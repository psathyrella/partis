# share of a sample's reads (afrec-s.json spans) whose V ends before the end of the conserved cysteine codon (span end < cyst + 3, in gene coordinates):
# a V 3' deletion never removes the cysteine, so such a read's V 3' end is wrong. Cysteine positions from the sample's allele-removal-s (else allele-removal,
# else the default set). past_cyst.py <sample dir> ...
import sys, os, json, collections
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
cyst = dict(glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['cyst-positions'])
for O in sys.argv[1:]:
    cp = dict(cyst)
    for rm in ['allele-removal-s', 'allele-removal']:
        if os.path.isdir(O + '/' + rm): cp.update(glutils.read_glfo(O + '/' + rm, 'igh')['cyst-positions']); break
    sp = json.load(open(O + '/afrec-s.json'))['spans']
    n = collections.Counter()
    for u, (g, st, en, muts, amb) in sp.items():
        n['all'] += 1
        if g not in cp: n['nocyst'] += 1; continue
        if en < cp[g] + 3: n['past'] += 1
    print('%-90s %7d reads  %6d (%.2f%%) end before the cysteine codon ends  %d genes without a cysteine position' % (O.replace('/fh/fast/matsen_e/dralph/partis-germline-inference/', ''), n['all'], n['past'], 100. * n['past'] / max(n['all'], 1), n['nocyst']))
