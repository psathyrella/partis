# the prototype's new alleles on the Briney replicates: for each, in how many replicates it is called, its SNPs, rho / LR, the template's reads,
# which step added it (new-allele search or link), and the distance to the closest default-set allele other than its template
import sys, json, os, collections, numpy
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
key = lambda s: s[:-12]
def hd(a, b):
    n = min(len(a), len(b)) - 12
    return sum(x != y for x, y in zip(a[:n], b[:n])) + abs(len(a) - len(b)) * 0
dirs = sys.argv[1:]
rows = []; cnt = collections.Counter()
for O in dirs:
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []): continue
            if key(na['seq']) in set(key(s) for s in default.values()): continue
            cnt[key(na['seq'])] += 1
            others = [(hd(na['seq'], s), n) for n, s in default.items() if n != g and len(s) == len(na['seq'])]
            dmin, nmin = min(others)
            rows.append((os.path.basename(O)[-1], g, len(na['snps']), na.get('rho', -1), na.get('lr', -1), gfo.get('n_reads', -1), 'link' if 'relinked' in na else 'search', dmin, nmin, key(na['seq'])))
for lab, sel in [('in 1 replicate', lambda c: c == 1), ('in 2+ replicates', lambda c: c >= 2)]:
    rr = [r for r in rows if sel(cnt[r[9]])]
    print('%s: %d calls; SNPs median %d (%s); rho median %.3f; LR median %.0f; template reads median %d; from the link %d; closest other default allele: median %d SNPs' % (
        lab, len(rr), numpy.median([r[2] for r in rr]), dict(sorted(collections.Counter(min(r[2], 9) for r in rr).items())), numpy.median([r[3] for r in rr]), numpy.median([r[4] for r in rr]),
        numpy.median([r[5] for r in rr]), sum(r[6] == 'link' for r in rr), numpy.median([r[7] for r in rr])))
print()
for r in sorted([r for r in rows if cnt[r[9]] == 1], key=lambda r: -r[2])[:25]:
    print('  rep %s  %-22s %2d SNPs  rho %.3f  LR %7.0f  template reads %5d  %-6s  closest other default %2d (%s)' % r[:9])
