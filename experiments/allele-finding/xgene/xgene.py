# for every new allele the prototype calls (f8-sm-<tag>.json), in every #500 whole-repertoire run: of its carriers (chosen reads on the template with
# all of its bases), the share that are at least as close to some other germline sequence of the post-removal set (any gene) as to the new allele,
# over the read's observed region. Labels each call true / spurious from score-<tag>.json. xgene.py <tag> <out tsv>
import sys, json, os
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
tag, outf = sys.argv[1:3]
def dist(a, b, lo, hi):
    return sum(1 for i in range(lo, min(hi, len(a), len(b))) if a[i] != b[i] and a[i] != 'N' and b[i] != 'N')
def best_shift(other, tseq, lo, hi):  # other germline placed on the template's coordinates by the shift (|s| <= 90) that best matches it over [lo, hi)
    best = None
    for s in range(-90, 91):
        idx = [i for i in range(lo, hi) if 0 <= i - s < len(other)]
        if len(idx) < 0.7 * (hi - lo): continue
        d = sum(1 for i in idx if other[i - s] != tseq[i]) / len(idx)
        if best is None or d < best[0]: best = (d, s)
    if best is None: return None
    s = best[1]
    return ''.join(other[i - s] if 0 <= i - s < len(other) else 'N' for i in range(len(tseq)))
out = open(outf, 'w')
for O in (sys.argv[3:] or [l.strip() for l in open('/tmp/dralph/alrm/af/ratio-dirs.txt')]):
    proto = json.load(open(O + '/f8-sm-%s.json' % tag)); sc = json.load(open(O + '/score-%s.json' % tag))['f8-sm-%s' % tag]
    rec = json.load(open(O + '/afrec.json')); chosen = set(rec['chosen'])
    gl = json.load(open(O + '/glseqs.json'))
    kept = glutils.read_glfo(O + '/allele-removal', 'igh')['seqs']['v'] if os.path.isdir(O + '/allele-removal/igh') else gl  # no post-removal set written: the starting set
    for T, gfo in proto['genes'].items():
        if not gfo['new']: continue
        tseq = gl[T]
        ex = rec['counts'].get(T, {}).get('n_bases_to_exclude', {'5p' : 0, '3p' : 0}); lo, hi = ex['5p'] or 0, len(tseq) - (ex['3p'] or 0)
        others = {}
        for g, s in kept.items():
            if s == tseq: continue
            o = best_shift(s, tseq, lo, hi)
            if o is not None and dist(o, tseq, lo, hi) <= 25: others[g] = o
        reads = [rec['reads'][u][2] for u in chosen if rec['reads'][u][0] == T and rec['reads'][u][1] <= 23]
        for na in gfo['new']:
            S = set(map(tuple, na['snps']))
            name = T + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])
            nseq = list(tseq)
            for p, b in S: nseq[p] = b
            nseq = ''.join(nseq)
            car = [m for m in reads if S <= set(map(tuple, m))]
            n_close, closest = 0, {}
            for m in car:
                r = list(tseq)
                for p, b in m: r[p] = b
                r = ''.join(r)
                dn = dist(r, nseq, lo, hi)
                if not others: continue
                g, do = min(((g, dist(r, o, lo, hi)) for g, o in others.items()), key=lambda x: x[1])
                if do <= dn:
                    n_close += 1; closest[g] = closest.get(g, 0) + 1
            label = 'spurious' if name in sc['spurious'] else 'true'
            top = max(closest, key=closest.get) if closest else '-'
            out.write('%s\t%s\t%s\t%d\t%d\t%.2f\t%s\n' % (O.split('partis-germline-inference/')[-1], name, label, len(car), n_close, n_close / max(1, len(car)), top))
    out.flush()
