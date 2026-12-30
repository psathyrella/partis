# alleles whose result changes between two variants (e.g. without and with --pooled-h), #500 runs only: which step changed it first, and the reads of its template
# changes.py <tagA> <tagB> <dir glob> ...   tag 'post2' = score-post2.json; prefix 'rec:' reads the -vsearch-rec dirs
import sys, json, glob, os, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
tA, tB, pats = sys.argv[1], sys.argv[2], sys.argv[3:]
def load(O, tag):
    if tag.startswith('rec:'):
        O, tag = O.replace('-vsearch', '-vsearch-rec', 1), tag[4:]
    if tag == 'post2':
        j, sfx = json.load(open(O + '/score-post2.json')), ''
    else:
        j, sfx = json.load(open(O + '/score-%s.json' % tag)), '-' + tag
    steps = [('prototype', 'f8-sm' + sfx), ('link', 'f8smlink' + sfx), ('I1', 'f8i1' + sfx + '-t0.1')]
    proto = json.load(open(O + '/f8-sm%s.json' % sfx))
    return [(s, set(j[k]['missing']), set(j[k]['spurious'])) for s, k in steps], proto
def hd(a, b):
    n = min(len(a), len(b)) - 12
    return sum(x != y for x, y in zip(a[:n], b[:n]))
tot = collections.Counter()
for pat in pats:
    for O in sorted(glob.glob(B + '/' + pat)):
        a, pa = load(O, tA); b, pb = load(O, tB)
        gl = json.load(open(O + '/glseqs.json'))
        nreads = {g : max(pa['genes'].get(g, {}).get('n_reads', 0), pb['genes'].get(g, {}).get('n_reads', 0)) for g in gl}
        sim = None
        changed = {}
        for (step, mA, sA), (_, mB, sB) in zip(a, b):
            for kind, x, y in [('missing', mA, mB), ('spurious', sA, sB)]:
                for g in x ^ y:
                    if (kind, g) not in changed:
                        changed[(kind, g)] = (step, 'gained' if g in y else 'lost')
        # keep only changes that survive to the final result
        fm, fs = a[-1][1] ^ b[-1][1], a[-1][2] ^ b[-1][2]
        for (kind, g), (step, d) in sorted(changed.items()):
            if g not in (fm if kind == 'missing' else fs):
                continue
            if kind == 'missing':
                if sim is None:
                    sim = glutils.read_glfo(json.load(open(O + '/score-post2.json' if os.path.exists(O + '/score-post2.json') else O.replace('-vsearch', '-vsearch-rec', 1) + '/score-post2.json'))['run'] + '/germlines/simulation', 'igh')['seqs']['v']
                T = min([t for t in gl if nreads.get(t, 0) > 0], key=lambda t: hd(sim[g], gl[t]))  # nearest template with reads
                tdist = hd(sim[g], gl[T])
            else:
                T = g.split('+')[0] if '+' in g else g
                tdist = None
            nr = nreads.get(T, 0)
            print('%-70s %-8s %-6s %-9s %-60s template %-30s %5d reads%s' % (O[len(B) + 1:], kind, d, step, g, T, nr, '' if tdist is None else ' (%d SNPs away)' % tdist))
            tot[(kind, d, 'template < 1000 reads' if nr < 1000 else 'template >= 1000 reads')] += 1
for k in sorted(tot):
    print(k, tot[k])
