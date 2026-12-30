# alleles whose fate changes between two neighbour-test variants (whole repertoires, after the neighbour test): for each, whether it's present in the
# simulation, its true reads in the sample, the neighbour that explained it (upper bound on rho < 0.1), that neighbour's true reads, and the ratio.
# nt_changes.py <dirs file> <tagA> <tagB>
import json, sys, re, collections
dirsf, tA, tB = sys.argv[1:4]
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
def truth(O):
    return json.load(open('/tmp/dralph/alrm/af/truth/out/' + O.replace('-vsearch-rec', '-vsearch').lstrip('/').replace('/', '_') + '.json'))['all']
rows = []
for O in [l.strip() for l in open(dirsf)]:
    sa, sb = json.load(open(O + '/score-%s.json' % tA)), json.load(open(O + '/score-%s.json' % tB))
    a, b = sa['f8i1-%s-t0.1' % tA], sb['f8i1-%s-t0.1' % tB]
    lost = set(b['missing']) - set(a['missing'])  # present alleles B loses
    removed = set(a['spurious']) - set(b['spurious'])  # absent alleles B removes
    if not lost and not removed: continue
    t = truth(O)
    i1 = json.load(open(O + '/f8i1-%s-t0.1.json' % tB))
    sim = glutils.read_glfo(sa['run'] + '/germlines/simulation', 'igh')['seqs']['v']
    mm = re.search(r'/mm-([\d.]+)/', O).group(1)
    for kind, names in [('present, lost', lost), ('absent, removed', removed)]:
        for X in names:
            res = i1['i1_results'].get(X)
            Ns = [tt for tt in res['tests'] if tt['rho_up'] < 0.1] if res else []
            N = min(Ns, key=lambda tt: tt['rho_up']) if Ns else None
            # the neighbour's true reads: the simulated allele with the neighbour's name, or 0 if it's a new allele not named in the simulation
            nr = t.get(N['N'], None) if N else None
            rows.append((kind, mm, X, t.get(X, 0), N['N'] if N else '-', nr, N['rho_up'] if N else None, N['n_pooled'] if N else None))
for kind in ['present, lost', 'absent, removed']:
    r = [x for x in rows if x[0] == kind]
    print('\n%s: %d (by multiplier %s)' % (kind, len(r), dict(collections.Counter(x[1] for x in r))))
    if kind == 'present, lost':
        rat = [x[3] / x[5] for x in r if x[5]]
        print('  true reads of the lost allele: median %d, range %d-%d; its true reads / its neighbour\'s: %s' % (sorted(x[3] for x in r)[len(r) // 2], min(x[3] for x in r), max(x[3] for x in r), ' '.join('%.3f' % v for v in sorted(rat))))
    for x in r[:8]:
        print('  mm %-4s %-35s true reads %5d | neighbour %-35s true reads %s | upper bound %.3f, pooled reads %s' % (x[1], x[2], x[3], x[4], x[5], x[6] if x[6] is not None else -1, x[7]))
