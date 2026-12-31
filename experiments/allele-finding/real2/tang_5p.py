# Tang 2020: (1) for each (gene, position, base) SNP of the prototype's new alleles, in which of each donor's two files (naive, other B cells) is it called;
# (2) for the new alleles with a SNP in V positions 0-29: where the carriers' reads start in V, against the template's other reads, and Ns near the read's start.
# tang_5p.py  (run with ~/work/partis/.venv and PYTHONPATH=/tmp/dralph/wt-ratio-rec)
import json, glob, collections, os, sys, numpy
from partis import utils
R = '/fh/fast/matsen_e/dralph/partis-germline-inference/real2/tang/'
files = collections.defaultdict(set)  # (gene, pos, base) -> set of (donor, file kind)
rows = []
for O in sorted(glob.glob(R + '*-naive') + glob.glob(R + '*-pass')):
    donor, kind = os.path.basename(O).split('-')
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    calls = [na for gfo in pr['genes'].values() for na in gfo['new']]
    for na in calls:
        for p, b in na['snps']:
            files[(na['template'].split('*')[0], p, b)].add((donor, kind))
    c5 = [na for na in calls if any(p < 30 for p, _ in na['snps'])]
    if len(c5) == 0:
        continue
    rec = json.load(open(O + '/afrec-g.json'))
    swf = glob.glob(O + '/partis/sw-cache-*.yaml')[0]
    _, alist, _ = utils.read_yaml_output(swf)
    ann = {l['unique_ids'][0] : l for l in alist}
    for na in c5:
        snps = set(tuple(s) for s in na['snps'])
        tr = [(u, set(tuple(m) for m in r[2])) for u, r in rec['reads'].items() if r[0] == na['template'] and u in ann]
        car = [u for u, m in tr if snps <= m]; oth = [u for u, m in tr if not (snps & m)]
        def stats(us):
            if len(us) == 0: return None
            d5 = [ann[u]['v_5p_del'] for u in us]; fv = [len(ann[u]['fv_insertion']) for u in us]
            nN = [ann[u]['input_seqs'][0][:40].count('N') for u in us]
            return len(us), numpy.mean(d5), numpy.mean([x == 0 for x in fv]), numpy.mean(fv), numpy.mean([x > 0 for x in nN])
        p5 = min(p for p, _ in snps if p < 30)
        # for each carrier: how far into the read (from its first V base) the 5' SNP is
        into = [p5 - ann[u]['v_5p_del'] for u in car]
        rows.append((donor, kind, na['template'], ' '.join('%d%s' % s for s in sorted(snps)), stats(car), stats(oth), collections.Counter(into).most_common(3),
                     [ann[u]['input_seqs'][0][:12] for u in car[:3]], [ann[u]['fv_insertion'] for u in car[:3]]))
print('== (1) SNPs (gene, position, base) called in >= 6 donors: in how many donors in the naive file only / the other B-cell file only / both')
for k, s in sorted(files.items(), key=lambda kv: -len(set(d for d, _ in kv[1]))):
    ds = collections.defaultdict(set)
    for d, kd in s: ds[d].add(kd)
    if len(ds) < 6: break
    nn = sum(v == {'naive'} for v in ds.values()); np_ = sum(v == {'pass'} for v in ds.values()); nb = sum(len(v) == 2 for v in ds.values())
    print('  %-10s %3d%s   donors %2d:  naive only %2d   other only %2d   both %2d' % (k[0], k[1], k[2], len(ds), nn, np_, nb))
print('== (2) new alleles with a SNP at V positions 0-29: carriers vs the template\'s reads with none of the SNPs')
print('   columns: reads, mean V 5\' deletion (where the read starts in V), fraction with no bases before V, mean bases before V, fraction with an N in the read\'s first 40 bases')
for donor, kind, t, s, sc, so, into, ex, fvx in rows:
    f = lambda st: 'none' if st is None else '%5d %5.1f %4.2f %5.1f %4.2f' % st
    print('  %-6s %-5s %-12s %-24s carriers %s | others %s | 5\' SNP this far into the read: %s | carrier read starts %s, bases before V %s' % (donor, kind, t, s, f(sc), f(so), into, ex, fvx))
print('TANG5P-DONE')
