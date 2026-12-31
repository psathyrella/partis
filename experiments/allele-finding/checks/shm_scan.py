# Does a read's apparent SHM rate vary along V more than position-dependent targeting (CDRs, hot spots) gives? A scan statistic over every stretch.
# Reads: one per collapse group (groups_all; its least mutated read), all mutations (no cap). Positions mutated in more than 30% of a gene's reads
# (likely allele SNPs) are left out. Expected rates: per file, gene and x bin, w_i = the number of mutations at position i among those reads, plus
# 0.1 x the gene's all-x profile scaled to the same total (so no position has rate 0).
# For a read with x mutations: for each stretch from one of its mutations to another (k >= 2 mutations in it), e = x * (sum of w over the stretch) / (sum of
# w), and, when k > e, LR = k ln(k / e) + (x - k) ln((x - k) / (x - e)) (binomial, rate inside vs outside the stretch); the read's statistic is the largest LR.
# Null: the same read's x mutations redrawn from w without replacement, 20 times. A read is flagged when its statistic is above the 99th percentile of the
# redraws pooled over its sample and x bin, so about 1% are flagged when w explains the reads.
# Part 2: carriers of each of the prototype's new alleles (reads of the template with all its SNPs), flagged fraction, with and without the SNPs themselves.
# $STAT chimera: partis's chimera statistic (utils.get_chimera_max_abs_diff, chunks of 75), with the same redraws as its null. $DUMP: see below.
# $STAT: greenwood (default): Greenwood's statistic, the sum of squared gaps between successive mutations with positions on the expected-rate scale (cum),
# for a rate that goes up and down along V; scan: the scan statistic above, for one stretch with a higher rate than the rest.
# shm_scan.py <label> [<afrec-g.json> <calls json> <simulation germline dir or ->] ...  (one row per label)
import sys, json, collections, numpy, os
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
XB = [(2, 5), (6, 10), (11, 15), (16, 23), (24, 40), (41, 80)]
KEEP = float(os.environ.get('KEEP', '0.2'))  # fraction of reads (random) used in part 1 and for the redraws
NDRAW = 20
rng = numpy.random.default_rng(0)
def xbin(x):
    for i, (lo, hi) in enumerate(XB):
        if lo <= x <= hi: return i
    return None
def scan(q, cum, x):  # q: sorted mutated positions; cum: cumulative normalized w (cum[p] = sum of w[0..p])
    q = numpy.asarray(q)
    hi = cum[q]; lo = numpy.where(q > 0, cum[numpy.maximum(q - 1, 0)], 0.)
    lo[q == 0] = 0.
    a, b = numpy.triu_indices(len(q), 1)  # stretches from mutation a to mutation b, k = b - a + 1 >= 2
    k = (b - a + 1).astype(float); e = x * (hi[b] - lo[a])
    e = numpy.clip(e, 1e-12, x - 1e-9)
    ok = k > e
    if not ok.any(): return 0.
    k, e = k[ok], e[ok]
    t2 = numpy.where(x - k > 0, (x - k) * numpy.log(numpy.maximum(x - k, 1e-300) / (x - e)), 0.)
    return float(numpy.max(k * numpy.log(k / e) + t2))
def greenwood(q, cum, x):  # positions mapped to the expected-rate scale (the middle of each position's share of cum), gaps between successive mutations (and the ends 0 and 1); the sum of squared gaps: large when the rate goes up and down along V more than w gives
    q = numpy.asarray(q)
    lo = numpy.where(q > 0, cum[numpy.maximum(q - 1, 0)], 0.)
    u = numpy.sort((lo + cum[q]) / 2)
    d = numpy.diff(numpy.concatenate([[0.], u, [1.]]))
    return float(numpy.sum(d * d))
def chimera(q, cum, x, L=None, chunk=75):  # partis's utils.get_chimera_max_abs_diff() on the read's V positions: the largest |mutation rate in the 75 bases before i - in the 75 after|, over i (no expected rates)
    m = numpy.zeros(L); m[numpy.asarray(q, dtype=int)] = 1
    c = numpy.concatenate([[0.], numpy.cumsum(m)])
    i = numpy.arange(chunk, L - chunk)
    if len(i) == 0: return 0.
    return float(numpy.max(numpy.abs((c[i] - c[i - chunk]) - (c[i + chunk] - c[i])) / chunk))
STATS = {'greenwood' : greenwood, 'scan' : scan, 'chimera' : chimera}
STAT = os.environ.get('STAT', 'greenwood')
stat0 = STATS[STAT]
DUMP = os.environ.get('DUMP')  # write each read's x and statistic, and the redraws', to <DUMP>-<label>.json
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
dkeys = set(s[:-12] for s in default.values())
def calls(cfn, simdir):  # [(template, snps, truth)] of the final new alleles, as real2/compare.py takes them
    pr = json.load(open(cfn)); out = []
    sim = None if simdir == '-' else set(s[:-12] for s in glutils.read_glfo(simdir, 'igh')['seqs']['v'].values())
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []): continue
            if na['seq'][:-12] in dkeys: continue
            out.append((na['template'], [tuple(s) for s in na['snps']], None if sim is None else na['seq'][:-12] in sim))
    return out
args = sys.argv[1:]; samples = collections.OrderedDict(); cur = None
i = 0
while i < len(args):
    if args[i].endswith('.json'):
        samples[cur].append(tuple(args[i:i + 3])); i += 3
    else:
        cur = args[i]; samples[cur] = []; i += 1
print('statistic: %s' % STAT)
print('Part 1: fraction of reads flagged (statistic above the 99th percentile of redraws); 0.01 if the expected rates explain the reads. reads in parentheses')
print('| sample | ' + ' | '.join('x %d-%d' % b for b in XB) + ' |')
P2 = []
for lab, trip in samples.items():
    obs = collections.defaultdict(list); nul = collections.defaultdict(list); car = []; dobs = []; dnul = []
    for fn, cfn, simdir in trip:
        rec = json.load(open(fn)); reads = rec['reads']
        use = [min((u for u in g if u in reads), key=lambda q: (reads[q][1], q)) for g in rec['groups_all'] if any(u in reads for u in g)]
        bygene = collections.defaultdict(list)
        for u in use:
            gene, n, muts = reads[u]
            bygene[gene].append((u, [(p, b) for p, b in muts]))
        cl = collections.defaultdict(list)
        for t, snps, tr in calls(cfn, simdir): cl[t].append((snps, tr))
        for gene, rl in bygene.items():
            if len(rl) < 100: continue
            c = collections.Counter(p for _, ms in rl for p, _ in ms)
            if len(c) == 0: continue  # no read of the gene has a mutation
            allele = set(p for p, v in c.items() if v > 0.3 * len(rl))
            L = max(c) + 1
            stat = (lambda q, cum, x: chimera(q, cum, x, L=L)) if STAT == 'chimera' else stat0
            call = cl.get(gene, [])
            byb = collections.defaultdict(list)
            for u, ms in rl:
                ps = sorted(p for p, _ in ms if p not in allele); b = xbin(len(ps))
                if b is not None: byb[b].append((u, ps, set(ms)))
            call_all = numpy.zeros(L)
            for _, ms in rl:
                for p, _ in ms:
                    if p not in allele: call_all[p] += 1
            for b, rr in byb.items():
                wb = numpy.zeros(L)
                for _, ps, _ in rr: wb[ps] += 1
                w = wb + 0.1 * call_all * wb.sum() / call_all.sum()
                cum = numpy.cumsum(w / w.sum())
                pw = w / w.sum(); nz = int((pw > 0).sum())
                for j, (u, ps, ms) in enumerate(rr):
                    x = len(ps)
                    if x > nz: continue
                    s = stat(ps, cum, x)
                    is_car = [(snps, tr) for snps, tr in call if set(snps) <= ms]
                    if rng.random() < KEEP:
                        obs[b].append(s); dobs.append((x, s))
                        for _ in range(NDRAW):
                            sn = stat(sorted(rng.choice(L, size=x, replace=False, p=pw)), cum, x); nul[b].append(sn); dnul.append((x, sn))
                    for snps, tr in is_car:
                        ps2 = [p for p in ps if p not in set(sp for sp, _ in snps)]
                        s2 = stat(ps2, cum, len(ps2)) if len(ps2) >= 2 else 0.
                        car.append((gene, tuple(snps), tr, b, s, xbin(len(ps2)), s2, os.path.dirname(fn)))
    thr = {b : numpy.percentile(v, 99) for b, v in nul.items() if len(v) > 0}
    cells = []
    for b in range(len(XB)):
        if len(obs[b]) < 50 or b not in thr: cells.append('-'); continue
        cells.append('%.3f (%d)' % (numpy.mean(numpy.array(obs[b]) > thr[b]), len(obs[b])))
    print('| %s | %s |' % (lab, ' | '.join(cells))); sys.stdout.flush()
    if STAT == 'chimera':
        print('   chimera-plot.py\'s cutoff (0.3), reads above it: %s' % ' '.join('%.4f' % numpy.mean(numpy.array(obs[b]) > 0.3) if len(obs[b]) >= 50 else '-' for b in range(len(XB))))
    if DUMP:
        json.dump({'obs' : dobs, 'null' : dnul}, open('%s-%s.json' % (DUMP, lab), 'w'))
    per = collections.defaultdict(lambda: [0, 0, 0, 0])  # (dir, gene, snps, truth) -> carriers, flagged, carriers with >= 2 other mutations, flagged without SNPs
    for gene, snps, tr, b, s, b2, s2, d in car:
        r = per[(d, gene, snps, tr)]
        if b in thr: r[0] += 1; r[1] += s > thr[b]
        if b2 in thr: r[2] += 1; r[3] += s2 > thr[b2]
    P2.append((lab, per))
print('\nPart 2: the prototype\'s new alleles, by sample and truth (simulation only): alleles, carriers, fraction of carriers flagged with the SNPs counted as mutations, and with them left out')
print('| sample | alleles | carriers | flagged, SNPs in | flagged, SNPs left out | alleles with more than half their carriers flagged (SNPs in) |')
for lab, per in P2:
    for tr in [True, False, None]:
        rows = [v for k, v in per.items() if k[3] is tr]
        if not rows: continue
        n = sum(r[0] for r in rows); f = sum(r[1] for r in rows); n2 = sum(r[2] for r in rows); f2 = sum(r[3] for r in rows)
        half = sum(1 for r in rows if r[0] > 0 and r[1] > 0.5 * r[0])
        print('| %s%s | %d | %d | %.3f | %.3f | %d |' % (lab, {True : ', true', False : ', spurious', None : ''}[tr], len(rows), n, f / max(n, 1), f2 / max(n2, 1), half))
print('SCAN-DONE')
