# Leave out reads whose V mutations are spread much more unevenly along V than the sample's per-position rates give (checks/unevenness.py), and write a
# copy of afrec.json without them. For each read of a gene with enough reads: unevenness = Greenwood's statistic / the median of the shuffled copies (20 per
# read) of the sample's reads with the same number of V mutations; the read is left out when its unevenness is above the <quantile> of the shuffled copies'
# own unevenness in its range of mutations (unevenness.XB). Reads with fewer than 2 mutations, or of genes with too few reads, are kept.
# $SPANS='<5' margin>,<3' margin>' (P17): test the reads of rec['spans'] over their masked spans instead.
# even_filter.py <afrec in> <afrec out> [quantile, default 0.999] [plotdir: writes uneven-reads.png, the unevenness of the reads and of the shuffled copies, log and linear]
import sys, json, collections, numpy, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import unevenness as uv
fin, fout = sys.argv[1], sys.argv[2]
Q = float(sys.argv[3]) if len(sys.argv) > 3 else 0.999
PLOTDIR = sys.argv[4] if len(sys.argv) > 4 else None
NDRAW = 20
rng = numpy.random.default_rng(0)
rec = json.load(open(fin))
rates = uv.gene_rates(rec)
obs = []  # (uid, n, range index, statistic)
nul = collections.defaultdict(list)  # n -> shuffled copies' statistics
SPANS = os.environ.get('SPANS')  # P17: '<5' margin>,<3' margin>': test every read in rec['spans'] (not just those main kept) over its masked span [start + 5' margin, end - 3' margin), with the rates restricted to that span
if SPANS:
    m5, m3 = [int(x) for x in SPANS.split(',')]
    totest = ((u, g, [p for p, _ in muts if s + m5 <= p < e - m3], (s + m5, e - m3)) for u, (g, s, e, muts, _) in rec['spans'].items())
else:
    totest = ((u, g, [p for p, _ in muts], None) for u, (g, _, muts) in rec['reads'].items())
for u, gene, mps, win in totest:
    if gene not in rates: continue
    allele, rt = rates[gene]
    ps = sorted(p for p in mps if p not in allele); n = len(ps); b = uv.xbin(n)
    if b is None: continue
    pw, cum = rt[b]
    if max(ps) >= len(pw): continue
    if win is not None:  # the rates over the read's masked span only
        pw = pw.copy(); pw[:max(win[0], 0)] = 0; pw[max(win[1], 0):] = 0
        if pw.sum() == 0: continue
        pw = pw / pw.sum(); cum = numpy.cumsum(pw)
    if n > int((pw > 0).sum()): continue
    obs.append((u, n, b, uv.greenwood(ps, cum)))
    for _ in range(NDRAW): nul[n].append(uv.greenwood(uv.shuffled(n, pw, rng), cum))
med = {n : numpy.median(v) for n, v in nul.items()}
nulr = collections.defaultdict(list)
for n, v in nul.items(): nulr[uv.xbin(n)] += list(numpy.array(v) / med[n])
thr = {b : numpy.quantile(v, Q) for b, v in nulr.items()}
drop = set(u for u, n, b, s in obs if s / med[n] > thr[b])
print('cutoffs (unevenness above which a read is left out), by range of V mutations: %s' % ' '.join('%d-%d: %.2f' % (uv.XB[b] + (thr[b], )) for b in sorted(thr)))
nb = collections.Counter(b for _, _, b, _ in obs); db = collections.Counter(b for u, _, b, _ in obs if u in drop)
print('%s: %d reads%s, %d tested, %d left out (%.4f); by range of V mutations: %s' % (fin, len(rec['spans'] if SPANS else rec['reads']), ' (spans, margins %s)' % SPANS if SPANS else '', len(obs), len(drop), len(drop) / max(len(obs), 1),
      ' '.join('%d-%d: %d/%d' % (uv.XB[b] + (db[b], nb[b])) for b in sorted(nb))))
out = dict(rec)
out['reads'] = {u : v for u, v in rec['reads'].items() if u not in drop}
out['chosen'] = [u for u in rec['chosen'] if u not in drop]
for k in ['groups', 'groups_all']:
    out[k] = [g2 for g2 in ([u for u in g if u not in drop] for g in rec[k]) if g2]
if 'naive' in rec: out['naive'] = {u : v for u, v in rec['naive'].items() if u not in drop}
out['even_filter'] = {'quantile' : Q, 'left_out' : sorted(drop), 'spans_margins' : SPANS}
json.dump(out, open(fout + '.tmp', 'w'))
os.replace(fout + '.tmp', fout)
if PLOTDIR:
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    os.makedirs(PLOTDIR, exist_ok=True)
    bins = numpy.linspace(-1, 3, 41)
    fig, axes = plt.subplots(2, len(uv.XB), figsize=(4 * len(uv.XB), 7), sharex=True)
    for c, (lo, hi) in enumerate(uv.XB):
        ro = numpy.clip([numpy.log2(s / med[n]) for _, n, b, s in obs if b == c], bins[0], bins[-1]); rn = numpy.clip(numpy.log2(nulr[c]), bins[0], bins[-1]) if c in nulr else []
        for r in range(2):
            ax = axes[r, c]
            if len(rn): ax.hist(rn, bins=bins, density=True, color='#d6d5cf', label='shuffled copies')
            if len(ro): ax.hist(ro, bins=bins, density=True, histtype='step', color='#2a78d6', lw=2, label='reads')
            if c in thr: ax.axvline(numpy.log2(thr[c]), color='#e34948', ls='--', lw=1, label='left out to the right')
            if r == 0: ax.set_yscale('log'); ax.set_title('%d-%d V mutations: %d of %d left out' % (lo, hi, db[c], nb[c]), fontsize=9, loc='left')
            if r == 1: ax.set_xlabel('unevenness (log2)')
            ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    axes[0, 0].legend(frameon=False, fontsize=8); axes[0, 0].set_ylabel('reads (density), log'); axes[1, 0].set_ylabel('reads (density), linear')
    fig.suptitle('Unevenness: the read\'s Greenwood statistic / the median of shuffled copies with the same number of mutations', fontsize=10, x=0.01, ha='left')
    plt.tight_layout(); plt.savefig(PLOTDIR + '/uneven-reads.png', dpi=110); plt.close()
