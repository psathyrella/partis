# Leave out reads whose V mutations are spread much more unevenly along V than the sample's per-position rates give (checks/unevenness.py), and write a
# copy of afrec.json without them. For each read of a gene with enough reads: unevenness = Greenwood's statistic / the median of the shuffled copies (20 per
# read) of the sample's reads with the same number of V mutations; the read is left out when its unevenness is above the <quantile> of the shuffled copies'
# own unevenness in its range of mutations (unevenness.XB). Reads with fewer than 2 mutations, or of genes with too few reads, are kept.
# even_filter.py <afrec in> <afrec out> [quantile, default 0.999]
import sys, json, collections, numpy, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import unevenness as uv
fin, fout = sys.argv[1], sys.argv[2]
Q = float(sys.argv[3]) if len(sys.argv) > 3 else 0.999
NDRAW = 20
rng = numpy.random.default_rng(0)
rec = json.load(open(fin))
rates = uv.gene_rates(rec)
obs = []  # (uid, n, range index, statistic)
nul = collections.defaultdict(list)  # n -> shuffled copies' statistics
for u, (gene, _, muts) in rec['reads'].items():
    if gene not in rates: continue
    allele, rt = rates[gene]
    ps = sorted(p for p, _ in muts if p not in allele); n = len(ps); b = uv.xbin(n)
    if b is None: continue
    pw, cum = rt[b]
    if n > int((pw > 0).sum()) or max(ps) >= len(pw): continue
    obs.append((u, n, b, uv.greenwood(ps, cum)))
    for _ in range(NDRAW): nul[n].append(uv.greenwood(uv.shuffled(n, pw, rng), cum))
med = {n : numpy.median(v) for n, v in nul.items()}
nulr = collections.defaultdict(list)
for n, v in nul.items(): nulr[uv.xbin(n)] += list(numpy.array(v) / med[n])
thr = {b : numpy.quantile(v, Q) for b, v in nulr.items()}
drop = set(u for u, n, b, s in obs if s / med[n] > thr[b])
nb = collections.Counter(b for _, _, b, _ in obs); db = collections.Counter(b for u, _, b, _ in obs if u in drop)
print('%s: %d reads, %d tested, %d left out (%.4f); by range of V mutations: %s' % (fin, len(rec['reads']), len(obs), len(drop), len(drop) / max(len(obs), 1),
      ' '.join('%d-%d: %d/%d' % (uv.XB[b] + (db[b], nb[b])) for b in sorted(nb))))
out = dict(rec)
out['reads'] = {u : v for u, v in rec['reads'].items() if u not in drop}
out['chosen'] = [u for u in rec['chosen'] if u not in drop]
for k in ['groups', 'groups_all']:
    out[k] = [g2 for g2 in ([u for u in g if u not in drop] for g in rec[k]) if g2]
if 'naive' in rec: out['naive'] = {u : v for u, v in rec['naive'].items() if u not in drop}
out['even_filter'] = {'quantile' : Q, 'left_out' : sorted(drop)}
json.dump(out, open(fout + '.tmp', 'w'))
os.replace(fout + '.tmp', fout)
