# How unevenly a read's V mutations are spread along V, against shuffled copies (used by checks/shm_scan.py and checks/even_filter.py).
# Expected rates: per sample, gene and range of the number of V mutations, w_i = mutations at position i among one read per collapse group (groups_all, its
# least mutated read), plus 0.1 x the gene's profile over all ranges scaled to the same total; positions mutated in more than 30% of those reads (likely an
# allele's SNPs) are left out. A shuffled copy of a read keeps its number of mutations n and puts them at n distinct positions drawn with probability w.
# Greenwood's statistic: positions mapped to the cumulative share of w (the middle of each position's share), the sum of squared gaps between successive
# mutations and the ends 0 and 1; large when the rate goes up and down along V.
import collections, numpy
XB = [(2, 5), (6, 10), (11, 15), (16, 23), (24, 40), (41, 80)]
MIN_GENE_READS = 100
def xbin(n):
    for i, (lo, hi) in enumerate(XB):
        if lo <= n <= hi: return i
    return None
def greenwood(q, cum):
    q = numpy.asarray(q)
    lo = numpy.where(q > 0, cum[numpy.maximum(q - 1, 0)], 0.)
    u = numpy.sort((lo + cum[q]) / 2)
    d = numpy.diff(numpy.concatenate([[0.], u, [1.]]))
    return float(numpy.sum(d * d))
def gene_rates(rec):  # gene -> (positions left out, {range index : (w normalized, cumulative w)}), from one read per collapse group
    reads = rec['reads']
    use = [min((u for u in g if u in reads), key=lambda q: (reads[q][1], q)) for g in rec['groups_all'] if any(u in reads for u in g)]
    bygene = collections.defaultdict(list)
    for u in use:
        bygene[reads[u][0]].append([p for p, _ in reads[u][2]])
    out = {}
    for gene, rl in bygene.items():
        c = collections.Counter(p for ps in rl for p in ps)
        if len(rl) < MIN_GENE_READS or len(c) == 0: continue
        allele = set(p for p, v in c.items() if v > 0.3 * len(rl))
        L = max(c) + 1
        call = numpy.zeros(L)
        for ps in rl:
            for p in ps:
                if p not in allele: call[p] += 1
        if call.sum() == 0: continue
        wb = collections.defaultdict(lambda: numpy.zeros(L))
        for ps in rl:
            ps = [p for p in ps if p not in allele]; b = xbin(len(ps))
            if b is not None: wb[b][ps] += 1
        rates = {}
        for b in range(len(XB)):
            w = wb[b] + 0.1 * call * max(wb[b].sum(), 1.) / call.sum()
            pw = w / w.sum()
            rates[b] = (pw, numpy.cumsum(pw))
        out[gene] = (allele, rates)
    return out
def shuffled(n, pw, rng):
    return sorted(rng.choice(len(pw), size=n, replace=False, p=pw))
