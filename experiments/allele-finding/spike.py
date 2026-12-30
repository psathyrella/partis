#!/usr/bin/env python
# spike a synthetic new allele into a real sample's recorded reads, then run the prototype on that gene: real SHM and artifacts, known truth.
# For a random fraction <rho> of the gene's reads (clone-collapse representatives), set the read's bases at the snp positions to the new allele's
# (S = template + snps): mutations at those positions are replaced by S. Reads then carry S plus their own real mutations, like a new allele's reads.
# spike.py --afrec <> --gl-seqs <> --gene <> --nsnp N --rho R --seed s [prototype options...]; prints one json line
import sys, json, random, collections
import numpy
argv = sys.argv[1:]
def pop(name, typ=str, default=None):
    if name in argv:
        i = argv.index(name); v = argv[i + 1]; del argv[i : i + 2]; return typ(v)
    return default
gene = pop('--gene'); nsnp = pop('--nsnp', int); rho = pop('--rho', float); seed = pop('--seed', int, 1)
sys.argv = [sys.argv[0]] + argv
src = open('/tmp/dralph/alrm/af/levelfree-frozen6.py').read().split("all_groups = []")[0]
exec(src)  # defines args, stage1, call_alleles, etc.
all_groups = []
rec = json.load(open(args.afrec)); glseqs = json.load(open(args.gl_seqs)); chosen = set(rec['chosen'])
tseq = glseqs[gene]
ex = rec['counts'][gene]['n_bases_to_exclude']; lo, n3 = ex['5p'] or 0, ex['3p'] or 0
reads = [(n, frozenset((p, b) for p, b in m)) for u, (g, n, m) in rec['reads'].items() if g == gene and u in chosen]
random.seed(seed); numpy.random.seed(seed)
cpos_hi = len(tseq) - max(n3, 3)
positions = sorted(random.sample(range(lo + 3, cpos_hi - 3), nsnp))
snps = frozenset((p, random.choice([b for b in 'ACGT' if b != tseq[p]])) for p in positions)
# the gene's own calls before spiking: spike only into reads that carry none of their snps, so the new allele is the template plus S and nothing else
base_alleles, _ = call_alleles(gene, tseq, [(n, m) for n, m in reads if args.max_n_mutes is None or n <= args.max_n_mutes])
base_snps = set(pb for na in base_alleles for pb in map(tuple, na['snps']))
spiked = []
nspk = 0
for n, m in reads:
    if len(m & base_snps) == 0 and random.random() < rho / max(0.05, 1 - sum(na['rho'] for na in base_alleles)):  # scale so the spiked share of all reads stays about rho
        mm = set(pb for pb in m if pb[0] not in positions) | set(snps)
        spiked.append((len(mm), frozenset(mm))); nspk += 1
    else:
        spiked.append((n, m))
spiked = [(n, m) for n, m in spiked if args.max_n_mutes is None or n <= args.max_n_mutes]
if args.rho_floor_quantile is not None:  # sample floor from every gene, the spiked one included (it is one gene of many)
    all_rho = []
    for g in set(g for g, _, _ in rec['reads'].values()):
        rr = spiked if g == gene else [(n, frozenset((p, b) for p, b in m)) for u, (gg, n, m) in rec['reads'].items() if gg == g and u in chosen and (args.max_n_mutes is None or n <= args.max_n_mutes)]
        if len(rr) < 50: continue
        s1, _ = stage1(rr, max(n for n, _ in rr), tseq=glseqs.get(g))
        all_rho += [fo['rho'] for fo in s1.values()]
    args.min_rho = max(args.min_rho, float(numpy.quantile(all_rho, args.rho_floor_quantile)))
new_alleles, keep = call_alleles(gene, tseq, spiked)
called = [frozenset(map(tuple, na['snps'])) for na in new_alleles]
found = snps in called
partial = [c for c in called if c != snps and len(c & snps) > 0]
basesets = [frozenset(map(tuple, na['snps'])) for na in base_alleles]
other = [c for c in called if len(c & snps) == 0 and c not in basesets]  # new calls that weren't there before spiking and don't involve S
print(json.dumps({'gene' : gene, 'nsnp' : nsnp, 'rho' : rho, 'seed' : seed, 'n_reads' : len(spiked), 'n_spiked' : nspk, 'snps' : sorted(snps), 'found' : found, 'n_partial' : len(partial), 'partial' : [sorted(c) for c in partial], 'n_other' : len(other), 'other' : [sorted(c) for c in other], 'n_base' : len(base_alleles), 'base_lost' : sum(1 for b in basesets if b not in called), 'min_rho' : args.min_rho}))
