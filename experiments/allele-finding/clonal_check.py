# are the reads carrying (gene, pos, base) in a real sample clonally related? For the clone-collapse representatives carrying it, count distinct
# CDR3 nucleotide sequences (from the run's final sw-cache) against the same for an equal number of random representatives of the gene: clonal_check.py <sample dir> gene:pos:base ...
import sys, json, random, glob, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import utils
sd = sys.argv[1]
rec = json.load(open(sd + '/afrec.json')); chosen = set(rec['chosen'])
swf = glob.glob(sd + '/partis/sw-cache-*.yaml')[0]
_, antns, _ = utils.read_output(swf)
cdr3 = {}
for l in antns:
    cpos = l['codon_positions']
    for u, s in zip(l['unique_ids'], l['input_seqs']):
        cdr3[u] = l['seqs'][0][cpos['v'] : cpos['j'] + 3] if 'seqs' in l else None
random.seed(1)
for spec in sys.argv[2:]:
    gene, pos, base = spec.split(':'); pos = int(pos)
    gene_reads = [u for u, (g, n, m) in rec['reads'].items() if g == gene and u in chosen and n <= 23 and u in cdr3]
    carriers = [u for u in gene_reads if [pos, base] in rec['reads'][u][2]]
    rnd = random.sample(gene_reads, min(len(carriers), len(gene_reads)))
    def ndistinct(us): return len(set(cdr3[u] for u in us))
    top = collections.Counter(cdr3[u] for u in carriers).most_common(3)
    print('%-22s carriers %4d, distinct CDR3s %4d (random reps of the gene: %4d of %4d); largest CDR3 groups among carriers: %s' % (spec, len(carriers), ndistinct(carriers), ndistinct(rnd), len(rnd), ' '.join(str(c) for _, c in top)))
