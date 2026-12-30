# simulated alleles with < 10 / < 100 true reads among a replay's reads (afrec reads), summed over replay dirs: nreads_sub.py <replay dir> ...
import sys, json, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import utils, glutils
n10 = n100 = ntot = 0
for O in sys.argv[1:]:
    R = json.load(open(O + '/score-post2.json'))['run']
    _, antns, _ = utils.read_output(R + '/simu.yaml')
    tv = {u: l['v_gene'] for l in antns for u in l['unique_ids']}
    uids = json.load(open(O + '/afrec.json'))['reads']
    c = collections.Counter(tv[u] for u in uids if u in tv)
    sim = glutils.read_glfo(R + '/germlines/simulation', 'igh')['seqs']['v']
    for g in sim:
        ntot += 1; n10 += c[g] < 10; n100 += c[g] < 100
print(ntot, n10, n100)
