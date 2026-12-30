# per simulated V allele: reads in the sample (every uid allele finding saw) and reads after clone collapse (chosen); truth_one.py <replay dir> <run dir> <out json>
import sys, json, collections
O, R, outf = sys.argv[1:4]
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import utils
rec = json.load(open(O + '/afrec.json'))
uids, chosen = set(rec['reads']), set(rec['chosen'])
_, antns, _ = utils.read_output(R + '/simu.yaml')
n_all, n_chosen = collections.Counter(), collections.Counter()
for a in antns:
    for u in a['unique_ids']:
        if u in uids:
            n_all[a['v_gene']] += 1
            if u in chosen:
                n_chosen[a['v_gene']] += 1
json.dump({'all' : n_all, 'chosen' : n_chosen, 'n_uids' : len(uids), 'n_found' : sum(n_all.values())}, open(outf, 'w'))
