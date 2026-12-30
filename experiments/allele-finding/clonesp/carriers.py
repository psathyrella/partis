# for a called new allele (template + (position, base) list): the chosen reads carrying all of its bases, with each read's true V allele and true clone (simu.yaml)
# carriers.py <replay dir> <template> <p><b>.<p><b>...
import sys, json, collections
O, T, S = sys.argv[1:4]
S = set((int(x[:-1]), x[-1]) for x in S.split('.'))
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import utils
rec = json.load(open(O + '/afrec.json'))
R = json.load(open(O + '/score-post2.json'))['run']
chosen = set(rec['chosen'])
_, antns, _ = utils.read_output(R + '/simu.yaml')
truth = {}
for i, a in enumerate(antns):
    for u in a['unique_ids']:
        truth[u] = (i, a['v_gene'], len(a['unique_ids']))
on_t = [u for u in chosen if rec['reads'][u][0] == T]
car = [u for u in on_t if S <= set(map(tuple, rec['reads'][u][2]))]
print('%d chosen reads on %s, %d carry all of %s' % (len(on_t), T, len(car), sorted(S)))
print('true V of carriers:', collections.Counter(truth[u][1] for u in car if u in truth))
fam = collections.Counter(truth[u][0] for u in car if u in truth)
print('carriers per true clone (clone index: carriers, clone size):', [(f, c, len(antns[f]['unique_ids'])) for f, c in fam.most_common(10)])
# how many reads of each of those clones are chosen, and their true V
for f, c in fam.most_common(5):
    us = antns[f]['unique_ids']
    print('  clone %d: %d reads, %d chosen, v %s, chosen reads with all of S: %d' % (f, len(us), sum(u in chosen for u in us), antns[f]['v_gene'], c))
print('true V of all chosen reads on the template:', collections.Counter(truth[u][1] for u in on_t if u in truth).most_common(5))
