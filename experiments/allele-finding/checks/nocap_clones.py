# for a spurious call made without the 23-mutation cap: its carriers (every read on the template with all of its bases, from afrec-g.json) by true clone,
# and how many collapse groups (groups_all) those carriers fall in
import sys, json, collections
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import utils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/'
for rel, T, S in [('rep-clonal-vsearch-rec-n2000/ratio/geometric-5/e2e/template-kept/mm-2/seed-1', 'IGHV2-70*05', '110T.178A.185T.196G.230G.277G'),
                  ('rep-base10-vsearch-rec/ratio/sample/briney-326780-1/mm-2/seed-1', 'IGHV3-33*06', '8A.38C.91A.233A.262T.284T')]:
    import glob
    cands = glob.glob(B + rel.replace('seed-1', 'seed-*'))
    for O in cands:
        rec = json.load(open(O + '/afrec-g.json'))
        Sset = set((int(x[:-1]), x[-1]) for x in S.split('.'))
        car = [u for u, (g, n, m) in rec['reads'].items() if g == T and Sset <= set(map(tuple, m))]
        if not car: continue
        R = json.load(open(O + '/score-kcxc.json'))['run']
        _, antns, _ = utils.read_output(R + '/simu.yaml')
        clone = {u : i for i, a in enumerate(antns) for u in a['unique_ids']}
        tv = {u : a['v_gene'] for a in antns for u in a['unique_ids']}
        grp = {u : i for i, g in enumerate(rec['groups_all']) for u in g}
        cc = collections.Counter(clone.get(u) for u in car)
        print(O.split('inference/')[1][:75], T + '+' + S)
        print('  %d carriers, true V %s; %d true clones (largest: %s); %d collapse groups; mutations: median %d' % (len(car), collections.Counter(tv.get(u) for u in car).most_common(2), len(cc), cc.most_common(3), len(set(grp.get(u) for u in car)), sorted(rec['reads'][u][1] for u in car)[len(car) // 2]))
        break
