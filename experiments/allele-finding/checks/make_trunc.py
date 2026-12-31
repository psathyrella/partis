# P17: simulated samples whose reads start where real reads start. For each of the 48 full-size generated-set whole-repertoire runs (e2e and clonal e2e), and
# for each of two real samples (Briney 326780 replicate 1: nearly every read starts 20-45 bases into V; Gidoni S2: most reads are full length, 3% start far
# in), each simulated read's 5' end is cut so that it starts at a V position drawn from the real sample's read starts (smith-waterman V 5' deletions,
# pooled over genes): the bases before V (fv insertion) plus, if the drawn start is past the read's own, the difference. Writes
# p17/trunc/<real sample>/<run path>/reads.fa. make_trunc.py
import sys, os, glob, json, random
sys.path.insert(0, '/tmp/dralph/wt-ratio-rec')
from partis import utils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
P = B + '/p17'
REAL = {'briney-1' : B + '/real2/briney-326780-1', 'gidoni-S2' : B + '/real2/gidoni/S2'}
starts = {}
for lab, d in REAL.items():
    _, alist, _ = utils.read_yaml_output(glob.glob(d + '/partis/sw-cache-*.yaml')[0])
    starts[lab] = [l['v_5p_del'] for l in alist]
json.dump(starts, open(P + '/real-read-starts.json', 'w'))
dirs = [l.strip() for l in open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt') if '-rec-n' not in l and ('/rep-e2e' in l or '/e2e/' in l)]
print(len(dirs), 'runs')
for O in dirs:
    R = B + '/runs/clonal/' + O.split('rep-clonal-vsearch-rec/ratio/')[1] if '/rep-clonal' in O else B + '/runs/e2e/ratio/' + O.split('rep-e2e-vsearch-rec/ratio/')[1]
    _, alist, _ = utils.read_yaml_output(R + '/simu.yaml')
    for lab in REAL:
        rng = random.Random(0)
        od = '%s/trunc/%s/%s' % (P, lab, R[len(B + '/runs/'):])
        os.makedirs(od, exist_ok=True)
        with open(od + '/reads.fa', 'w') as f:
            for l in alist:
                for iseq, (u, s) in enumerate(zip(l['unique_ids'], l['input_seqs'])):
                    cut = len(l['fv_insertion']) + max(0, rng.choice(starts[lab]) - l['v_5p_del'])
                    f.write('>%s\n%s\n' % (u, s[cut:]))
        with open(od + '/run.txt', 'w') as f: f.write(R + '\n')
    print(O, 'done')
