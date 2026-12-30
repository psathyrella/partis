# check: after the keep-every-read subsample fix, the prototype's output on a whole-repertoire run (no --subsample) is unchanged
import subprocess, sys, json
O = '/fh/fast/matsen_e/dralph/partis-germline-inference/rep-clonal-vsearch-rec/ratio/geometric-5/e2e/template-removed/mm-1/seed-1'
out = '/tmp/dralph/alrm/af/checks/kcsub.json'
subprocess.check_call([sys.executable, '/tmp/dralph/alrm/af/levelfree-frozen8.py', '--smooth-h', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23',
                       '--keep-clone-reads', '--stage3-null-w0', '--pooled-h', '--max-w', '50', '--min-lr-candidate', '3', '--consensus-extend', '--outfname', out], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
a, b = json.load(open(O + '/f8-sm-kcphl3.json')), json.load(open(out))
print('identical:', a['genes'] == b['genes'], sum(len(g['new']) for g in a['genes'].values()), 'new alleles')
