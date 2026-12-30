# --drop-top-bins: without it the prototype's output on a run equals kcxc's; with it, what changes
import subprocess, sys, json
O = '/fh/fast/matsen_e/dralph/partis-germline-inference/rep-e2e-vsearch-rec/ratio/template-removed/mm-1/seed-1'
base = [sys.executable, '/tmp/dralph/alrm/af/levelfree-frozen8.py', '--smooth-h', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23',
        '--keep-clone-reads', '--stage3-null-w0', '--pooled-h', '--max-w', '50', '--min-lr-candidate', '3', '--cross-closest', '--consensus-extend']
ref = json.load(open(O + '/f8-sm-kcxc.json'))
for extra, out in [([], 'dt0.json'), (['--drop-top-bins'], 'dt1.json')]:
    of = '/tmp/dralph/alrm/af/checks/' + out
    subprocess.check_call(base + extra + ['--outfname', of], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    p = json.load(open(of))
    calls = sorted('%s+%s rho %.3f lr %.0f' % (g, '.'.join('%d%s' % tuple(pb) for pb in na['snps']), na['rho'], na['lr']) for g, gfo in p['genes'].items() for na in gfo['new'])
    print('drop-top-bins' if extra else 'default', '| same as kcxc:', p['genes'] == ref['genes'], '|', calls)
