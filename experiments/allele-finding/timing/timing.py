# wall time of the prototype (pooled h(x), w <= 50) at several stage 1 thresholds (--min-lr-candidate), on a few 20,000-read #500 runs
import subprocess, time, sys, json, os
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
runs = [B + '/rep-base10-vsearch/ratio/sample/tang-AG391/mm-1/seed-1', B + '/rep-e2e-vsearch/ratio/template-removed/mm-1/seed-1', B + '/rep-clonal-vsearch/ratio/geometric-5/e2e/template-removed/mm-1/seed-1']
print('| run | ' + ' | '.join('stage 1 LR %s: seconds (new alleles)' % t for t in ['10', '5', '3', '2']) + ' |')
for O in runs:
    cells = []
    for t in ['10', '5', '3', '2']:
        outf = '/tmp/dralph/alrm/af/timing/out-%s.json' % t
        cmd = [sys.executable, '/tmp/dralph/alrm/af/levelfree-frozen8.py', '--smooth-h', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23',
               '--stage3-null-w0', '--pooled-h', '--max-w', '50', '--min-lr-candidate', t, '--consensus-extend', '--outfname', outf]
        t0 = time.time()
        subprocess.check_call(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        n = sum(len(g['new']) for g in json.load(open(outf))['genes'].values())
        cells.append('%.1f (%d)' % (time.time() - t0, n))
    print('| %s | %s |' % (O[len(B) + 1:], ' | '.join(cells)), flush=True)
