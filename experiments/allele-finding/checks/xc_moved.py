# reads --cross-closest moves to a closer template, on a few 20,000-read #500 runs of each kind
import subprocess, sys
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
for O in [B + '/rep-base10-vsearch/ratio/sample/tang-AG391/mm-1/seed-1', B + '/rep-base10-vsearch/ratio/sample/briney-326780-1/mm-2/seed-1', B + '/rep-e2e-vsearch/ratio/template-removed/mm-1/seed-1',
          B + '/rep-e2e-vsearch/ratio/template-kept/mm-0.15/seed-2', B + '/rep-clonal-vsearch/ratio/geometric-5/e2e/template-removed/mm-1/seed-1']:
    out = subprocess.run([sys.executable, '/tmp/dralph/alrm/af/levelfree-frozen8.py', '--cross-closest', '--smooth-h', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23',
                          '--stage3-null-w0', '--pooled-h', '--max-w', '50', '--min-lr-candidate', '3', '--consensus-extend', '--outfname', '/tmp/dralph/alrm/af/checks/xcm.json'], capture_output=True, text=True).stdout
    import json
    n = json.load(open('/tmp/dralph/alrm/af/checks/xcm.json'))['n_reads']
    print('%-80s %s of %d reads' % (O[len(B) + 1:], [l.strip() for l in out.splitlines() if 'moved' in l], n))
